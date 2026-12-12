"""Filter a probe pool using reverse-complement BLASTN alignments."""

from __future__ import annotations

from collections import Counter, defaultdict
from heapq import heapify, heappop, heappush
from numbers import Integral, Real
from pathlib import Path
import re
from string import Formatter
import subprocess
from tempfile import TemporaryDirectory

import pandas as pd

from ._optimizer_units import collapse_units


def _blastn_hits(sequences):
    with TemporaryDirectory(prefix="uprobe-cross-hybridization-") as temp:
        fasta = Path(temp) / "oligos.fa"
        hits = Path(temp) / "hits.tsv"
        with fasta.open("w", encoding="ascii") as handle:
            for index, sequence in enumerate(sequences):
                handle.write(f">o{index}\n{sequence}\n")
        command = [
            "blastn", "-task", "blastn-short", "-word_size", "4",
            "-query", str(fasta), "-subject", str(fasta), "-dust", "no",
            "-soft_masking", "false", "-evalue", "1000000",
            # Retain every subject and use BLASTN's unlimited per-subject HSP default.
            "-max_target_seqs", str(len(sequences)),
            "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send",
            "-out", str(hits),
        ]
        try:
            subprocess.run(command, capture_output=True, text=True, check=True)
        except FileNotFoundError as exc:
            raise RuntimeError("cross_hybridization requires blastn on PATH") from exc
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"BLASTN failed: {exc.stderr.strip()}") from exc
        with hits.open(encoding="ascii") as handle:
            for line in handle:
                query, subject, identity, length, *coords = line.split()
                yield int(query[1:]), int(subject[1:]), float(identity), int(length), *map(int, coords)


def _sequence(value, name):
    if not isinstance(value, str):
        raise ValueError(f"Expected a nucleotide sequence in {name!r}")
    value = value.upper().replace("U", "T")
    if not re.fullmatch(r"[ACGTRYSWKMBDHVN]*", value):
        raise ValueError(f"Invalid nucleotide sequence in {name!r}")
    return value


def _probe_definition(probes, name):
    owner, *parts = name.split(".")
    definition = probes.get(owner)
    for part in parts:
        definition = (definition or {}).get("parts", {}).get(part)
    if definition is None:
        raise ValueError(f"Unknown oligo or named probe part: {name!r}")
    return definition


def _part_spans(definition, name, sequence, row, requested, spans, offset=0):
    spans[name].append((offset, offset + len(sequence)))
    if not any(part.startswith(f"{name}.") for part in requested):
        return
    template = definition.get("template")
    if not isinstance(template, str):
        raise ValueError(f"Cannot resolve named coordinates within {name!r}")
    cursor = 0
    for literal, field, spec, conversion in Formatter().parse(template):
        literal = _sequence(literal, name)
        if not sequence.startswith(literal, cursor):
            raise ValueError(f"Probe sequence disagrees with template for {name!r}")
        cursor += len(literal)
        if field is None:
            continue
        child = f"{name}.{field}"
        child_definition = definition.get("parts", {}).get(field)
        if spec or conversion or child_definition is None or child not in row:
            raise ValueError(f"Cannot resolve coordinates of probe part {child!r}")
        child_sequence = _sequence(row[child], child)
        if not sequence.startswith(child_sequence, cursor):
            raise ValueError(f"Probe sequence disagrees with part {child!r}")
        _part_spans(child_definition, child, child_sequence, row, requested, spans, offset + cursor)
        cursor += len(child_sequence)
    if cursor != len(sequence):
        raise ValueError(f"Probe sequence disagrees with template length for {name!r}")


def _settings(config, protocol):
    if not isinstance(config, dict) or config.get("aligner", "blastn") != "blastn":
        raise ValueError("cross_hybridization expects a mapping with aligner: blastn")
    identity = config.get("perc_identity", 80)
    coverage = config.get("coverage", 0)
    minimum = config.get("min_alignment_length", 10)
    for name, value in (("perc_identity", identity), ("coverage", coverage)):
        if isinstance(value, bool) or not isinstance(value, Real) or not 0 <= value <= 100:
            raise ValueError(f"{name} must be a percentage in [0, 100]")
    if isinstance(minimum, bool) or not isinstance(minimum, Integral) or minimum < 4:
        raise ValueError("min_alignment_length must be an integer >= 4 (BLASTN word size)")
    strategy = config.get("strategy", "remove_by_degree")
    if strategy not in ("remove_by_degree", "remove_by_larger_region"):
        raise ValueError(f"Unknown cross-hybridization strategy: {strategy!r}")

    probes = (protocol or {}).get("probes", {})
    if protocol is not None and (not isinstance(probes, dict) or not probes):
        raise ValueError("protocol.probes must name the physical oligos")
    selected = config.get("oligos", list(probes))
    if (not isinstance(selected, (tuple, list)) or not selected
            or any(not isinstance(name, str) or not name for name in selected)):
        raise ValueError("oligos must list named probe columns or protocol parts")
    if not probes:
        if any("." in name for name in selected):
            raise ValueError("Named probe parts require protocol.probes")
        probes = dict.fromkeys(selected, {})

    rules = defaultdict(list)
    requested = set(selected)
    interactions = config.get("allowed_interactions", [])
    if not isinstance(interactions, (tuple, list)):
        raise ValueError("allowed_interactions must list part pairs and scopes")
    for rule in interactions:
        parts = rule.get("parts") if isinstance(rule, dict) else None
        if (not isinstance(parts, (tuple, list)) or len(parts) != 2
                or any(not isinstance(part, str) or "." not in part for part in parts)
                or rule.get("scope") not in ("unit", "pool")):
            raise ValueError("allowed_interactions requires two named parts and a unit or pool scope")
        first, second = parts
        a, b = first.split(".")[0], second.split(".")[0]
        pool = rule["scope"] == "pool"
        rules[a, b].append((first, second, pool))
        rules[b, a].append((second, first, pool))
        requested.update(parts)
    for name in requested:
        _probe_definition(probes, name)
    return probes, selected, requested, rules, identity, coverage, minimum, strategy


def _occurrences(df, probes, selected, requested):
    occurrences = defaultdict(set)
    spans_by_row = []
    unit_indices = {}
    owners = sorted({name.split(".")[0] for name in requested})
    for values in df.itertuples(index=False, name=None):
        row = dict(zip(df.columns, values))
        key = (row["target"], *(row[name] for name in probes))
        unit = unit_indices.setdefault(key, len(spans_by_row))
        spans = defaultdict(list)
        for owner in owners:
            if owner not in row:
                raise ValueError(f"Missing physical oligo column {owner!r}")
            sequence = _sequence(row[owner], owner)
            if not sequence:
                raise ValueError(f"Empty physical oligo {owner!r} at unit {unit}")
            _part_spans(probes[owner], owner, sequence, row, requested, spans)
        for name in requested:
            if not spans[name]:
                raise ValueError(f"Probe part {name!r} has no coordinates in its physical oligo")
        if unit < len(spans_by_row):
            if any(spans[name] != spans_by_row[unit][name] for name in requested):
                raise ValueError(f"Duplicate functional unit {unit} has inconsistent probe part coordinates")
            continue
        for name in selected:
            owner = name.split(".")[0]
            for start, end in spans[name]:
                if start < end:
                    sequence = _sequence(row[owner][start:end], owner)
                    occurrences[sequence].add((unit, owner, start))
        spans_by_row.append(spans)
    return occurrences, spans_by_row


def _within(spans, name, start, end):
    return any(a <= start and end <= b for a, b in spans[name])


def _conflicts(occurrences, spans, rules, identity, coverage, minimum):
    sequences = list(occurrences)
    copies = list(occurrences.values())
    edges = set()
    allowed = set()
    seen = set()
    if not sequences:
        return edges, 0
    for query, subject, match, length, qs, qe, ss, se in _blastn_hits(sequences):
        if match < identity or length < minimum or (qe - qs) * (se - ss) >= 0:
            continue
        q0, q1 = min(qs, qe) - 1, max(qs, qe)
        s0, s1 = min(ss, se) - 1, max(ss, se)
        covered = max((q1 - q0) / len(sequences[query]), (s1 - s0) / len(sequences[subject]))
        if 100 * covered < coverage:
            continue
        coordinates = tuple(sorted(((query, q0, q1), (subject, s0, s1))))
        if coordinates in seen:
            continue
        seen.add(coordinates)
        for a, left, x in copies[query]:
            for b, right, y in copies[subject]:
                if a == b and left == right:
                    continue  # Intramolecular folding uses existing probe attributes.
                if any(
                    (pool or a == b)
                    and _within(spans[a], first, x + q0, x + q1)
                    and _within(spans[b], second, y + s0, y + s1)
                    for first, second, pool in rules.get((left, right), ())
                ):
                    endpoints = ((a, left, x + q0, x + q1), (b, right, y + s0, y + s1))
                    allowed.add(tuple(sorted(endpoints)))
                else:
                    edges.add((min(a, b), max(a, b)))
    return edges, len(allowed)


def _prune(edges, targets, strategy):
    removed = {a for a, b in edges if a == b}
    counts = Counter(target for row, target in enumerate(targets) if row not in removed)
    neighbors = defaultdict(set)
    for a, b in edges:
        if a not in removed and b not in removed:
            neighbors[a].add(b)
            neighbors[b].add(a)

    def priority(row):
        if strategy == "remove_by_larger_region":
            return -counts[targets[row]], -len(neighbors[row]), -row
        return 0, -len(neighbors[row]), -row

    # Degrees and target counts only decrease, so stale priorities can be fixed lazily.
    heap = [priority(row) for row in neighbors]
    heapify(heap)
    while heap:
        entry = heappop(heap)
        row = -entry[-1]
        if not neighbors[row]:
            continue
        current = priority(row)
        if entry != current:
            heappush(heap, current)
            continue
        removed.add(row)
        counts[targets[row]] -= 1
        for other in neighbors[row]:
            neighbors[other].remove(row)
        neighbors[row].clear()
    return removed


def cross_hybridization(df: pd.DataFrame, config: dict, *, protocol: dict | None = None):
    """Return the retained functional units and a JSON-serializable report.

    An opposite-strand HSP must meet all three thresholds. Coverage is the larger
    percentage of either selected sequence spanned by the HSP, and alignment
    length includes gap columns. Named parts retain their parent oligo and
    coordinates. Unit and pool exemptions apply only to HSPs contained in both
    configured parts. BLASTN requires a four-base seed and can miss potential
    duplexes. This reports sequence-level predictions.
    """
    probes, selected, requested, rules, identity, coverage, minimum, strategy = _settings(config, protocol)
    units = collapse_units(df, tuple(probes))
    targets = units["target"].tolist() if not units.empty else []
    occurrences, spans = _occurrences(df, probes, selected, requested)
    edges, allowed = _conflicts(occurrences, spans, rules, identity, coverage, minimum)
    removed = _prune(edges, targets, strategy)
    keep = [row for row in range(len(units)) if row not in removed]
    before = Counter(targets)
    after = Counter(targets[row] for row in keep)
    return units.iloc[keep].copy(), {
        "input_units": len(units),
        "output_units": len(keep),
        "conflicts_before": len(edges),
        "conflicts_after": sum(a not in removed and b not in removed for a, b in edges),
        "allowed_interaction_count": allowed,
        "removed_units": len(removed),
        "per_target_counts": {str(target): {"input_units": n, "output_units": after[target]}
                              for target, n in before.items()},
    }
