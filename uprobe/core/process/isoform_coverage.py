"""Measure coverage of a complete transcript universe by functional probes."""

from __future__ import annotations

import ast
from collections.abc import Mapping
from numbers import Integral
import re
from string import Formatter

import pandas as pd

from ..layout import compile_layout
from ..utils import reverse_complement
from ._optimizer_units import oligo_columns


def _target_reference(node):
    if isinstance(node, ast.Name) and node.id == 'target_region':
        return 'target_region'
    if (isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name)
            and node.value.id == 'target_parts' and isinstance(node.slice, ast.Constant)
            and isinstance(node.slice.value, str)):
        return f'target_parts.{node.slice.value}'
    return None


def _expression_sites(node):
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Add):
        return _expression_sites(node.left) | _expression_sites(node.right)
    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id == 'rc' and len(node.args) == 1 and not node.keywords):
        reference = _target_reference(node.args[0])
        if reference:
            return {reference}
    # A directly copied sense segment is not a complementary binding arm.
    if _target_reference(node):
        return set()
    if any(isinstance(item, ast.Name) and item.id in {'target_region', 'target_parts'}
           for item in ast.walk(node)):
        raise ValueError('unsupported target-dependent probe expression')
    return set()


def _probe_sites(probe):
    if 'expr' in probe:
        return _expression_sites(ast.parse(probe['expr'], mode='eval').body)
    sites = set()
    for _, part, _, _ in Formatter().parse(probe.get('template', '')):
        if part is not None:
            sites.update(_probe_sites(probe['parts'][part]))
    return sites


def _binding_plan(columns, protocol, extract):
    probes = protocol.get('probes', {})
    if not probes and len(columns) == 1:
        return [{'target_region'}], None
    sites = [_probe_sites(probes[column]) for column in columns]
    if not sites or not all(sites):
        raise ValueError('missing binding expressions for one or more oligos')
    named = set.union(*sites) - {'target_region'}
    compiled = None
    if named:
        compiled = compile_layout(extract.get('layout'), extract.get('length'))
        if not named <= {f'target_parts.{name}' for name in compiled[0]}:
            raise ValueError('binding expressions reference undefined layout parts')
    return sites, compiled


def _sequence(value):
    return value.upper().replace('U', 'T') if isinstance(value, str) else ''


def _layout_parts(row, region, compiled):
    names, combinations = compiled
    columns = [f'target_parts.{name}' for name in names]
    layouts = []
    for sizes in combinations.get(len(region), ()):
        segments = {}
        offset = 0
        for column, size in zip(columns, sizes):
            segment = region[offset:offset + size]
            recorded_length = row.get(column + '.length', size)
            if ((column in row and _sequence(row[column]) != segment)
                    or pd.isna(recorded_length) or recorded_length != size):
                break
            segments[column] = segment
            offset += size
        else:
            layouts.append(segments)
    if len(layouts) != 1:
        raise ValueError('candidate layout is missing, inconsistent, or ambiguous')
    return layouts[0]


def _binding_pattern(row, sequences, sites, compiled, inferred):
    region = _sequence(row.get('target_region'))
    if not region or not all(sequences):
        raise ValueError('missing target region or physical oligo sequence')
    parts = _layout_parts(row, region, compiled) if compiled else {}
    references = {**parts, 'target_region': region}
    named = set.union(*sites)
    for sequence, oligo_sites in zip(sequences, sites):
        for site in oligo_sites:
            segment = references[site]
            if not re.fullmatch(r'[ACGT]+', segment):
                raise ValueError('missing or ambiguous binding site sequence')
            complement = reverse_complement(segment)
            if (inferred and complement != sequence) or complement not in sequence:
                raise ValueError('oligo sequence does not substantiate the required binding site')
    if 'target_region' in named:
        return region

    # Anchor only the binding span. Internal spacers constrain the distance
    # between arms, while terminal non-binding bases impose no extra constraint.
    keys = list(parts)
    bound_indices = [index for index, key in enumerate(keys) if key in named]
    return ''.join(
        parts[key] if key in named else f'.{{{len(parts[key])}}}'
        for key in keys[bound_indices[0]:bound_indices[-1] + 1]
    )


def isoform_coverage(
    df: pd.DataFrame,
    config: dict,
    *,
    protocol: dict | None = None,
    evaluation_transcripts: Mapping | None = None,
) -> dict:
    """Evaluate exact binding per target against explicit 5'-to-3' transcripts.

    Supply the full evaluation universe as {target: {transcript_id: sequence}}.
    Design transcript annotations do not establish coverage. Protocol probe
    expressions identify whole target windows or named layout parts that each
    oligo reverse-complements. Recorded layout sizes fix the binding geometry.
    Without a protocol, only a single oligo equal to rc(target_region) can be
    evaluated via the conventional 'probe' column. Ambiguous transcript bases
    do not establish exact matches.
    """
    threshold = config.get('min_probes_per_isoform', 1)
    if isinstance(threshold, bool) or not isinstance(threshold, Integral) or threshold < 1:
        raise ValueError('min_probes_per_isoform must be a positive integer')
    if evaluation_transcripts is not None and not isinstance(evaluation_transcripts, Mapping):
        raise ValueError('evaluation_transcripts must map targets to transcript sequences')
    if len(df) and ('target' not in df or df['target'].isna().any()):
        raise ValueError('isoform_coverage requires a target for each candidate')

    protocol = protocol or {}
    universe = evaluation_transcripts or {}
    extract = protocol.get('extracts', {}).get('target_region', {})
    raw_source = str(extract.get('source', '')).lower() in {'genome', 'dna', 'direct', 'custom'}
    groups = df.groupby('target', sort=False, observed=True).indices if 'target' in df else {}
    transcript_column = next((col for col in ('transcript_names', 'transcript_name') if col in df), None)
    plan_error = None
    if len(df) and not raw_source:
        try:
            if protocol.get('probes'):
                columns = oligo_columns(df, protocol)
            elif 'probe' in df and 'layout_id' not in df:
                columns = ['probe']
            else:
                raise ValueError('physical oligos require protocol.probes')
            sites, compiled = _binding_plan(columns, protocol, extract)
        except (KeyError, SyntaxError, ValueError) as exc:
            plan_error = str(exc)

    report = {}
    for target in dict.fromkeys([*groups, *(protocol.get('targets') or []), *universe]):
        rows = df.iloc[groups.get(target, [])]
        if raw_source or (len(rows) and transcript_column and rows[transcript_column].map(lambda names: names in ('custom', ['custom'])).all()):
            report[str(target)] = {'status': 'not_applicable', 'reason': 'no transcript definition'}
            continue
        transcripts = universe.get(target)
        if not isinstance(transcripts, Mapping) or not transcripts:
            report[str(target)] = {'status': 'insufficient_data', 'reason': 'missing evaluation transcripts'}
            continue
        sequences = {name: _sequence(sequence) for name, sequence in transcripts.items()}
        if any(not isinstance(name, str) or not name.strip()
               or not re.fullmatch(r'[ACGTRYSWKMBDHVN]+', sequence)
               for name, sequence in sequences.items()):
            report[str(target)] = {'status': 'insufficient_data', 'reason': 'invalid evaluation transcript'}
            continue
        if len(rows) and plan_error is not None:
            report[str(target)] = {'status': 'insufficient_data', 'reason': plan_error}
            continue

        patterns = {}
        try:
            for row in rows.to_dict('records'):
                unit = tuple(_sequence(row[column]) for column in columns)
                pattern = _binding_pattern(row, unit, sites, compiled, not protocol.get('probes'))
                patterns.setdefault(unit, set()).add(pattern)
        except ValueError as exc:
            report[str(target)] = {'status': 'insufficient_data', 'reason': str(exc)}
            continue
        compiled_patterns = [tuple(re.compile(pattern) for pattern in alternatives)
                             for alternatives in patterns.values()]
        counts = {
            name: sum(any(pattern.search(sequence) for pattern in alternatives)
                      for alternatives in compiled_patterns)
            for name, sequence in sequences.items()
        }
        values = counts.values()
        total = len(counts)
        covered = sum(value > 0 for value in values)
        report[str(target)] = {
            'status': 'ok',
            'isoform_coverage': covered / total,
            'effective_isoform_coverage': sum(value >= threshold for value in values) / total,
            'mean_probes_per_isoform': sum(values) / total,
            'min_probes_per_isoform': min(values),
            'isoform_probe_counts': counts,
            'total_isoforms': total,
            'covered_isoforms': covered,
        }
    return report
