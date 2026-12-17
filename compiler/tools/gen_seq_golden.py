#!/usr/bin/env python
"""Golden values for the native sequence kernels (crate upl-seq), from U-Probe (main, see uprobe_ref.py).

Every value is produced by the U-Probe function the pipeline itself calls (and, for the
primer3 Tm, by primer3-py through uprobe's ``cal_temp``); nothing is re-derived here, except
the two places marked "spec" below, where 0.7.0 has no function of its own:

- ``seqops.tsv``: UPL slices are checked against Python slicing, concatenation against ``+``.
- ``matches.tsv``: a UPL base pattern is rewritten as the regular expression with the same
  meaning (an IUPAC code becomes a character class) and run through U-Probe's
  ``apply_sequence_filter``.

Run from the repository root with the reference environment (see compiler/spec/kernels.md):

    compiler/.ref-venv/bin/python compiler/tools/gen_seq_golden.py

The output is deterministic for a given seed and given package versions.
"""
import argparse
import importlib.metadata
import math
import platform
import random
import sys
from pathlib import Path

import pandas as pd

import uprobe
import uprobe_ref
from uprobe.core import composition, hybridization
from uprobe.core.attributes import TM_FORMULAS, _add_attributes, _attributes
from uprobe.core.process.sequence_filter import apply_sequence_filter
from uprobe.core.utils import reverse_complement

SEED = 20261214
N_RANDOM = 2000
OUT = Path(__file__).resolve().parent.parent / 'crates' / 'upl-seq' / 'tests' / 'golden'

GRID = {
    'temperature_c': [37, 47, 60],  # read by no Tm formula; declared to show that
    'na_mM': [50, 115, 300, 390, 1000],
    'mg_mM': [0, 1.5, 10],
    'dntp_mM': [0, 0.6, 1],
    'probe_nM': [0.25, 5, 50, 500],
    'formamide_pct': [0, 10, 30, 50],
}
METHODS = hybridization.TM_METHODS
IUPAC = {'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'R': '[AG]', 'Y': '[CT]', 'S': '[CG]', 'W': '[AT]',
         'K': '[GT]', 'M': '[AC]', 'B': '[CGT]', 'D': '[AGT]', 'H': '[ACT]', 'V': '[ACG]', 'N': '[ACGT]'}
PATTERNS = [
    'A{5}|T{5}|C{5}|G{5}', 'AAAAA', 'GGGG', 'CTCGAG', '^S{2}', 'S{2}$', 'GCTNAGC', 'CCAN{6}TGG',
    '^N{1,}$', '^B{0,}$', '^H', 'G{4}|C{4}', '^A|T$', '(AC){3}', '(A|AC){2}G', '(GC|CG|S{3}){2,}',
    'W{6,}', 'S{8,10}', '^(A|C|G|T){10,20}$', 'R{4}Y{4}', 'K{0}', 'M{2,3}K', 'D{5}V', '^N{60}', 'N{61}',
    '(A{0,2}){0,3}C', '(T{0,}G){0,}C$', '((G|C){2}W){2}', '^G', 'C$', 'TTAGGG', '(CA){4,}|(TG){4,}', 'A{2,}C{2,}G{2,}',
    '^(S{1,}W{1,}){1,3}$', 'N{10}S{3}$', 'ACGT', '(ACGT){2}', 'V{12}', 'H{0,2}GG',
]


def fmt(value):
    """An int as is, a float by its shortest round-trip text, NaN as 'nan'."""
    if isinstance(value, bool):
        return '1' if value else '0'
    if isinstance(value, int):
        return str(value)
    value = float(value)
    if math.isnan(value):
        return 'nan'
    return repr(value)


def call(function, *args, **kwargs):
    try:
        return fmt(function(*args, **kwargs))
    except Exception as exc:  # recorded: the kernels document what Python raises
        return f'ERR:{type(exc).__name__}'


def random_seq(rng, length, gc=0.5, alphabet=None):
    if alphabet:
        return ''.join(rng.choice(alphabet) for _ in range(length))
    return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(length))


def build_sequences(rng):
    seqs = []

    def add(kind, seq):
        seqs.append((kind, seq))

    for _ in range(N_RANDOM):
        add('random', random_seq(rng, rng.randint(10, 120), rng.uniform(0.1, 0.9)))
    for length in range(55, 67):  # around primer3's 60-nt switch of formula
        for _ in range(12):
            add('near60', random_seq(rng, length, rng.uniform(0.2, 0.8)))
    add('empty', '')
    for length in range(1, 10):
        for _ in range(8):
            add('short', random_seq(rng, length, rng.uniform(0.1, 0.9)))
    for base in 'ACGT':
        for length in (1, 2, 3, 4, 5, 8, 10, 30, 59, 60, 61, 120):
            add('homopolymer', base * length)
    for unit in ('AC', 'GT', 'AT', 'CG', 'CA', 'TTAGGG', 'GGGGCC', 'ACGT'):
        for length in (12, 24, 60, 66):
            add('repeat', (unit * 60)[:length])
    for half in (1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 29, 30, 31, 40, 60):
        for _ in range(4):
            left = random_seq(rng, half, rng.uniform(0.2, 0.8))
            add('palindrome', left + reverse_complement(left))
    for _ in range(40):
        seq = list(random_seq(rng, rng.randint(2, 80), rng.uniform(0.2, 0.8)))
        for _ in range(rng.randint(1, 4)):
            seq[rng.randrange(len(seq))] = 'N'
        add('with_n', ''.join(seq))
    for seq in ('N', 'NN', 'NNNNNNNN', 'ANNNNT', 'NACGTACGTACGTN'):
        add('with_n', seq)
    for _ in range(30):
        add('lower', random_seq(rng, rng.randint(2, 80), rng.uniform(0.2, 0.8)).lower())
    for _ in range(30):
        seq = random_seq(rng, rng.randint(2, 80), rng.uniform(0.2, 0.8))
        add('mixed_case', ''.join(c.lower() if rng.random() < 0.4 else c for c in seq))
    for _ in range(20):
        add('with_u', random_seq(rng, rng.randint(2, 70), alphabet='ACGU'))
    for _ in range(10):
        add('with_u', random_seq(rng, rng.randint(2, 70), alphabet='acgu'))
    for _ in range(30):
        add('iupac', random_seq(rng, rng.randint(2, 70), alphabet='ACGTACGTACGTRYSWKMBDHVN'))
    for _ in range(10):
        add('lower_n', random_seq(rng, rng.randint(2, 70), alphabet='acgtacgtn'))
    return seqs


def header(title, columns):
    versions = (f'python={platform.python_version()} primer3-py={importlib.metadata.version("primer3-py")} '
                f'uprobe={uprobe.__version__ if hasattr(uprobe, "__version__") else importlib.metadata.version("uprobe")} '
                f'uprobe_commit={uprobe_ref.commit()} pandas={pd.__version__}')
    return [f'# {title}', '# generated by compiler/tools/gen_seq_golden.py; do not edit',
            f'# {versions}', f'# seed={SEED}', '\t'.join(columns)]


def write(name, lines):
    path = OUT / name
    path.write_text('\n'.join(lines) + '\n')
    print(f'{name}: {len([l for l in lines if not l.startswith("#")]) - 1} rows', file=sys.stderr)


def declared_conditions(block):
    return hybridization.validate_hybridization(block)


def tm_value(seq, method, block):
    """Tm exactly as _add_attributes computes it for an annealing_temperature attribute."""
    declared = declared_conditions(block)
    if method == 'primer3':
        return call(_attributes.cal_temp, seq, **hybridization.tm_arguments(declared))
    return call(TM_FORMULAS[method], seq, **hybridization.tm_formula_arguments(method, declared))


def grid_blocks(fields):
    blocks = [{}]
    for key in fields:
        blocks = [dict(block, **{key: value}) for block in blocks for value in GRID[key]]
    return blocks


def random_block(rng, continuous):
    if not continuous:
        return {key: rng.choice(values) for key, values in GRID.items()}
    return {
        'temperature_c': round(rng.uniform(20, 75), 1),
        'na_mM': round(math.exp(rng.uniform(math.log(50), math.log(1000))), 3),
        'mg_mM': rng.choice([0, round(rng.uniform(0, 10), 3)]),
        'dntp_mM': rng.choice([0, round(rng.uniform(0, 1), 3)]),
        'probe_nM': round(math.exp(rng.uniform(math.log(0.25), math.log(500))), 4),
        'formamide_pct': rng.choice([0, round(rng.uniform(0, 50), 2)]),
    }


def block_columns(block):
    return [fmt(float(block[key])) for key in hybridization.FIELDS]


def gen_tm(rng, seqs):
    lines = header('Tm (annealing_temperature) by method and declared hybridization conditions',
                   ['seq_id', 'method', *hybridization.FIELDS, 'tm'])
    for index, (_, seq) in enumerate(seqs):
        for method in METHODS:
            blocks = [random_block(rng, False) for _ in range(3)] + [random_block(rng, True)]
            for block in blocks:
                lines.append('\t'.join([str(index), method, *block_columns(block), tm_value(seq, method, block)]))
    # The whole grid on a few sequences: every field a method reads, crossed.
    wanted = {'random': 8, 'near60': 4, 'palindrome': 4, 'homopolymer': 2, 'short': 2}
    chosen = []
    for kind, count in wanted.items():
        ids = [i for i, (k, s) in enumerate(seqs) if k == kind and len(s) >= 2]
        chosen += rng.sample(ids, count)
    for index in chosen:
        seq = seqs[index][1]
        for method in METHODS:
            fields = (('na_mM', 'mg_mM', 'dntp_mM', 'probe_nM', 'formamide_pct') if method == 'primer3'
                      else hybridization.TM_FORMULA_FIELDS[method])
            for block in grid_blocks(fields):
                block = {**{key: GRID[key][0] for key in GRID}, **block}
                lines.append('\t'.join([str(index), method, *block_columns(block), tm_value(seq, method, block)]))
    write('tm.tsv', lines)


def gen_scalar(seqs):
    lines = header("Per-sequence values; rc: U-Probe's reverse_complement of the text (IUPAC complemented, case kept)",
                   ['seq_id', 'rc', 'gc', 'length', 'self_match', 'rna_dna_dg37_probe', 'rna_dna_dg37_target'])
    lengths = pd.Series([seq for _, seq in seqs]).str.len().astype('Int64')
    for index, (_, seq) in enumerate(seqs):
        lines.append('\t'.join([
            str(index),
            reverse_complement(seq),
            call(_attributes.cal_gc_content, seq),
            str(int(lengths[index])),
            call(_attributes.cal_self_match, seq),
            call(_attributes.cal_rna_dna_dg37, seq, 'probe'),
            call(_attributes.cal_rna_dna_dg37, seq, 'target'),
        ]))
    write('scalar.tsv', lines)


def random_positions(rng, length):
    if rng.random() < 0.35:
        return None
    limit = max(length, 1) + 5
    while True:
        value = [rng.choice([-1, 1]) * rng.randint(1, limit), rng.choice([-1, 1]) * rng.randint(1, limit)]
        try:
            composition._positions(value, 'golden')
            return value
        except ValueError:
            continue


def gen_composition(rng, seqs):
    lines = header('base_fraction, max_homopolymer, max_window_count through composition_settings and '
                   "composition_function; '-' is an option left out",
                   ['seq_id', 'kind', 'bases', 'start', 'end', 'window', 'value'])
    bases_choices = ['A', 'C', 'G', 'T', 'GC', 'CG', 'AT', 'ACGT', 'CT', 'AGT', 'ag', 'U', 'gcu']
    for index, (_, seq) in enumerate(seqs):
        for _ in range(6):
            kind = rng.choice(composition.COMPOSITION_TYPES)
            attr = {}
            if kind != 'max_homopolymer' or rng.random() < 0.7:
                attr['bases'] = rng.choice(bases_choices)
            positions = random_positions(rng, len(seq))
            if positions is not None:
                attr['positions'] = positions
            if kind == 'max_window_count':
                attr['window'] = rng.randint(1, 14)
            settings = composition.composition_settings(kind, attr, 'golden')
            value = call(composition.composition_function(kind, settings), seq)
            start, end = positions if positions is not None else ('-', '-')
            lines.append('\t'.join([str(index), kind, attr.get('bases', '-'), str(start), str(end),
                                    str(attr.get('window', '-')), value]))
    write('composition.tsv', lines)


def pattern_regex(pattern):
    """spec: the regular expression a base pattern stands for (upl.md section 9)."""
    return ''.join(IUPAC.get(c, c) for c in pattern)


def gen_matches(seqs):
    lines = header('matches(s, pattern): one row per pattern, one 0/1 character per non-empty sequence of '
                   'seqs.tsv in order (empty sequences skipped: 0.7.0 drops them before matching)',
                   ['pattern', 'regex', 'matched'])
    kept = [seq for _, seq in seqs if seq]
    table = pd.DataFrame({'s': kept})
    for pattern in PATTERNS:
        regex = pattern_regex(pattern)
        passing = apply_sequence_filter(table, {'target': 's', 'exclude_patterns': [regex]})
        matched = ~table.index.isin(passing.index)
        lines.append('\t'.join([pattern, regex, ''.join('1' if m else '0' for m in matched)]))
    write('matches.tsv', lines)


def gen_spread(rng, seqs):
    lines = header("spread: 0.7.0 'difference' attributes and the automatic tm_diff, through _add_attributes",
                   ['kind', 'values', 'result'])
    special = [float('nan'), float('inf'), -float('inf'), 0.0, -0.0]
    pairs = [(rng.uniform(-50, 120), rng.uniform(-50, 120)) for _ in range(300)]
    pairs += [(a, b) for a in special + [42.5] for b in special + [17.25]]
    pairs += [(float(rng.randint(0, 40)), float(rng.randint(0, 40))) for _ in range(60)]
    table = pd.DataFrame(pairs, columns=['a', 'b'])
    protocol = {'attributes': {'d': {'type': 'difference', 'of': ['a', 'b']}}}
    out = _add_attributes(table.copy(), protocol, {}, OUT, None, 1)
    for (a, b), d in zip(pairs, out['d']):
        lines.append('\t'.join(['difference', f'{fmt(a)},{fmt(b)}', fmt(d)]))
    # tm_diff over 2 and 3 Tm attributes of one method and one set of conditions.
    clean = [seq for kind, seq in seqs if kind in ('random', 'short', 'near60', 'palindrome') and len(seq) >= 2]
    dirty = [seq for kind, seq in seqs if kind in ('with_n', 'iupac')]
    for method, count, pool in (('primer3', 2, clean), ('primer3', 3, clean), ('oligominer', 3, clean + dirty * 20),
                                ('merfish_design', 2, clean + dirty * 20), ('multi_padlock_design', 4, clean)):
        columns = [f'p{i}' for i in range(count)]
        table = pd.DataFrame([[rng.choice(pool) for _ in columns] for _ in range(250)], columns=columns)
        protocol = {'hybridization': {'na_mM': 390, 'probe_nM': 25, 'formamide_pct': 30},
                    'attributes': {f't{i}': {'type': 'annealing_temperature', 'target': f'p{i}', 'tm_method': method}
                                   for i in range(count)}}
        out = _add_attributes(table.copy(), protocol, {}, OUT, None, 1)
        for _, row in out.iterrows():
            values = ','.join(fmt(row[f't{i}']) for i in range(count))
            lines.append('\t'.join(['tm_diff', values, fmt(row['tm_diff'])]))
    write('spread.tsv', lines)


def gen_seqops(rng, seqs):
    lines = header('spec: UPL slice s[a .. b] (1-based, inclusive, negative from the 3\' end) as Python slicing; '
                   'reverse as s[::-1]; concat as +', ['op', 'seq_id', 'a', 'b', 'result'])
    for index, (kind, seq) in enumerate(seqs):
        n = len(seq)
        lines.append('\t'.join(['reverse', str(index), '-', '-', seq[::-1]]))
        other = rng.randrange(len(seqs))
        lines.append('\t'.join(['concat', str(index), str(other), '-', seq + seqs[other][1]]))
        if n == 0:
            continue
        for _ in range(3):
            first, last = sorted((rng.randint(1, n), rng.randint(1, n)))
            a = first if rng.random() < 0.5 else first - n - 1
            b = last if rng.random() < 0.5 else last - n - 1
            lines.append('\t'.join(['slice', str(index), str(a), str(b), seq[first - 1:last]]))
    write('seqops.tsv', lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    seqs = build_sequences(rng)
    lines = header("The sequences; the other files refer to them by seq_id (row number, from 0). "
                   "'kind' comes first so that an empty sequence is an empty last field",
                   ['seq_id', 'kind', 'seq'])
    lines += [f'{i}\t{kind}\t{seq}' for i, (kind, seq) in enumerate(seqs)]
    write('seqs.tsv', lines)
    gen_scalar(seqs)
    gen_composition(random.Random(SEED + 1), seqs)
    gen_tm(random.Random(SEED + 2), seqs)
    gen_matches(seqs)
    gen_spread(random.Random(SEED + 3), seqs)
    gen_seqops(random.Random(SEED + 4), seqs)


if __name__ == '__main__':
    main()
