#!/usr/bin/env python
"""Whole-pipeline equivalence of `uprobe-upl` with U-Probe main (the successor of 0.7.0), per feature.

Runs the four differential suites, reads the verdict each prints per protocol or kernel, reads
which U-Probe features every corpus protocol uses, and writes compiler/spec/parity.md:

    cargo test -p upl-seq  --test golden        kernels against U-Probe values
    cargo test -p upl-exec --test differential  literal-target protocols
    cargo test -p upl-exec --test reference     reference-backed protocols (FASTA, GTF)
    cargo test -p upl-exec --test align         alignment, folding and optimiser protocols

    PATH=TOOLS:$PATH UPL_TOOLS_DIR=TOOLS compiler/.ref-venv/bin/python compiler/tools/parity_report.py [--check]

`--check` writes nothing and exits 1 when spec/parity.md is not what the suites give now.
The verdicts come from the tests; three things are written by hand below and nowhere else:
which feature a documented difference belongs to (OWNERS), the U-Probe features UPL leaves out on
purpose (UNSUPPORTED), and the U-Probe feature lists (read from the U-Probe sources where a list
exists there).
"""
import argparse
import collections
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import yaml

COMPILER = Path(__file__).resolve().parent.parent
REPO = COMPILER.parent
TESTS = COMPILER / 'crates' / 'upl-exec' / 'tests'
OUT = COMPILER / 'spec' / 'parity.md'
SUITES = (
    ('literal', 'differential', 'corpus', 'golden', 'protocols with literal sequence targets'),
    ('reference', 'reference', 'ref_corpus', 'ref_golden', 'gene and region targets on FASTA + GTF'),
    ('alignment', 'align', 'align_corpus', 'align_golden',
     'Bowtie, Bowtie 2, Jellyfish, RNAfold, blastn; optimisers; the shipped templates'),
)
VERDICT = re.compile(r'(\S+)\s+(exact|documented difference|excluded|UNEXPLAINED|MISMATCH)\b(.*)$')
CODE = re.compile(r'PB-\d+|M\d{4}(?:/E\d{4})?|E\d{4}')

# U-Probe feature lists. Attribute types: the dispatch of uprobe/core/attributes/__init__.py.
ATTRIBUTE_TYPES = ('gc_content', 'length', 'annealing_temperature', 'rna_dna_dg37', 'base_fraction',
                   'max_homopolymer', 'max_window_count', 'self_match', 'fold_score', 'blocks',
                   'mapped_genes', 'mapped_sites', 'kmer_count')
TM_METHODS = ('primer3', 'multi_padlock_design', 'merfish_design', 'oligominer')

# The feature a documented difference or exclusion belongs to (labels as built in `features`).
OWNERS = {
    'M0026': ['corner case: lower-case target sequence'],
    'M0014': ['corner case: filter or sort on an attribute of a part that reads `probe_index`'],
    'M0002': ['corner case: filter on a column that does not exist'],
    'M0099/E0208': ['corner case: `base_fraction` positions of mixed sign'],
    'M0099/E0514': ['corner case: `difference` of attributes of different kinds'],
}
# Exclusions where the reference itself stops the run and `migrate` refuses the protocol.
BOTH_REFUSE = {'M0002'}
# U-Probe features UPL does not have, with the reason (python-behaviours.md entry).
UNSUPPORTED = {
    'attribute `blocks`': 'legacy attribute, removed (PB-40; yaml-mapping.md difference 25)',
}


def run_suite(package, test):
    env = dict(os.environ, UPL_DIFF_TABLE='1')
    # The comparison is against U-Probe's programs; the repeats of the suites on the in-process
    # back end (`*_native_back_end`) would otherwise print their verdicts first.
    done = subprocess.run(['cargo', 'test', '-q', '-p', package, '--test', test, '--', '--nocapture',
                           '--test-threads', '1', '--skip', 'native_back_end'], cwd=COMPILER, env=env,
                          capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def verdicts(text, names):
    out = {}
    for line in text.splitlines():
        m = VERDICT.search(line)
        if not m:
            continue
        # The first line of a table can follow the progress output of the test harness.
        name = max((n for n in names if m.group(1).endswith(n)), key=len, default=None)
        if name and name not in out:
            code = CODE.search(m.group(3))
            out[name] = (m.group(2), code.group(0) if code else '', m.group(3).strip(' :(')[:150])
    return out


def operators(condition):
    found = sorted(set(re.findall(r'>=|<=|==|!=|<|>|&|\|', str(condition))))
    kinds = []
    if any(op in found for op in ('>=', '<=', '<', '>')):
        kinds.append('comparison')
    if '==' in found or '!=' in found:
        kinds.append('equality')
    if '&' in found:
        kinds.append('conjunction `&`')
    if '|' in found:
        kinds.append('alternative `|`')
    return kinds or ['other']


def features(name, protocol):
    """The U-Probe features a protocol uses, as (group, label)."""
    out = set()
    extract = (protocol.get('extracts') or {}).get('target_region') or {}
    out.add(('Extract', f"extract source `{extract.get('source', 'genome')}`"))
    for target in protocol.get('targets') or []:
        if isinstance(target, dict):
            out.add(('Extract', 'target: literal sequence'))
        elif ':' in str(target):
            out.add(('Extract', 'target: region `chr:start-end`'))
        else:
            out.add(('Extract', 'target: gene name'))
    transcripts = extract.get('transcripts')
    if transcripts is not None:
        out.add(('Extract', 'extract `transcripts: %s`' % ('[ids]' if isinstance(transcripts, list) else transcripts)))
    if isinstance(extract.get('length'), list):
        out.add(('Extract', 'extract `length: [min, max]`'))
    for key in ('layout', 'masked', 'mask'):
        if extract.get(key):
            out.add(('Extract', f'extract `{key}`'))
    for attr in (protocol.get('attributes') or {}).values():
        kind = str(attr.get('type'))
        out.add(('Attribute', f'attribute `{kind}`'))
        if kind == 'annealing_temperature':
            out.add(('Attribute', 'Tm method `%s`' % attr.get('tm_method', 'primer3')))
        if kind == 'mapped_genes':
            out.add(('Attribute', 'mapped_genes aligner `%s`' % attr.get('aligner', 'bowtie')))
            for option in ('exempt_copies', 'binding_sites', 'max_gap'):
                if attr.get(option):
                    out.add(('Attribute', f'mapped_genes `{option}`'))
        if attr.get('hybridization'):
            out.add(('Attribute', 'attribute-level `hybridization` override'))
    post = protocol.get('post_process') or {}
    for rule in (post.get('filters') or {}).values():
        if isinstance(rule, dict):
            for key in rule:
                if key != 'condition':
                    out.add(('Filter', f'filter key `{key}`'))
            if 'condition' in rule:
                for kind in operators(rule['condition']):
                    out.add(('Filter', f'filter condition: {kind}'))
        else:
            out.add(('Filter', 'filter written as a string'))
    for step, value in post.items():
        if value not in (None, False, {}, []) or step in ('cross_hybridization', 'isoform_coverage'):
            group = 'Optimiser' if step in ('cross_hybridization', 'homogeneity', 'isoform_coverage') else 'Post-process'
            out.add((group, f'step `{step}`'))
    overlap = post.get('remove_overlap')
    if isinstance(overlap, dict) and isinstance(overlap.get('location_interval'), int) \
            and overlap['location_interval'] < 0:
        out.add(('Post-process', 'negative `location_interval` (overlapping probes)'))
    if protocol.get('gene_expression'):
        out.add(('Attribute', '`gene_expression` table'))
    text = yaml.safe_dump(protocol)
    if 'probe_index' in text:
        out.add(('Probe', 'probe expressions reading `probe_index`'))
    if protocol.get('encoding'):
        out.add(('Probe', '`encoding` table'))
    if len(protocol.get('probes') or {}) > 1:
        out.add(('Probe', 'several oligos per unit'))
    if name.startswith('tpl_'):
        out.add(('Template', f'template `{name[4:]}.yaml`'))
    return out


def known_features():
    """Every U-Probe feature that has a list in the U-Probe sources, so that a feature no protocol
    uses still gets a row."""
    sys.path.insert(0, str(REPO))
    known = {('Attribute', f'attribute `{kind}`') for kind in ATTRIBUTE_TYPES}
    known |= {('Attribute', f'Tm method `{method}`') for method in TM_METHODS}
    try:
        from uprobe.core.process import STEP_ORDER
        from uprobe.core.validate import SOURCES
    except Exception:  # the report still lists what the corpora use
        STEP_ORDER, SOURCES = (), ()
    for step in STEP_ORDER:
        group = 'Optimiser' if step in ('cross_hybridization', 'homogeneity', 'isoform_coverage') else 'Post-process'
        known.add((group, f'step `{step}`' if step != 'filters' else 'step `filters`'))
    known |= {('Extract', f'extract source `{source}`') for source in SOURCES}
    known |= {('Template', f'template `{path.name}`') for path in (REPO / 'uprobe' / 'templates').glob('*.yaml')}
    return known


YAML_LINE = re.compile(r'(\S+)\s+(byte-identical|identical but for the last digits of|documented difference:|'
                       r'excluded:)(.*)$')
YAML_TOTAL = re.compile(r'YAML mode, uprobe profile, .*?: (\d+) protocols: (\d+) byte-identical, (\d+) identical but '
                        r'for float last digits \(largest relative difference ([^,]+), bound ([^)]+)\), (\d+) documented '
                        r'difference, (\d+) excluded')


def yaml_mode(text, names):
    """The YAML-mode test of a suite (front end, profile uprobe): totals and the lines that are not identical."""
    total = YAML_TOTAL.search(text)
    rows = []
    for line in text.splitlines():
        m = YAML_LINE.search(line)
        if not m or m.group(2).startswith(('byte', 'identical')):
            continue
        name = max((n for n in names if m.group(1).endswith(n)), key=len, default=None)
        if name:
            rows.append((name, m.group(2).rstrip(':'), m.group(3).strip()[:170]))
    return (tuple(total.groups()) if total else None), rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--check', action='store_true')
    args = parser.parse_args()

    import uprobe_ref
    commit = uprobe_ref.commit()
    lines = [f'# Equivalence with U-Probe main at commit {commit[:7]}', '',
             'Generated by `compiler/tools/parity_report.py` from the output of the four differential',
             f'suites; do not edit. The reference is U-Probe main at commit `{commit}`, the successor of',
             f"0.7.0 with the fixes of {' and '.join(uprobe_ref.FIXES)} (the package still reports version 0.7.0). A protocol is",
             '**exact** when `uprobe-upl run` on the YAML protocol (read by the front end) gives the rows of `uprobe run` in the',
             'same order with equal sequences and integers, floats within 1e-6, and the same exit code,',
             'status, counts, stages, warning codes, per-target counts and optimiser reports, with and',
             'without the plan optimisations. A **documented difference** is a deliberate decision of the',
             'UPL language; its code is a `migrate` note (`Mnnnn`, `diagnostics.md`) or an entry of',
             '`python-behaviours.md` (`PB-n`). **Excluded** protocols do not translate: the UPL checker',
             'rejects what U-Probe accepts, or U-Probe itself stops the run and `migrate` refuses the protocol.', '']
    failed = []
    code, text = run_suite('upl-seq', 'golden')
    if code:
        failed.append('upl-seq golden')
    kernels = re.findall(r'^golden (.+?)\s+(\d+) cases\s+(.*)$', text, re.M)
    usage = collections.defaultdict(lambda: collections.defaultdict(list))  # (group, label) -> verdict -> names
    non_exact = []
    totals = []
    yaml_totals, yaml_rows = [], []
    for label, test, corpus, golden, what in SUITES:
        protocols = {path.stem: yaml.safe_load(path.read_text()) for path in sorted((TESTS / corpus).glob('*.yaml'))}
        code, text = run_suite('upl-exec', test)
        seen = verdicts(text, protocols)
        total, rows = yaml_mode(text, protocols)
        if total is None:
            failed.append(f'upl-exec {test}: the YAML-mode test printed no total')
        yaml_totals.append((label, total))
        yaml_rows += [(label, *row) for row in rows]
        if code:
            failed.append(f'upl-exec {test}')
        if 'SKIPPED' in text:
            failed.append(f'upl-exec {test}: skipped, external programs missing')
        count = collections.Counter()
        for name, protocol in protocols.items():
            verdict, why, detail = seen.get(name, ('NOT RUN', '', ''))
            count[verdict] += 1
            if verdict != 'exact':
                non_exact.append((label, name, verdict, why, detail))
            for feature in features(name, protocol):
                usage[feature][verdict].append((name, why))
            for owner in OWNERS.get(why, []):
                if owner.startswith('corner case'):
                    usage[('Corner case', owner[len('corner case: '):])][verdict].append((name, why))
        versions = json.loads((TESTS / golden / 'VERSIONS.json').read_text())
        totals.append((label, what, len(protocols), count, versions))

    lines += ['## 1. Suites, UPL mode', '',
              'The YAML protocol is read by the front end with `--profile upl`: the table has the UPL columns',
              '(`summary.md`) and is compared with U-Probe through the column renames (`M0031`).', '',
              '| Suite | What | Protocols | Exact | Documented difference | Excluded | Other |',
              '|---|---|---|---|---|---|---|']
    for label, what, n, count, _ in totals:
        other = n - count['exact'] - count['documented difference'] - count['excluded']
        lines.append(f"| {label} | {what} | {n} | {count['exact']} | {count['documented difference']} | "
                     f"{count['excluded']} | {other} |")
    n = sum(t[2] for t in totals)
    summed = sum((t[3] for t in totals), collections.Counter())
    lines.append(f"| **all** | | **{n}** | **{summed['exact']}** | **{summed['documented difference']}** | "
                 f"**{summed['excluded']}** | **{n - summed['exact'] - summed['documented difference'] - summed['excluded']}** |")
    lines += ['', '## 1b. Suites, YAML mode (profile `uprobe`)', '',
              'The same protocols as `uprobe-upl run NAME.yaml` reads them (`yaml.md`): the table is compared with the',
              'golden TSV of U-Probe **byte for byte**. "Float last digits": same header, rows and text in every',
              'other cell; floats differ in their last digits only (asserted within the relative bound).', '',
              '| Suite | Protocols | Byte-identical | Float last digits | Largest relative difference | Documented difference | Excluded |',
              '|---|---|---|---|---|---|---|']
    sums = [0, 0, 0, 0, 0]
    for label, total in yaml_totals:
        if total is None:
            lines.append(f'| {label} | NOT RUN | | | | | |')
            continue
        n_all, same, digits, worst, bound, documented, excluded = total
        lines.append(f'| {label} | {n_all} | {same} | {digits} | {float(worst):.1e} (bound {bound}) | {documented} | {excluded} |')
        sums = [a + int(b) for a, b in zip(sums, (n_all, same, digits, documented, excluded))]
    share = f'{100 * sums[1] / sums[0]:.1f} %' if sums[0] else '-'
    lines.append(f'| **all** | **{sums[0]}** | **{sums[1]}** ({share}) | **{sums[2]}** | | **{sums[3]}** | **{sums[4]}** |')
    lines += ['', '| Suite | Protocol | YAML mode | What |', '|---|---|---|---|']
    for label, name, verdict, detail in yaml_rows:
        detail = detail.replace('|', '\\|')
        lines.append(f'| {label} | `{name}` | {verdict} | {detail} |')
    versions = totals[-1][4]
    number = re.compile(r'\d+\.\d+(?:\.\d+)?')
    tools = ', '.join(f'{k} {number.search(str(v)).group(0)}' for k, v in (versions.get('tools') or {}).items()
                      if number.search(str(v)))
    lines += ['', f"Reference run: U-Probe {versions.get('uprobe')} at commit {str(versions.get('uprobe_commit'))[:7]} ({versions.get('uprobe_ref')}), Python {versions.get('python')}, NumPy "
              f"{versions.get('numpy')}, pandas {versions.get('pandas')}, {versions.get('machine')}; {tools}.", '',
              '## 2. Kernels (`upl-seq` against values computed by U-Probe)', '', '| Kernel | Cases | Result |', '|---|---|---|']
    lines += [f'| `{name.strip()}` | {cases} | {result.strip()} |' for name, cases, result in kernels]

    lines += ['', '## 3. Per U-Probe feature', '',
              'Status of a feature: **exact** when every protocol that uses it is exact or differs only',
              'through another feature; **documented difference** when a difference belongs to the feature',
              'itself; **not supported**; **not exercised** when no corpus protocol uses it.', '']
    rows = set(usage) | known_features() | {('Attribute', k) for k in UNSUPPORTED}
    counts = collections.Counter()
    unsupported, unexercised = [], []
    for group in ('Extract', 'Probe', 'Attribute', 'Filter', 'Post-process', 'Optimiser', 'Template', 'Corner case'):
        lines += [f'### {group}', '', '| U-Probe feature | Protocols | Exact | Other | Status |', '|---|---|---|---|---|']
        for key in sorted(k for k in rows if k[0] == group):
            by = usage.get(key, {})
            total = sum(len(v) for v in by.values())
            exact = len(by.get('exact', []))
            own = sorted({why for verdict, items in by.items() if verdict != 'exact' for _, why in items
                          if key[1] in OWNERS.get(why, []) or group == 'Corner case'})
            bad = sorted(v for v in by if v not in ('exact', 'documented difference', 'excluded'))
            if key[1] in UNSUPPORTED:
                status = f'**not supported**: {UNSUPPORTED[key[1]]}'
                unsupported.append(key[1])
            elif total == 0:
                status = 'not exercised by a corpus protocol'
                unexercised.append(key[1])
            elif bad:
                status = '**UNEXPLAINED**'
            elif own:
                excluded = group == 'Corner case' and not exact and set(by) == {'excluded'}
                refused = excluded and set(own) <= BOTH_REFUSE
                status = ('**error on both sides** (U-Probe stops the run, `migrate` refuses): ' if refused else
                          '**not supported** (rejected by the checker): ' if excluded else
                          '**documented difference**: ') + ', '.join(own)
                if excluded and not refused:
                    unsupported.append(key[1])
            else:
                status = 'exact'
                if group == 'Template':
                    # A template whose filters leave nothing on the synthetic reference is
                    # compared on status, counts and stages only: say so.
                    table = TESTS / 'align_golden' / ('tpl_' + key[1].split('`')[1][:-5]) / 'probes.tsv'
                    probes = table.read_text().count('\n') - 1 if table.exists() else 0
                    status += (f' ({probes} probes compared' if probes else
                               ' (U-Probe designs no probe on the synthetic reference: status, counts and stages compared, no table')
                    # The same template with sequences for its N placeholders and targets that keep probes.
                    working = TESTS / 'align_golden' / ('work_' + key[1].split('`')[1][:-5]) / 'probes.tsv'
                    if working.exists():
                        status += f"; {working.read_text().count(chr(10)) - 1} probes compared in `{working.parent.name}`"
                    status += '); indexes built during the run'
            counts[status.split(':')[0].split(' (')[0].replace('*', '') if not status.startswith('**not supported** (') else 'not supported (rejected by the checker)'] += 1
            lines.append(f'| {key[1]} | {total} | {exact} | {total - exact} | {status} |')
        lines.append('')

    lines += ['## 4. Every protocol that is not exact', '', '| Suite | Protocol | Verdict | Code | First difference |',
              '|---|---|---|---|---|']
    for label, name, verdict, why, detail in non_exact:
        detail = detail.replace('|', '\\|')
        lines.append(f'| {label} | `{name}` | {verdict} | {why} | {detail} |')
    lines += ['', '## 5. In brief', '',
              'Features by status: ' + ', '.join(f'{n} {status}' for status, n in sorted(counts.items())) + '.',
              'Not supported: ' + ('; '.join(unsupported) or 'none') + '.',
              'Not exercised: ' + ('; '.join(unexercised) or 'none') + '.', '',
              'Outside this comparison (see `summary.md` 3, `yaml-mapping.md`): the HTML and XLSX reports, the',
              'raw candidate table, clock fields of `summary.json`, the `homogeneity` entry of `optimizer` in',
              '`summary.json`, and genome download (`genome_fetch.py`). Index building during `run` is compared for',
              'the shipped templates (`tpl_*`, `work_*`) and `kmer_locus_only`, which start from an empty index',
              'directory; the other alignment protocols run on indexes built ahead (`align.md` 3). The x86-64',
              'evaluation order of Tm (`kernels.md` 1.1) is not covered: the goldens are made on macOS arm64.', '',
              'Parity exception (`encoding.md` 4.6, open question 8): `uprobe generate-barcodes` called seqwalk;',
              '`uprobe-upl generate-readouts` generates natively with the same guarantee (no two sequences share a',
              'k-mer, reverse complements included; the same `k` search, GC limits and patterns) but other sequences,',
              'deterministic for a seed. The 0.7.0 output was never pinned by a test and depended on the seqwalk',
              'version; the native sets are checked by their guarantee (`crates/uprobe-cli/tests/generate_readouts.rs`).', '']
    text = '\n'.join(lines)
    if args.check:
        if not OUT.exists() or OUT.read_text() != text:
            print(f'{OUT} is not up to date', file=sys.stderr)
            return 1
    else:
        OUT.write_text(text)
        print(f'wrote {OUT}: {n} protocols, {summed["exact"]} exact, {summed["documented difference"]} documented, '
              f'{summed["excluded"]} excluded', file=sys.stderr)
    if failed:
        print('suites that did not pass: ' + '; '.join(failed), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
