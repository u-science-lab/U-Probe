#!/usr/bin/env python
"""Golden raw tables (`uprobe run --raw`) of U-Probe for the `uprobe` profile of the compiler.

`uprobe run --raw` saves the candidates before post-processing as NAME_TIME_raw.xlsx and, only
when the table has more rows than an Excel worksheet, as NAME_TIME_raw.tsv (`api._save_table`).
This script runs the U-Probe command line with `exceeds_excel_rows` answering yes, so that U-Probe
itself writes the TSV (pandas `to_csv`, as for the final table), and stores it:

    compiler/crates/upl-exec/tests/raw_golden/NAME.tsv

    compiler/.ref-venv/bin/python compiler/tools/gen_raw_golden.py

The protocols are corpus files of gen_run_golden.py (literal targets, no genome entry needed).
"""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

COMPILER = Path(__file__).resolve().parent.parent
CORPUS = COMPILER / 'crates' / 'upl-exec' / 'tests' / 'corpus'
OUT = COMPILER / 'crates' / 'upl-exec' / 'tests' / 'raw_golden'
NAMES = ('ng_gc_filter', 'ng_tm_conditions', 'ng_layout_two_probes', 'ng_probe_index', 'ng_source_genome',
         'pi_attribute_on_indexed_part', 'm_base_fraction_mixed_positions', 'edge_mixed_case')
RUN = ('import sys; import uprobe.core.api as api; api.exceeds_excel_rows = lambda df: True; '
       'from uprobe.core.cli import main; sys.argv = ["uprobe"] + sys.argv[1:]; main()')


def main():
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    with tempfile.TemporaryDirectory(prefix='uprobe-raw-') as tmp:
        work = Path(tmp).resolve()
        (work / 'stub.fa').write_text('>stub\nACGT\n')
        (work / 'stub.gtf').write_text('')
        (work / 'genomes.yaml').write_text(
            f'ref:\n  fasta: {work}/stub.fa\n  gtf: {work}/stub.gtf\n  align_index: []\n')
        for name in NAMES:
            out, cwd = work / 'out' / name, work / 'cwd' / name
            cwd.mkdir(parents=True)
            done = subprocess.run([sys.executable, '-c', RUN, 'run', '-p', str(CORPUS / f'{name}.yaml'), '-g',
                                   str(work / 'genomes.yaml'), '-o', str(out), '--threads', '1', '--raw'],
                                  cwd=cwd, capture_output=True, text=True)
            tables = sorted(out.glob('*_raw.tsv'))
            assert done.returncode == 0 and len(tables) == 1, (name, done.returncode, done.stderr[-2000:])
            shutil.copyfile(tables[0], OUT / f'{name}.tsv')
            print(f'{name}\t{tables[0].read_bytes().count(b"\n") - 1} rows')


if __name__ == '__main__':
    main()
