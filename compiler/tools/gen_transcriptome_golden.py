#!/usr/bin/env python
"""Golden outputs of `uprobe genome add --transcriptome --records` of U-Probe (main, see uprobe_ref.py).

Writes, deterministically (seed below), under compiler/crates/uprobe-cli/tests/genome_tx/:

    inputs/tx.fa, tx.tsv, tx.csv     a small transcriptome and two transcript tables (TSV with a
                                     '#' preamble, CSV with other column names and quoting)
    inputs/dup.fa, other.tsv         inputs of the error cases
    inputs/protocol.yaml             a source: mRNA protocol over the transcriptome (case run)
    CASE/annotation.gtf, transcript.fa   the files `uprobe genome add` wrote
    CASE/genomes.yaml                the registry it wrote; CASE/stdout.txt what it printed
    CASE/warnings.txt                its warnings (the messages, without the log prefix)
    CASE/error.txt                   the error of a failing case
    CASE/args.json                   the arguments after `uprobe genome add`
    run/probes.tsv                   `uprobe run -p in/protocol.yaml -g genomes.yaml --threads 1`
                                     after the genome add of the run case
    VERSIONS.json

Paths under the temporary directory of a case are written as <ROOT>. Every case runs as
`uprobe genome add ARGS -g genomes.yaml` in a fresh temporary directory holding a copy of inputs/
as in/. `bowtie-build` must be on PATH (default_align_index then gives [bowtie2, bowtie]), and
`bowtie-inspect` for the existing_wrong case:

    PATH=$HOME/.local/share/mamba/envs/upl-ref-tools/bin:$PATH \\
        $HOME/.local/share/mamba/envs/uprobe-dev/bin/python compiler/tools/gen_transcriptome_golden.py
"""
import json
import os
import platform
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import uprobe_ref  # noqa: E402

REPO = Path(__file__).resolve().parent.parent.parent
OUT = REPO / 'compiler/crates/uprobe-cli/tests/genome_tx'
SEED = 20261216

TSV = """# transcript table exported for the test
# second comment line
transcript_id\tgene_name\tgene_id\ttag\tMANE_Select\tEnsembl_Canonical\tcds_start\tcds_end
ENST00000000001\tGENEA\tENSG_A1\tbasic,CCDS\tMANE Select\t1\t10\t99
ENST00000000002.1\tGENEA\tENSG_A1\tbasic|readthrough\t \t0\t\t
ENST00000000003\tGENEB\t\t  \tno\tyes\t5\t500

ENST00000000005.3\t"GENE C"\tENSGC\t"basic;TAG X"\ttrue\t\t1.0\t30
ENST00000000005.3\tignored\tENSGX\textra
ENST00000000009\tGENED\tENSGD\t\t\t\t\t
"""

CSV = '''Transcript,Gene,Ensembl_Gene_ID,Tags,mane,canonical,CDS_Start_In_Transcript,CDS_End_In_Transcript
ENST00000000001,GENEA,ENSG_A1,"basic,CCDS",yes,TRUE,10,99
"ENST00000000002.1",GENEA,ENSG_A1,"basic|""quoted""",,,,
ENST00000000003,GENEB,,,,canonical,x,
ENST00000000005,GENEC,ENSGC,,MANE Plus Clinical,ensembl_canonical,1,30
'''

OTHER = "transcript_id\tgene_name\nNM_1\tX\nNM_2\tY\n"

#: The protocol of the `run` case: source mRNA over the registered transcriptome, canonical
#: transcripts, with the Bowtie 1 off-target search of transcript.fa.
PROTOCOL = """name: tx_run
genome: tx
targets:
- GENEA
- GENEB
encoding: {}
hybridization:
  temperature_c: 37
  na_mM: 390
  mg_mM: 0
  dntp_mM: 0
  probe_nM: 2.6
  formamide_pct: 30
extracts:
  target_region:
    source: mRNA
    length: 25
    step: 7
    transcripts: canonical
probes:
  probe:
    template: '{bind}'
    parts:
      bind:
        expr: rc(target_region)
attributes:
  gc:
    target: target_region
    type: gc_content
  genes:
    target: target_region
    type: mapped_genes
    aligner: bowtie
    max_mismatches: 3
post_process:
  filters:
    gc:
      condition: gc >= 0.1 & gc <= 0.9
summary:
  report_name: ''
  attributes:
  - gc
"""

#: name: (args after `genome add`, extra input files)
CASES = {
    'tsv': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.tsv'],
    'csv': ['tx_csv', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.csv', '--jellyfish',
            '--species', 'Homo sapiens', '-o', 'refs'],
    'include': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.tsv', '--unlisted', 'include',
                '--index-dir', 'idx', '--existing-index', 'bowtie_transcript=missing/prefix',
                '--existing-index', 'bowtie2_genome=missing/genome', '--align-index', 'bowtie',
                '--no-jellyfish'],
    'dry_run': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.tsv', '--dry-run'],
    'duplicate': ['tx', '--transcriptome', 'in/dup.fa', '--records', 'in/tx.tsv'],
    'unmatched': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/other.tsv'],
    'existing_wrong': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.tsv',
                       '--existing-index', 'bowtie_transcript=bt/tx'],
    # Then `uprobe run -p in/protocol.yaml -g genomes.yaml -o out --threads 1`: run/probes.tsv.
    'run': ['tx', '--transcriptome', 'in/tx.fa', '--records', 'in/tx.tsv', '--align-index', 'bowtie'],
}


def sequence(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def fasta(records):
    out = []
    for header, seq in records:
        out.append(f'>{header}\n')
        out.extend(seq[i:i + 60] + '\n' for i in range(0, len(seq), 60))
    return ''.join(out)


def write_inputs(folder: Path):
    rng = random.Random(SEED)
    records = [('ENST00000000001.2 GENEA-201 protein_coding', sequence(rng, 120)),
               ('ENST00000000002.1', sequence(rng, 90)),
               ('ENST00000000003', sequence(rng, 80)),
               ('NOVEL_1 not in the table', sequence(rng, 70)),
               ('ENST00000000005.3', sequence(rng, 100))]
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'tx.fa').write_text(fasta(records))
    (folder / 'dup.fa').write_text(fasta(records[:2] + [('ENST00000000001.2 again', sequence(rng, 50))]))
    (folder / 'tx.tsv').write_text(TSV)
    (folder / 'tx.csv').write_text(CSV)
    (folder / 'other.tsv').write_text(OTHER)
    (folder / 'protocol.yaml').write_text(PROTOCOL)


def run_case(name, args, inputs: Path):
    golden = OUT / name
    if golden.exists():
        shutil.rmtree(golden)
    golden.mkdir(parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        shutil.copytree(inputs, root / 'in')
        if name == 'existing_wrong':
            # An index whose records are named by transcript id only, not <gene_id>_<transcript_id>.
            (root / 'bt').mkdir()
            subprocess.run(['bowtie-build', '-q', str(root / 'in/tx.fa'), str(root / 'bt/tx')], check=True,
                           capture_output=True)
        command = [sys.executable, '-c', 'from uprobe.core.cli import cli; cli()', 'genome', 'add', *args,
                   '-g', 'genomes.yaml']
        done = subprocess.run(command, cwd=root, capture_output=True, text=True,
                              env={**os.environ, 'PYTHONPATH': str(REPO)})
        norm = lambda text: text.replace(str(root), '<ROOT>')  # noqa: E731
        (golden / 'args.json').write_text(json.dumps({'args': args, 'exit_code': done.returncode}, indent=2) + '\n')
        (golden / 'stdout.txt').write_text(norm(done.stdout))
        logged = [line for line in done.stderr.splitlines() if ' @ ' in line and ': ' in line]
        warnings = [line.split(': ', 1)[1] for line in logged if ' WARNING ' in line]
        errors = [line.split(': ', 1)[1] for line in logged if ' ERROR ' in line]
        if warnings:
            (golden / 'warnings.txt').write_text(norm('\n'.join(warnings) + '\n'))
        if errors or done.returncode:
            (golden / 'error.txt').write_text(norm('\n'.join(errors) + '\n'))
        for path, target in ((root / 'genomes.yaml', 'genomes.yaml'),):
            if path.exists():
                (golden / target).write_text(norm(path.read_text()))
        out = root / ('refs' if '-o' in args else 'genomes') / args[0]
        index_root = root / 'idx' if '--index-dir' in args else out
        for path in (out / 'annotation.gtf', index_root / 'transcript.fa'):
            if path.exists():
                shutil.copyfile(path, golden / path.name)
        link = out / 'transcriptome.fa'
        if link.is_symlink():
            assert link.resolve() == (root / 'in/tx.fa').resolve(), link
        if name == 'run':
            command = [sys.executable, '-c', 'from uprobe.core.cli import cli; cli()', 'run', '-p', 'in/protocol.yaml',
                       '-g', 'genomes.yaml', '-o', 'out', '--threads', '1']
            ran = subprocess.run(command, cwd=root, capture_output=True, text=True,
                                 env={**os.environ, 'PYTHONPATH': str(REPO)})
            tables = sorted((root / 'out').glob('*_probes.tsv'))
            assert ran.returncode == 0 and len(tables) == 1, ran.stderr[-2000:]
            shutil.copyfile(tables[0], golden / 'probes.tsv')
        print(f'{name}: exit {done.returncode}, {len(warnings)} warning(s)')


def versions():
    sys.path.insert(0, str(REPO))
    import pandas
    import uprobe
    import yaml
    return {'python': platform.python_version(), 'uprobe': uprobe.__version__, **uprobe_ref.fields(),
            'pandas': pandas.__version__, 'pyyaml': yaml.__version__, 'platform': platform.platform(),
            'seed': SEED, 'cases': len(CASES),
            'command': 'uprobe genome add ARGS -g genomes.yaml (ARGS in CASE/args.json)'}


def main():
    if not shutil.which('bowtie-build'):
        sys.exit('bowtie-build must be on PATH (see the docstring)')
    inputs = OUT / 'inputs'
    write_inputs(inputs)
    for name, args in CASES.items():
        run_case(name, args, inputs)
    (OUT / 'VERSIONS.json').write_text(json.dumps(versions(), indent=2) + '\n')


if __name__ == '__main__':
    main()
