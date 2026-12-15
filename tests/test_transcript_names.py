"""transcript_names: sorted names, 'T1, T2' in every final table, also for UTR windows and without remove_overlap."""
import json
import random
import subprocess
import sys

import pandas as pd
import pytest

from uprobe.core.gen.fun import generate_target_seqs
from uprobe.core.process import normalize_transcript_names, post_process
from uprobe.core.report.run_summary import save_tsv

# An exon and a UTR shared by four transcripts whose ids do not sort in file order.
TRANSCRIPTS = ['T9', 'T10', 'Tb', 'Ta']
JOINED = ', '.join(sorted(TRANSCRIPTS))  # 'T10, T9, Ta, Tb'


@pytest.fixture
def shared(tmp_path):
    rng = random.Random(3)
    (tmp_path / 'g.fa').write_text('>1\n' + ''.join(rng.choice('ACGT') for _ in range(600)) + '\n')
    lines = []
    for transcript in TRANSCRIPTS:
        for feature, start, end in [('exon', 101, 300), ('CDS', 101, 200), ('three_prime_utr', 201, 300)]:
            lines.append(f'1\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "GS"; transcript_id "{transcript}"; '
                         'gene_name "S";\n')
    (tmp_path / 'g.gtf').write_text(''.join(lines))
    return str(tmp_path / 'g.fa'), str(tmp_path / 'g.gtf')


@pytest.mark.parametrize('source', ['mRNA', 'exon', 'CDS'])
def test_transcript_names_are_sorted(shared, source):
    fasta, gtf = shared
    windows = generate_target_seqs(source, ['S'], fasta, gtf, min_length=40, step=40)
    assert len(windows) and all(names == sorted(TRANSCRIPTS) for names in windows.transcript_names)


def test_order_does_not_depend_on_the_hash_seed(shared):
    fasta, gtf = shared
    code = ("import sys, json; from uprobe.core.gen.fun import generate_target_seqs; "
            "print(json.dumps(generate_target_seqs('mRNA', ['S'], sys.argv[1], sys.argv[2], 40, step=40)"
            ".transcript_names.tolist()))")
    seen = {subprocess.run([sys.executable, '-c', code, fasta, gtf], env={'PYTHONHASHSEED': seed},
                           capture_output=True, text=True, check=True).stdout for seed in ('1', '2', '3', '4')}
    assert seen == {json.dumps([sorted(TRANSCRIPTS)] * 5) + '\n'}


def test_utr_windows_name_their_transcript(shared):
    fasta, gtf = shared
    windows = generate_target_seqs('UTR', ['S'], fasta, gtf, min_length=40, step=40)
    # One tile per UTR line of the GTF, as before: each names the transcript of its line.
    assert windows.transcript_names.tolist() == [[t] for t in TRANSCRIPTS for _ in range(2)]
    assert set(windows.n_trans) == {1}


def test_one_format_after_remove_overlap(shared, tmp_path):
    fasta, gtf = shared
    windows = generate_target_seqs('mRNA', ['S'], fasta, gtf, min_length=40, step=40)
    kept = post_process(windows, {'post_process': {'remove_overlap': {'location_interval': 0}}})
    assert kept.transcript_names.tolist() == [JOINED] * len(kept)
    # Without remove_overlap the final table wrote a JSON list: the same format now.
    filtered = post_process(windows.assign(n=1), {'post_process': {'filters': {'n': {'condition': 'n >= 1'}}}})
    assert filtered.transcript_names.tolist() == [JOINED] * len(windows)
    # UTR lines of several transcripts at one site: the kept row lists them all, sorted.
    utr = generate_target_seqs('UTR', ['S'], fasta, gtf, min_length=40, step=40)
    kept = post_process(utr, {'post_process': {'remove_overlap': {'location_interval': 0}}})
    assert kept.transcript_names.tolist() == [JOINED] * 2
    save_tsv(kept, tmp_path / 't.tsv')
    assert pd.read_csv(tmp_path / 't.tsv', sep='\t').transcript_names.tolist() == [JOINED] * 2


def test_normalize_transcript_names():
    df = pd.DataFrame({'transcript_names': ['T2, T1', ['b', 'a'], 'custom', float('nan'), ('x',)]})
    cells = normalize_transcript_names(df).transcript_names.tolist()
    assert cells[:3] == ['T1, T2', 'a, b', 'custom'] and cells[4] == 'x'
    assert isinstance(cells[3], float)  # no transcript column for that row (region targets)
    assert df.transcript_names.tolist()[0] == 'T2, T1'  # the input table is not modified


def test_short_cds_pieces_and_positions_as_the_readme_states(tmp_path):
    # README, "How targets are read from the reference": CDS pieces of 100, 10 and 100 nt, 40-nt windows.
    rng = random.Random(4)
    (tmp_path / 'c.fa').write_text('>1\n' + ''.join(rng.choice('ACGT') for _ in range(700)) + '\n')
    (tmp_path / 'c.gtf').write_text(''.join(
        f'1\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "GC"; transcript_id "TC"; gene_name "C"; '
        'tag "Ensembl_canonical";\n'
        for feature, start, end in [('exon', 101, 600), ('CDS', 201, 300), ('CDS', 401, 410), ('CDS', 501, 600)]))
    fasta, gtf = str(tmp_path / 'c.fa'), str(tmp_path / 'c.gtf')
    merged = generate_target_seqs('CDS', ['C'], fasta, gtf, min_length=40, step=40)
    third = merged[merged.exon_name == '1_501_600_+']
    assert third.target_start.min() == 101 and '1_401_410_+' not in set(merged.exon_name)
    spliced = generate_target_seqs('CDS', ['C'], fasta, gtf, min_length=40, step=10, transcripts='canonical')
    assert spliced[spliced.exon_name == '1_501_600_+'].target_start.min() == 111
    assert spliced.exon_name.str.contains(';').any()  # windows across the junctions
