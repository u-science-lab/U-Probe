"""kmer_count with N, mapped_sites read names, the Jellyfish hash size and avoid_otp's counts."""
import math
import shutil
import subprocess

import pandas as pd
import pytest

from uprobe.core import attributes, tools
from uprobe.core.attributes import _attributes, add_attributes
from uprobe.core.attributes._attributes import cal_kmer_count
from uprobe.core.process import post_process
from uprobe.core.report.run_summary import save_tsv
from uprobe.core.tools import jellyfish_hash_size

GENOME = 'ACGTACGTTAGCCGATAGGCTAACGGATTACA'


# --- kmer_count --------------------------------------------------------------------------------------

def fake_jellyfish_query(cmd, **kwargs):
    """`jellyfish query <index> -s <fasta> -o <out>`: one line per k-mer without N, here counting its G."""
    fasta, out = cmd[cmd.index('-s') + 1], cmd[cmd.index('-o') + 1]
    lines = []
    for line in open(fasta).read().split():
        if not line.startswith('>'):
            lines += [f'{line[i:i + 4].upper()} {line[i:i + 4].upper().count("G")}' for i in range(len(line) - 3)
                      if not set(line[i:i + 4].upper()) - set('ACGT')]
    open(out, 'w').write(''.join(line + '\n' for line in lines))


def test_kmer_count_keeps_rows_aligned_when_a_sequence_has_n(tmp_path, monkeypatch):
    monkeypatch.setattr(_attributes.subp, 'check_call', fake_jellyfish_query)
    sequences = {'0': 'AAAAGAAA', '1': 'AANAAGGG', '2': 'NNNNNNNN', '3': 'ACGTAC', '4': 'ggggaaaa', '5': 'ACG'}
    counts = cal_kmer_count(str(tmp_path), 't', sequences, 'index.jf', kmer_len=4)
    # Sequence 1 gives 2 lines instead of 5 and sequence 2 none: the later rows took their counts.
    assert counts['0'] == 1 and counts['3'] == 1 and counts['4'] == 4
    assert math.isnan(counts['1']) and math.isnan(counts['2'])
    assert counts['5'] == 0  # shorter than k, as before


def test_kmer_count_rejects_an_unexpected_number_of_lines(tmp_path, monkeypatch):
    def truncated(cmd, **kwargs):
        open(cmd[cmd.index('-o') + 1], 'w').write('AAAA 1\n')
    monkeypatch.setattr(_attributes.subp, 'check_call', truncated)
    with pytest.raises(RuntimeError, match='jellyfish query wrote 1 line.s., 6 expected'):
        cal_kmer_count(str(tmp_path), 't', {'0': 'AAAAGAAA', '1': 'AAAA'}, 'index.jf', kmer_len=4)


@pytest.mark.skipif(not shutil.which('jellyfish'), reason='jellyfish is not installed')
def test_kmer_count_with_n_on_a_real_index(tmp_path):
    (tmp_path / 'g.fa').write_text(f'>g\n{GENOME}\n')
    subprocess.check_call(['jellyfish', 'count', '-m', '8', '-s', '1M', '-C', '-o', str(tmp_path / 'g.jf'),
                           str(tmp_path / 'g.fa')])
    sequences = {'0': 'ACGTACGTTA', '1': 'ACGTNCGTTAGCC', '2': 'NNNNNNNNNN', '3': 'TTAGCCGATA', '4': 'acgtacgtta',
                 '5': 'CGTTAGCC'}
    counts = cal_kmer_count(str(tmp_path), 't', sequences, str(tmp_path / 'g.jf'), kmer_len=8)
    assert counts['0'] == 1 and counts['3'] == 1 and counts['4'] == 1
    assert counts['5'] == 2  # CGTTAGCC occurs on both strands
    assert math.isnan(counts['1']) and math.isnan(counts['2'])


# --- mapped_sites ------------------------------------------------------------------------------------

def run_mapped_sites(tmp_path, monkeypatch, sequences):
    """The mapped_sites attribute over ``sequences`` with a fake Bowtie 2 that reports each read's name."""
    reads = []

    def align(fq_path, index, sam_path, **kwargs):
        lines = open(fq_path).read().split('\n')
        batch = [(lines[i][1:], lines[i + 1]) for i in range(0, len(lines) - 1, 4)]
        reads.append(batch)
        open(sam_path, 'w').write(''.join(
            f'{name}\t0\t{name}\t{len(seq)}\t1\t{len(seq)}M\t*\t0\t0\t{seq}\t*\n' for name, seq in batch))

    monkeypatch.setattr(_attributes, 'bowtie2_align_se_sen', align)
    monkeypatch.setattr(attributes, 'index_prefix_of', lambda *args: tmp_path / 'index')
    df = pd.DataFrame({'probe_id': [f't_{i}' for i in range(len(sequences))], 'target': 't',
                       'target_region': sequences})
    protocol = {'attributes': {'sites': {'target': 'target_region', 'type': 'mapped_sites', 'aligner': 'bowtie2'}}}
    genome = {'fasta': str(tmp_path / 'g.fa'), 'align_index': ['bowtie2']}
    return add_attributes(df, protocol, genome), reads[-1]


def test_mapped_sites_names_reads_by_their_sequence(tmp_path, monkeypatch):
    a, b, c = 'ACGTACGTAC', 'TTTTGGGGCC', 'GATTACAGAT'
    first, reads = run_mapped_sites(tmp_path, monkeypatch, [a, b, a, c])
    # One read per distinct sequence, whatever its row.
    assert [seq for _, seq in reads] == [a, b, c] and len({name for name, _ in reads}) == 3
    names = dict((seq, name) for name, seq in reads)
    assert all(str(index) != name and not name.startswith('t_') for index, name in enumerate(names.values()))
    assert first.sites.tolist()[0] == first.sites.tolist()[2] == [(names[a], 10, 19)]
    assert first.sites_num.tolist() == [1, 1, 1, 1]
    # Bowtie 2 seeds its pseudo-random choices from the read name: the same sequence in another row,
    # or in another table, must be the same read.
    second, reads = run_mapped_sites(tmp_path / 'again', monkeypatch, [c, c, b, a])
    assert dict((seq, name) for name, seq in reads) == names
    assert second.sites.tolist() == [[(names[c], 10, 19)]] * 2 + [[(names[b], 10, 19)], [(names[a], 10, 19)]]


# --- the Jellyfish hash size -------------------------------------------------------------------------------

@pytest.mark.parametrize('requested, fasta_bytes, expected', [
    ('1G', 3_100_000_000, '1G'),     # a human genome: as before
    ('1G', 20_000, '1000000'),       # a toy genome allocated 7.6 GB for its 20 kb
    ('1G', 140_000_000, '140000000'),
    ('64G', 20_000, '1000000'),
    ('100M', 500_000_000, '100M'),
    ('500000', 2_000, '500000'),
    ('odd', 2_000, 'odd'),           # not a size this function reads: passed on to Jellyfish
])
def test_jellyfish_hash_size(requested, fasta_bytes, expected):
    assert jellyfish_hash_size(requested, fasta_bytes) == expected


def test_jellyfish_index_sizes_the_hash_from_the_fasta(tmp_path, monkeypatch):
    built = []

    def build(fasta, k, out, threads, size, canonical=True):
        built.append(size)
        open(out, 'w').write('x')

    monkeypatch.setattr(tools, 'build_jf_index', build)
    (tmp_path / 'g.fa').write_text(f'>g\n{GENOME}\n')
    tools.jellyfish_index(tmp_path / 'g.fa', 35, 1, '1G')
    assert built == ['1000000']


# --- avoid_otp ---------------------------------------------------------------------------------------------

def test_avoid_otp_writes_integer_counts(tmp_path):
    df = pd.DataFrame({
        'probe_id': ['a_1', 'a_2', 'b_1'], 'target': ['chr1:1-1000', 'chr1:1-1000', 'chr2:1-1000'],
        'target_region': ['ACGT', 'TTTT', 'GGGG'],
        'sites': [[('chr1', 10, 13)], [('chr1', 300, 303), ('chr3', 5, 8)], [('chr2', 10, 13)]],
        'sites_num': [1, 2, 1],
    })
    config = {'post_process': {'avoid_otp': {'chr1:1-1000': {'target_regions': ['chr1:1-1000']}}}}
    result = post_process(df, config)
    kept = result[result.target == 'chr1:1-1000']
    assert kept.on_target.tolist() == [1, 1] and kept.off_target.tolist() == [0, 1]
    assert all(isinstance(value, int) for value in kept.on_target.tolist() + kept.off_target.tolist())
    # A target without an avoid_otp entry has no counts: the cell is empty, not 'nan' or '1.0'.
    assert result[result.target == 'chr2:1-1000'].on_target.isna().all()
    save_tsv(result, tmp_path / 't.tsv')
    cells = [line.split('\t') for line in (tmp_path / 't.tsv').read_text().splitlines()]
    column = cells[0].index('on_target'), cells[0].index('off_target')
    assert sorted((row[column[0]], row[column[1]]) for row in cells[1:]) == [('', ''), ('1', '0'), ('1', '1')]
