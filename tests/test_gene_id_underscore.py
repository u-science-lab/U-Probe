"""A gene_id with an underscore (UND_X1, PF3D7_0100100, ENSG....15_PAR_Y) is one gene, not its first piece.

transcript.fa records are named <gene_id>_<transcript_id>; the gene of a record is read from the
GTF's gene ids, not by cutting the name at its first underscore.
"""
import pandas as pd
import pytest

from uprobe.core.attributes._attributes import gene_hits_of, transcript_gene
from uprobe.core.copies import read_transcripts
from uprobe.core.offtarget import GeneAnnotation, OffTargetCounter, record_gene_problem

# (gene_id, transcript_id, gene_name, biotype)
GENES = [
    ('UND_X1', 'T1', 'Alpha', 'lncRNA'),
    ('UND_X2', 'T2', 'Beta', 'protein_coding'),
    ('UND', 'T3', 'Gamma', 'protein_coding'),
    ('PLAIN', 'NM_1.2', 'Delta', 'protein_coding'),
]
SETTINGS = {'aligner': 'bowtie', 'strand': 'sense', 'max_mismatches': 2}


@pytest.fixture
def gtf(tmp_path):
    path = tmp_path / 'g.gtf'
    path.write_text(''.join(
        f'1\ttest\texon\t1\t100\t.\t+\t.\tgene_id "{gene}"; transcript_id "{transcript}"; gene_name "{name}"; '
        f'gene_biotype "{biotype}";\n' for gene, transcript, name, biotype in GENES))
    return path


def test_each_gene_id_keeps_its_name_and_biotype(gtf):
    annotation = GeneAnnotation.from_gtf(gtf)
    assert annotation.names == {'UND_X1': 'Alpha', 'UND_X2': 'Beta', 'UND': 'Gamma', 'PLAIN': 'Delta'}
    assert annotation.biotypes['UND_X1'] == 'lncRNA' and annotation.biotypes['UND'] == 'protein_coding'
    assert annotation.target_keys('Alpha') == {'UND_X1', 'Alpha'}
    assert annotation.label('UND_X2') == 'Beta'


@pytest.mark.parametrize('transcripts', [False, True])
def test_the_gene_of_a_record(gtf, transcripts):
    annotation = GeneAnnotation.from_gtf(gtf, transcripts=transcripts)
    assert [annotation.gene_of(record) for record in ('UND_X1_T1', 'UND_X2_T2', 'UND_T3', 'PLAIN_NM_1.2')] == [
        'UND_X1', 'UND_X2', 'UND', 'PLAIN']
    assert annotation.transcript_id('UND_X1_T1') == 'T1' and annotation.transcript_id('PLAIN_NM_1.2') == 'NM_1.2'
    # A record of no annotated gene: up to its first underscore, as before.
    assert annotation.gene_of('ZZZ_T9') == 'ZZZ' == transcript_gene('ZZZ_T9')


def test_nested_ids_are_resolved_exactly(tmp_path):
    # Gene A with transcript B_T, and gene A_B with transcript T2: the record A_B_T belongs to A.
    path = tmp_path / 'nested.gtf'
    path.write_text(''.join(f'1\tt\texon\t1\t9\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}"; gene_name "{n}";\n'
                            for g, t, n in [('A', 'B_T', 'One'), ('A_B', 'T2', 'Two')]))
    annotation = GeneAnnotation.from_gtf(path)
    assert annotation.gene_of('A_B_T') == 'A' and annotation.gene_of('A_B_T2') == 'A_B'


def test_hits_are_grouped_by_the_whole_gene_id(gtf):
    annotation = GeneAnnotation.from_gtf(gtf)
    records = {'UND_X1_T1': 0, 'UND_X2_T2': 1, 'UND_T3': 2}
    assert gene_hits_of(records, annotation.gene_of) == {'UND_X1': 0, 'UND_X2': 1, 'UND': 2}
    assert gene_hits_of(records) == {'UND': 0}  # without the annotation: the old reading


def test_a_probe_does_not_count_its_own_gene(gtf):
    # Alpha's window hits its own transcript and Beta's: one off-target gene, named.
    df = pd.DataFrame({'target': ['Alpha'], 'seq': ['S1']})
    counter = OffTargetCounter({}, {'gtf': str(gtf)}, {})
    hits = {'S1': gene_hits_of({'UND_X1_T1': 0, 'UND_X2_T2': 1}, counter.gene_annotation().gene_of)}
    counter.annotate(df, 'hits', 'seq', hits, SETTINGS)
    assert df.hits_off_targets.tolist() == ['Beta:1']


def test_read_transcripts_by_gene_id(gtf, tmp_path):
    path = tmp_path / 'transcript.fa'
    path.write_text('>UND_X1_T1\nACGT\n>UND_X2_T2\nGGGG\n>UND_T3\nCCCC\n')
    annotation = GeneAnnotation.from_gtf(gtf)
    assert list(read_transcripts(path, {'UND_X2'}, annotation.gene_of)) == [('UND_X2', b'GGGG')]
    assert list(read_transcripts(path, {'UND'}, annotation.gene_of)) == [('UND', b'CCCC')]


def test_index_records_with_underscored_gene_ids_are_accepted(gtf):
    annotation = GeneAnnotation.from_gtf(gtf)
    names = ['UND_X1_T1', 'UND_X2_T2', 'UND_T3', 'PLAIN_NM_1.2']
    assert record_gene_problem(names, set(annotation.names), 'index', 'rebuild') == ''
    assert 'NM_000003.1' in record_gene_problem(names + ['NM_000003.1'], set(annotation.names), 'index', 'rebuild')
