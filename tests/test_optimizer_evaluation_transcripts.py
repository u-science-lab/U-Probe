from uprobe.core.gen.evaluation_transcripts import load_evaluation_transcripts


def _feature(contig, kind, start, end, strand, target, transcript, tags=''):
    return (f'{contig}\ttest\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t'
            f'gene_name "{target}"; transcript_id "{transcript}"; {tags}\n')


def test_evaluation_loads_all_annotated_isoforms_and_rejects_partial_universes(tmp_path):
    fasta = tmp_path / 'reference.fa'
    fasta.write_text('>chr1\nAACGTTTTGGCAATCG\n', encoding='ascii')
    gtf = tmp_path / 'annotation.gtf'
    gtf.write_text(''.join([
        _feature('1', 'exon', 1, 4, '-', 'g', 'tx1', 'tag "MANE_Select";'),
        _feature('1', 'exon', 9, 12, '-', 'g', 'tx1', 'tag "MANE_Select";'),
        _feature('1', 'exon', 1, 6, '-', 'g', 'tx2'),
        _feature('1', 'exon', 2, 5, '+', 'missing', 'ok'),
        _feature('1', 'transcript', 1, 6, '+', 'missing', 'no_exons'),
        _feature('1', 'exon', 2, 5, '+', 'broken', 'ok'),
        _feature('1', 'exon', 14, 20, '+', 'broken', 'out_of_bounds'),
    ]), encoding='ascii')
    sequences, errors = load_evaluation_transcripts(
        {'fasta': fasta, 'gtf': gtf}, ['g', 'missing', 'broken', 'absent'],
    )
    assert sequences == {'g': {'tx1': 'TGCCCGTT', 'tx2': 'AACGTT'}}
    assert 'no_exons' in errors['missing']
    assert 'out_of_bounds' in errors['broken']
    assert 'no reference transcript annotation' in errors['absent']


def test_evaluation_accepts_transcriptome_only_reference(tmp_path):
    fasta = tmp_path / 'transcriptome.fa'
    fasta.write_text('>tx.1\nAACG\n>tx.2\nTTGC\n', encoding='ascii')
    gtf = tmp_path / 'annotation.gtf'
    gtf.write_text(''.join(
        _feature(name, kind, 1, 4, '+', 'g', name)
        for name in ('tx.1', 'tx.2')
        for kind in ('transcript', 'exon')
    ), encoding='ascii')
    assert load_evaluation_transcripts({'fasta': fasta, 'gtf': gtf}, ['g']) == (
        {'g': {'tx.1': 'AACG', 'tx.2': 'TTGC'}}, {},
    )
