"""Targets that cannot be extracted are named with their reason: at validate_targets where the
reference tells (unknown sequence, coordinates past its end, transcripts that do not fit), and
never dropped silently together with every other target."""
import json
import logging
import random
from pathlib import Path

import pytest

from uprobe.core.api import InvalidTargetsError, UProbeAPI
from uprobe.core.gen import fun
from uprobe.core.gen.fun import TargetExtractionError, TranscriptSelectionError, generate_target_seqs

GENOME = ''.join(random.Random(5).choice('ACGT') for _ in range(1000))
GTF = [
    # (chromosome, gene, transcript, feature, start, end, tags)
    ('1', 'A', 'TA1', 'exon', 101, 300, 'tag "Ensembl_canonical";'),
    ('1', 'B', 'TB1', 'exon', 401, 600, ''),
    ('9', 'Lost', 'TL1', 'exon', 101, 300, 'tag "Ensembl_canonical";'),   # contig 9 is not in the FASTA
    ('1', 'Long', 'TG1', 'exon', 901, 1100, 'tag "Ensembl_canonical";'),  # past the end of contig 1
    ('1', 'Dup', 'TD1', 'exon', 601, 700, ''),
    ('2', 'Dup', 'TD2', 'exon', 1, 100, ''),
]


@pytest.fixture
def reference(tmp_path):
    (tmp_path / 'g.fa').write_text(f'>1\n{GENOME}\n>2\n{GENOME[:200]}\n')
    (tmp_path / 'g.gtf').write_text(''.join(
        f'{chrom}\ttest\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "G{gene}"; transcript_id "{transcript}"; '
        f'gene_name "{gene}"; {tags}\n' for chrom, gene, transcript, feature, start, end, tags in GTF))
    return {'fasta': str(tmp_path / 'g.fa'), 'gtf': str(tmp_path / 'g.gtf'), 'align_index': []}


def make_api(reference, out, targets, source='mRNA', **region):
    protocol = {
        'name': 't', 'genome': 'g', 'encoding': {}, 'targets': targets,
        'extracts': {'target_region': {'source': source, 'length': 40, 'step': 40, **region}},
        'probes': {'pad': {'template': '{part1}', 'parts': {'part1': {'expr': 'rc(target_region)'}}}},
        'attributes': {'target_gc': {'target': 'target_region', 'type': 'gc_content'}},
        'post_process': {'filters': {'target_gc': {'condition': 'target_gc >= 0'}}},
    }
    api = UProbeAPI(protocol, {'g': reference}, out)
    api.indexed = []
    api.build_genome_index = lambda **kwargs: api.indexed.append(kwargs)
    return api


def summary(out):
    return json.loads((Path(out) / 'summary.json').read_text())


# --- regions (source: genome) -------------------------------------------------------------------

@pytest.mark.parametrize('region, reason', [
    ('7:1-100', "sequence '7' is not in the FASTA"),
    ('1:901-1100', 'ends at 1100, after the end of 1 (1000 bp)'),
    ('1:2001-2100', 'starts at 2001, after the end of 1 (1000 bp)'),
    ('1:300-200', 'ends before it starts'),
    ('A', 'is not chrom:start-end'),
])
def test_an_invalid_region_stops_the_run_at_validation(reference, tmp_path, region, reason):
    api = make_api(reference, tmp_path / 'out', ['1:1-200', region], source='genome')
    with pytest.raises(InvalidTargetsError) as error:
        api.run_workflow()
    assert error.value.targets == [region] and reason in str(error.value)
    assert api.indexed == []  # before the indexes are built
    report = summary(tmp_path / 'out')
    assert report['status'] == 'error' and report['stopped_at'] == 'validate_targets'
    assert report['inputs']['invalid_targets'] == [region]
    assert reason in report['warnings'][0]['reasons'][region]


def test_continue_invalid_skips_an_invalid_region_and_keeps_the_others(reference, tmp_path):
    api = make_api(reference, tmp_path / 'out', ['7:1-100', '1:1-200', '1:901-1100'], source='genome')
    result = api.run_workflow(continue_on_invalid_targets=True)
    assert set(result['target']) == {'1:1-200'} and len(result) == 5
    report = summary(tmp_path / 'out')
    assert report['status'] == 'partial'
    assert report['inputs']['valid_targets'] == ['1:1-200']
    assert report['inputs']['invalid_targets'] == ['7:1-100', '1:901-1100']
    assert set(report['warnings'][0]['reasons']) == {'7:1-100', '1:901-1100'}


def test_a_region_is_never_clipped_silently(reference):
    with pytest.raises(TargetExtractionError, match='ends at 1100, after the end of 1'):
        generate_target_seqs('genome', ['1:901-1100'], reference['fasta'], None, 40, step=40)
    with pytest.raises(TargetExtractionError, match="sequence '7' is not in the FASTA"):
        generate_target_seqs('genome', ['1:1-100', '7:1-100'], reference['fasta'], None, 40, step=40)


# --- genes ----------------------------------------------------------------------------------------

def test_a_gene_on_a_missing_contig_is_invalid_and_does_not_remove_the_others(reference, tmp_path):
    api = make_api(reference, tmp_path / 'stop', ['A', 'Lost', 'B', 'Long'])
    with pytest.raises(InvalidTargetsError) as error:
        api.run_workflow()
    assert error.value.targets == ['Lost', 'Long'] and api.indexed == []
    assert "Lost (sequence '9' is not in the FASTA" in str(error.value)
    assert 'Long (its features end at 1100, after the end of 1 (1000 bp)' in str(error.value)
    assert summary(tmp_path / 'stop')['stopped_at'] == 'validate_targets'

    api = make_api(reference, tmp_path / 'skip', ['A', 'Lost', 'B', 'Long'])
    result = api.run_workflow(continue_on_invalid_targets=True)
    assert result['target'].value_counts().to_dict() == {'A': 5, 'B': 5}
    report = summary(tmp_path / 'skip')
    assert report['inputs']['valid_targets'] == ['A', 'B'] and report['inputs']['invalid_targets'] == ['Lost', 'Long']


def test_extraction_names_the_failing_target(reference):
    # Without validation (the function called directly): the error names the target and the reason.
    with pytest.raises(TargetExtractionError) as error:
        generate_target_seqs('mRNA', ['A', 'Lost', 'B'], reference['fasta'], reference['gtf'], 40, step=40)
    assert list(error.value.failures) == ['Lost'] and "sequence '9' is not in the FASTA" in str(error.value)
    # failures=: the failing target is recorded and the others are extracted.
    failures = {}
    windows = generate_target_seqs('mRNA', ['A', 'Lost', 'B'], reference['fasta'], reference['gtf'], 40, step=40,
                                   failures=failures)
    assert list(failures) == ['Lost'] and windows['target'].value_counts().to_dict() == {'A': 5, 'B': 5}


def test_an_extraction_failure_is_not_swallowed(reference, tmp_path, monkeypatch):
    # A failure validation cannot foresee: the run fails naming the target, or, with
    # --continue-invalid, skips that target only. It used to drop every gene target (exit 3).
    read = fun._read_segment

    def broken(fa, chrom, start, end, strand):
        if start == 401:
            raise OSError('unreadable block')
        return read(fa, chrom, start, end, strand)

    monkeypatch.setattr(fun, '_read_segment', broken)
    api = make_api(reference, tmp_path / 'stop', ['A', 'B'])
    with pytest.raises(TargetExtractionError, match='B: unreadable block'):
        api.run_workflow()
    report = summary(tmp_path / 'stop')
    assert report['status'] == 'error' and report['stopped_at'] == 'extract_target_regions'

    api = make_api(reference, tmp_path / 'skip', ['A', 'B'])
    result = api.run_workflow(continue_on_invalid_targets=True)
    assert set(result['target']) == {'A'}
    report = summary(tmp_path / 'skip')
    assert report['inputs']['invalid_targets'] == ['B'] and report['inputs']['valid_targets'] == ['A']
    assert report['warnings'][0]['reasons'] == {'B': 'unreadable block'}


# --- transcripts ----------------------------------------------------------------------------------

@pytest.mark.parametrize('transcripts, message', [
    (['TA1', 'NOPE'], 'transcript NOPE is not in the GTF'),
    ('canonical', 'no transcript of B is tagged Ensembl_canonical'),
    ('mane', 'no transcript of B is tagged MANE_Select or Ensembl_canonical'),
    (['TA1'], 'no listed transcript belongs to target B'),
])
def test_transcript_selection_errors_stop_at_validation(reference, tmp_path, transcripts, message):
    api = make_api(reference, tmp_path / 'out', ['A', 'B'], transcripts=transcripts)
    with pytest.raises(TranscriptSelectionError, match=message):
        api.run_workflow()
    assert api.indexed == []  # it used to surface at extract_target_regions, after the indexes were built
    report = summary(tmp_path / 'out')
    assert report['status'] == 'error' and report['stopped_at'] == 'validate_targets'
    assert message in report['error']


# --- duplicate gene names ---------------------------------------------------------------------------

def test_a_gene_name_at_several_loci_is_one_target_with_a_warning(reference, tmp_path):
    records = []
    handler = logging.Handler()
    handler.emit = records.append
    logger = logging.getLogger('uprobe.core.api')
    logger.addHandler(handler)
    try:
        api = make_api(reference, tmp_path / 'out', ['A', 'Dup'])
        result = api.run_workflow()
    finally:
        logger.removeHandler(handler)
    # Behaviour kept: both loci are tiled as one target.
    assert result['target'].value_counts().to_dict() == {'A': 5, 'Dup': 4}
    messages = [r.getMessage() for r in records if r.levelno == logging.WARNING]
    assert any('Dup' in m and '1:601-700' in m and '2:1-100' in m and 'A' not in m.split(':')[0] for m in messages)
    warning = [w for w in summary(tmp_path / 'out')['warnings'] if w['code'] == 'duplicate_gene_names']
    assert warning and warning[0]['targets'] == ['Dup']
    assert warning[0]['loci'] == {'Dup': ['1:601-700(+) GDup', '2:1-100(+) GDup']}


# --- uprobe validate --check-targets and the mask option ----------------------------------------------

def test_validate_reports_genes_the_fasta_cannot_give_and_shared_names(reference):
    from uprobe.core.validate import validate_protocol
    protocol = {'genome': 'g', 'encoding': {}, 'targets': ['A', 'Lost', 'Long', 'Dup'],
                'extracts': {'target_region': {'source': 'mRNA', 'length': 40}},
                'probes': {'p': {'template': '{a}', 'parts': {'a': {'expr': 'rc(target_region)'}}}}}
    findings = validate_protocol(protocol, {'g': reference}, check_targets=True)
    errors = {f.path: f.message for f in findings if f.severity == 'error'}
    assert "sequence '9' is not in the FASTA" in errors['targets[1]']
    assert 'after the end of 1 (1000 bp)' in errors['targets[2]']
    warnings = {f.path: f.message for f in findings if f.severity == 'warning'}
    assert '1:601-700(+) GDup; 2:1-100(+) GDup' in warnings['targets[3]']

    protocol['targets'] = ['1:2001-2100']
    protocol['extracts']['target_region']['source'] = 'genome'
    findings = validate_protocol(protocol, {'g': reference}, check_targets=True)
    assert any('starts after the end of 1 (1000 bp)' in f.message for f in findings if f.severity == 'error')


def test_a_mask_without_masked_drop_is_reported_by_the_run(reference, tmp_path):
    from uprobe.core.cli import _validate_and_normalize_protocol
    (tmp_path / 'repeats.bed').write_text('1\t0\t100\n')
    records = []
    handler = logging.Handler()
    handler.emit = records.append
    logger = logging.getLogger('uprobe.core.cli')
    logger.addHandler(handler)

    def messages(**region):
        del records[:]
        api = make_api(reference, tmp_path / 'out', ['1:1-200'], source='genome',
                       mask=str(tmp_path / 'repeats.bed'), **region)
        _validate_and_normalize_protocol(api.protocol, reference)
        return [r.getMessage() for r in records if r.levelno == logging.WARNING and 'mask' in r.getMessage()]

    try:
        # The mask alone was ignored without a word: every window was kept.
        assert ['has no effect without masked: drop' in m for m in messages()] == [True]
        assert ['has no effect without masked: drop' in m for m in messages(masked='keep')] == [True]
        assert messages(masked='drop') == []
    finally:
        logger.removeHandler(handler)
