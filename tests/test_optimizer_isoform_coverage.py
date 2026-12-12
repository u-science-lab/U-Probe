import json
from pathlib import Path

import pandas as pd
import pytest
import yaml

from uprobe.core.gen.probe import construct_probes
from uprobe.core.process.isoform_coverage import isoform_coverage
from uprobe.core.utils import reverse_complement


def _protocol(name):
    root = Path(__file__).resolve().parents[1]
    return yaml.safe_load((root / 'uprobe' / 'templates' / f'{name}.yaml').read_text(encoding='utf-8'))


def test_single_oligo_uses_complete_evaluation_universe():
    first = 'AACGTTAGGCTAAGTTGCCA'
    second = 'GTCCTACAGGATCTGGTACA'
    protocol = _protocol('smfish_stellaris')
    candidates = pd.DataFrame({
        'target': ['GAPDH'] * 3,
        'target_region': [first, second, first],
        'smfish_probe': [reverse_complement(s) for s in (first, second, first)],
        'transcript_names': ['design_only'] * 3,
    })
    before = candidates.copy(deep=True)
    transcripts = {
        'GAPDH': {'both': first + second + first, 'first': first, 'none': 'C' * 25},
        'empty_target': {'one': first},
    }
    result = isoform_coverage(candidates, {'min_probes_per_isoform': 2},
                              protocol=protocol, evaluation_transcripts=transcripts)
    assert result['GAPDH'] == {
        'status': 'ok',
        'isoform_coverage': 2 / 3,
        'effective_isoform_coverage': 1 / 3,
        'mean_probes_per_isoform': 1,
        'min_probes_per_isoform': 0,
        'isoform_probe_counts': {'both': 2, 'first': 1, 'none': 0},
        'total_isoforms': 3,
        'covered_isoforms': 2,
    }
    assert result['empty_target']['isoform_probe_counts'] == {'one': 0}
    assert json.loads(json.dumps(result, allow_nan=False)) == result
    pd.testing.assert_frame_equal(candidates, before)


def test_combined_oligos_require_all_arms_in_order_at_the_recorded_spacing():
    protocol = _protocol('mipseq')
    left, right, primer = 'ACGTTGCGTCTAA', 'GGTACAAAGTCCT', 'ATCATGTAACGCG'
    parts = {'arm5_site': left, 'arm3_site': right, 'gap': 'A', 'primer_site': primer}
    window = ''.join(parts.values())
    context = {'target': 'Th', 'target_region': window, 'target_parts': parts,
               'encoding': protocol['encoding']}
    candidates = construct_probes(protocol, [context]).assign(
        target='Th', target_region=window, transcript_names='design_only',
    )
    before = candidates.copy(deep=True)
    transcripts = {'Th': {
        'full': window,
        'spacer_substitution': left + right + 'T' + primer,
        'partial': left + right,
        'primer_only': primer,
        'reverse_direction': reverse_complement(window),
        'spacing': left + right + 'AA' + primer,
        'wrong_order': primer + right + 'A' + left,
    }}
    result = isoform_coverage(candidates, {}, protocol=protocol, evaluation_transcripts=transcripts)
    assert result['Th']['isoform_probe_counts'] == {
        'full': 1, 'spacer_substitution': 1, 'partial': 0, 'primer_only': 0,
        'reverse_direction': 0, 'spacing': 0, 'wrong_order': 0,
    }
    pd.testing.assert_frame_equal(candidates, before)


def test_missing_evidence_differs_from_no_transcript_definition():
    candidates = pd.DataFrame({'target': ['g'], 'target_region': ['ACGA'], 'probe': ['TCGT']})
    assert isoform_coverage(candidates, {})['g']['status'] == 'insufficient_data'
    assert isoform_coverage(candidates.assign(transcript_names='custom'), {})['g']['status'] == 'not_applicable'
    dna = {'extracts': {'target_region': {'source': 'genome'}}}
    assert isoform_coverage(candidates, {}, protocol=dna)['g']['status'] == 'not_applicable'
    universe = {'g': {'x': 'ACGA'}}
    assert isoform_coverage(candidates, {}, evaluation_transcripts=universe)['g']['isoform_coverage'] == 1
    result = isoform_coverage(candidates.assign(probe='TGCT'), {}, evaluation_transcripts=universe)
    assert result['g']['status'] == 'insufficient_data'
    assert 'isoform_coverage' not in result['g']
    with pytest.raises(ValueError, match='positive integer'):
        isoform_coverage(candidates, {'min_probes_per_isoform': True})
