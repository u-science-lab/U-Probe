"""Sequence attributes on lower-case (soft-masked) sequences and on sequences with N."""
import math

import pandas as pd
import pytest

from uprobe.core.attributes import add_attributes
from uprobe.core.attributes._attributes import (cal_gc_content, cal_rna_dna_dg37, cal_self_match, cal_temp,
                                                cal_temp_merfish_design, cal_temp_multi_padlock_design,
                                                cal_temp_oligominer, self_match)
from uprobe.core.composition import base_fraction, max_homopolymer, max_window_count
from uprobe.core.process import post_process

SEQ = 'ACGGTCAAGCTTGGCCATTTTGACCGTAGC'
MIXED = 'ACGGTCAAGCTTggccattttgACCGTAGC'


@pytest.mark.parametrize('function', [
    cal_gc_content, cal_self_match, self_match, cal_temp, cal_temp_merfish_design, cal_temp_multi_padlock_design,
    cal_temp_oligominer, cal_rna_dna_dg37,
    lambda seq: base_fraction(seq, 'GC'), lambda seq: base_fraction(seq, 'A', (1, 12)),
    lambda seq: max_homopolymer(seq), lambda seq: max_window_count(seq, 'C', 6),
])
def test_attributes_ignore_case(function):
    assert function(SEQ) == function(SEQ.lower()) == function(MIXED)


def test_gc_content_of_soft_masked_sequence():
    assert cal_gc_content('acgt') == 0.5
    assert cal_gc_content('GGcc') == 1.0
    assert cal_gc_content('acgu') == 0.5


def test_self_match_of_mixed_case_sequence():
    assert self_match('GGGGAAAACCCC') == self_match('GGGGaaaacccc') == 2


def test_attributes_keep_the_case_of_the_sequences():
    df = pd.DataFrame({'target': ['t'], 'target_region': [MIXED]})
    attributes = {'gc': {'target': 'target_region', 'type': 'gc_content'},
                  'tm': {'target': 'target_region', 'type': 'annealing_temperature'},
                  'sm': {'target': 'target_region', 'type': 'self_match'}}
    result = add_attributes(df, {'attributes': attributes}, {})
    assert result['target_region'].tolist() == [MIXED]
    assert result['gc'].iloc[0] == pytest.approx(cal_gc_content(SEQ)) and result['gc'].iloc[0] > 0.4
    assert result['tm'].iloc[0] == pytest.approx(cal_temp(SEQ))


@pytest.mark.parametrize('seq', ['ACGTACGTNCGTACGTACGT', 'ACGTACGTRCGTACGTACGT', 'ACGT' * 20 + 'N', 'nACGTACGTACGTACGTACG'])
def test_primer3_tm_of_sequence_with_other_bases_is_nan(seq):
    assert math.isnan(cal_temp(seq))
    assert math.isnan(cal_temp(seq, mv_conc=300, formamide_conc=7.5))


def test_primer3_tm_reads_u_as_t():
    assert cal_temp('ACGUACGUACGUACGUACGU') == cal_temp('ACGTACGTACGTACGTACGT')


@pytest.mark.parametrize('sequence_of', ['probe', 'target'])
def test_rna_dna_dg37_of_sequence_with_other_bases_is_nan(sequence_of):
    assert math.isnan(cal_rna_dna_dg37('ACGNACGT', sequence_of))
    assert math.isnan(cal_rna_dna_dg37('ACGRACGT', sequence_of))
    assert not math.isnan(cal_rna_dna_dg37('ACGUACGT', sequence_of))


def test_window_with_n_fails_its_filter_instead_of_aborting_the_run():
    windows = [SEQ, SEQ[:10] + 'N' + SEQ[11:], SEQ[::-1]]
    df = pd.DataFrame({'target': ['a', 'a', 'b'], 'target_region': windows})
    protocol = {'attributes': {'tm': {'target': 'target_region', 'type': 'annealing_temperature'},
                               'dg': {'target': 'target_region', 'type': 'rna_dna_dg37', 'sequence': 'target'}},
                'post_process': {'filters': {'tm': {'condition': 'tm >= 0 & tm <= 200'}}}}
    result = add_attributes(df, protocol, {})
    assert result['tm'].isna().tolist() == [False, True, False]
    assert result['dg'].isna().tolist() == [False, True, False]
    final = post_process(result, protocol)
    assert final['target_region'].tolist() == [windows[0], windows[2]]
    assert final.attrs['post_process_stages'] == [{'stage': 'Filters', 'before': 3, 'after': 2, 'removed': 1}]
    # A NaN passes neither side of a window, whichever attribute holds it.
    for condition in ('dg <= 0', 'dg >= -1000'):
        kept = post_process(result, {'post_process': {'filters': {'dg': {'condition': condition}}}})
        assert len(kept) == 2
