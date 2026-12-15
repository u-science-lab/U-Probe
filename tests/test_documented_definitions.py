"""Behaviours that are documented rather than changed, and the validation warnings that point at them."""
import math
import random

import pandas as pd
import pytest

from test_no_genome import literal_protocol
from uprobe.core.attributes._attributes import cal_temp, self_match
from uprobe.core.composition import base_fraction, composition_settings, max_homopolymer
from uprobe.core.process import remove_overlap
from uprobe.core.validate import validate_protocol


def findings_at(protocol, path, severity):
    return [f for f in validate_protocol(protocol) if f.path == path and f.severity == severity]


def test_difference_of_attributes_of_different_kinds_is_a_warning():
    protocol = literal_protocol()
    protocol['attributes'].update(
        binding_tm={'target': 'probe.binding', 'type': 'annealing_temperature'},
        tm_gap={'type': 'difference', 'of': ['target_tm', 'binding_tm']},
        mixed={'type': 'difference', 'of': ['target_tm', 'target_gc']},
        nested={'type': 'difference', 'of': ['tm_gap', 'target_gc']})
    assert not [f for f in validate_protocol(protocol) if f.severity == 'error']
    assert not findings_at(protocol, 'attributes.tm_gap.of', 'warning')
    warning, = findings_at(protocol, 'attributes.mixed.of', 'warning')
    assert 'annealing_temperature' in warning.message and 'gc_content' in warning.message
    assert findings_at(protocol, 'attributes.nested.of', 'warning')


def test_position_filter_on_literal_sequences_is_a_validation_warning():
    protocol = literal_protocol()
    protocol['post_process']['filters']['near_5p'] = {'condition': 'target_start <= 1000'}
    warning, = findings_at(protocol, 'post_process.filters.near_5p.condition', 'warning')
    assert 'target_start' in warning.message and 'not applied' in warning.message
    assert not [f for f in validate_protocol(protocol) if f.severity == 'error']
    protocol['targets'] = ['GAPDH']
    assert not findings_at(protocol, 'post_process.filters.near_5p.condition', 'warning')


def test_report_diagnostics_tolerate_a_table_without_a_filter_column():
    # The report recounts each filter on the raw table; one without the filter's column gives no count.
    from uprobe.core.report.compact import build_report_data
    protocol = literal_protocol()
    table = pd.DataFrame({'target': ['SEQ1'], 'target_region': ['ACGT' * 8], 'target_tm': [60.0]})
    data = build_report_data(table, protocol, raw_df=table)
    assert [(d['metric'], d['passed'], d['rejected']) for d in data['diagnostics']] == [('target_gc', None, None)]
    full = table.assign(target_gc=[0.5])
    data = build_report_data(full, protocol, raw_df=full)
    assert [(d['metric'], d['passed'], d['rejected']) for d in data['diagnostics']] == [('target_gc', 1, 0)]


def test_positions_of_mixed_sign_count_from_both_ends():
    assert composition_settings('base_fraction', {'bases': 'A', 'positions': [5, -5]})['positions'] == (5, -5)
    # Bases 5 to the 5th from the 3' end: AC of ACGTACGTAC.
    assert base_fraction('ACGTACGTAC', 'A', (5, -5)) == 0.5
    assert base_fraction('ACGTACGTAC', 'A', (-6, 6)) == 0.5
    # On a sequence too short for the two ends to meet, the part is empty.
    assert math.isnan(base_fraction('ACGT', 'A', (5, -5)))
    assert max_homopolymer('ACGT', 'ACGT', (5, -5)) == 0


def test_self_match_definition():
    # Ordered pairs of reverse-complementary 4-mers; a self-complementary 4-mer pairs with itself once.
    assert self_match('ACGT') == 1
    assert self_match('GGGGAAAACCCC') == 2
    assert self_match('AACGTT') == 2      # (0, 2) and (1, 1); (2, 0) is the pair left out
    assert self_match('AAAAAAAA') == 0


def test_primer3_tm_of_long_sequences_ignores_probe_concentration():
    rng = random.Random(1)
    short, long = (''.join(rng.choice('ACGT') for _ in range(n)) for n in (60, 61))
    assert cal_temp(short, dna_conc=5000) != cal_temp(short, dna_conc=50)
    assert cal_temp(long, dna_conc=5000) == cal_temp(long, dna_conc=50)
    gc = (long.count('G') + long.count('C')) / len(long)
    assert cal_temp(long) == pytest.approx(81.5 + 16.6 * math.log10(0.05) + 41 * gc - 600 / len(long), abs=1e-6)
    assert cal_temp(long, mv_conc=300) > cal_temp(long) and cal_temp(long, formamide_conc=5) < cal_temp(long)


def test_remove_overlap_returns_targets_in_alphabetical_order():
    df = pd.DataFrame({'target': ['b', 'b', 'a', 'a'], 'sub_region': ['1-30', '40-70', '1-30', '10-40'],
                       'target_region': ['A' * 30, 'C' * 31, 'G' * 30, 'T' * 31]})
    kept = remove_overlap(df, {}, 0)
    assert kept['target'].tolist() == ['a', 'b', 'b']
    assert kept['sub_region'].tolist() == ['1-30', '1-30', '40-70']
