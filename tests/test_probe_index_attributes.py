"""Attributes of parts that read probe_index: tm_diff, difference and the provisional-value warning."""
import copy
import random

import pandas as pd
import pytest

from uprobe.core.api import UProbeAPI
from uprobe.core.attributes._attributes import cal_gc_content, cal_temp
from uprobe.core.process.provisional import probe_index_attributes, provisional_value_uses

TAGS = ['GGGCGCGGCCGCGGGCCCGG', 'ATATTATAATTTAATATTAA', 'ACGTGCATCGATCAGCTAGC']


def make_protocol(**attributes):
    rng = random.Random(7)
    sequence = ''.join(rng.choice('ACGT') for _ in range(400))
    return {
        'name': 'indexed', 'genome': 'none', 'targets': [{'TEST': sequence}],
        'extracts': {'target_region': {'source': 'mRNA', 'length': 30, 'step': 7}},
        'encoding': {'TEST': {'tags': TAGS}},
        'probes': {'p': {'template': '{binding}{tag}', 'parts': {
            'binding': {'expr': 'rc(target_region)'},
            'tag': {'expr': "encoding[target]['tags'][probe_index % 3]"}}}},
        'attributes': {
            'binding_tm': {'target': 'p.binding', 'type': 'annealing_temperature'},
            'target_tm': {'target': 'target_region', 'type': 'annealing_temperature'},
            'binding_gc': {'target': 'p.binding', 'type': 'gc_content'},
            **attributes},
        'post_process': {'filters': {'binding_gc': {'condition': 'binding_gc >= 0'}},
                         'remove_overlap': {'location_interval': 0}},
        'summary': {'report_name': '', 'attributes': ['binding_tm']},
    }


def run(protocol, tmp_path):
    api = UProbeAPI(copy.deepcopy(protocol), {}, tmp_path, require_genome=False)
    api.build_genome_index = lambda **kwargs: None
    final = api.run_workflow().sort_values('probe_index', kind='stable').reset_index(drop=True)
    assert len(final) > 6 and api.summary['status'] == 'ok'
    # remove_overlap dropped candidates, so the final numbers differ from the provisional ones.
    assert final['probe_index'].tolist() == list(range(len(final)))
    assert final['p.tag'].tolist() == [TAGS[i % 3] for i in range(len(final))]
    return api, final


def tm_span(final, names):
    return final[names].max(axis=1) - final[names].min(axis=1)


def test_tm_diff_is_the_same_column_without_probe_index_attributes(tmp_path):
    _, final = run(make_protocol(), tmp_path)
    pd.testing.assert_series_equal(final['tm_diff'], tm_span(final, ['binding_tm', 'target_tm']), check_names=False)


def test_tm_diff_survives_one_recomputed_tm(tmp_path):
    # One Tm attribute reads probe_index: tm_diff was dropped from the final table.
    _, final = run(make_protocol(tag_tm={'target': 'p.tag', 'type': 'annealing_temperature'}), tmp_path)
    assert final['tag_tm'].tolist() == pytest.approx([cal_temp(tag) for tag in final['p.tag']])
    assert 'tm_diff' in final.columns
    pd.testing.assert_series_equal(final['tm_diff'], tm_span(final, ['binding_tm', 'target_tm', 'tag_tm']),
                                   check_names=False)


def test_tm_diff_uses_every_tm_after_two_are_recomputed(tmp_path):
    # Two Tm attributes read probe_index: tm_diff was rebuilt from those two only.
    _, final = run(make_protocol(tag_tm={'target': 'p.tag', 'type': 'annealing_temperature'},
                                 probe_tm={'target': 'p', 'type': 'annealing_temperature'}), tmp_path)
    names = ['binding_tm', 'target_tm', 'tag_tm', 'probe_tm']
    pd.testing.assert_series_equal(final['tm_diff'], tm_span(final, names), check_names=False)
    assert (final['tm_diff'] > (final['tag_tm'] - final['probe_tm']).abs() + 1e-9).any()


def test_difference_is_recomputed_from_the_final_values(tmp_path):
    protocol = make_protocol(tag_gc={'target': 'p.tag', 'type': 'gc_content'},
                             gc_gap={'type': 'difference', 'of': ['tag_gc', 'binding_gc']},
                             gap_of_gap={'type': 'difference', 'of': ['gc_gap', 'binding_gc']},
                             fixed_gap={'type': 'difference', 'of': ['binding_tm', 'target_tm']})
    _, final = run(protocol, tmp_path)
    assert final['tag_gc'].tolist() == pytest.approx([cal_gc_content(tag) for tag in final['p.tag']])
    assert final['gc_gap'].tolist() == pytest.approx((final['tag_gc'] - final['binding_gc']).abs().tolist())
    assert final['gap_of_gap'].tolist() == pytest.approx((final['gc_gap'] - final['binding_gc']).abs().tolist())
    assert final['fixed_gap'].tolist() == pytest.approx((final['binding_tm'] - final['target_tm']).abs().tolist())


def test_attributes_that_depend_on_probe_index():
    protocol = make_protocol(tag_gc={'target': 'p.tag', 'type': 'gc_content'},
                             gc_gap={'type': 'difference', 'of': ['tag_gc', 'binding_gc']},
                             fixed_gap={'type': 'difference', 'of': ['binding_tm', 'target_tm']},
                             probe_tm={'target': 'p', 'type': 'annealing_temperature'})
    assert probe_index_attributes(protocol) == ['tag_gc', 'gc_gap', 'probe_tm', 'tm_diff']
    assert probe_index_attributes(make_protocol()) == []
    assert provisional_value_uses(protocol) == {}
    protocol['post_process']['filters'].update(gap={'condition': ['gc_gap <= 1', 'binding_gc >= 0']},
                                               spread={'condition': 'tm_diff <= 100 & binding_tm >= 0'})
    protocol['post_process']['sorts'] = {'is_ascending': ['binding_gc', 'probe_tm'], 'is_descending': ['tag_gc']}
    assert provisional_value_uses(protocol) == {'filters': {'gap': ['gc_gap'], 'spread': ['tm_diff']},
                                                'sorts': ['probe_tm', 'tag_gc']}


def test_filter_or_sort_on_provisional_values_warns(tmp_path, caplog):
    from uprobe.core import api as api_module
    protocol = make_protocol(tag_gc={'target': 'p.tag', 'type': 'gc_content'})
    protocol['post_process']['filters']['tag_gc'] = {'condition': 'tag_gc >= 0'}
    protocol['post_process']['sorts'] = {'is_ascending': ['tag_gc']}
    api_module.log.propagate = True
    try:
        with caplog.at_level('WARNING'):
            api, _ = run(protocol, tmp_path)
    finally:
        api_module.log.propagate = False
    assert 'provisional' in caplog.text and 'tag_gc' in caplog.text
    warning = next(w for w in api.summary['warnings'] if w['code'] == 'provisional_probe_index_values')
    assert warning['filters'] == {'tag_gc': ['tag_gc']} and warning['sorts'] == ['tag_gc']
    assert 'tag_gc' in warning['message']

    api, _ = run(make_protocol(tag_gc={'target': 'p.tag', 'type': 'gc_content'}), tmp_path / 'unused')
    assert not [w for w in api.summary['warnings'] if w['code'] == 'provisional_probe_index_values']
