"""Filters and sorts of post_process: directions, thresholds, unknown columns, ties."""
import math

import numpy as np
import pandas as pd
import pytest

from uprobe.core.process import apply_condition, filter_table, parse_condition, post_process, sort_table


def test_sort_keeps_direction_of_each_surviving_key():
    df = pd.DataFrame({'gc': [0.3, 0.5, 0.4]})
    # 'missing' (descending) is not a column: gc keeps its own direction, ascending.
    result = sort_table(df, ['missing', 'gc'], [False, True])
    assert result['gc'].tolist() == [0.3, 0.4, 0.5]
    result = sort_table(df, ['gc', 'missing'], [False, True])
    assert result['gc'].tolist() == [0.5, 0.4, 0.3]


def test_post_process_sort_with_missing_ascending_key():
    df = pd.DataFrame({'target': ['a'] * 3, 'tm': [50.0, 70.0, 60.0]})
    config = {'post_process': {'sorts': {'is_ascending': ['missing'], 'is_descending': ['tm']}}}
    assert post_process(df, config)['tm'].tolist() == [70.0, 60.0, 50.0]


@pytest.mark.parametrize('condition,expected', [
    ('a <= 3e-1', [('a', '<=', 0.3)]),
    ('a <= 3E-1', [('a', '<=', 0.3)]),
    ('a >= 1e3', [('a', '>=', 1000.0)]),
    ('a >= -1.5e+2', [('a', '>=', -150.0)]),
    ('a < .5', [('a', '<', 0.5)]),
    ('a > 5.', [('a', '>', 5.0)]),
    ('a >= 35 & a <= 80', [('a', '>=', 35), ('a', '<=', 80)]),
    ('a == +2', [('a', '==', 2)]),
])
def test_condition_thresholds(condition, expected):
    parsed = parse_condition(condition)
    assert parsed == expected
    assert [type(value) for _, _, value in parsed] == [type(value) for _, _, value in expected]


def test_scientific_threshold_filters_as_written():
    df = pd.DataFrame({'a': [0.1, 0.25, 0.5, 2.0]})
    assert filter_table(df, {'f': {'condition': 'a <= 3e-1'}})['a'].tolist() == [0.1, 0.25]


@pytest.mark.parametrize('condition', ['a <= 3x', 'a <= 3 | b >= 1', 'a <= 3e', 'a <= 1.2.3', 'a <= 3 or a >= 5',
                                       'a b <= 3', 'a <= 0x10'])
def test_condition_rejects_text_around_the_number(condition):
    with pytest.raises(ValueError, match='Invalid condition'):
        parse_condition(condition)


def test_filter_on_unknown_column_is_an_error():
    df = pd.DataFrame({'gc': [0.3, 0.5]})
    with pytest.raises(ValueError, match="post_process.filters.typo: no column 'gc_contnt'.*did you mean 'gc_content'"):
        filter_table(df.rename(columns={'gc': 'gc_content'}), {'typo': {'condition': 'gc_contnt >= 0.4'}})
    with pytest.raises(ValueError, match="no column 'x'"):
        apply_condition(df, [('x', '<=', 1)])
    with pytest.raises(ValueError, match="no column 'x'"):
        post_process(df.assign(target='t'), {'post_process': {'filters': {'x': {'condition': ['gc >= 0', 'x <= 1']}}}})


def test_position_filter_without_position_column_warns(caplog):
    # The mipseq template filters target_start, which literal-sequence targets do not have.
    from uprobe.core import process
    df = pd.DataFrame({'gc': [0.3, 0.5]})
    process.logger.propagate = True
    try:
        with caplog.at_level('WARNING'):
            assert len(filter_table(df, {'near_5p': {'condition': 'target_start <= 1000'}})) == 2
    finally:
        process.logger.propagate = False
    assert 'post_process.filters.near_5p' in caplog.text and 'target_start' in caplog.text
    df['target_start'] = [5, 2000]
    assert filter_table(df, {'near_5p': {'condition': 'target_start <= 1000'}})['gc'].tolist() == [0.3]


def test_filters_drop_nan():
    df = pd.DataFrame({'tm': [60.0, math.nan, 70.0, math.nan]})
    for condition in ('tm >= 0', 'tm <= 1000', 'tm > 0', 'tm < 1000'):
        assert filter_table(df, {'tm': {'condition': condition}})['tm'].tolist() == [60.0, 70.0]
    assert filter_table(df, {'tm': {'condition': 'tm == 60'}})['tm'].tolist() == [60.0]


@pytest.mark.parametrize('size', [8, 40, 600, 5000])
def test_single_key_sort_keeps_incoming_order_of_ties(size):
    # pandas' default quicksort reorders ties once the table is large enough.
    rng = np.random.default_rng(0)
    df = pd.DataFrame({'key': rng.integers(0, 3, size), 'row': np.arange(size)})
    for ascending in (True, False):
        result = sort_table(df, ['key'], [ascending])
        assert result['key'].is_monotonic_increasing if ascending else result['key'].is_monotonic_decreasing
        for _, group in result.groupby('key'):
            assert group['row'].is_monotonic_increasing
