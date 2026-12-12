import itertools
import json

import numpy as np
import pandas as pd
import pytest

from uprobe.core.process.homogeneity import homogeneity


PROTOCOL = {"probes": {"oligo": {}}}


def _candidates(values):
    sequences = ["AC" + "".join(bases) for bases in itertools.product("ACGT", repeat=2)]
    return pd.DataFrame({
        "target": "gene",
        "oligo": sequences[:len(values)],
        "custom": values,
    })


@pytest.mark.parametrize("normalization", ["none", "minmax", "zscore"])
def test_single_property_matches_exhaustive_search(normalization):
    data = _candidates([1.0, 2.0, 9.0, 11.0, 8.0, 8.1])
    initial = data.copy(deep=True)
    result, report = homogeneity(data, {
        "number_desired": 3,
        "properties": {"custom": 2},
        "normalization": normalization,
    }, protocol=PROTOCOL)

    optimal = min(np.var(sample) for sample in itertools.combinations(data.custom, 3))
    assert np.var(result.custom) == pytest.approx(optimal)
    variance_scale = {
        "none": 1,
        "minmax": np.ptp(data.custom) ** 2,
        "zscore": np.var(data.custom),
    }
    metrics = report["gene"]
    assert metrics["loss"] == pytest.approx(optimal / variance_scale[normalization])
    assert metrics["weights"] == {"custom": 1.0}
    assert metrics["attribute_statistics"]["custom"] == pytest.approx({
        "mean": result.custom.mean(),
        "std": np.std(result.custom),
        "variance": optimal,
        "min": result.custom.min(),
        "max": result.custom.max(),
    })
    pd.testing.assert_frame_equal(data, initial)
    json.dumps(report, allow_nan=False)


def test_weighted_search_improves_seeded_start_and_is_reproducible():
    data = _candidates([0.0, 1.0, 2.0, 10.0, 12.0, 16.0, 80.0, 100.0])
    data["other"] = [19.0, 19.3, 19.4, 23.0, 22.0, 24.0, 82.0, 2.0]
    data["ignored"] = np.arange(len(data)) ** 3
    data["constant"] = 5.0
    config = {
        "number_desired": 3,
        "properties": {"custom": 2, "other": 1, "ignored": 0, "constant": 1},
        "random_seed": 42,
    }

    _, baseline = homogeneity(data, {**config, "n_iterations": 0}, protocol=PROTOCOL)
    result, report = homogeneity(data, config, protocol=PROTOCOL)
    again, repeated_report = homogeneity(data, config, protocol=PROTOCOL)
    pd.testing.assert_frame_equal(result, again)
    assert repeated_report == report
    metrics = report["gene"]
    assert metrics["loss"] < baseline["gene"]["loss"]
    assert metrics["weights"] == {"custom": .5, "other": .25, "ignored": 0, "constant": .25}
    assert metrics["attribute_statistics"]["constant"]["variance"] == 0
    expected = (
        .5 * np.var(result.custom) / np.ptp(data.custom) ** 2
        + .25 * np.var(result.other) / np.ptp(data.other) ** 2
    )
    assert metrics["loss"] == pytest.approx(expected)


def test_complete_combination_identity_keeps_locations_and_reports_shortfall():
    data = pd.DataFrame({
        "target": ["gene"] * 3,
        "padlock": ["AACCGG"] * 3,
        "primer": ["ACTG", "ACTG", "TGAC"],
        "transcript_name": ["tx1", "tx2", "tx1"],
        "target_start": [10, 30, 60],
        "target_end": [16, 36, 66],
        "target_region": ["CCGGTT", "CCGGTT", "CCGGTT"],
        "custom": [2.0, 2.0, 2.0],
    })
    initial = data.copy(deep=True)
    result, report = homogeneity(
        data,
        {"number_desired": 4, "properties": {"custom": 1}},
        protocol={"probes": {"padlock": {}, "primer": {}}},
    )

    assert list(zip(result.padlock, result.primer)) == [
        ("AACCGG", "ACTG"), ("AACCGG", "TGAC"),
    ]
    assert set(result.iloc[0].transcript_name.split(", ")) == {"tx1", "tx2"}
    assert result.iloc[0].oligo_sites == "10-15;30-35"
    assert report["gene"]["input_units"] == 2
    assert report["gene"]["output_units"] == 2
    assert report["gene"]["shortfall"] == 2
    assert report["gene"]["loss"] == 0
    pd.testing.assert_frame_equal(data, initial)


def test_target_specific_count_uses_equal_space_config():
    data = _candidates([1.0, 2.0, 3.0, 4.0])
    data["target"] = ["gene", "gene", "second", "second"]
    data.index = [5, 5, 10, 10]
    result, report = homogeneity(data, {
        "number_desired": 1,
        "second": {"number_desired": 2},
        "properties": {"custom": 1},
    }, protocol=PROTOCOL)
    assert result.index.tolist() == [5, 10, 10]
    assert report["gene"]["requested_units"] == 1
    assert report["second"]["requested_units"] == 2


@pytest.mark.parametrize("values, weights", [
    ([1.0, 2.0], {"unknown": 1}),
    (["1", "2"], {"custom": 1}),
    ([1.0, np.nan], {"custom": 1}),
    ([1.0, np.inf], {"custom": 1}),
    ([1.0, 2.0], {"custom": 0}),
    ([1.0, 2.0], {"custom": np.inf}),
    ([1.0, 2.0], {"custom": -1}),
])
def test_invalid_properties_are_rejected(values, weights):
    with pytest.raises(ValueError):
        homogeneity(_candidates(values), {
            "number_desired": 1,
            "properties": weights,
        }, protocol=PROTOCOL)
