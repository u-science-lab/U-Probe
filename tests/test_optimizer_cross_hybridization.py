import json
import shutil

import pandas as pd
import pytest

import uprobe.core.process.cross_hybridization as cross


def test_strategies_and_thresholds(monkeypatch):
    df = pd.DataFrame({
        "target": ["rare", "common", "common", "common", "other"],
        "probe": ["A" * 16, "T" * 16, "TT" + "C" * 14, "C" * 16, "G" * 16],
    })
    monkeypatch.setattr(cross, "_blastn_hits", lambda _: iter([
        (0, 1, 90, 12, 1, 12, 12, 1),
        (0, 2, 90, 12, 1, 12, 12, 1),
        (1, 0, 90, 12, 1, 12, 12, 1),  # symmetric duplicate
        (4, 3, 90, 12, 1, 12, 1, 12),  # same orientation
        (4, 3, 79, 12, 1, 12, 12, 1),  # identity below threshold
        (4, 3, 90, 11, 1, 11, 11, 1),  # coverage below threshold
        (4, 3, 90, 9, 1, 12, 12, 1),   # minimum length below threshold
    ]))
    config = {"oligos": ["probe"], "coverage": 75}
    degree, report = cross.cross_hybridization(df, config)
    assert degree.index.tolist() == [1, 2, 3, 4]
    assert report["conflicts_before"] == 2
    assert report["conflicts_after"] == 0
    assert report["removed_units"] == 1
    json.dumps(report, allow_nan=False)
    region, report = cross.cross_hybridization(df, {**config, "strategy": "remove_by_larger_region"})
    assert region.index.tolist() == [0, 3, 4]
    assert report["per_target_counts"]["common"] == {"input_units": 3, "output_units": 1}


@pytest.fixture
def composite():
    anchor, tail = "TAGTGGAGCCT", "AGGCTCCACTA"
    df = pd.DataFrame({
        "target": ["x", "x", "x"],
        "padlock": ["CCGC" + anchor + "TGTC", "CCCC" + anchor + "TGTC", "CCGC" + anchor + "TGTC"],
        "rca_primer": ["TCCG" + tail + "GGGT"] * 3,
        "padlock.flank": ["CCGC", "CCCC", "CCGC"],
        "padlock.anchor_r": [anchor] * 3,
        "rca_primer.rca_tail": [tail] * 3,
        "transcript_names": ["t1", "t2", "t3"],
        "start": [3, 5, 23],
        "end": [21, 23, 41],
    })
    protocol = {"probes": {
        "padlock": {"template": "{flank}{anchor_r}TGTC", "parts": {
            "flank": {"expr": "flank"}, "anchor_r": {"template": anchor, "parts": {}},
        }},
        "rca_primer": {"template": "TCCG{rca_tail}GGGT", "parts": {
            "rca_tail": {"template": tail, "parts": {}},
        }},
    }}
    return df, protocol


def test_composite_exemptions_respect_coordinates_and_scope(monkeypatch, composite):
    df, protocol = composite
    original = df.copy(deep=True)
    rule = {"parts": ["padlock.anchor_r", "rca_primer.rca_tail"], "scope": "pool"}
    hit = (0, 1, 100, 11, 5, 15, 15, 5)
    monkeypatch.setattr(cross, "_blastn_hits", lambda _: iter([
        hit, (1, 0, 100, 11, 5, 15, 15, 5), (2, 1, 100, 11, 5, 15, 15, 5),
    ]))
    keep, report = cross.cross_hybridization(df, {"allowed_interactions": [rule]}, protocol=protocol)
    assert keep.index.tolist() == [0, 1]
    assert "t3" in keep.loc[0, "transcript_names"]
    assert report["allowed_interaction_count"] == 4
    assert report["conflicts_before"] == 0
    keep, report = cross.cross_hybridization(
        df, {"allowed_interactions": [{**rule, "scope": "unit"}]}, protocol=protocol,
    )
    assert keep.index.tolist() == [0]
    assert report["allowed_interaction_count"] == 2
    assert report["conflicts_before"] == 1

    # The extending alignment crosses a part boundary inside a functional unit.
    monkeypatch.setattr(cross, "_blastn_hits", lambda _: iter([hit, (0, 1, 100, 12, 4, 15, 16, 5)]))
    keep, report = cross.cross_hybridization(df, {"allowed_interactions": [rule]}, protocol=protocol)
    assert keep.index.tolist() == [1]
    assert report["conflicts_before"] == 2
    assert report["conflicts_after"] == 0
    pd.testing.assert_frame_equal(df, original)


def test_part_selection_and_shared_sequence_self_hit(monkeypatch, composite):
    df, protocol = composite
    monkeypatch.setattr(cross, "_blastn_hits", lambda _: iter([(0, 0, 100, 11, 1, 11, 11, 1)]))
    keep, report = cross.cross_hybridization(df, {"oligos": ["padlock.anchor_r"]}, protocol=protocol)
    assert keep.index.tolist() == [0]
    assert report["conflicts_before"] == 1
    with pytest.raises(ValueError, match="Unknown.*missing"):
        cross.cross_hybridization(df, {"oligos": ["padlock.missing"]}, protocol=protocol)


def test_duplicates_with_different_part_boundaries_are_rejected():
    df = pd.DataFrame({
        "target": ["a", "a"], "probe": ["ACGTACGT"] * 2,
        "probe.left": ["ACGT", "ACGTA"], "probe.right": ["ACGT", "CGT"],
    })
    protocol = {"probes": {"probe": {"template": "{left}{right}", "parts": {
        "left": {"expr": "left"}, "right": {"expr": "right"},
    }}}}
    with pytest.raises(ValueError, match="inconsistent probe part coordinates"):
        cross.cross_hybridization(df, {"oligos": ["probe.left"]}, protocol=protocol)


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn unavailable")
def test_real_blastn_reverse_complement():
    original = "TCAGGATACCGTCCAGAACTGT"
    reverse_complement = original.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    df = pd.DataFrame({"target": ["a", "b", "c"], "probe": [original, reverse_complement, "A" * 22]})
    keep, report = cross.cross_hybridization(df, {
        "oligos": ["probe"], "min_alignment_length": 18, "perc_identity": 100, "coverage": 80,
    })
    assert keep.index.tolist() == [0, 2]
    assert report["conflicts_before"] == 1
    assert report["conflicts_after"] == 0


@pytest.mark.skipif(shutil.which("blastn") is None, reason="blastn unavailable")
def test_real_blastn_composite_exemption(composite):
    df, protocol = composite
    df = df.iloc[[0]].copy()
    df["padlock.flank"] = "AAAA"
    df["padlock"] = "AAAA" + df["padlock.anchor_r"] + "AAAA"
    df["rca_primer"] = "AAAA" + df["rca_primer.rca_tail"] + "AAAA"
    protocol["probes"]["padlock"]["template"] = "{flank}{anchor_r}AAAA"
    protocol["probes"]["rca_primer"]["template"] = "AAAA{rca_tail}AAAA"
    config = {"perc_identity": 100, "min_alignment_length": 11}
    keep, report = cross.cross_hybridization(df, config, protocol=protocol)
    assert keep.empty
    assert report["conflicts_before"] == 1
    config["allowed_interactions"] = [{
        "parts": ["padlock.anchor_r", "rca_primer.rca_tail"], "scope": "unit",
    }]
    keep, report = cross.cross_hybridization(df, config, protocol=protocol)
    assert keep.index.tolist() == [0]
    assert report["allowed_interaction_count"] == 1
