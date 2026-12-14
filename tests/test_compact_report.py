import json
import re
import pandas as pd
from uprobe.core.report.compact import build_report_data, save_compact_report


def fixture_data():
    raw = pd.DataFrame({"probe_id": ["p1", "p2", "p3"], "target": ["A", "A", "B"], "score": [0, 2, 9], "custom.part1": ["ACGT", "TGCA", "AAAA"]})
    protocol = {"name": "Custom", "targets": ["A", {"B": "AAAA"}], "attributes": {"score": {"type": "self_match"}}, "post_process": {"filters": {"score": {"condition": "score <= 4"}}}, "summary": {"report": {"key_metrics": ["score"], "table_columns": ["target", "score"]}}}
    return raw, protocol


def test_actual_counts_partial_coverage_and_custom_columns():
    raw, protocol = fixture_data()
    data = build_report_data(raw.iloc[:1], protocol, raw)
    assert (data["rawCount"], data["filterCount"], data["finalCount"]) == (3, 2, 1)
    assert data["covered"] == 1 and data["targetCount"] == 2
    assert data["state"] == "partial"
    assert data["tableColumns"] == list(raw.columns)
    assert data["statistics"][0]["median"] == 0
    assert data["diagnostics"][0]["rejected"] == 1


def test_empty_result_retains_raw_and_diagnostics(tmp_path):
    raw, protocol = fixture_data()
    data = build_report_data(raw.iloc[:0], protocol, raw)
    assert data["state"] == "empty" and data["finalCount"] == 0
    assert len(data["rawRows"]) == 3 and data["rows"] == []
    assert save_compact_report(raw.iloc[:0], protocol, tmp_path / "empty.html", raw)


def test_raw_preview_embeds_only_the_rows_it_shows():
    # The raw dialog previews 100 rows; embedding every candidate made the report of a
    # 200-kb Oligopaint run (581,793 candidates) 422 MB, 358 MB of it unused rows.
    _, protocol = fixture_data()
    raw = pd.DataFrame({"probe_id": [f"p{i}" for i in range(250)], "target": ["A"] * 250, "score": range(250)})
    data = build_report_data(raw.iloc[:1], protocol, raw)
    assert data["rawCount"] == 250
    assert [row["probe_id"] for row in data["rawRows"]] == [f"p{i}" for i in range(100)]
    assert data["diagnostics"][0]["passed"] == 5


def report_payload(path):
    html = path.read_text()
    return json.loads(re.search(r'<script type="application/json" id="report-data">(.*?)</script>', html, re.S).group(1))


def test_raw_workbook_is_embedded_only_on_request(tmp_path):
    # The embedded raw workbook made 63 of the 66 MB of a 200-kb Oligopaint report. The report
    # now names the raw table files of the run; summary.report.embed_raw: true embeds the workbook.
    raw, protocol = fixture_data()
    data = report_payload(save_compact_report(raw.iloc[:1], protocol, tmp_path / "r.html", raw,
                                              raw_files=["run_raw.tsv", "run_raw.xlsx"]))
    assert data["rawXlsxData"] is None and data["rawFiles"] == ["run_raw.tsv", "run_raw.xlsx"]
    assert len(data["rawRows"]) == 3 and data["xlsxData"]
    protocol["summary"]["report"]["embed_raw"] = True
    data = report_payload(save_compact_report(raw.iloc[:1], protocol, tmp_path / "e.html", raw))
    assert data["rawXlsxData"] and data["rawFiles"] == []


def test_standalone_counts_are_unknown():
    raw, protocol = fixture_data()
    data = build_report_data(raw, protocol)
    assert data["rawCount"] is None and data["filterCount"] is None
    assert data["diagnostics"][0]["passed"] is None


def test_no_filters_not_reported_as_full_pass_rate():
    raw, protocol = fixture_data()
    protocol["post_process"] = {}
    data = build_report_data(raw, protocol, raw)
    assert data["filtersConfigured"] is False and data["filterCount"] is None


def test_safe_offline_english_report_and_exact_export_data(tmp_path):
    raw, protocol = fixture_data()
    protocol["name"] = '</script><script>alert("x")</script>'
    raw.loc[0, "custom.part1"] = '<img src=x onerror=alert(1)>'
    path = save_compact_report(raw, protocol, tmp_path / "safe.html", raw)
    html = path.read_text()
    assert '<html lang="en">' in html
    assert 'Run information' not in html
    assert 'View fields' not in html
    assert 'Matching colors group sequences and their attributes.' in html
    assert not re.search(r"[\u4e00-\u9fff]", html)
    assert 'src="https://' not in html and 'href="https://' not in html
    assert '<script>alert("x")</script>' not in html
    payload = re.search(r'<script type="application/json" id="report-data">(.*?)</script>', html, re.S).group(1)
    data = json.loads(payload)
    assert data["rows"][0]["score"] == 0
    assert data["rows"][0]["custom.part1"] == '<img src=x onerror=alert(1)>'


def test_optimizer_section_requires_execution_and_preserves_unit_counts(tmp_path):
    raw, protocol = fixture_data()
    protocol["probes"] = {"primary": {}, "secondary": {}}
    protocol["post_process"]["cross_hybridization"] = {"perc_identity": 92}
    path = save_compact_report(raw, protocol, tmp_path / "report.html")
    assert "optimizer" not in report_payload(path)
    assert "Probe Set Optimization" not in path.read_text()

    cross = {"conflicts_before": 3, "conflicts_after": 0, "removed_units": 1,
             "allowed_interaction_count": 2, "per_target_counts": {"A": {"input_units": 2, "output_units": 1}}}
    raw.attrs["optimizer"] = {"cross_hybridization": cross}
    raw.attrs["post_process_stages"] = [{"stage": "Cross-hybridization", "before": 9, "after": 1}]
    save_compact_report(raw, protocol, path)
    html = path.read_text()
    assert html.index("Selection overview") < html.index('id="optimization"') < html.index("Target summary")
    result = report_payload(path)["optimizer"]
    assert list(result) == ["cross_hybridization"]
    assert result["cross_hybridization"]["rows"] == cross
    params = result["cross_hybridization"]["parameters"]
    assert params["perc_identity"] == 92 and params["min_alignment_length"] == 10
    assert params["oligos"] == ["primary", "secondary"]


def test_homogeneity_statistics_use_stage_units_not_raw_rows():
    from uprobe.core.process.homogeneity import homogeneity

    raw = pd.DataFrame({"target": ["A", "A", "A", "A", "B"], "left": ["a", "a", "a", "b", "c"],
                        "right": ["x", "x", "y", "z", "x"], "temperature": [60, 60, 61, 68, 62],
                        "size": [20, 20, 21, 30, 22]})
    protocol = {"probes": {"left": {}, "right": {}}, "attributes": {
        "temperature": {"type": "annealing_temperature"}, "size": {"type": "length"}}}
    final, rows = homogeneity(raw, {"properties": {"temperature": 3, "size": 1},
                                    "number_desired": 2, "random_seed": 1}, protocol=protocol)
    final.attrs["optimizer"] = {"homogeneity": rows}
    result = build_report_data(final, protocol, raw)["optimizer"]["homogeneity"]
    assert (result["requested"], result["selected"], result["shortfall"]) == (4, 3, 1)
    assert result["properties"] == [{"name": "temperature", "weight": .75, "unit": "°C"},
                                    {"name": "size", "weight": .25, "unit": "nt"}]
    before = rows["A"].pop("input_attribute_statistics")
    assert round(before["temperature"]["std"], 6) == round(pd.Series([60, 61, 68]).std(ddof=0), 6)
    assert rows["B"]["shortfall"] == 1
    legacy = build_report_data(final, protocol, raw)["optimizer"]["homogeneity"]
    assert "input_attribute_statistics" not in legacy["rows"]["A"]


def test_isoform_totals_use_evaluated_transcripts_and_configured_threshold(tmp_path):
    raw, protocol = fixture_data()
    protocol["post_process"]["isoform_coverage"] = {"min_probes_per_isoform": 3}
    empty = raw.iloc[:0].copy()
    rows = {
        "A": {"status": "ok", "total_isoforms": 3, "covered_isoforms": 2, "min_probes_per_isoform": 0,
              "isoform_probe_counts": {"a": 0, "b": 2, "c": 4}},
        "B": {"status": "ok", "total_isoforms": 1, "covered_isoforms": 0, "isoform_probe_counts": {"d": 0}},
        "C": {"status": "not_applicable"}, "D": {"status": "insufficient_data"},
    }
    empty.attrs["optimizer"] = {"isoform_coverage": rows}
    result = report_payload(save_compact_report(empty, protocol, tmp_path / "iso.html"))["optimizer"]["isoform_coverage"]
    assert (result["total"], result["covered"], result["effective"]) == (4, 2, 1)
    assert result["unevaluated"] == 2 and result["threshold"] == 3
    assert result["rows"] == rows
