"""Run optimizer protocols through the same entry points used by customers."""

import copy
from importlib import import_module
import json
from pathlib import Path
import shutil

import pandas as pd
import pytest
import yaml
from click.testing import CliRunner
from pyfaidx import Fasta

from uprobe.core.api import UProbeAPI
from uprobe.core.cli import cli
from uprobe.core.process.cross_hybridization import cross_hybridization
from uprobe.core.transcriptome import add_transcriptome


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "examples" / "optimizer"


@pytest.fixture
def design(tmp_path):
    protocol = yaml.safe_load((FIXTURE / "protocol.yaml").read_text(encoding="utf-8"))
    fasta = shutil.copyfile(FIXTURE / "reference.fa", tmp_path / "reference.fa")
    gtf = shutil.copyfile(FIXTURE / "annotation.gtf", tmp_path / "annotation.gtf")
    genomes = {"optimizer_toy": {"fasta": str(fasta), "gtf": str(gtf), "align_index": []}}
    return protocol, genomes


def _write_yaml(path, data):
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    return str(path)


def _summary(output):
    def invalid_constant(value):
        raise AssertionError(f"Non-JSON number in summary: {value}")

    return json.loads((output / "summary.json").read_text(), parse_constant=invalid_constant)


def _cli_run(protocol, genomes, tmp_path):
    args = [
        "-p", _write_yaml(tmp_path / "protocol.yaml", protocol),
        "-g", _write_yaml(tmp_path / "genomes.yaml", genomes),
    ]
    runner = CliRunner()
    check = runner.invoke(cli, ["validate", *args, "--check-targets"])
    assert check.exit_code == 0, (check.output, check.exception)
    output = tmp_path / "out"
    run = runner.invoke(cli, ["run", *args, "-o", str(output), "-t", "1", "--json"])
    assert run.exit_code == 0, (run.output, run.exception)
    summary = _summary(output)
    return pd.read_csv(output / summary["output_files"]["tsv"], sep="\t"), summary


def _assert_coverage(report, expected):
    assert report["status"] == "ok"
    assert report["isoform_probe_counts"] == expected
    assert report["total_isoforms"] == len(expected)


@pytest.mark.skipif(not shutil.which("blastn"), reason="requires real BLASTN")
def test_smfish_workflow_from_yaml(design, tmp_path):
    protocol, genomes = design
    result, summary = _cli_run(protocol, genomes, tmp_path)
    optimizer = summary["optimizer"]
    assert len(result) == 4 and result["target_tm"].is_monotonic_increasing
    assert summary["status"] == "partial" and summary["targets"]["Filtered"]["final"] == 0
    assert optimizer["cross_hybridization"]["conflicts_after"] == 0
    assert optimizer["homogeneity"]["Toy"]["output_units"] == 4
    assert summary["targets"]["Toy"]["requested_probes"] == 4
    _assert_coverage(optimizer["isoform_coverage"]["Toy"], {"toy.1": 4, "toy.2": 0})
    _assert_coverage(optimizer["isoform_coverage"]["Filtered"], {"filtered.1": 0})
    _, recheck = cross_hybridization(result, protocol["post_process"]["cross_hybridization"], protocol=protocol)
    assert recheck["conflicts_before"] == 0


@pytest.mark.skipif(not shutil.which("blastn"), reason="requires real BLASTN")
def test_mipseq_workflow_from_yaml(design, tmp_path):
    single, genomes = design
    protocol = yaml.safe_load((ROOT / "uprobe/templates/mipseq.yaml").read_text(encoding="utf-8"))
    protocol.pop("meta")
    protocol.update(genome=single["genome"], targets=["Toy"], encoding={"Toy": {"B1": "GAG", "B2": "CAT"}})
    protocol["extracts"]["target_region"]["step"] = 40
    for name, part, literal in [
        ("padlock", "anchor_r", "TAGTGGAGCCT"),
        ("rca_primer", "rca_tail", "AGGCTCCACTA"),
    ]:
        probe = protocol["probes"][name]
        probe["template"] = probe["template"].replace(literal, "{" + part + "}")
        probe["parts"][part] = {"expr": repr(literal)}
    protocol["attributes"].pop("target_mapped_genes")
    attributes = ["arm_5_tm", "arm_3_tm", "primer_tm"]
    protocol["summary"] = {"report_name": "", "attributes": attributes}
    protocol["post_process"] = {
        "cross_hybridization": {
            "perc_identity": 100, "min_alignment_length": 11,
            "allowed_interactions": [
                {"parts": ["padlock.anchor_r", "rca_primer.rca_tail"], "scope": "pool"}
            ],
        },
        "homogeneity": {"number_desired": 2, "properties": dict.fromkeys(attributes, 1.0), "random_seed": 42},
        "isoform_coverage": {"min_probes_per_isoform": 1},
    }
    result, summary = _cli_run(protocol, genomes, tmp_path)
    optimizer = summary["optimizer"]
    assert len(result) == 2 and result[["padlock", "rca_primer"]].notna().all().all()
    assert optimizer["cross_hybridization"]["allowed_interaction_count"] > 0
    assert optimizer["cross_hybridization"]["conflicts_after"] == 0
    assert set(optimizer["homogeneity"]["Toy"]["properties"]) == set(attributes)
    _assert_coverage(optimizer["isoform_coverage"]["Toy"], {"toy.1": 2, "toy.2": 0})


@pytest.mark.parametrize("step", ["cross_hybridization", "homogeneity", "isoform_coverage"])
def test_single_optimizer_python_api(design, tmp_path, step):
    if step == "cross_hybridization" and not shutil.which("blastn"):
        pytest.skip("requires real BLASTN")
    protocol, genomes = design
    config = protocol["post_process"][step]
    if step == "homogeneity":
        config.update(Toy={"number_desired": 6}, number_desired=1)
    protocol["post_process"] = {step: config}
    api = UProbeAPI(protocol, genomes, tmp_path / "api")
    final = api.run_workflow(threads=1)
    summary = _summary(api.output_dir)
    assert len(final) > 0
    assert list(summary["optimizer"]) == [step]
    if step == "homogeneity":
        assert summary["targets"]["Toy"]["requested_probes"] == 6
        assert summary["optimizer"][step]["Toy"]["shortfall"] == 1
        warning = next(item for item in summary["warnings"] if item["code"] == "fewer_probes_than_requested")
        assert warning["counts"]["Toy"] == {"requested": 6, "final": 5}
    if step == "isoform_coverage":
        _assert_coverage(summary["optimizer"][step]["Toy"], {"toy.1": 5, "toy.2": 0})


def test_standalone_post_process_transcriptome_and_empty_results(design, tmp_path):
    protocol, genomes = design
    source = genomes[protocol["genome"]]
    fasta = tmp_path / "transcripts.fa"
    with Fasta(source["fasta"]) as genome:
        fasta.write_text(
            f">toy.1\n{genome['1'][:200].seq}\n>toy.2\n{genome['1'][200:320].seq}\n"
            f">filtered.1\n{genome['1'][320:400].seq}\n",
            encoding="ascii",
        )
    records = tmp_path / "transcripts.tsv"
    records.write_text(
        "transcript_id\tgene_name\tgene_id\tmane\n"
        "toy.1\tToy\tgene1\ttrue\ntoy.2\tToy\tgene1\tfalse\nfiltered.1\tFiltered\tgene2\ttrue\n",
        encoding="ascii",
    )
    genomes_path = tmp_path / "transcriptomes.yaml"
    registered = add_transcriptome(protocol["genome"], fasta, records, tmp_path / "refs", genomes_path,
                                  align_index=[], mane_column="mane")
    protocol["post_process"] = {"isoform_coverage": {"min_probes_per_isoform": 1}}
    api = UProbeAPI(copy.deepcopy(protocol), {protocol["genome"]: registered["entry"]}, tmp_path / "source")
    candidates = api.run_workflow(threads=1)
    initial = _summary(api.output_dir)
    assert initial["targets"]["Toy"]["transcripts"]["ids"] == ["toy.1"]
    _assert_coverage(initial["optimizer"]["isoform_coverage"]["Toy"], {"toy.1": 5, "toy.2": 0})
    candidates.drop(columns=["target_gc", "target_tm"]).to_csv(tmp_path / "probes.csv", index=False)
    protocol["post_process"]["filters"] = {"target_gc": {"condition": "target_gc > 1"}}
    output = tmp_path / "standalone"
    run = CliRunner().invoke(cli, [
        "post-process", "-p", _write_yaml(tmp_path / "standalone.yaml", protocol),
        "-g", str(genomes_path), "--probes", str(tmp_path / "probes.csv"), "-o", str(output), "-t", "1",
    ])
    assert run.exit_code == 0, (run.output, run.exception)
    summary = _summary(output)
    assert summary["status"] == "no_probes" and summary["output_files"]["tsv"] is None
    _assert_coverage(summary["optimizer"]["isoform_coverage"]["Toy"], {"toy.1": 0, "toy.2": 0})


def test_old_workflow_does_not_load_optimizer_resources(design, tmp_path, monkeypatch):
    from uprobe.core.gen import evaluation_transcripts

    def unexpected(*args, **kwargs):
        pytest.fail("An optimizer accessed resources when disabled")

    monkeypatch.setattr(evaluation_transcripts, "load_evaluation_transcripts", unexpected)
    monkeypatch.setattr(import_module("uprobe.core.process.cross_hybridization"), "_blastn_hits", unexpected)
    protocol, genomes = design
    protocol["post_process"] = {"equal_space": {"number_desired": 2}, "sorts": {"is_ascending": ["target_tm"]}}
    api = UProbeAPI(protocol, genomes, tmp_path / "api")
    final = api.run_workflow(threads=1)
    summary = _summary(api.output_dir)
    assert "optimizer" not in summary
    assert final.groupby("target").size().to_dict() == {"Filtered": 1, "Toy": 2}
    assert final["target_tm"].is_monotonic_increasing


def test_dna_and_missing_transcript_resources_are_distinct(design, tmp_path):
    protocol, _ = design
    sequence = "AGGACTATGACGCTACCGAGTTACGGTGCCTAACCTCCGT"
    protocol["targets"] = [{"Toy": sequence}]
    protocol["extracts"]["target_region"] = {"source": "genome", "length": 20, "step": 20}
    protocol["post_process"] = {"isoform_coverage": {"min_probes_per_isoform": 1}}
    api = UProbeAPI(protocol, {}, tmp_path / "dna", require_genome=False)
    api.build_genome_index = lambda **kwargs: None
    assert len(api.run_workflow(threads=1)) == 2
    summary = _summary(api.output_dir)
    assert summary["status"] == "ok"
    assert summary["optimizer"]["isoform_coverage"]["Toy"]["status"] == "not_applicable"

    protocol["targets"] = ["Toy"]
    protocol["extracts"]["target_region"]["source"] = "mRNA"
    raw = pd.DataFrame({"target": ["Toy"], "target_region": [sequence], "smfish_probe": [
        "ACGGAGGTTAGGCACCGTAACTCGGTAGCGTCATAGTCCT"
    ]})
    # A preconstructed table can be post-processed even without reference
    # resources. Its design still succeeds and the evaluation lacks a denominator.
    api = UProbeAPI(protocol, {}, tmp_path / "missing", require_genome=False)
    result = api.post_process_probes(raw, threads=1)
    assert len(result) == 1
    assessment = result.attrs["optimizer"]["isoform_coverage"]["Toy"]
    assert assessment["status"] == "insufficient_data"
    assert "isoform_coverage" not in assessment


def test_isoform_coverage_runs_after_final_probe_numbering(design, tmp_path, monkeypatch):
    from uprobe.core import api as api_module

    protocol, genomes = design
    protocol["targets"] = ["Toy"]
    protocol["encoding"] = {"Toy": {"readouts": ["CAAC", "GCCA"]}}
    probe = protocol["probes"]["smfish_probe"]
    probe["template"] += "{readout}"
    probe["parts"]["readout"] = {"expr": "encoding[target]['readouts'][probe_index % 2]"}
    protocol["post_process"] = {
        "filters": {"start": {"condition": "target_start >= 41"}},
        "isoform_coverage": {"min_probes_per_isoform": 1},
    }
    evaluate = api_module.isoform_coverage
    received = []

    def observe(table, *args, **kwargs):
        received.append(table.copy())
        return evaluate(table, *args, **kwargs)

    monkeypatch.setattr(api_module, "isoform_coverage", observe)
    api = UProbeAPI(protocol, genomes, tmp_path / "api")
    final = api.run_workflow(threads=1)
    assert len(received) == 1
    assert received[0]["probe_index"].tolist() == list(range(4))
    assert received[0]["smfish_probe"].tolist() == final["smfish_probe"].tolist()
    assert final.iloc[0]["smfish_probe"].endswith("CAAC")
    report = _summary(api.output_dir)["optimizer"]["isoform_coverage"]["Toy"]
    _assert_coverage(report, {"toy.1": 4, "toy.2": 0})
