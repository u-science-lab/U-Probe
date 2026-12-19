//! Codebooks end to end (`spec/encoding.md` 8): `run` on the test reference `offt` writes the
//! MERlin and starfish (SpaceTx) codebooks, the round list and U-Probe's codebook table, fills
//! `summary.json`, and gives the same files on a second run.

use serde_json::Value;
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::process::Command;

fn refs() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../upl-exec/tests/refs/offt")
}

fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-encoding-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let offt = refs();
    std::fs::write(
        dir.join("genomes.yaml"),
        format!(
            "offt:\n  fasta: {}\n  gtf: {}\n",
            offt.join("offt.fa").display(),
            offt.join("offt.gtf").display()
        ),
    )
    .unwrap();
    std::fs::copy(offt.join("expr_genes.tsv"), dir.join("expr_genes.tsv")).unwrap();
    dir
}

/// Runs `uprobe-upl run protocol.upl` in `dir`; returns stderr.
fn run(dir: &Path, upl: &str, out: &str) -> String {
    std::fs::write(dir.join("protocol.upl"), upl).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .args([
            "run",
            "protocol.upl",
            "-g",
            "genomes.yaml",
            "-o",
            out,
            "--no-report",
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&o.stderr).into_owned();
    assert_eq!(o.status.code(), Some(0), "{stderr}");
    stderr
}

const MERFISH: &str = r#"protocol mf "MERFISH codebook test"
import merfish_moffitt2016 from "std:encoding"
reference offt
targets {
  gene UNIQ1
  gene UNIQ2
  gene PARA1
}
sample cells(file: "expr_genes.tsv", ids: ["gene_name"], value: "TPM", min_value: 0)
codebook code(
  binary(bits: 16, weight: 4, distance: 4),
  readouts: merfish_moffitt2016,
  assign: balanced(cells),
  blanks: 3,
  min_probes: 12
) from "test"
imaging two(rounds: 8, channels: ["Cy5", "Alexa750"], map: sequential)
experiment {
  image code with two
}
site = windows(mrna(), length: 30 nt)
oligo probe = "A" + rc(code.readout(index + 1)) + rc(site) + rc(code.readout(index + 2))
measure g = gc(site)
require g in 0.3 .. 0.7
select {
  take_evenly(10)
}
emit probe
"#;

fn rc(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// The shape of a SpaceTx codebook (starfish `Codebook.from_json`): `version`, `mappings`
/// of `{codeword: [{r, c, v}], target}` with 0-based rounds and channels inside the plan.
fn check_spacetx(json: &Value, rounds: u64, channels: u64, weight: usize) -> Vec<String> {
    assert!(json["version"].is_string());
    let mappings = json["mappings"].as_array().unwrap();
    let mut targets = Vec::new();
    let mut words = HashSet::new();
    for m in mappings {
        let obj = m.as_object().unwrap();
        assert_eq!(obj.len(), 2, "{m}");
        let target = m["target"].as_str().unwrap();
        targets.push(target.to_string());
        let codeword = m["codeword"].as_array().unwrap();
        assert_eq!(codeword.len(), weight, "{m}");
        let mut seen = HashSet::new();
        for e in codeword {
            assert_eq!(e.as_object().unwrap().len(), 3);
            let (r, c, v) = (
                e["r"].as_u64().unwrap(),
                e["c"].as_u64().unwrap(),
                e["v"].as_u64().unwrap(),
            );
            assert!(r < rounds && c < channels && v == 1, "{e}");
            assert!(seen.insert((r, c)), "a (round, channel) twice in {m}");
        }
        let mut key: Vec<(u64, u64)> = seen.into_iter().collect();
        key.sort_unstable();
        assert!(words.insert(key), "two targets with one codeword");
    }
    let unique: HashSet<&String> = targets.iter().collect();
    assert_eq!(unique.len(), targets.len());
    targets
}

#[test]
fn merfish_codebook_outputs() {
    let dir = scratch("merfish");
    let stderr = run(&dir, MERFISH, "out");
    let out = dir.join("out");
    // MERlin.
    let merlin = std::fs::read_to_string(out.join("mf.codebook.merlin.csv")).unwrap();
    let lines: Vec<&str> = merlin.lines().collect();
    assert_eq!(lines[0], "version,1.0");
    assert_eq!(lines[1], "codebook_name,mf");
    assert_eq!(lines[2].split(',').count(), 17);
    assert_eq!(lines[3], "name,id,barcode");
    assert_eq!(lines.len(), 4 + 3 + 3);
    for row in &lines[4..] {
        let barcode = row.split(',').nth(2).unwrap();
        assert_eq!(barcode.len(), 16);
        assert_eq!(barcode.matches('1').count(), 4);
    }
    assert!(lines[7].starts_with("Blank-01,"));
    // Balanced: PARA1 (TPM 100) and UNIQ1 do not share a bit.
    let word = |name: &str| {
        lines
            .iter()
            .find(|l| l.starts_with(&format!("{name},")))
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .to_string()
    };
    let (a, b) = (word("PARA1"), word("UNIQ1"));
    assert!(a
        .chars()
        .zip(b.chars())
        .all(|(x, y)| !(x == '1' && y == '1')));
    // starfish.
    let json: Value = serde_json::from_str(
        &std::fs::read_to_string(out.join("mf.codebook.starfish.json")).unwrap(),
    )
    .unwrap();
    let targets = check_spacetx(&json, 8, 2, 4);
    assert_eq!(targets[..3], ["UNIQ1", "UNIQ2", "PARA1"]);
    assert_eq!(targets.len(), 6);
    // Rounds: 16 slots, the readout probes to order.
    let rounds = std::fs::read_to_string(out.join("mf.rounds.tsv")).unwrap();
    assert_eq!(rounds.lines().count(), 17);
    assert!(rounds
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("1\tCy5\tbit 1\tRS0015\tATCCTCCTTCAATACATCCC"));
    // The probes carry the reverse complement of the readouts of their target's word.
    let probes = std::fs::read_to_string(out.join("mf_probes.tsv")).unwrap();
    let header: Vec<&str> = probes.lines().next().unwrap().split('\t').collect();
    let (ti, pi) = (
        header.iter().position(|h| *h == "target").unwrap(),
        header.iter().position(|h| *h == "probe").unwrap(),
    );
    let readout: Vec<(String, String)> = rounds
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[4].to_string(), f[5].to_string())
        })
        .collect();
    for line in probes.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let mine: Vec<&String> = readout
            .iter()
            .filter(|(_, t)| t.split(',').any(|x| x == f[ti]))
            .map(|(seq, _)| seq)
            .collect();
        assert_eq!(mine.len(), 4);
        assert!(mine.iter().any(|s| f[pi].contains(&rc(s))), "{line}");
    }
    // U-Probe's table and summary.json; W0853 (10 probes, fewer than 12).
    let table = std::fs::read_to_string(out.join("mf.codebook.tsv")).unwrap();
    assert!(
        table.lines().nth(1).unwrap().ends_with("under_probed"),
        "{table}"
    );
    assert!(stderr.contains("warning[W0853]"), "{stderr}");
    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
    let enc = &summary["encoding"];
    assert_eq!(enc["size"], 140);
    assert_eq!(enc["optimal"], true);
    assert_eq!(enc["assignment"], "balanced(cells)");
    assert_eq!(enc["assignment_applied"], true);
    assert_eq!(enc["loads"].as_array().unwrap().len(), 16);
    assert_eq!(enc["spots_per_round"].as_array().unwrap().len(), 8);
    assert_eq!(enc["max_load"], 100.0);
    assert_eq!(enc["under_probed"].as_array().unwrap().len(), 3);
    assert!(summary["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|w| w["code"] == "W0853"));
    // Determinism: a second run writes the same files.
    run(&dir, MERFISH, "again");
    for f in [
        "mf.codebook.merlin.csv",
        "mf.codebook.starfish.json",
        "mf.rounds.tsv",
        "mf.codebook.tsv",
        "mf_probes.tsv",
    ] {
        assert_eq!(
            std::fs::read(out.join(f)).unwrap(),
            std::fs::read(dir.join("again").join(f)).unwrap(),
            "{f}"
        );
    }
}

#[test]
fn pseudocolour_codebook_outputs() {
    let dir = scratch("seqfish");
    let upl = r#"protocol sf "seqFISH codebook test"
import seqfish_takei2025 from "std:encoding"
reference offt
targets {
  gene UNIQ1
  gene UNIQ2
}
codebook code(pseudocolour(rounds: 4, colours: 16), readouts: seqfish_takei2025, assign: seeded(3), blanks: 2) from "test"
imaging ch1(rounds: 64, channels: ["647"], map: sequential)
experiment {
  image code with ch1
}
site = windows(mrna(), length: 28 nt)
oligo probe = rc(code.readout(index)) + "T" + rc(site) + "T" + rc(code.readout(index + 1))
measure g = gc(site)
require g in 0.3 .. 0.7
select {
  take_evenly(5)
}
emit probe
"#;
    run(&dir, upl, "out");
    let out = dir.join("out");
    // No MERlin codebook for a pseudocolour code.
    assert!(!out.join("sf.codebook.merlin.csv").exists());
    let json: Value = serde_json::from_str(
        &std::fs::read_to_string(out.join("sf.codebook.starfish.json")).unwrap(),
    )
    .unwrap();
    let targets = check_spacetx(&json, 64, 1, 4);
    assert_eq!(targets, ["UNIQ1", "UNIQ2", "Blank-01", "Blank-02"]);
    // One pseudocolour per barcoding round: round r's colour is a hybridisation in 16r .. 16r+15.
    for m in json["mappings"].as_array().unwrap() {
        let rs: Vec<u64> = m["codeword"]
            .as_array()
            .unwrap()
            .iter()
            .map(|e| e["r"].as_u64().unwrap())
            .collect();
        for (k, r) in rs.iter().enumerate() {
            assert_eq!(*r / 16, k as u64, "{m}");
        }
    }
    let summary: Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("summary.json")).unwrap()).unwrap();
    assert_eq!(summary["encoding"]["kind"]["type"], "pseudocolour");
    assert_eq!(summary["encoding"]["size"], 65536);
    assert_eq!(summary["encoding"]["assignment"], "seeded(3)");
}

#[test]
fn amplifier_imaging_and_notices_in_the_summary() {
    let dir = scratch("hcr");
    let upl = r#"protocol hm "HCR multiplex test"
reference offt
targets {
  gene UNIQ1 with amp B1
  gene UNIQ2 with amp B2
}
table amp(odd: hcr_initiator, spacer_odd: seq, spacer_even: seq, even: hcr_initiator) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
  B2 = ["CCTCGTAAATCCTCATCA", "AA", "AA", "ATCATCCAGTAAACCGCC"]
} from "Choi 2018"
imaging two(rounds: 1, channels: ["488", "647"], map: {B1: [1, 1], B2: [1, 2]})
experiment {
  image amp with two
}
site = windows(mrna(), length: 52 nt, parts: [left 25 nt, gap 2 nt, right 25 nt])
oligo probe_odd = amp.odd + amp.spacer_odd + rc(site.left)
oligo probe_even = rc(site.right) + amp.spacer_even + amp.even
select {
  take_evenly(3)
}
emit probe_odd, probe_even
"#;
    let stderr = run(&dir, upl, "out");
    assert!(stderr.contains("warning[W0850]"), "{stderr}");
    let summary: Value = serde_json::from_str(
        &std::fs::read_to_string(dir.join("out").join("summary.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(summary["notices"][0]["family"], "hcr");
    let amps = &summary["amplifiers"][0];
    assert_eq!(amps["table"], "amp");
    assert_eq!(amps["targets"][1]["channel"], "647");
    assert!(summary.get("encoding").is_none());
}

#[test]
fn generated_tables_reproduce_and_match_cli() {
    let dir = scratch("generated");
    let src = include_str!("../../../examples/encoding/orthogonal.upl");
    run(&dir, src, "out");
    run(&dir, src, "again");
    let read = |name: &str| std::fs::read(dir.join("out").join(name)).unwrap();
    for name in [
        "extra.tsv",
        "generated.codebook.merlin.csv",
        "generated.codebook.starfish.json",
        "generated.rounds.tsv",
        "generated_probes.tsv",
    ] {
        assert_eq!(
            read(name),
            std::fs::read(dir.join("again").join(name)).unwrap()
        );
    }
    let tsv = read("extra.tsv");
    let rounds = String::from_utf8(read("generated.rounds.tsv")).unwrap();
    for row in std::str::from_utf8(&tsv).unwrap().lines().skip(1) {
        assert!(rounds.contains(row));
    }
    let avoid = upl_code::stdlib::library()
        .iter()
        .filter(|c| c.system == "merfish_moffitt2016")
        .filter_map(|c| c.sequence.as_deref())
        .collect::<Vec<_>>()
        .join("\n");
    std::fs::write(dir.join("avoid.txt"), avoid).unwrap();
    let cli = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
            .args(args)
            .current_dir(&dir)
            .output()
            .unwrap()
    };
    let out = cli(&[
        "generate-readouts",
        "--count",
        "6",
        "--length",
        "20",
        "--k",
        "8",
        "--seed",
        "1",
        "--avoid",
        "avoid.txt",
        "--format",
        "tsv",
    ]);
    assert_eq!(out.stdout, tsv);
    let mut lock: Value = serde_json::from_slice(&read("generated.lock.json")).unwrap();
    let summary: Value = serde_json::from_slice(&read("summary.json")).unwrap();
    assert_eq!(
        lock["source"]["generated_tables"],
        summary["generated_tables"]
    );
    assert_eq!(
        summary["generated_tables"][0]["sha256"],
        upl_exec::sha256_hex(&tsv)
    );
    let args = [
        "run",
        "protocol.upl",
        "-o",
        "locked",
        "--no-report",
        "--locked",
        "--lock",
        "out/generated.lock.json",
    ];
    let out = cli(&args);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(tsv, std::fs::read(dir.join("locked/extra.tsv")).unwrap());
    lock["source"]["generated_tables"][0]["sha256"] = Value::from("wrong");
    std::fs::write(dir.join("out/generated.lock.json"), lock.to_string()).unwrap();
    let out = cli(&args);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("generated_tables"));
    std::fs::remove_dir_all(dir).unwrap();
}
