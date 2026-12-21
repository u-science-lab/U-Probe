//! Modifications on the command line (`compiler/spec/upl.md` 7.1 and section 11): every
//! kind and every position rule on literal targets through `check`, `plan` and `run`; the
//! column `OLIGO.modifications` and the key `modifications` of `summary.json`; the name
//! of a dye from a table; the warning for a thermodynamic measurement; what stays as it was.

use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-modifications-{}-{test}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn write(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.display().to_string()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The rows of a table as maps from column name to cell, and the header.
fn table(path: &Path) -> (Vec<String>, Vec<std::collections::BTreeMap<String, String>>) {
    let content = std::fs::read_to_string(path).unwrap();
    let mut lines = content.lines();
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_string)
        .collect();
    let rows = lines
        .map(|l| {
            header
                .iter()
                .cloned()
                .zip(l.split('\t').map(str::to_string))
                .collect()
        })
        .collect();
    (header, rows)
}

/// Checks, runs and returns the table and the summary of a protocol called `p`.
fn design(
    test: &str,
    src: &str,
) -> (
    Vec<String>,
    Vec<std::collections::BTreeMap<String, String>>,
    Value,
) {
    let dir = scratch(test);
    let file = write(&dir, "p.upl", src);
    let out = run(&["check", &file]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert_eq!(run(&["fmt", "--check", &file]).status.code(), Some(0));
    let out_dir = dir.join("out");
    let out = run(&["run", &file, "-o", &out_dir.display().to_string()]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let (header, rows) = table(&out_dir.join("p_probes.tsv"));
    let summary =
        serde_json::from_str(&std::fs::read_to_string(out_dir.join("summary.json")).unwrap())
            .unwrap();
    (header, rows, summary)
}

/// `(type, name, at_base, after_base)` of an internal record.
type Site = (String, Option<String>, Option<u64>, Option<u64>);

/// The internal records of a cell, in order.
fn internal(cell: &str) -> Vec<Site> {
    let records: Vec<Value> = serde_json::from_str(cell).unwrap();
    records
        .iter()
        .filter(|r| r["position"] == "internal")
        .map(|r| {
            (
                r["type"].as_str().unwrap().to_string(),
                r["name"].as_str().map(str::to_string),
                r["at_base"].as_u64(),
                r["after_base"].as_u64(),
            )
        })
        .collect()
}

/// The base numbers of the records of one kind.
fn bases(cell: &str, kind: &str) -> Vec<u64> {
    internal(cell)
        .into_iter()
        .filter(|r| r.0 == kind)
        .map(|r| r.2.or(r.3).unwrap())
        .collect()
}

const TARGET: &str = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC";

/// Every kind and every position rule in one protocol: a 20-nt binding part, `TTAT`
/// (bases 21-24) and `ACGT` (bases 25-28).
const ALL: &str = r#"protocol p

targets {
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC" with colour red
}

table colour(dye: text, text: seq) {
  red = ["ATTO 647N", "ACGT"]
}

site = windows(literal(), length: 20 nt)

part text = "TTAT"
part arm = colour.text

oligo probe = rc(site) + text + arm
oligo short = "ACGTACGT"

modify probe(
  five_prime: anchor("acrydite"),
  three_prime: blocker("inverted dT"),
  internal: [
    fluorophore(colour.dye, at: each("T"), of: text),
    nucleotide("LNA", at: every(2, start: 2), of: arm),
    label("biotin", at: [1, 3]),
    quencher("BHQ-1", at: 5),
    spacer("C3", after: boundary(text, arm)),
    phosphorothioate(after: every(7)),
    disulfide(after: 2)
  ]
)
modify short(five_prime: phosphate, three_prime: fluorophore("Quasar 670"))

emit probe, short
"#;

#[test]
fn every_kind_and_every_rule_reach_the_table() {
    assert!(ALL.contains(TARGET));
    let (header, rows, summary) = design("all", ALL);
    // One column per modified oligo, directly after the oligo; the sequences are plain.
    assert_eq!(
        header,
        [
            "target",
            "site",
            "start",
            "end",
            "index",
            "probe",
            "probe.modifications",
            "short",
            "short.modifications",
            "text",
            "arm"
        ]
    );
    assert_eq!(rows.len(), TARGET.len() - 19);
    for row in &rows {
        assert_eq!(row["probe"].len(), 28);
        assert!(row["probe"].ends_with("TTATACGT"), "{}", row["probe"]);
        assert!(row["probe"].chars().all(|c| "ACGT".contains(c)));
        // The same sites in every row: all of them lie at fixed places of this oligo.
        assert_eq!(
            row["probe.modifications"], rows[0]["probe.modifications"],
            "row {}",
            row["index"]
        );
    }
    // The exact text of a cell: keys in this order, `, ` and `: ` as U-Probe writes them.
    assert_eq!(
        rows[0]["short.modifications"],
        r#"[{"probe": "short", "type": "phosphate", "position": "5prime"}, {"probe": "short", "type": "fluorophore", "position": "3prime", "name": "Quasar 670"}]"#
    );
    let cell = &rows[0]["probe.modifications"];
    let records: Vec<Value> = serde_json::from_str(cell).unwrap();
    assert_eq!(
        records.first().unwrap(),
        &json!({"probe": "probe", "type": "anchor", "position": "5prime", "name": "acrydite"})
    );
    assert_eq!(
        records.last().unwrap(),
        &json!({"probe": "probe", "type": "blocker", "position": "3prime", "name": "inverted dT"})
    );
    // Internal sites in 5'->3' order, a base before the bond after it.
    let some = |s: &str| Some(s.to_string());
    assert_eq!(
        internal(cell),
        [
            ("label".to_string(), some("biotin"), Some(1), None),
            ("phosphorothioate".to_string(), None, None, Some(1)),
            ("disulfide".to_string(), None, None, Some(2)),
            ("label".to_string(), some("biotin"), Some(3), None),
            ("quencher".to_string(), some("BHQ-1"), Some(5), None),
            ("phosphorothioate".to_string(), None, None, Some(8)),
            ("phosphorothioate".to_string(), None, None, Some(15)),
            // each("T") of `TTAT` at 21-24
            ("fluorophore".to_string(), some("ATTO 647N"), Some(21), None),
            ("fluorophore".to_string(), some("ATTO 647N"), Some(22), None),
            ("phosphorothioate".to_string(), None, None, Some(22)),
            ("fluorophore".to_string(), some("ATTO 647N"), Some(24), None),
            // boundary(text, arm)
            ("spacer".to_string(), some("C3"), None, Some(24)),
            // every(2, start: 2) of `arm` at 25-28
            ("nucleotide".to_string(), some("LNA"), Some(26), None),
            ("nucleotide".to_string(), some("LNA"), Some(28), None),
        ]
    );
    // summary.json: the entries as declared, with the number of rows that carry them.
    let n = rows.len();
    assert_eq!(
        summary["modifications"]["short"],
        json!([
            {"position": "5prime", "type": "phosphate", "units": n},
            {"position": "3prime", "type": "fluorophore", "name": "Quasar 670", "units": n},
        ])
    );
    let probe = summary["modifications"]["probe"].as_array().unwrap();
    assert_eq!(probe.len(), 9);
    assert_eq!(
        probe[1],
        json!({"position": "internal", "type": "fluorophore", "name_from": "colour.dye",
               "rule": "at: each(\"T\")", "of": "text", "units": n})
    );
    assert_eq!(
        probe[5],
        json!({"position": "internal", "type": "spacer", "name": "C3",
               "rule": "after: boundary(text, arm)", "units": n})
    );
    assert_eq!(probe[6]["rule"], "after: every(7, start: 1)");
}

#[test]
fn the_plan_carries_the_layout_only_when_a_part_is_named() {
    let dir = scratch("plan");
    let file = write(&dir, "p.upl", ALL);
    let out = run(&["plan", "--json", &file]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let plan: Value = serde_json::from_slice(&out.stdout).unwrap();
    let emit = plan["nodes"]
        .as_array()
        .unwrap()
        .iter()
        .find(|n| n["op"] == "emit")
        .unwrap();
    let oligos = emit["oligos"].as_array().unwrap();
    // `probe`: three operands; the regions of `text` and `arm` for the items that name them.
    let layout = &oligos[0]["layout"];
    assert_eq!(layout["operands"].as_array().unwrap().len(), 3);
    assert_eq!(layout["operands"][1], json!({"lit": "TTAT"}));
    assert_eq!(
        layout["regions"],
        json!([[[1, 1]], [[2, 2]], [], [], [[1, 1]], [], []])
    );
    // `short` names no part: its entry is what an end modification always was.
    assert!(oligos[1].get("layout").is_none(), "{}", oligos[1]);
    // A `text` column is a parameter of the plan with a value per target.
    let params = plan["params"].as_array().unwrap();
    let dye = params.iter().find(|p| p["name"] == "colour.dye").unwrap();
    assert_eq!(dye["type"], "text");
    assert!(plan["targets"][0]["values"]
        .as_array()
        .unwrap()
        .contains(&json!({"text": "ATTO 647N"})));
    // The text of the plan names the modification.
    let shown = text(&run(&["plan", &file]).stdout);
    assert!(shown.contains("\"ATTO 647N\""), "{shown}");
    // `explain` lists the `modify`.
    let explained = text(&run(&["explain", &file]).stdout);
    assert!(explained.contains("modify"), "{explained}");
}

/// Two targets with a dye and an arm each: the arm of `b` is two bases longer.
const PER_TARGET: &str = r#"protocol p

targets {
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGC" with colour red
  sequence b = "GATCGATCGACTAGCTAGCATCGACGATCGA" with colour green
}

table colour(dye: text, arm: seq) {
  red = ["ATTO 647N", "ACGT"]
  green = ["Cy3", "ACGTTC"]
}

site = windows(literal(), length: 20 nt, step: 5 nt)

part arm = colour.arm
part link = "AA"
part binding = rc(site)

oligo probe = arm + link + binding

modify probe(
  three_prime: fluorophore(colour.dye),
  internal: [
    spacer("C3", after: boundary(arm, link)),
    label("biotin", at: each("T"), of: arm),
    nucleotide("LNA", at: every(6), of: binding)
  ]
)

emit probe
"#;

#[test]
fn a_name_and_a_position_follow_the_target() {
    let (header, rows, summary) = design("per-target", PER_TARGET);
    assert!(header.contains(&"probe.modifications".to_string()));
    let of = |target: &str| -> Vec<&std::collections::BTreeMap<String, String>> {
        rows.iter().filter(|r| r["target"] == target).collect()
    };
    assert!(!of("a").is_empty() && !of("b").is_empty());
    for (target, dye, arm) in [("a", "ATTO 647N", "ACGT"), ("b", "Cy3", "ACGTTC")] {
        for row in of(target) {
            let cell = &row["probe.modifications"];
            let records: Vec<Value> = serde_json::from_str(cell).unwrap();
            assert_eq!(
                records.last().unwrap(),
                &json!({"probe": "probe", "type": "fluorophore", "position": "3prime", "name": dye})
            );
            // The boundary is where this target's arm ends.
            assert_eq!(bases(cell, "spacer"), [arm.len() as u64]);
            // Every T of the arm.
            let ts: Vec<u64> = arm
                .char_indices()
                .filter(|(_, c)| *c == 'T')
                .map(|(i, _)| i as u64 + 1)
                .collect();
            assert_eq!(bases(cell, "label"), ts);
            // Bases 1, 7, 13, 19 of the 20-nt binding part, behind the arm and the link.
            let start = arm.len() as u64 + 2;
            assert_eq!(
                bases(cell, "nucleotide"),
                [start + 1, start + 7, start + 13, start + 19]
            );
            assert_eq!(row["probe"].len(), arm.len() + 22);
        }
    }
    let entries = summary["modifications"]["probe"].as_array().unwrap();
    // The 5' end, the internal entries as written, the 3' end.
    assert_eq!(entries[3]["name_from"], "colour.dye");
    assert!(entries[3].get("name").is_none());
    assert_eq!(entries[1]["of"], "arm");
    assert_eq!(entries[1]["units"], rows.len());
}

/// A rule whose sites depend on the sequence of the row: every T of the binding part.
#[test]
fn a_row_without_a_base_of_the_rule_has_no_record() {
    let src = r#"protocol p

targets {
  sequence a = "ACGACGACGACGACGACGACGAAAAAAAAAAAAAAAAAAAAAAAA"
}

site = windows(literal(), length: 20 nt, step: 5 nt)

part binding = site

oligo probe = "GG" + binding

modify probe(internal: [fluorophore("Cy5", at: each("T"), of: binding)])

emit probe
"#;
    let (_, rows, summary) = design("each", src);
    assert_eq!(rows.len(), 6);
    for row in &rows {
        let expected: Vec<u64> = row["probe"]
            .char_indices()
            .skip(2)
            .filter(|(_, c)| *c == 'T')
            .map(|(i, _)| i as u64 + 1)
            .collect();
        assert_eq!(bases(&row["probe.modifications"], "fluorophore"), expected);
    }
    // The target has no T at all: every cell is the empty list, and no unit carries the dye.
    assert!(rows.iter().all(|r| r["probe.modifications"] == "[]"));
    assert_eq!(summary["modifications"]["probe"][0]["units"], 0);
}

const WARNED: &str = r#"protocol p

targets {
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC"
}

conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM, formamide: 30 %)

site = windows(literal(), length: 20 nt)

part binding = rc(site)
part tail = "TTATTTATTT"

oligo probe = binding + tail

modify probe(internal: [nucleotide("LNA", at: every(3), of: binding)])

measure whole = tm(probe, at: hyb)
measure bound = tm(binding, at: hyb)
measure tail_tm = tm(tail, at: hyb)
measure probe_gc = gc(probe)

emit probe
"#;

#[test]
fn a_thermodynamic_measurement_of_a_modified_sequence_is_warned() {
    let dir = scratch("warned");
    let file = write(&dir, "p.upl", WARNED);
    let out = run(&["check", &file]);
    // A warning: the protocol checks and runs.
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let shown = text(&out.stderr) + &text(&out.stdout);
    assert_eq!(shown.matches("warning[W0026]").count(), 2, "{shown}");
    assert!(
        shown.contains("`tm` measures `probe` as unmodified DNA")
            && shown.contains("`tm` measures `binding` as unmodified DNA")
            && shown.contains("no correction is applied"),
        "{shown}"
    );
    // Not for the part the modification does not touch, and not for `gc`.
    assert!(!shown.contains("measures `tail`"), "{shown}");
    assert!(!shown.contains("`gc` measures"), "{shown}");

    // The value is that of the plain sequence: the same number with and without `modify`.
    let plain = WARNED.replace(
        "modify probe(internal: [nucleotide(\"LNA\", at: every(3), of: binding)])\n\n",
        "",
    );
    assert_ne!(plain, WARNED);
    let plain_file = write(&dir, "plain.upl", &plain);
    let out = run(&["check", &plain_file]);
    assert!(!(text(&out.stderr) + &text(&out.stdout)).contains("W0026"));
    let a = dir.join("a").display().to_string();
    let b = dir.join("b").display().to_string();
    assert_eq!(run(&["run", &file, "-o", &a]).status.code(), Some(0));
    assert_eq!(run(&["run", &plain_file, "-o", &b]).status.code(), Some(0));
    let (_, modified) = table(&dir.join("a/p_probes.tsv"));
    let (header, unmodified) = table(&dir.join("b/p_probes.tsv"));
    assert!(!header.iter().any(|h| h.ends_with(".modifications")));
    assert_eq!(modified.len(), unmodified.len());
    for (m, u) in modified.iter().zip(&unmodified) {
        for column in ["probe", "whole", "bound", "tail_tm", "probe_gc"] {
            assert_eq!(m[column], u[column], "{column}");
        }
    }

    // A kind that does not change the duplex gives no warning.
    let dyed = WARNED.replace("nucleotide(\"LNA\"", "label(\"biotin\"");
    let out = run(&["check", &write(&dir, "dyed.upl", &dyed)]);
    assert_eq!(out.status.code(), Some(0));
    assert!(!(text(&out.stderr) + &text(&out.stdout)).contains("W0026"));
}

#[test]
fn a_template_may_have_the_name_of_a_position_rule() {
    let src = r#"protocol p

targets {
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGC"
}

site = windows(literal(), length: 20 nt, step: 5 nt)

template every(unit: seq, copies: int) = repeat(unit, copies)

oligo probe = rc(site) + every("TA", copies: 3)

modify probe(internal: [phosphorothioate(after: every(10))])

emit probe
"#;
    let (_, rows, _) = design("template", src);
    for row in &rows {
        assert!(row["probe"].ends_with("TATATA"));
        assert_eq!(
            bases(&row["probe.modifications"], "phosphorothioate"),
            [1, 11, 21]
        );
    }
}

#[test]
fn the_forms_that_existed_keep_their_plan_and_gain_only_the_column() {
    let example = here().join("../../examples/isoform_padlock.upl");
    let src = std::fs::read_to_string(&example).unwrap();
    assert!(src.contains("modify "));
    let out = run(&["plan", "--json", &example.display().to_string()]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let shown = text(&out.stdout);
    assert!(!shown.contains("\"layout\""), "{shown}");
}

#[test]
fn a_yaml_protocol_keeps_the_table_of_u_probe() {
    let dir = scratch("yaml");
    let corpus = here().join("../upl-exec/tests/corpus/edge_mixed_case.yaml");
    let yaml = std::fs::read_to_string(corpus).unwrap();
    let anchor = "    template: '{bind}'\n";
    assert!(yaml.contains(anchor));
    let modified = yaml.replace(
        anchor,
        &format!(
            "{anchor}    modifications:\n      5prime: phosphate\n      internal:\n      - type: phosphorothioate\n        after_base: 3\n"
        ),
    );
    let file = write(&dir, "a.yaml", &modified);
    // The `uprobe` profile: the table of the protocol without the modifications.
    let out_dir = dir.join("out");
    let out = run(&[
        "run",
        "-p",
        &file,
        "-o",
        &out_dir.display().to_string(),
        "--no-report",
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert_eq!(
        std::fs::read_to_string(out_dir.join("edge_mixed_case_probes.tsv")).unwrap(),
        std::fs::read_to_string(here().join("../upl-exec/tests/golden/edge_mixed_case/probes.tsv"))
            .unwrap()
    );
    // The `upl` profile has the column, with the records of the YAML.
    let upl_dir = dir.join("upl");
    let out = run(&[
        "run",
        "-p",
        &file,
        "-o",
        &upl_dir.display().to_string(),
        "--profile",
        "upl",
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let (_, rows) = table(&upl_dir.join("edge_mixed_case_probes.tsv"));
    assert!(!rows.is_empty());
    for row in &rows {
        assert_eq!(
            row["probe.modifications"],
            r#"[{"probe": "probe", "type": "phosphate", "position": "5prime"}, {"probe": "probe", "type": "phosphorothioate", "position": "internal", "after_base": 3}]"#
        );
    }
}

#[test]
fn the_example_runs_and_names_a_dye_per_target() {
    let example = here().join("../../examples/modified_probes.upl");
    let dir = scratch("example");
    let out_dir = dir.join("out");
    let out = run(&[
        "run",
        &example.display().to_string(),
        "-o",
        &out_dir.display().to_string(),
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let name = std::fs::read_dir(&out_dir)
        .unwrap()
        .flatten()
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .find(|n| n.ends_with("_probes.tsv"))
        .unwrap();
    let (header, rows) = table(&out_dir.join(name));
    let at = header.iter().position(|h| h == "probe").unwrap();
    assert_eq!(header[at + 1], "probe.modifications");
    let mut dyes = std::collections::BTreeSet::new();
    for row in &rows {
        for (kind, name, _, _) in internal(&row["probe.modifications"]) {
            if kind == "fluorophore" {
                dyes.insert(name.unwrap());
            }
        }
        // One spacer, at the boundary of the linker and the arm.
        assert_eq!(bases(&row["probe.modifications"], "spacer").len(), 1);
        // Five dyes on the track `TCCAG` x 5: its T's.
        assert_eq!(bases(&row["probe.modifications"], "fluorophore").len(), 5);
    }
    assert_eq!(dyes.len(), 2, "{dyes:?}");
}
