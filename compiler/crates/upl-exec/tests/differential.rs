//! Differential test against U-Probe (Python).
//!
//! `tests/corpus/*.yaml` are U-Probe protocols with literal targets; `tests/golden/NAME/` holds
//! what the real `uprobe run` wrote for each (`compiler/tools/gen_run_golden.py`). Every
//! protocol is migrated with `upl-migrate`, run by this crate with and without the
//! optimisation passes, and compared with the golden table: the same rows in the same order,
//! equal sequences and integers, floats within [`TOLERANCE`]. Nothing is skipped silently:
//! the test prints one line per protocol (exact / documented difference / excluded) and fails
//! on any mismatch that [`EXPECTED`] does not explain, and on any entry of [`EXPECTED`] that
//! no longer applies.

#[path = "common/strict.rs"]
mod strict;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Largest absolute difference allowed between a float of U-Probe and ours.
const TOLERANCE: f64 = 1e-6;

/// Columns of the U-Probe table that UPL deliberately does not produce (bookkeeping of the
/// extraction and of the multi-site report).
const NOT_PRODUCED: &[&str] = &[
    "probe_id",
    "sub_region",
    "transcript_names",
    "n_trans",
    "exon_name",
    "layout_id",
    "n_sites",
    "oligo_sites",
];

#[derive(Clone, Copy, PartialEq, Debug)]
enum Class {
    /// The protocol cannot be written in UPL: `migrate` or `check` refuses it (also when
    /// U-Probe itself stops the run on it: an error on both sides).
    Excluded,
    /// UPL deliberately differs from U-Probe here; the difference named is asserted.
    Documented,
}

/// Every protocol that is not reproduced exactly: (name, class, code, what differs).
/// `code` is a migration or checker code, or `PB-n`, the entry of
/// `compiler/spec/python-behaviours.md`.
const EXPECTED: &[(&str, Class, &str, &str)] = &[
    // `positions: [5, -5]` (a start from the 5' end, an end from the 3' end) is accepted
    // unchecked by U-Probe; a UPL range needs both ends on one side (PB-12).
    (
        "m_base_fraction_mixed_positions",
        Class::Excluded,
        "M0099/E0208",
        "E0208",
    ),
    // `difference` of a Tm and a GC fraction: `spread` takes measurements of one type (PB-13).
    (
        "m_difference_mixed_types",
        Class::Excluded,
        "M0099/E0514",
        "E0514",
    ),
    // Lower-case targets: U-Probe keeps the case in its output (its attributes ignore it);
    // UPL sequences are upper-case (M0026, PB-6). Every number is equal.
    (
        "edge_lowercase",
        Class::Documented,
        "M0026",
        "column `target_region`, row 1: U-Probe `ctgcgaatgtttgagacttcagtcaggaac`, UPL `CTGCGAATGTTTGAGACTTCAGTCAGGAAC`",
    ),
    (
        "edge_mixed_case",
        Class::Documented,
        "M0026",
        "column `target_region`, row 2: U-Probe `GGCCTAAGCCCCCTGGGACGgttttcactt`, UPL `GGCCTAAGCCCCCTGGGACGGTTTTCACTT`",
    ),
    (
        "sp_case_insensitive",
        Class::Documented,
        "M0026",
        "column `target_region`, row 1: U-Probe `aggtccagcagggactacgccaaatgcctt`, UPL `AGGTCCAGCAGGGACTACGCCAAATGCCTT`",
    ),
    // A filter on a column that does not exist: U-Probe stops the run (exit 1, at
    // post_process); in UPL the name is unknown, and `migrate` refuses the protocol (M0002).
    (
        "f_unknown_column",
        Class::Excluded,
        "M0002",
        "no column `no_such_column`",
    ),
    // The same two protocols without a `genome:` key (`ng_*`: run without a registry).
    (
        "ng_layout_two_probes",
        Class::Excluded,
        "M0099/E0514",
        "E0514",
    ),
    (
        "ng_unknown_column",
        Class::Excluded,
        "M0002",
        "no column `no_such_column`",
    ),
    // A filter and a sort key on an attribute of a part that reads `probe_index`: U-Probe
    // evaluates them under extraction-order numbering and says so
    // (`provisional_probe_index_values`); UPL cannot read an index-dependent measurement
    // before selection, and `migrate` leaves both out (M0014, PB-5).
    // The same for a sort key alone: U-Probe sorts by provisional values and reports it; the
    // key is left out of the UPL order (M0014).
    (
        "pi_sort_on_indexed_part",
        Class::Documented,
        "M0014",
        "summary warnings: U-Probe [\"provisional_probe_index_values\"], UPL []",
    ),
    (
        "pi_attribute_on_indexed_part",
        Class::Documented,
        "M0014",
        "column `target`, row 2: U-Probe `geneA`, UPL `geneB`",
    ),
];

fn expected(name: &str) -> Option<(Class, &'static str, &'static str)> {
    EXPECTED
        .iter()
        .find(|e| e.0 == name)
        .map(|e| (e.1, e.2, e.3))
}

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

struct Tsv {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

fn parse_tsv(text: &str) -> Tsv {
    let mut lines = text.lines();
    let header = lines
        .next()
        .unwrap_or("")
        .split('\t')
        .map(String::from)
        .collect();
    let rows = lines
        .map(|l| l.split('\t').map(String::from).collect())
        .collect();
    Tsv { header, rows }
}

impl Tsv {
    fn column(&self, name: &str) -> Option<Vec<&str>> {
        let i = self.header.iter().position(|h| h == name)?;
        Some(
            self.rows
                .iter()
                .map(|r| r.get(i).map_or("", String::as_str))
                .collect(),
        )
    }
}

/// The renames `migrate` reports (`M0031`, `M0033`): "`old` -> `new`".
fn renames(diagnostics: &[upl_migrate::MDiag]) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for d in diagnostics {
        let parts: Vec<&str> = d.message.split('`').collect();
        let mut i = 1;
        while i + 2 < parts.len() {
            if parts[i + 1].trim() == "->" {
                out.insert(parts[i].to_string(), parts[i + 2].to_string());
                i += 4;
            } else {
                i += 2;
            }
        }
    }
    out
}

struct Run {
    tsv: Option<String>,
    summary: serde_json::Value,
    exit: u8,
}

fn run_upl(src: &str, optimise: bool) -> Result<Run, String> {
    let analysis = upl_check::analyze(src);
    let Some(protocol) = &analysis.protocol else {
        let first = analysis
            .diagnostics
            .iter()
            .find(|d| d.is_error())
            .map_or(String::new(), |d| format!("{}: {}", d.code, d.message));
        return Err(format!("check: {first}"));
    };
    let passes: Option<&[&str]> = if optimise { None } else { Some(&[]) };
    let plan = upl_plan::compile(protocol, passes).map_err(|e| format!("plan: {e}"))?;
    let outcome = upl_exec::run(&plan, &upl_exec::Options::default()).map_err(|d| {
        d.iter()
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(Run {
        exit: outcome.status.exit_code(),
        tsv: outcome.tsv,
        summary: outcome.summary,
    })
}

/// The optimised plan must give the table of the plan as lowered, without the columns of
/// measurements nothing reads (pass `dead`): same rows, same text in every shared column.
fn plans_differ(optimised: &Run, literal: &Run) -> Option<String> {
    let (o, l) = match (&optimised.tsv, &literal.tsv) {
        (None, None) => return None,
        (Some(o), Some(l)) => (parse_tsv(o), parse_tsv(l)),
        _ => return Some("only one of the optimised and unoptimised plans wrote a table".into()),
    };
    if optimised.exit != literal.exit {
        return Some("optimised and unoptimised plans exit differently".into());
    }
    for name in &o.header {
        if o.column(name) != l.column(name) {
            return Some(format!(
                "optimised and unoptimised plans differ in column `{name}`"
            ));
        }
    }
    None
}

/// What the comparison of one protocol found.
#[derive(Default)]
struct Report {
    /// Differences from U-Probe; empty: exact.
    differences: Vec<String>,
    max_error: f64,
    rows: usize,
    compared: usize,
    /// Columns of U-Probe with no counterpart, with the reason each is legitimate.
    not_compared: Vec<String>,
}

fn compare_cells(name: &str, golden: &[&str], ours: &[&str], shift: i64, r: &mut Report) {
    for (row, (g, o)) in golden.iter().zip(ours).enumerate() {
        let same = if let (Ok(a), Ok(b)) = (g.parse::<i64>(), o.parse::<i64>()) {
            a + shift == b
        } else if g.is_empty() || o.is_empty() {
            g.is_empty() && o.is_empty()
        } else if let (Ok(a), Ok(b)) = (g.parse::<f64>(), o.parse::<f64>()) {
            let e = (a + shift as f64 - b).abs();
            if e <= TOLERANCE {
                r.max_error = r.max_error.max(e);
            }
            e <= TOLERANCE
        } else {
            g == o
        };
        if !same {
            r.differences.push(format!(
                "column `{name}`, row {}: U-Probe `{g}`, UPL `{o}`",
                row + 1
            ));
            return;
        }
    }
}

/// A U-Probe column name as the UPL protocol names it.
fn upl_name(name: &str, renamed: &BTreeMap<String, String>) -> String {
    renamed
        .get(name)
        .cloned()
        .unwrap_or_else(|| name.replace(['.', ':'], "_"))
}

/// The `optimizer.homogeneity` report of U-Probe with the attribute names of the UPL
/// protocol: the items of `properties`, the keys of `weights` and of the statistics.
fn rename_attributes(
    v: &serde_json::Value,
    renamed: &BTreeMap<String, String>,
) -> serde_json::Value {
    use serde_json::Value;
    let mut v = v.clone();
    for target in v.as_object_mut().into_iter().flat_map(|o| o.values_mut()) {
        if let Some(Value::Array(items)) = target.get_mut("properties") {
            for item in items {
                if let Some(name) = item.as_str() {
                    *item = Value::String(upl_name(name, renamed));
                }
            }
        }
        for key in [
            "weights",
            "input_attribute_statistics",
            "attribute_statistics",
        ] {
            if let Some(Value::Object(map)) = target.get_mut(key) {
                *map = std::mem::take(map)
                    .into_iter()
                    .map(|(k, x)| (upl_name(&k, renamed), x))
                    .collect();
            }
        }
    }
    v
}

/// JSON equality with numbers within 1e-9 (relative).
fn close(a: &serde_json::Value, b: &serde_json::Value) -> bool {
    use serde_json::Value::*;
    match (a, b) {
        (Number(x), Number(y)) => {
            let (x, y) = (x.as_f64().unwrap(), y.as_f64().unwrap());
            (x - y).abs() <= 1e-9 * x.abs().max(y.abs()).max(1.0)
        }
        (Array(x), Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| close(p, q)),
        (Object(x), Object(y)) => {
            x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| close(v, w)))
        }
        _ => a == b,
    }
}

fn compare(golden_dir: &Path, upl: &str, renamed: &BTreeMap<String, String>, run: &Run) -> Report {
    let mut r = Report::default();
    let meta: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(golden_dir.join("meta.json")).unwrap())
            .unwrap();
    let golden_exit = meta["exit_code"].as_u64().unwrap() as u8;
    if golden_exit != run.exit {
        r.differences.push(format!(
            "exit code: U-Probe {golden_exit}, UPL {}",
            run.exit
        ));
    }
    let golden_summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(golden_dir.join("summary.json")).unwrap())
            .unwrap();
    for key in ["candidate_windows", "final_probes", "targets_with_probes"] {
        let (g, o) = (&golden_summary["counts"][key], &run.summary["counts"][key]);
        if g != o && !(g.is_null() && o.as_u64() == Some(0)) {
            r.differences
                .push(format!("summary counts.{key}: U-Probe {g}, UPL {o}"));
        }
    }
    let codes = |s: &serde_json::Value| -> Vec<String> {
        let mut out: Vec<String> = s["warnings"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|w| w["code"].as_str().map(String::from))
                    .collect()
            })
            .unwrap_or_default();
        out.sort();
        out
    };
    if codes(&golden_summary) != codes(&run.summary) {
        r.differences.push(format!(
            "summary warnings: U-Probe {:?}, UPL {:?}",
            codes(&golden_summary),
            codes(&run.summary)
        ));
    }
    if let Some(targets) = golden_summary["targets"].as_object() {
        for (target, entry) in targets {
            let ours = &run.summary["targets"][target];
            for key in ["candidate_windows", "final", "requested_probes"] {
                if entry[key] != ours[key] {
                    r.differences.push(format!(
                        "summary targets.{target}.{key}: U-Probe {}, UPL {}",
                        entry[key], ours[key]
                    ));
                }
            }
        }
    }
    if golden_summary["status"] != run.summary["status"] {
        r.differences.push(format!(
            "summary status: U-Probe {}, UPL {}",
            golden_summary["status"], run.summary["status"]
        ));
    }
    let golden_tsv = std::fs::read_to_string(golden_dir.join("probes.tsv")).ok();
    let (golden, ours) = match (&golden_tsv, &run.tsv) {
        (None, None) => return r,
        (Some(g), Some(o)) => (parse_tsv(g), parse_tsv(o)),
        (g, o) => {
            r.differences.push(format!(
                "probes table: U-Probe {}, UPL {}",
                if g.is_some() { "written" } else { "none" },
                if o.is_some() { "written" } else { "none" }
            ));
            return r;
        }
    };
    r.rows = golden.rows.len();
    if golden.rows.len() != ours.rows.len() {
        r.differences.push(format!(
            "rows: U-Probe {}, UPL {}",
            golden.rows.len(),
            ours.rows.len()
        ));
        return r;
    }
    // The stages of the summary: same names, same counts.
    let stages = |s: &serde_json::Value| -> Vec<String> {
        s["stages"]
            .as_array()
            .map(|a| {
                a.iter()
                    .map(|x| {
                        format!(
                            "{} {}->{}",
                            x["stage"].as_str().unwrap_or("?"),
                            x["before"],
                            x["after"]
                        )
                    })
                    .collect()
            })
            .unwrap_or_default()
    };
    let (gs, os) = (stages(&golden_summary), stages(&run.summary));
    if gs != os {
        r.differences
            .push(format!("summary stages: U-Probe {gs:?}, UPL {os:?}"));
    }
    // `optimizer.homogeneity`, its attributes under their UPL names.
    let g = rename_attributes(&golden_summary["optimizer"]["homogeneity"], renamed);
    let o = &run.summary["optimizer"]["homogeneity"];
    if !close(&g, o) {
        r.differences.push(format!(
            "summary optimizer.homogeneity: U-Probe {g}, UPL {o}"
        ));
    }
    for name in &golden.header {
        let g = golden.column(name).unwrap();
        let (target, shift): (String, i64) = match name.as_str() {
            "target_region" => ("site".into(), 0),
            "probe_index" => ("index".into(), 1),
            n if NOT_PRODUCED.contains(&n) => {
                r.not_compared.push(format!("{name} (bookkeeping)"));
                continue;
            }
            n if n.starts_with("target_parts.") => {
                let rest = &n["target_parts.".len()..];
                if rest.contains('.') {
                    r.not_compared.push(format!("{name} (bookkeeping)"));
                    continue;
                }
                (format!("site.{rest}"), 0)
            }
            n => (
                renamed
                    .get(n)
                    .cloned()
                    .unwrap_or_else(|| n.replace(['.', ':'], "_")),
                0,
            ),
        };
        match ours.column(&target) {
            Some(o) => {
                r.compared += 1;
                compare_cells(name, &g, &o, shift, &mut r);
            }
            None => {
                let is_sequence = g
                    .iter()
                    .all(|v| !v.is_empty() && v.bytes().all(|b| b.is_ascii_alphabetic()));
                if name == "tm_diff" {
                    r.not_compared
                        .push("tm_diff (automatic column; UPL: declare `spread`)".into());
                } else if upl.contains(&format!("measure {target} =")) {
                    r.not_compared.push(format!(
                        "{name} (measurement nothing reads: not computed, plan.md 8.1)"
                    ));
                } else if is_sequence {
                    r.not_compared
                        .push(format!("{name} (part written inline, not named in UPL)"));
                } else {
                    r.differences
                        .push(format!("column `{name}` has no counterpart `{target}`"));
                }
            }
        }
    }
    r
}

#[test]
fn every_protocol_matches_u_probe_or_is_explained() {
    let dir = root();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("corpus"))
        .unwrap()
        .filter_map(|e| {
            let p = e.unwrap().path();
            (p.extension()? == "yaml")
                .then(|| p.file_stem().unwrap().to_string_lossy().into_owned())
        })
        .collect();
    names.sort();
    assert!(
        names.len() >= 40,
        "the corpus has {} protocols",
        names.len()
    );
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let mut table = String::new();
    let mut failures: Vec<String> = Vec::new();
    let (mut exact, mut documented, mut excluded) = (0, 0, 0);
    let mut worst = 0f64;
    let mut cells = 0usize;
    for name in &names {
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let yaml =
            std::fs::read_to_string(dir.join("corpus").join(format!("{name}.yaml"))).unwrap();
        let golden = dir.join("golden").join(name);
        // Through the front end, as `uprobe-upl run NAME.yaml --profile upl` reads it.
        let _ = &yaml;
        let (front_upl, front_diagnostics) =
            strict::front_upl(&dir.join("corpus").join(format!("{name}.yaml")));
        let want = expected(name);
        let outcome: Result<Report, String> = match &front_upl {
            None => Err(front_diagnostics
                .iter()
                .find(|d| d.severity == upl_migrate::Severity::Error)
                .map_or("migrate failed".into(), |d| {
                    format!("{}: {}", d.code, d.message)
                })),
            Some(upl) => run_upl(upl, true).and_then(|optimised| {
                let literal = run_upl(upl, false)?;
                let renamed = renames(&front_diagnostics);
                // Both plans against U-Probe: the plan as lowered also computes the
                // measurements nothing reads, which the optimised plan leaves out.
                let mut report = compare(&golden, upl, &renamed, &literal);
                let optimised_report = compare(&golden, upl, &renamed, &optimised);
                report.differences.extend(
                    optimised_report
                        .differences
                        .into_iter()
                        .map(|d| format!("optimised plan: {d}")),
                );
                report.max_error = report.max_error.max(optimised_report.max_error);
                if let Some(d) = plans_differ(&optimised, &literal) {
                    report.differences.push(d);
                }
                Ok(report)
            }),
        };
        let line = match (&outcome, want) {
            (Ok(r), None) if r.differences.is_empty() => {
                exact += 1;
                worst = worst.max(r.max_error);
                cells += r.rows * r.compared;
                format!("exact ({} rows, {} columns)", r.rows, r.compared)
            }
            (Ok(r), Some((Class::Documented, code, what))) if !r.differences.is_empty() => {
                if r.differences.iter().any(|d| d.contains(what)) {
                    documented += 1;
                    format!("documented difference ({code}): {}", r.differences[0])
                } else {
                    failures.push(format!(
                        "{name}: expected `{what}`, found {:?}",
                        r.differences
                    ));
                    "MISMATCH".into()
                }
            }
            (Err(e), Some((Class::Excluded, code, what))) => {
                if e.contains(what) {
                    excluded += 1;
                    format!("excluded ({code}): {e}")
                } else {
                    failures.push(format!("{name}: expected exclusion `{what}`, found `{e}`"));
                    "MISMATCH".into()
                }
            }
            (Ok(r), None) => {
                failures.push(format!("{name}: {:?}", r.differences));
                format!("MISMATCH: {}", r.differences[0])
            }
            (Ok(_), Some(_)) => {
                failures.push(format!("{name}: listed in EXPECTED but reproduced exactly"));
                "MISMATCH: listed as different, but exact".into()
            }
            (Err(e), _) => {
                failures.push(format!("{name}: {e}"));
                format!("MISMATCH: {e}")
            }
        };
        let extra = match &outcome {
            Ok(r) if !r.not_compared.is_empty() => {
                format!(
                    " | U-Probe columns without counterpart: {}",
                    r.not_compared.join("; ")
                )
            }
            _ => String::new(),
        };
        writeln!(table, "{name:<36} {line}{extra}").unwrap();
    }
    println!("{table}");
    println!(
        "{} protocols: {exact} exact, {documented} documented difference, {excluded} excluded; \
         {cells} cells compared; largest float difference {worst:e} (bound {TOLERANCE:e})",
        exact + documented + excluded + failures.len()
    );
    assert!(
        failures.is_empty(),
        "{} unexplained mismatch(es):\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// Protocols whose `uprobe` table is not the table of U-Probe: (name, a text the difference
/// or the error contains). None: `compiler/spec/yaml.md` 5 says how each former difference
/// is reproduced.
const STRICT_EXPECTED: &[(&str, &str)] = &[];

/// YAML mode: every protocol through the front end with the `uprobe` profile; the table
/// equals the golden TSV of U-Probe byte for byte, or but for last digits of floats.
#[test]
fn yaml_mode_uprobe_profile_writes_the_table_of_u_probe() {
    let dir = root();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("corpus"))
        .unwrap()
        .filter_map(|e| {
            let p = e.unwrap().path();
            (p.extension()? == "yaml")
                .then(|| p.file_stem().unwrap().to_string_lossy().into_owned())
        })
        .collect();
    names.sort();
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let mut tally = strict::Tally::default();
    for name in &names {
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let golden = std::fs::read_to_string(dir.join("golden").join(name).join("probes.tsv")).ok();
        let env = strict::Env {
            genomes: None,
            base: None,
            cache: upl_ref::CacheMode::Off,
            continue_invalid: false,
            threads: 1,
        };
        let ours = strict::uprobe_run(&dir.join("corpus").join(format!("{name}.yaml")), &env);
        // A protocol U-Probe stops on (exit 1, no table) must be an error here as well.
        let meta: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(dir.join("golden").join(name).join("meta.json")).unwrap(),
        )
        .unwrap();
        let ours = match ours {
            Err(_) if golden.is_none() && meta["exit_code"] == 1 => Ok(None),
            other => other,
        };
        let expected = STRICT_EXPECTED.iter().find(|e| e.0 == name).map(|e| e.1);
        tally.record(name, golden.as_deref(), ours, expected);
    }
    tally.finish("literal targets (tests/corpus)");
}

/// `uprobe run --raw`: the candidates before post-processing. The golden files are the raw
/// TSV U-Probe itself writes (`tools/gen_raw_golden.py`); the comparison is byte for byte.
#[test]
fn yaml_mode_raw_table_is_the_raw_table_of_u_probe() {
    let dir = root();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("raw_golden"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|x| x == "tsv"))
        .map(|p| p.file_stem().unwrap().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert!(names.len() >= 8, "{names:?}");
    let mut tally = strict::Tally::default();
    for name in &names {
        let golden =
            std::fs::read_to_string(dir.join("raw_golden").join(format!("{name}.tsv"))).unwrap();
        let env = strict::Env {
            genomes: None,
            base: None,
            cache: upl_ref::CacheMode::Off,
            continue_invalid: false,
            threads: 1,
        };
        let ours = strict::uprobe_raw(&dir.join("corpus").join(format!("{name}.yaml")), &env);
        tally.record(name, Some(&golden), ours, None);
    }
    assert_eq!(tally.identical, names.len(), "{}", tally.lines);
}
