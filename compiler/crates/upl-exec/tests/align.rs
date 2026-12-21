//! Differential test of the alignment-based measurements against U-Probe (Python).
//!
//! `tests/refs/offt/` is a synthetic reference with off-target structure by construction
//! (paralogs at 85-98 % identity, a processed pseudogene, a repeated element in several
//! genes, overlapping genes on opposite strands, a shared exon, tandem repeats, expression
//! tables); `tests/align_corpus/*.yaml` are U-Probe protocols over it, and
//! `tests/align_golden/NAME/` what the real `uprobe run` wrote with Bowtie 1.3.1, Bowtie 2
//! 2.5.5 and Jellyfish 2.3.1 (`compiler/tools/gen_align_golden.py`).
//!
//! The test builds the indexes with this compiler in a temporary directory, migrates every
//! protocol, runs it with and without the optimisation passes, and compares every cell of
//! the table (counts, gene lists, detail strings; floats within [`TOLERANCE`]), exit code,
//! status, stages, warnings and the off-target statistics of `summary.json`. It prints one
//! line per protocol (exact / documented difference / excluded) and fails on anything
//! [`EXPECTED`] and [`excluded`] do not explain.
//!
//! The external programs are looked up in `UPL_TOOLS_DIR`, then on `PATH`. Without them the
//! tests print a message on standard error (not captured by the test harness) and pass.

#[path = "common/strict.rs"]
mod strict;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use upl_align::index::{self, Kind};
use upl_align::tools::Tools;

const TOLERANCE: f64 = 1e-6;
const PROGRAMS: &[&str] = &[
    "bowtie",
    "bowtie-build",
    "bowtie2",
    "bowtie2-build",
    "jellyfish",
    "RNAfold",
    "blastn",
];

/// Columns of the U-Probe table without a UPL column of their own: bookkeeping of the
/// extraction, and the provenance columns that `tests/reference.rs` compares.
const SKIPPED: &[&str] = &[
    "probe_id",
    "layout_id",
    "n_sites",
    "oligo_sites",
    "sub_region",
    "exon_name",
    "utr_name",
    "transcript_names",
    "n_trans",
];

/// Protocols that are not reproduced exactly: (name, entry of `python-behaviours.md`, what
/// the first difference found must contain). A protocol listed here that matches is a
/// failure too. Empty: `mapped_sites` reads carry the names U-Probe gives them
/// (`upl_align::ReadNames::Sha1`), so the alignments and their order are equal.
const EXPECTED: &[(&str, &str, &str)] = &[];

/// Protocols whose tables differ with `--backend native` because they search with local
/// alignment: the in-process search finds alignments Bowtie 2 does not, and lists the sites of
/// `mapped_sites` in its own order (`spec/native-local.md` 4). Their differences are counted
/// and reported; every other protocol must stay exact on the native back end.
const LOCAL_DIFFERS: &[&str] = &[
    "bt2_both",
    "bt2_sense",
    "copies_bt2",
    "expr_bt2",
    "expr_tx_bt2",
    "fold_double_hyb_rca",
    "long_bt2_both",
    "long_bt2_sense",
    "otp_default",
    "otp_dense",
    "otp_one_target",
    "otp_range",
    "otp_two_attrs",
    "pipe_bt2",
    "probe_bt2_antisense",
    "sites_30",
    "sites_50",
    "sites_mrna",
    "sites_probe",
    "two_attrs",
];

/// Why a protocol cannot run here, from the diagnostics of `upl_exec::run`; `None`: the
/// failure is not an accepted exclusion.
fn excluded(error: &str) -> Option<String> {
    // Nothing of the corpus is excluded any more; the table stays for future entries.
    let reasons: [(&str, &str, &str); 0] = [];
    for (code, function, why) in reasons {
        if error.contains(code) && error.contains(function) {
            return Some(format!("{code}: {why}"));
        }
    }
    None
}

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// A line the test harness does not capture.
fn announce(message: &str) {
    let _ = writeln!(std::io::stderr(), "{message}");
}

struct Setup {
    genomes: PathBuf,
    dir: PathBuf,
    /// Build a missing index during the run, as `uprobe run` and the `uprobe` profile do.
    build_missing: bool,
}

/// Protocols run as a user runs a shipped template: against a registry whose index directory
/// starts empty, every index built on demand by the run itself. Prebuilding the indexes of
/// the *translated* plan hid that `locus_only` was dropped (the genome-wide index it then
/// asked for was simply there).
fn as_shipped(name: &str) -> bool {
    name.starts_with("tpl_") || name.starts_with("work_") || name == "kmer_locus_only"
}

/// The registry of [`as_shipped`] protocols: the same reference, an index directory that no
/// test fills in advance.
fn on_demand(setup: &Setup) -> Setup {
    static WRITE: std::sync::Once = std::sync::Once::new();
    let dir = setup.dir.join("ondemand");
    let genomes = dir.join("genomes.yaml");
    WRITE.call_once(|| {
        std::fs::create_dir_all(dir.join("idx")).unwrap();
        let text = std::fs::read_to_string(&setup.genomes).unwrap().replace(
            &setup.dir.join("idx").display().to_string(),
            &dir.join("idx").display().to_string(),
        );
        std::fs::write(&genomes, text).unwrap();
    });
    Setup {
        genomes,
        dir,
        build_missing: true,
    }
}

fn corpus() -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(root().join("align_corpus"))
        .unwrap()
        .filter_map(|e| {
            let p = e.unwrap().path();
            (p.extension()? == "yaml")
                .then(|| p.file_stem().unwrap().to_string_lossy().into_owned())
        })
        .collect();
    names.sort();
    names
}

/// The protocol through the front end, as `uprobe-upl run NAME.yaml --profile upl` reads it.
fn migrate(name: &str) -> upl_migrate::Migration {
    let (output, diagnostics) =
        strict::front_upl(&root().join("align_corpus").join(format!("{name}.yaml")));
    upl_migrate::Migration {
        exact: output.is_some(),
        output,
        diagnostics,
        origins: Vec::new(),
        columns: upl_migrate::PyColumns::default(),
    }
}

fn plan_of(src: &str, optimise: bool) -> Result<(upl_plan::Plan, Vec<upl_syntax::Span>), String> {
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
    Ok((plan, protocol.targets.iter().map(|t| t.span).collect()))
}

/// The programs, and the indexes of every protocol of the corpus, built once per test
/// binary with this compiler. `None`: a program is missing.
fn setup() -> Option<&'static Setup> {
    static SETUP: OnceLock<Option<Setup>> = OnceLock::new();
    SETUP
        .get_or_init(|| {
            let tools = Tools::from_env();
            let missing: Vec<&str> = PROGRAMS.iter().copied().filter(|p| tools.find(p).is_none()).collect();
            if !missing.is_empty() {
                announce(&format!(
                    "\nSKIPPED: the alignment tests (tests/align.rs) did not run: {} not found in \
                     UPL_TOOLS_DIR or on PATH. Install bowtie, bowtie2 and jellyfish, or set \
                     UPL_TOOLS_DIR to the directory that holds them.\n",
                    missing.join(", ")
                ));
                return None;
            }
            let dir = std::env::temp_dir().join(format!("upl-align-test-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(dir.join("idx")).unwrap();
            let reference = root().join("refs/offt");
            let genomes = dir.join("genomes.yaml");
            std::fs::write(
                &genomes,
                format!(
                    "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n  align_index: [bowtie, bowtie2]\n  jellyfish: true\noptimizer:\n  fasta: {}\n  gtf: {}\n  align_index: []\n",
                    reference.join("offt.fa").display(),
                    reference.join("offt.gtf").display(),
                    dir.join("idx").display(),
                    root().join("refs/optimizer/reference.fa").display(),
                    root().join("refs/optimizer/annotation.gtf").display()
                ),
            )
            .unwrap();
            let mut kinds: BTreeSet<Kind> = BTreeSet::new();
            for name in corpus().into_iter().filter(|n| !as_shipped(n)) {
                if let Some(upl) = migrate(&name).output {
                    if let Ok((plan, _)) = plan_of(&upl, false) {
                        kinds.extend(plan.measures().into_iter().filter_map(upl_exec::align::kind_of));
                    }
                }
            }
            let registry = upl_ref::Registry::load(&genomes).unwrap();
            let entry = index::Reference::from_entry(registry.resolve("offt").unwrap()).unwrap();
            let started = std::time::Instant::now();
            // The in-process index too: the suites run a second time on it.
            kinds.insert(Kind::NativeTranscript);
            kinds.insert(Kind::NativeGenome);
            for kind in &kinds {
                index::build(&entry, *kind, &tools, 2).unwrap_or_else(|e| panic!("{}: {e}", kind.word()));
            }
            announce(&format!(
                "alignment tests: {} indexes built in {} ({:.1} s)",
                kinds.len(),
                dir.join("idx").display(),
                started.elapsed().as_secs_f64()
            ));
            Some(Setup {
                genomes,
                dir,
                build_missing: false,
            })
        })
        .as_ref()
}

struct Run {
    /// Codes and messages of the notes of the run.
    notes: Vec<String>,
    tsv: Option<String>,
    summary: serde_json::Value,
    lock: serde_json::Value,
    exit: u8,
}

fn run_upl(setup: &Setup, src: &str, optimise: bool, threads: usize) -> Result<Run, String> {
    let (plan, spans) = plan_of(src, optimise)?;
    let base = root();
    let options = upl_exec::Options {
        genomes: Some(&setup.genomes),
        base_dir: Some(&base),
        gtf_cache: upl_ref::CacheMode::Dir(setup.dir.join("gtf-cache")),
        target_spans: &spans,
        threads,
        build_missing: setup.build_missing,
        work_dir: Some(&setup.dir),
        backend: strict::BACKEND.with(|b| b.get()),
        ..upl_exec::Options::default()
    };
    let outcome = upl_exec::run(&plan, &options).map_err(|d| {
        d.iter()
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(Run {
        notes: outcome
            .notes
            .iter()
            .map(|n| format!("{}: {}", n.code, n.message))
            .collect(),
        exit: outcome.status.exit_code(),
        tsv: outcome.tsv,
        summary: outcome.summary,
        lock: outcome.lock,
    })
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

/// The renames `migrate` reports: "`old` -> `new`".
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

#[derive(Default)]
struct Report {
    differences: Vec<String>,
    /// Cells that differ, in the columns compared row by row.
    differing: usize,
    documented: Vec<(&'static str, String)>,
    rows: usize,
    compared: usize,
    cells: usize,
    alignment_cells: usize,
    not_compared: Vec<String>,
}

const DETAILS: &[&str] = &["off_targets", "unexpressed", "copies", "hit_transcripts"];

/// The UPL column of a U-Probe column.
fn counterpart(name: &str, renamed: &BTreeMap<String, String>) -> (String, i64) {
    let plain = |n: &str| {
        renamed
            .get(n)
            .cloned()
            .unwrap_or_else(|| n.replace(['.', ':'], "_"))
    };
    match name {
        "target_region" => ("site".into(), 0),
        "probe_index" => ("index".into(), 1),
        "target_start" => ("start".into(), 0),
        "target_end" => ("end".into(), 0),
        n if n.starts_with("target_parts.") && !n["target_parts.".len()..].contains('.') => {
            (format!("site.{}", &n["target_parts.".len()..]), 0)
        }
        n => {
            if let Some(found) = renamed.get(n) {
                return (found.clone(), 0);
            }
            for detail in DETAILS {
                if let Some(base) = n.strip_suffix(&format!("_{detail}")) {
                    return (format!("{}.{detail}", plain(base)), 0);
                }
            }
            (plain(n), 0)
        }
    }
}

fn compare_cells(name: &str, golden: &[&str], ours: &[&str], shift: i64, r: &mut Report) {
    let mut differing = 0usize;
    for (row, (g, o)) in golden.iter().zip(ours).enumerate() {
        let same = if let (Ok(a), Ok(b)) = (g.parse::<i64>(), o.parse::<i64>()) {
            a + shift == b
        } else if g.is_empty() || o.is_empty() {
            g.is_empty() && o.is_empty()
        } else if let (Ok(a), Ok(b)) = (g.parse::<f64>(), o.parse::<f64>()) {
            (a + shift as f64 - b).abs() <= TOLERANCE
        } else {
            // Text, and the list of sites of `mapped_sites`: the same alignments in the same order.
            g == o
        };
        if !same {
            if differing == 0 {
                r.differences.push(format!(
                    "column `{name}`, row {}: U-Probe `{g}`, UPL `{o}`",
                    row + 1
                ));
            }
            differing += 1;
        }
    }
    r.differing += differing;
    if differing == 0 {
        r.cells += golden.len();
    }
}

/// The codes of the summary warnings; `stable`: without those that describe the candidates a
/// measurement saw (they follow the order of the plan).
fn warning_codes(summary: &serde_json::Value, stable: bool) -> Vec<String> {
    let mut out: Vec<String> = summary["warnings"]
        .as_array()
        .map(|a| {
            a.iter()
                .filter_map(|w| w["code"].as_str().map(String::from))
                .collect()
        })
        .unwrap_or_default();
    if stable {
        out.retain(|c| !c.contains("expression_table") && c != "copies_not_checked");
    }
    out.sort();
    out.dedup();
    out
}

/// The off-target statistics of `summary.json` (U-Probe `off_targets`): per attribute the
/// number of off-target genes, the copies with their shares, the expression counts.
fn compare_statistics(
    golden: &serde_json::Value,
    ours: &serde_json::Value,
    renamed: &BTreeMap<String, String>,
    lowered: bool,
    r: &mut Report,
) {
    let Some(attributes) = golden["off_targets"]["attributes"].as_object() else {
        return;
    };
    let windows = &golden["counts"]["candidate_windows"];
    for (name, stats) in attributes {
        let upl = renamed.get(name).cloned().unwrap_or_else(|| name.clone());
        let mine = &ours["off_targets"]["attributes"][&upl];
        if mine.is_null() {
            r.differences
                .push(format!("off_targets.attributes.{name}: not reported"));
            continue;
        }
        let measured = &mine["candidates_measured"];
        if !measured.is_u64() || (lowered && measured != windows) {
            r.differences.push(format!(
                "off_targets.attributes.{name}.candidates_measured: {measured}, candidate \
                 windows {windows}"
            ));
        }
        // Settings do not depend on the candidates; counts do.
        let settings = ["aligner", "max_mismatches", "strand", "absent", "max_gap"];
        let all = measured == windows;
        for key in [
            "aligner",
            "max_mismatches",
            "strand",
            "off_target_genes",
            "exempt_copies",
            "copy_genes",
            "copies",
            "copies_not_exempt",
            "targets_without_sequence",
            "below_min_value",
            "missing_from_table",
            "absent",
            "missing_from_table_examples",
            "missing_transcripts",
            "below_target_fraction",
            "max_gap",
        ] {
            if !all && !settings.contains(&key) {
                continue;
            }
            if stats.get(key).is_some() && !close(&stats[key], &mine[key]) {
                r.differences.push(format!(
                    "off_targets.attributes.{name}.{key}: U-Probe {}, UPL {}",
                    stats[key], mine[key]
                ));
            }
        }
    }
    let (g, o) = (
        &golden["off_targets"]["gene_expression"],
        &ours["off_targets"]["gene_expression"],
    );
    let every = attributes.keys().all(|name| {
        let upl = renamed.get(name).cloned().unwrap_or_else(|| name.clone());
        &ours["off_targets"]["attributes"][&upl]["candidates_measured"] == windows
    });
    if let Some(expression) = g.as_object().filter(|_| every) {
        for (key, value) in expression {
            if !close(value, &o[key]) {
                r.differences.push(format!(
                    "off_targets.gene_expression.{key}: U-Probe {value}, UPL {}",
                    o[key]
                ));
            }
        }
    }
}

/// JSON equality with numbers within the tolerance.
fn close(a: &serde_json::Value, b: &serde_json::Value) -> bool {
    use serde_json::Value::*;
    match (a, b) {
        (Number(x), Number(y)) => (x.as_f64().unwrap() - y.as_f64().unwrap()).abs() <= TOLERANCE,
        (Array(x), Array(y)) => x.len() == y.len() && x.iter().zip(y).all(|(p, q)| close(p, q)),
        (Object(x), Object(y)) => {
            x.len() == y.len() && x.iter().all(|(k, v)| y.get(k).is_some_and(|w| close(v, w)))
        }
        _ => a == b,
    }
}

fn compare(
    golden_dir: &Path,
    upl: &str,
    renamed: &BTreeMap<String, String>,
    run: &Run,
    full: bool,
) -> Report {
    let mut r = Report::default();
    let read = |name: &str| std::fs::read_to_string(golden_dir.join(name));
    let meta: serde_json::Value = serde_json::from_str(&read("meta.json").unwrap()).unwrap();
    let golden_exit = meta["exit_code"].as_u64().unwrap() as u8;
    if golden_exit != run.exit {
        r.differences.push(format!(
            "exit code: U-Probe {golden_exit}, UPL {}",
            run.exit
        ));
    }
    let gsum: serde_json::Value = serde_json::from_str(&read("summary.json").unwrap()).unwrap();
    let osum = &run.summary;
    for key in [
        "requested_targets",
        "valid_targets",
        "candidate_windows",
        "final_probes",
        "targets_with_probes",
    ] {
        let (g, o) = (&gsum["counts"][key], &osum["counts"][key]);
        if g != o {
            r.differences
                .push(format!("summary counts.{key}: U-Probe {g}, UPL {o}"));
        }
    }
    if warning_codes(&gsum, !full) != warning_codes(osum, !full) {
        r.differences.push(format!(
            "summary warnings: U-Probe {:?}, UPL {:?}",
            warning_codes(&gsum, !full),
            warning_codes(osum, !full)
        ));
    }
    for key in ["status", "stopped_at"] {
        if gsum[key] != osum[key] {
            r.differences.push(format!(
                "summary {key}: U-Probe {}, UPL {}",
                gsum[key], osum[key]
            ));
        }
    }
    if let (Some(gt), Some(ot)) = (gsum["targets"].as_object(), osum["targets"].as_object()) {
        for (target, entry) in gt {
            for key in ["candidate_windows", "final", "requested_probes"] {
                if entry[key]
                    != ot
                        .get(target)
                        .map_or(serde_json::Value::Null, |t| t[key].clone())
                {
                    r.differences.push(format!(
                        "summary targets.{target}.{key}: U-Probe {}, UPL {}",
                        entry[key], osum["targets"][target][key]
                    ));
                }
            }
        }
    }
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
    if stages(&gsum) != stages(osum) {
        r.differences.push(format!(
            "summary stages: U-Probe {:?}, UPL {:?}",
            stages(&gsum),
            stages(osum)
        ));
    }
    // Statistics describe the candidates that reached the measurement (`summary.md` 4b):
    // all of them in the plan as lowered, where the numbers are those of U-Probe. An optimised
    // plan measures after the cheap filters; its statistics are compared when it measured
    // every candidate too, and its settings always.
    compare_statistics(&gsum, osum, renamed, full, &mut r);
    // The optimiser reports: every field of `cross_hybridization`, `isoform_coverage` and `homogeneity`.
    for optimiser in ["cross_hybridization", "isoform_coverage", "homogeneity"] {
        let (g, o) = (&gsum["optimizer"][optimiser], &osum["optimizer"][optimiser]);
        if !close(g, o) {
            r.differences.push(format!(
                "summary optimizer.{optimiser}: U-Probe {g}, UPL {o}"
            ));
        }
    }
    if gsum["inputs"]["isoform_coverage"] != osum["inputs"]["isoform_coverage"] {
        r.differences.push(format!(
            "summary inputs.isoform_coverage: U-Probe {}, UPL {}",
            gsum["inputs"]["isoform_coverage"], osum["inputs"]["isoform_coverage"]
        ));
    }
    let golden_tsv = read("probes.tsv").ok();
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
    let on_model = golden.header.iter().any(|h| h == "target_start");
    let alignment = |upl_name: &str| {
        let base = upl_name.split('.').next().unwrap_or(upl_name);
        ["mapped_genes(", "mapped_sites(", "kmer_count("]
            .iter()
            .any(|f| upl.contains(&format!("measure {base} = {f}")))
            || ["on_target", "off_target", "target_ratio"].contains(&upl_name)
    };
    for name in &golden.header {
        if SKIPPED.contains(&name.as_str()) || (on_model && (name == "start" || name == "end")) {
            continue;
        }
        if name.starts_with("target_parts.") && name["target_parts.".len()..].contains('.') {
            continue;
        }
        let g = golden.column(name).unwrap();
        let (target, shift) = counterpart(name, renamed);
        match ours.column(&target) {
            Some(o) => {
                r.compared += 1;
                let before = r.cells;
                compare_cells(name, &g, &o, shift, &mut r);
                if alignment(&target) {
                    r.alignment_cells += r.cells - before;
                }
            }
            None => {
                let is_sequence = g
                    .iter()
                    .all(|v| !v.is_empty() && v.bytes().all(|b| b.is_ascii_alphabetic()));
                let base = target.split('.').next().unwrap_or(&target).to_string();
                if name == "tm_diff" {
                    r.not_compared.push("tm_diff (automatic column)".into());
                } else if upl.contains(&format!("measure {base} =")) {
                    r.not_compared
                        .push(format!("{name} (measurement nothing reads: not computed)"));
                } else if is_sequence {
                    r.not_compared.push(format!("{name} (part written inline)"));
                } else {
                    r.differences
                        .push(format!("column `{name}` has no counterpart `{target}`"));
                }
            }
        }
    }
    r
}

fn tables_differ(a: &Run, b: &Run, what: &str) -> Option<String> {
    if a.exit != b.exit {
        return Some(format!("{what}: exit codes differ"));
    }
    (a.tsv != b.tsv).then(|| format!("{what}: the probe tables differ"))
}

enum Verdict {
    Exact(Report),
    Documented(Report, String),
    Excluded(String),
    Failed(String),
}

fn judge(setup: &Setup, name: &str) -> Verdict {
    let fresh;
    let setup = if as_shipped(name) {
        fresh = on_demand(setup);
        &fresh
    } else {
        setup
    };
    let migration = migrate(name);
    let Some(upl) = &migration.output else {
        let why = migration
            .diagnostics
            .iter()
            .find(|d| d.severity == upl_migrate::Severity::Error)
            .map_or("migrate failed".into(), |d| {
                format!("{}: {}", d.code, d.message)
            });
        return Verdict::Failed(format!("migrate: {why}"));
    };
    let searched;
    let upl = if EXHAUSTIVE.with(|e| e.get()) {
        searched = with_exhaustive_search(upl);
        &searched
    } else {
        upl
    };
    let literal = match run_upl(setup, upl, false, 1) {
        Ok(run) => run,
        Err(e) => {
            return match excluded(&e) {
                Some(why) => Verdict::Excluded(why),
                None => Verdict::Failed(e),
            }
        }
    };
    let optimised = match run_upl(setup, upl, true, 1) {
        Ok(run) => run,
        Err(e) => return Verdict::Failed(format!("optimised plan: {e}")),
    };
    let renamed = renames(&migration.diagnostics);
    let golden = root().join("align_golden").join(name);
    let mut report = compare(&golden, upl, &renamed, &literal, true);
    let other = compare(&golden, upl, &renamed, &optimised, false);
    report.differences.extend(
        other
            .differences
            .into_iter()
            .map(|d| format!("optimised plan: {d}")),
    );
    // The optimised plan leaves out measurements nothing reads; the columns both plans
    // write must agree to the byte.
    if let (Some(a), Some(b)) = (&literal.tsv, &optimised.tsv) {
        let (a, b) = (parse_tsv(a), parse_tsv(b));
        for column in &b.header {
            if a.column(column) != b.column(column) {
                report.differences.push(format!(
                    "optimised and unoptimised plans differ in `{column}`"
                ));
            }
        }
    }
    report.alignment_cells = report.alignment_cells.max(other.alignment_cells);
    if EXHAUSTIVE.with(|e| e.get()) && !report.differences.is_empty() {
        return exhaustive_cross_hybridization(&golden, &literal, report);
    }
    let native = strict::BACKEND.with(|b| b.get()) == upl_align::Backend::Native;
    if native && LOCAL_DIFFERS.contains(&name) {
        if report.differences.is_empty() {
            return Verdict::Failed("listed in LOCAL_DIFFERS but it matches".into());
        }
        let columns: BTreeSet<&str> = report
            .differences
            .iter()
            .filter(|d| !d.starts_with("optimised"))
            .filter_map(|d| d.split('`').nth(1))
            .collect();
        let text = format!(
            "native local alignment (spec/native-local.md 4): {} of {} cells differ, in {}; first: {}",
            report.differing,
            report.rows * report.compared,
            columns.into_iter().collect::<Vec<_>>().join(", "),
            report.differences[0]
        );
        return Verdict::Documented(report, text);
    }
    let want = EXPECTED.iter().find(|e| e.0 == name);
    match (report.differences.is_empty(), want) {
        (true, None) if report.documented.is_empty() => Verdict::Exact(report),
        (true, None) => {
            let text = report
                .documented
                .iter()
                .map(|(code, what)| format!("{code}: {what}"))
                .collect::<Vec<_>>()
                .join("; ");
            Verdict::Documented(report, text)
        }
        (true, Some(e)) => Verdict::Failed(format!("listed in EXPECTED ({}) but it matches", e.1)),
        (false, Some(e)) if report.differences[0].contains(e.2) => {
            let text = format!("{}: {}", e.1, report.differences[0]);
            Verdict::Documented(report, text)
        }
        (false, _) => Verdict::Failed(report.differences.join(" | ")),
    }
}

thread_local! {
    /// The protocols run with `cross_hybridization(search: exhaustive)`.
    static EXHAUSTIVE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The protocol with every `cross_hybridization` step opting into the exhaustive search.
fn with_exhaustive_search(upl: &str) -> String {
    upl.replace(
        "cross_hybridization()",
        "cross_hybridization(search: exhaustive)",
    )
    .replace(
        "cross_hybridization(",
        "cross_hybridization(search: exhaustive, ",
    )
    .replace(
        "search: exhaustive, search: exhaustive)",
        "search: exhaustive)",
    )
}

/// With `search: exhaustive`, `cross_hybridization` runs the in-process exhaustive search
/// (`spec/cross-hybridization.md`): its conflicts include every conflict of blastn, so the
/// table may differ from U-Probe's. What must hold: the same units enter the step, at least
/// the conflicts of blastn are found, and the optimised and unoptimised plans agree.
fn exhaustive_cross_hybridization(golden: &Path, run: &Run, report: Report) -> Verdict {
    if let Some(d) = report
        .differences
        .iter()
        .find(|d| d.starts_with("optimised and unoptimised plans differ"))
    {
        return Verdict::Failed(d.clone());
    }
    let summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(golden.join("summary.json")).unwrap())
            .unwrap();
    let (theirs, ours) = (
        &summary["optimizer"]["cross_hybridization"],
        &run.summary["optimizer"]["cross_hybridization"],
    );
    let number = |v: &serde_json::Value, key: &str| v[key].as_u64().unwrap_or(0);
    if theirs["input_units"] != ours["input_units"] {
        return Verdict::Failed(format!(
            "exhaustive cross_hybridization: input units {} (blastn {})",
            ours["input_units"], theirs["input_units"]
        ));
    }
    if number(ours, "conflicts_before") < number(theirs, "conflicts_before") {
        return Verdict::Failed(format!(
            "exhaustive cross_hybridization: {} conflicts, fewer than blastn's {}",
            ours["conflicts_before"], theirs["conflicts_before"]
        ));
    }
    let text = format!(
        "exhaustive search (spec/cross-hybridization.md 7): {} conflicts (blastn {}), \
         {} of {} units kept (blastn {}), {} rows (U-Probe {})",
        ours["conflicts_before"],
        theirs["conflicts_before"],
        ours["output_units"],
        ours["input_units"],
        theirs["output_units"],
        run.tsv
            .as_deref()
            .map_or(0, |t| t.lines().count().saturating_sub(1)),
        report.rows
    );
    Verdict::Documented(report, text)
}

#[test]
fn alignment_protocols_match_u_probe_or_are_explained() {
    alignment_protocols(upl_align::Backend::External, false);
}

/// The same suite with `--backend native`: `mapped_genes(method: end_to_end)` on the
/// in-process FM-index and `kmer_count` by the in-process scan (Bowtie 2 searches and blastn
/// stay external). Every table must equal the golden output exactly as with the programs.
#[test]
fn alignment_protocols_match_u_probe_on_the_native_back_end() {
    alignment_protocols(upl_align::Backend::Native, false);
}

/// The protocols with `cross_hybridization`, each step given `search: exhaustive`: the units
/// entering the step and the plans agree, at least blastn's conflicts are found
/// ([`exhaustive_cross_hybridization`]); the tables that differ are listed.
#[test]
fn cross_hybridization_protocols_with_the_exhaustive_search() {
    // External programs for every other search, so that only the cross-hybridization search
    // differs from the golden runs.
    alignment_protocols(upl_align::Backend::External, true);
}

/// The lock file of a run names the back end that answered each search.
fn programs_used(lock: &serde_json::Value) -> BTreeSet<(String, String)> {
    lock["backends"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|b| {
            (
                b["backend"].as_str().unwrap_or("").to_string(),
                b["program"].as_str().unwrap_or("").to_string(),
            )
        })
        .collect()
}

fn alignment_protocols(backend: upl_align::Backend, exhaustive: bool) {
    let Some(setup) = setup() else { return };
    let mut names = corpus();
    assert!(
        names.len() >= 59,
        "the corpus has {} protocols",
        names.len()
    );
    if exhaustive {
        names.retain(|n| {
            std::fs::read_to_string(root().join("align_corpus").join(format!("{n}.yaml")))
                .unwrap()
                .contains("cross_hybridization")
        });
    }
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let names: Vec<String> = names
        .into_iter()
        .filter(|n| only.as_ref().is_none_or(|o| n.contains(o.as_str())))
        .collect();
    // Protocols are independent: four at a time.
    let verdicts: Vec<Verdict> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4)
            .map(|worker| {
                let names = &names;
                scope.spawn(move || {
                    strict::BACKEND.with(|b| b.set(backend));
                    EXHAUSTIVE.with(|e| e.set(exhaustive));
                    names
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| i % 4 == worker)
                        .map(|(i, n)| (i, judge(setup, n)))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        let mut all: Vec<(usize, Verdict)> = handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect();
        all.sort_by_key(|(i, _)| *i);
        all.into_iter().map(|(_, v)| v).collect()
    });
    let mut table = String::new();
    let mut failures = Vec::new();
    let (mut exact, mut documented, mut excluded, mut cells, mut alignment) =
        (0, 0, 0, 0usize, 0usize);
    for (name, verdict) in names.iter().zip(&verdicts) {
        let line = match verdict {
            Verdict::Exact(r) => {
                exact += 1;
                cells += r.cells;
                alignment += r.alignment_cells;
                format!("exact ({} rows, {} columns)", r.rows, r.compared)
            }
            Verdict::Documented(r, why) => {
                documented += 1;
                cells += r.cells;
                alignment += r.alignment_cells;
                format!(
                    "documented difference ({} rows, {} columns): {why}",
                    r.rows, r.compared
                )
            }
            Verdict::Excluded(why) => {
                excluded += 1;
                format!("excluded: {why}")
            }
            Verdict::Failed(why) => {
                failures.push(format!("{name}: {why}"));
                format!("UNEXPLAINED: {why}")
            }
        };
        let _ = writeln!(table, "{name:<26} {line}");
        if let Verdict::Exact(r) | Verdict::Documented(r, _) = verdict {
            if !r.not_compared.is_empty() {
                let _ = writeln!(
                    table,
                    "{:<26}   not compared: {}",
                    "",
                    r.not_compared.join(", ")
                );
            }
        }
    }
    let _ = writeln!(
        table,
        "\n{} protocols: {exact} exact, {documented} documented difference, {excluded} excluded, {} \
         unexplained; {cells} cells compared, {alignment} of them of alignment measurements",
        names.len(),
        failures.len()
    );
    println!("{table}");
    if std::env::var("UPL_DIFF_TABLE").is_ok() {
        announce(&table);
    }
    announce(&format!(
        "alignment suite, --backend {}{}: {} protocols, {exact} exact, {documented} documented, \
         {excluded} excluded, {} unexplained; {alignment} alignment cells",
        backend.as_str(),
        if exhaustive {
            ", search: exhaustive"
        } else {
            ""
        },
        names.len(),
        failures.len()
    ));
    assert!(failures.is_empty(), "\n{table}\n{}", failures.join("\n"));
    assert!(
        only.is_some() || exhaustive || alignment > 20_000,
        "only {alignment} alignment cells were compared"
    );
}

/// Results do not depend on `--threads`: the tables of one and four threads are equal to the
/// byte, for every back end and the steps that read them.
#[test]
fn results_do_not_depend_on_the_thread_count() {
    let Some(setup) = setup() else { return };
    for name in [
        "bt1_v3_both",
        "bt2_both",
        "two_attrs",
        "unit_hcr_gap10",
        "expr_tx",
        "copies_default",
        "kmer_several",
        "sites_30",
        "otp_dense",
        "pool_1",
        "id_str",
    ] {
        let upl = migrate(name).output.unwrap();
        let one = run_upl(setup, &upl, true, 1).unwrap();
        let four = run_upl(setup, &upl, true, 4).unwrap();
        assert_eq!(tables_differ(&one, &four, name), None);
        assert!(one.tsv.is_some(), "{name}");
    }
    // `scope: locus`: the temporary index is counted with the threads of the run.
    let fresh = on_demand(setup);
    for name in ["kmer_locus_only", "tpl_oligopaint"] {
        let upl = migrate(name).output.unwrap();
        let one = run_upl(&fresh, &upl, true, 1).unwrap();
        let four = run_upl(&fresh, &upl, true, 4).unwrap();
        assert_eq!(tables_differ(&one, &four, name), None);
        assert!(one.tsv.is_some(), "{name}");
    }
}

/// `search: budgeted` on `mapped_genes(method: local)` and `mapped_sites`
/// (`spec/native-local.md` 6), in process: the run succeeds, its table does not depend on the
/// thread count, the measurements keep their columns, and every off-target gene or site it
/// reports is one the exhaustive search reports too (counts at most the exhaustive ones, below
/// the cap of 100).
#[test]
fn budgeted_local_search_on_the_native_back_end() {
    let Some(setup) = setup() else { return };
    strict::BACKEND.with(|b| b.set(upl_align::Backend::Native));
    let budgeted = |upl: &str| -> String {
        let mut out = upl.replace("method: local", "method: local, search: budgeted");
        let mut from = 0;
        while let Some(at) = out[from..].find("mapped_sites(") {
            let open = from + at + "mapped_sites(".len();
            let close = open + out[open..].find(')').unwrap();
            out.insert_str(close, ", search: budgeted");
            from = close;
        }
        out
    };
    for name in ["bt2_both", "two_attrs", "sites_30", "otp_dense"] {
        let upl = migrate(name).output.unwrap();
        let changed = budgeted(&upl);
        assert!(changed.contains("search: budgeted"), "{name}");
        let one = run_upl(setup, &changed, true, 1).unwrap();
        let four = run_upl(setup, &changed, true, 4).unwrap();
        assert_eq!(tables_differ(&one, &four, name), None);
        let all = run_upl(setup, &upl, true, 4).unwrap();
        let (ours, theirs) = (
            parse_tsv(one.tsv.as_deref().unwrap()),
            parse_tsv(all.tsv.as_deref().unwrap()),
        );
        assert_eq!(ours.header, theirs.header, "{name}");
        let mut compared = 0;
        // The measurements searched with the budget: `measure NAME = mapped_...`.
        let measured: Vec<&str> = changed
            .lines()
            .filter(|l| l.contains("search: budgeted"))
            .filter_map(|l| l.trim().strip_prefix("measure "))
            .filter_map(|l| l.split(" =").next())
            .collect();
        assert!(!measured.is_empty(), "{name}");
        for column in measured {
            let (Some(a), Some(b)) = (ours.column(column), theirs.column(column)) else {
                continue;
            };
            if a.len() != b.len() {
                continue;
            }
            for (x, y) in a.iter().zip(&b) {
                if let (Ok(x), Ok(y)) = (x.parse::<i64>(), y.parse::<i64>()) {
                    if y < 100 {
                        assert!(x <= y, "{name}: {column} {x} > {y}");
                        compared += 1;
                    }
                }
            }
        }
        assert!(compared > 0, "{name}: no count compared");
    }
    strict::BACKEND.with(|b| b.set(upl_align::Backend::External));
}

/// `kmer_count(scope: locus)` (0.7.0 `locus_only: true`) reads no index of the reference;
/// a missing index is an error (`E0751`) unless the run may build it, and is then built
/// where 0.7.0 keeps it, once, also when several runs ask for it at the same time.
#[test]
fn locus_scope_and_indexes_built_on_demand() {
    let Some(setup) = setup() else { return };
    let upl = migrate("tpl_oligopaint").output.unwrap();
    assert!(upl.contains("scope: locus"), "{upl}");
    let dir = setup.dir.join("locus");
    std::fs::create_dir_all(dir.join("idx")).unwrap();
    let text = std::fs::read_to_string(&setup.genomes).unwrap().replace(
        &setup.dir.join("idx").display().to_string(),
        &dir.join("idx").display().to_string(),
    );
    let genomes = dir.join("genomes.yaml");
    std::fs::write(&genomes, text).unwrap();
    let strict_setup = Setup {
        genomes: genomes.clone(),
        dir: dir.clone(),
        build_missing: false,
    };
    // UPL mode without `--build-missing`: the Bowtie 2 genome index of `mapped_sites` is
    // missing; the k-mer count asks for no index.
    let error = run_upl(&strict_setup, &upl, true, 1).err().unwrap();
    assert!(
        error.contains("E0751") && error.contains("`mapped_sites`"),
        "{error}"
    );
    assert!(!error.contains("jellyfish"), "{error}");
    assert!(std::fs::read_dir(dir.join("idx")).unwrap().next().is_none());
    // Several runs at once, each allowed to build: one builds, the others wait for it.
    let building = Setup {
        genomes,
        dir: dir.clone(),
        build_missing: true,
    };
    let runs: Vec<Run> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..3)
            .map(|_| scope.spawn(|| run_upl(&building, &upl, true, 2).unwrap()))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    for run in &runs[1..] {
        assert_eq!(tables_differ(&runs[0], run, "concurrent builds"), None);
    }
    assert!(runs[0].tsv.is_some());
    let genome_index = dir.join("idx/bowtie2_genome");
    let mut names: Vec<String> = std::fs::read_dir(&genome_index)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(
        names,
        [
            "offt.1.bt2",
            "offt.2.bt2",
            "offt.3.bt2",
            "offt.4.bt2",
            "offt.rev.1.bt2",
            "offt.rev.2.bt2",
            "offt.upl.json"
        ],
        "the layout of 0.7.0, and no lock or temporary file left"
    );
    assert!(
        !dir.join("idx/jf_genome").exists(),
        "no genome-wide k-mer index"
    );
    let left: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with(".upl-locus-kmers"))
        .collect();
    assert!(
        left.is_empty(),
        "temporary locus indexes are removed: {left:?}"
    );
    // The lock file names the program, its version and the scope.
    let backends = runs[0].lock["backends"].as_array().unwrap();
    let locus = backends
        .iter()
        .find(|b| b["index"]["scope"] == "locus")
        .unwrap_or_else(|| panic!("{}", runs[0].lock));
    assert_eq!(locus["program"], "jellyfish");
    assert_eq!(locus["index"]["index"], "jellyfish:18:stranded:locus");
    assert!(locus["version"].as_str().is_some_and(|v| v != "unknown"));
    assert!(locus["index"]["built_from"]["fasta"]["sha256"].is_string());
    // The same counts as the genome-wide index: `scope: genome` builds
    // jf_genome/offt.k18.stranded.jf on demand and gives the same table.
    let genome_wide = upl.replace(",\n  scope: locus", "");
    assert_ne!(genome_wide, upl);
    let run = run_upl(&building, &genome_wide, true, 1).unwrap();
    assert_eq!(run.tsv, runs[0].tsv);
    assert!(dir.join("idx/jf_genome/offt.k18.stranded.jf").is_file());
}

/// The hits of a sequence do not depend on the other queries of the call or their order.
#[test]
fn hits_of_a_sequence_do_not_depend_on_the_batch() {
    use upl_align::search::{Bowtie, Bowtie2, Mode, Params, Searcher, Strand};
    let Some(setup) = setup() else { return };
    let tools = Tools::from_env();
    let golden = std::fs::read_to_string(root().join("align_golden/sites_30/probes.tsv")).unwrap();
    let table = parse_tsv(&golden);
    let windows: Vec<Vec<u8>> = table
        .column("target_region")
        .unwrap()
        .iter()
        .map(|s| s.as_bytes().to_vec())
        .collect();
    let forward: Vec<&[u8]> = windows.iter().map(|w| &w[..]).collect();
    let backward: Vec<&[u8]> = forward.iter().rev().copied().collect();
    let idx = setup.dir.join("idx");
    let names = |hits: &upl_align::search::Hits, q: usize| -> Vec<(String, u64, u64, bool)> {
        hits.by_query[q]
            .iter()
            .map(|h| {
                (
                    hits.references[h.reference as usize].clone(),
                    h.start,
                    h.end,
                    h.forward,
                )
            })
            .collect()
    };
    let bowtie2 = Bowtie2::new(&tools, "the test").unwrap();
    let local = |threads| Params {
        mode: Mode::Local { budgeted: false },
        strand: Strand::Both,
        threads,
        names: Default::default(),
    };
    let genome = idx.join("bowtie2_genome/offt");
    let a = bowtie2.search(&genome, &forward, &local(1)).unwrap();
    let b = bowtie2.search(&genome, &backward, &local(4)).unwrap();
    let c = bowtie2.search(&genome, &forward[..7], &local(2)).unwrap();
    let n = forward.len();
    let mut multi = 0;
    for q in 0..n {
        assert_eq!(names(&a, q), names(&b, n - 1 - q), "query {q}");
        multi += usize::from(a.by_query[q].len() > 1);
    }
    for q in 0..7 {
        assert_eq!(names(&a, q), names(&c, q));
    }
    assert!(
        multi >= 10,
        "the windows over the repeat have several alignments ({multi})"
    );
    let bowtie = Bowtie::new(&tools).unwrap();
    let exhaustive = |threads| Params {
        mode: Mode::EndToEnd { mismatches: 3 },
        strand: Strand::Both,
        threads,
        names: Default::default(),
    };
    let transcripts = idx.join("bowtie_transcript/offt");
    let a = bowtie
        .search(&transcripts, &forward, &exhaustive(1))
        .unwrap();
    let b = bowtie
        .search(&transcripts, &backward, &exhaustive(4))
        .unwrap();
    for q in 0..n {
        assert_eq!(names(&a, q), names(&b, n - 1 - q), "query {q}");
    }
    assert!(bowtie.clock().calls() == 2 && bowtie2.clock().calls() == 3);
}

/// A missing index names the measurement and the command that builds it; an index built
/// from other files is refused; the lock file records programs, versions and indexes.
#[test]
fn indexes_are_checked_and_recorded() {
    let Some(setup) = setup() else { return };
    let upl = migrate("two_attrs").output.unwrap();
    let run = run_upl(setup, &upl, true, 1).unwrap();
    let backends = run.lock["backends"].as_array().unwrap();
    assert_eq!(backends.len(), 2, "{}", run.lock);
    for (entry, program, version) in [
        (&backends[0], "bowtie", "1."),
        (&backends[1], "bowtie2", "2."),
    ] {
        assert_eq!(entry["program"], program);
        assert!(
            entry["version"].as_str().unwrap().starts_with(version),
            "{entry}"
        );
        assert_eq!(entry["index_verified"], true);
        assert_eq!(entry["index"]["files"].as_array().unwrap().len(), 6);
        assert_eq!(entry["index"]["sha256"].as_str().unwrap().len(), 64);
        assert!(entry["index"]["built_from"]["fasta"]["sha256"].is_string());
    }
    assert!(run.summary["external_programs"]["calls"].as_u64().unwrap() >= 2);

    // A second registry: the same reference with an empty index directory, then with an
    // index whose record names other reference files.
    let other = setup.dir.join("other");
    std::fs::create_dir_all(other.join("idx")).unwrap();
    let text = std::fs::read_to_string(&setup.genomes).unwrap().replace(
        &setup.dir.join("idx").display().to_string(),
        &other.join("idx").display().to_string(),
    );
    let genomes = other.join("genomes.yaml");
    std::fs::write(&genomes, text).unwrap();
    let elsewhere = Setup {
        genomes: genomes.clone(),
        dir: other.clone(),
        build_missing: false,
    };
    let error = run_upl(&elsewhere, &upl, true, 1).err().unwrap();
    for part in [
        "E0751",
        "`exhaustive`",
        "mapped_genes(method: end_to_end)",
        "reference build offt",
        "--index bowtie",
    ] {
        assert!(error.contains(part), "{error}");
    }
    let registry = upl_ref::Registry::load(&genomes).unwrap();
    let entry = index::Reference::from_entry(registry.resolve("offt").unwrap()).unwrap();
    let tools = Tools::from_env();
    for kind in [Kind::BowtieTranscript, Kind::Bowtie2Transcript] {
        assert!(index::build(&entry, kind, &tools, 1).unwrap().built);
        assert!(
            !index::build(&entry, kind, &tools, 1).unwrap().built,
            "a complete index is left alone"
        );
    }
    assert!(run_upl(&elsewhere, &upl, true, 1).is_ok());
    let stamp = index::stamp_path(&entry.path(Kind::BowtieTranscript));
    let recorded = std::fs::read_to_string(&stamp).unwrap();
    let mut json: serde_json::Value = serde_json::from_str(&recorded).unwrap();
    json["gtf"]["sha256"] = "0".repeat(64).into();
    std::fs::write(&stamp, json.to_string()).unwrap();
    let error = run_upl(&elsewhere, &upl, true, 1).err().unwrap();
    assert!(
        error.contains("E0752") && error.contains("another gtf"),
        "{error}"
    );
    // Without the record (an index built by U-Probe) it is used as it is.
    std::fs::remove_file(&stamp).unwrap();
    let run = run_upl(&elsewhere, &upl, true, 1).unwrap();
    assert_eq!(run.lock["backends"][0]["index_verified"], false);
}

/// A transcriptome index built from a plain transcriptome FASTA (records named by transcript
/// id only) and written under `indexes:` by hand is refused (`E0755`), Bowtie and native
/// alike: `mapped_genes` would count every transcript as a gene. The result of the check is
/// kept next to the index; an index of the reference's own `transcript.fa` passes.
#[test]
fn a_transcriptome_index_of_a_plain_fasta_is_refused() {
    let Some(setup) = setup() else { return };
    let tools = Tools::from_env();
    let (Some(build), Some(_)) = (tools.find("bowtie-build"), tools.find("bowtie-inspect")) else {
        announce("skipped: bowtie-build / bowtie-inspect not found");
        return;
    };
    let upl = migrate("two_attrs").output.unwrap();
    let dir = setup.dir.join("plain");
    std::fs::create_dir_all(&dir).unwrap();
    let genes = upl_align::gtf::GeneTable::read(&root().join("refs/offt/offt.gtf")).unwrap();
    let own = std::fs::read_to_string(setup.dir.join("idx/transcript.fa")).unwrap();
    let plain: String = own
        .lines()
        .map(|l| match l.strip_prefix('>') {
            Some(record) => format!(">{}\n", genes.transcript_id(record)),
            None => format!("{l}\n"),
        })
        .collect();
    assert_ne!(plain, own);
    let fasta = dir.join("plain.fa");
    std::fs::write(&fasta, plain).unwrap();
    let prefix = dir.join("plain");
    let status = std::process::Command::new(build)
        .arg("-q")
        .arg(&fasta)
        .arg(&prefix)
        .status()
        .unwrap();
    assert!(status.success());
    let native = dir.join("plain.fmi");
    upl_index::build(&fasta, &native, &upl_index::BuildOptions::default()).unwrap();

    let registry = |key: &str, path: &Path| -> Setup {
        let text = std::fs::read_to_string(&setup.genomes).unwrap().replacen(
            "  jellyfish: true\n",
            &format!(
                "  jellyfish: true\n  indexes:\n    {key}: {}\n",
                path.display()
            ),
            1,
        );
        let genomes = dir.join(format!("{key}.yaml"));
        std::fs::write(&genomes, text).unwrap();
        Setup {
            genomes,
            dir: dir.clone(),
            build_missing: false,
        }
    };
    let refused = |setup: &Setup, what: &str| {
        let error = run_upl(setup, &upl, true, 1).err().unwrap();
        for part in [
            "E0755",
            "records of the",
            what,
            "are not named <gene_id>_<transcript_id>",
            "from `indexes:`",
            "uprobe-upl reference build offt",
            "--transcriptome FASTA --records TABLE",
        ] {
            assert!(error.contains(part), "{part}: {error}");
        }
    };

    strict::BACKEND.with(|b| b.set(upl_align::Backend::External));
    let bowtie = registry("bowtie_transcript", &prefix);
    refused(&bowtie, "bowtie index");
    let kept = index::record_check_path(&prefix);
    assert!(kept.exists(), "the check is kept next to the index");
    // The kept result answers the next run (bowtie-inspect does not run again).
    refused(&bowtie, "bowtie index");

    strict::BACKEND.with(|b| b.set(upl_align::Backend::Native));
    refused(&registry("upl_transcript", &native), "native index");

    // A copy of the reference's own index without its record (as U-Probe 0.7.0 leaves it):
    // checked, used, no note.
    strict::BACKEND.with(|b| b.set(upl_align::Backend::External));
    let built = setup.dir.join("idx/bowtie_transcript/offt");
    let copy = dir.join("own");
    for file in index::files(Kind::BowtieTranscript, &built).unwrap() {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        std::fs::copy(&file, dir.join(name.replacen("offt", "own", 1))).unwrap();
    }
    let run = run_upl(&registry("bowtie_transcript", &copy), &upl, true, 1).unwrap();
    assert!(
        run.notes.iter().all(|n| !n.starts_with("W0752")),
        "{:?}",
        run.notes
    );
    assert_eq!(run.lock["backends"][0]["index_verified"], false);
    assert!(index::record_check_path(&copy).exists());
}

/// Protocols whose `uprobe` table is not the table of U-Probe: (name, a text the difference
/// or the error contains). `compiler/spec/yaml.md` explains each.
const STRICT_EXPECTED: &[(&str, &str)] = &[];

/// YAML mode: every protocol through the front end with the `uprobe` profile; the table
/// equals the golden TSV of U-Probe byte for byte, or but for last digits of floats.
#[test]
fn yaml_mode_uprobe_profile_writes_the_table_of_u_probe() {
    yaml_mode(upl_align::Backend::External);
}

/// The same with `--backend native`.
#[test]
fn yaml_mode_uprobe_profile_writes_the_table_of_u_probe_on_the_native_back_end() {
    yaml_mode(upl_align::Backend::Native);
}

/// With `--backend native` the lock file names the in-process back end for the searches it
/// answers and the program for the others; `auto` takes the native index that exists.
#[test]
fn the_lock_file_names_the_back_end() {
    let Some(setup) = setup() else { return };
    let run = |name: &str, backend| {
        strict::BACKEND.with(|b| b.set(backend));
        let upl = migrate(name).output.expect("migrates");
        let run = run_upl(setup, &upl, true, 2).unwrap_or_else(|e| panic!("{name}: {e}"));
        strict::BACKEND.with(|b| b.set(upl_align::Backend::External));
        run
    };
    let external = run("bt1_v2_both", upl_align::Backend::External);
    let native = run("bt1_v2_both", upl_align::Backend::Native);
    let auto = run("bt1_v2_both", upl_align::Backend::Auto);
    assert_eq!(external.tsv, native.tsv);
    assert_eq!(external.tsv, auto.tsv);
    let program = |run: &Run| {
        programs_used(&run.lock)
            .into_iter()
            .find(|(b, _)| b == "transcriptome/end_to_end")
            .map(|(_, p)| p)
    };
    assert_eq!(program(&external).as_deref(), Some("bowtie"));
    assert_eq!(program(&native).as_deref(), Some("upl-index"));
    assert_eq!(program(&auto).as_deref(), Some("upl-index"));
    let entry = &native.lock["backends"][0];
    assert_eq!(entry["index"]["format_version"], 2, "{entry}");
    assert_eq!(entry["index"]["index"], "native");
    assert_eq!(entry["index_verified"], true);
    assert!(entry["index"]["parameters"]["sa_rate"].is_number());
    assert!(entry["version"]
        .as_str()
        .unwrap()
        .contains("index format 2"));
    // Local alignment in process too: no bowtie2, no note.
    let local = run("bt2_both", upl_align::Backend::Native);
    let used = programs_used(&local.lock);
    assert!(!used.iter().any(|(_, p)| p == "bowtie2"), "{used:?}");
    assert!(used.iter().any(|(_, p)| p == "upl-index"), "{used:?}");
    assert!(
        !local.notes.iter().any(|n| n.contains("W0751")),
        "{:?}",
        local.notes
    );
    let external = run("bt2_both", upl_align::Backend::External);
    assert!(programs_used(&external.lock)
        .iter()
        .any(|(_, p)| p == "bowtie2"));
    // `cross_hybridization` on blastn under every back end (a note with `native`); in
    // process only with `search: exhaustive`; the lock file records the search.
    let search = |run: &Run| {
        run.lock["backends"]
            .as_array()
            .into_iter()
            .flatten()
            .find(|b| b["backend"] == "cross_hybridization")
            .map(|b| (b["search"].clone(), b["program"].clone()))
    };
    let xhyb = run("xhyb_opposite", upl_align::Backend::Native);
    assert_eq!(
        search(&xhyb),
        Some((serde_json::json!("seeded"), serde_json::json!("blastn")))
    );
    assert!(
        xhyb.notes
            .iter()
            .any(|n| n.contains("W0751") && n.contains("search: exhaustive")),
        "{:?}",
        xhyb.notes
    );
    let quiet = run("xhyb_opposite", upl_align::Backend::External);
    assert!(!quiet.notes.iter().any(|n| n.contains("W0751")));
    assert_eq!(quiet.tsv, xhyb.tsv);
    let upl = with_exhaustive_search(&migrate("xhyb_opposite").output.unwrap());
    let exhaustive = run_upl(setup, &upl, true, 2).unwrap();
    assert_eq!(
        search(&exhaustive),
        Some((
            serde_json::json!("exhaustive"),
            serde_json::json!("upl-align")
        ))
    );
    assert!(!exhaustive.notes.iter().any(|n| n.contains("W0751")));
    // k-mer counts in process: no Jellyfish.
    let kmers = run("copies_k20", upl_align::Backend::Native);
    assert!(
        !programs_used(&kmers.lock)
            .iter()
            .any(|(_, p)| p == "jellyfish"),
        "{}",
        kmers.lock["backends"]
    );
    // `fold` in process with `native` and `auto`, RNAfold with `external`; same table.
    let folds = |backend| {
        let run = run("fold_two_temps", backend);
        let program = programs_used(&run.lock)
            .into_iter()
            .find(|(b, _)| b == "fold")
            .map(|(_, p)| p);
        (run.tsv, program)
    };
    let (external, by_rnafold) = folds(upl_align::Backend::External);
    let (native, by_native) = folds(upl_align::Backend::Native);
    let (auto, by_auto) = folds(upl_align::Backend::Auto);
    assert_eq!(by_rnafold.as_deref(), Some("RNAfold"));
    assert_eq!(by_native.as_deref(), Some("upl-fold"));
    assert_eq!(by_auto.as_deref(), Some("upl-fold"));
    assert_eq!(external, native);
    assert_eq!(external, auto);
}

fn yaml_mode(backend: upl_align::Backend) {
    let Some(setup) = setup() else { return };
    strict::BACKEND.with(|b| b.set(backend));
    let dir = root();
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let mut tally = strict::Tally::default();
    for name in &corpus() {
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let golden_dir = dir.join("align_golden").join(name);
        let golden = std::fs::read_to_string(golden_dir.join("probes.tsv")).ok();
        // The `uprobe` profile builds a missing index as `uprobe run` does.
        let fresh = on_demand(setup);
        let genomes = if as_shipped(name) {
            &fresh.genomes
        } else {
            &setup.genomes
        };
        let env = strict::Env {
            genomes: Some(genomes),
            base: Some(&dir),
            cache: upl_ref::CacheMode::Dir(setup.dir.join("gtf-cache-yaml")),
            continue_invalid: false,
            threads: 2,
        };
        let ours = strict::uprobe_run(&dir.join("align_corpus").join(format!("{name}.yaml")), &env);
        let expected = STRICT_EXPECTED.iter().find(|e| e.0 == name).map(|e| e.1);
        // Local alignment differs on the native back end (LOCAL_DIFFERS): any difference.
        let local = backend == upl_align::Backend::Native && LOCAL_DIFFERS.contains(&name.as_str());
        let expected = if local { Some("") } else { expected };
        tally.record(name, golden.as_deref(), ours, expected);
    }
    strict::BACKEND.with(|b| b.set(upl_align::Backend::External));
    tally.finish(&format!(
        "alignment attributes (tests/align_corpus), --backend {}",
        backend.as_str()
    ));
}

/// `exempt: copies(...)` that exempts nothing for a target says so (`W0756`): the note names
/// the target, the number of other genes hit and the largest share below the minimum, and
/// leaves out the targets that have an exempt copy.
#[test]
fn copies_that_exempt_nothing_are_explained() {
    let Some(setup) = setup() else { return };
    let note = |run: &Run| -> Vec<String> {
        let found = run.notes.iter().filter(|n| n.starts_with("W0756"));
        found.cloned().collect()
    };
    // k = 32: no gene of the fixture holds half of a target's 32-mers.
    let none = run_upl(setup, &migrate("copies_k32").output.unwrap(), true, 1).unwrap();
    let stats = &none.summary["off_targets"]["attributes"];
    let (name, stats) = stats.as_object().unwrap().iter().next().unwrap();
    assert_eq!(stats["copy_genes"], 0, "{stats}");
    let notes = note(&none);
    assert_eq!(notes.len(), 1, "{:?}", none.notes);
    let text = &notes[0];
    assert!(
        text.contains(&format!("`{name}`: `exempt: copies(kmer: 32 nt")),
        "{text}"
    );
    assert!(text.contains("exempts no gene for "), "{text}");
    assert!(text.contains("other gene(s) hit: "), "{text}");
    for target in ["PARA1 (7 other gene(s) hit", "SHA1 (1 other gene(s) hit"] {
        assert!(text.contains(target), "{text}");
    }
    assert!(
        text.contains("the largest share below it is 0.762 ("),
        "{text}"
    );

    // The default k: targets with an exempt copy are not named.
    let some = run_upl(setup, &migrate("copies_default").output.unwrap(), true, 1).unwrap();
    let stats = &some.summary["off_targets"]["attributes"];
    let (_, stats) = stats.as_object().unwrap().iter().next().unwrap();
    let exempted: Vec<&String> = stats["copies"].as_object().unwrap().keys().collect();
    assert!(!exempted.is_empty(), "{stats}");
    for text in note(&some) {
        let named = text.split("exempts no gene for ").nth(1).unwrap();
        let named = named.split(". A gene is exempt").next().unwrap();
        for target in &exempted {
            assert!(
                !named
                    .split("; ")
                    .any(|t| t.starts_with(&format!("{target} ("))),
                "{text}"
            );
        }
    }
}
