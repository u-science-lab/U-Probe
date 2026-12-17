//! Differential test of reference-backed protocols against U-Probe (Python).
//!
//! `tests/refs/` holds small references (a synthetic genome built to hit the corners of the
//! U-Probe extraction, and the references of `tests/examples`), `tests/ref_corpus/*.yaml` U-Probe
//! protocols over them, `tests/ref_golden/NAME/` what the real `uprobe run` wrote
//! (`compiler/tools/gen_ref_golden.py`). Every protocol is migrated, bound to the registry
//! `tests/refs/genomes.yaml`, run with and without the optimisation passes, and compared:
//! rows and their order, sequences, positions on the target, the provenance columns
//! (`upl.md` 11) against the U-Probe columns they come from, floats within [`TOLERANCE`], exit
//! code, status, counts, stages, warning codes, per-target transcripts. The test prints one
//! line per protocol (exact / documented difference / excluded) and fails on anything
//! [`EXPECTED`] does not explain.

#[path = "common/strict.rs"]
mod strict;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use upl_exec::bind;

const TOLERANCE: f64 = 1e-6;

/// Columns of the U-Probe table without a UPL column: bookkeeping of the extraction.
const BOOKKEEPING: &[&str] = &["probe_id", "layout_id", "n_sites", "oligo_sites"];

/// Protocols that are not reproduced exactly: (name, code, what differs). The difference
/// named must be found; a protocol listed here that matches is a failure too.
const EXPECTED: &[(&str, &str, &str)] = &[];

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

fn cache_dir() -> PathBuf {
    std::env::temp_dir().join(format!("upl-exec-gtf-cache-{}", std::process::id()))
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

fn run_upl(src: &str, optimise: bool, continue_invalid: bool) -> Result<Run, String> {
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
    let spans: Vec<upl_syntax::Span> = protocol.targets.iter().map(|t| t.span).collect();
    let (genomes, base) = (root().join("refs/genomes.yaml"), root());
    let options = upl_exec::Options {
        genomes: Some(&genomes),
        continue_invalid,
        base_dir: Some(&base),
        gtf_cache: upl_ref::CacheMode::Dir(cache_dir()),
        target_spans: &spans,
        ..upl_exec::Options::default()
    };
    let outcome = upl_exec::run(&plan, &options).map_err(|d| {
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

#[derive(Default)]
struct Report {
    differences: Vec<String>,
    /// Differences that `python-behaviours.md` explains, found and asserted: (entry, text).
    documented: Vec<(&'static str, String)>,
    max_error: f64,
    rows: usize,
    compared: usize,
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

/// The names of a U-Probe `transcript_names` cell, in order: sorted names joined by `, `.
fn names(cell: &str) -> Vec<String> {
    cell.split(',')
        .map(|n| n.trim().to_string())
        .filter(|n| !n.is_empty())
        .collect()
}

/// A UPL `segment` (`chrom:start-end(strand)`, joined by `;`) as its pieces.
fn pieces(segment: &str) -> Vec<(String, i64, i64, char)> {
    segment
        .split(';')
        .filter(|p| !p.is_empty())
        .map(|p| {
            let (place, strand) = p.rsplit_once('(').expect("segment strand");
            let (chrom, range) = place.rsplit_once(':').expect("segment chrom");
            let (a, b) = range.split_once('-').expect("segment range");
            (
                chrom.to_string(),
                a.parse().unwrap(),
                b.parse().unwrap(),
                strand.chars().next().unwrap(),
            )
        })
        .collect()
}

/// Smallest and largest genome coordinate of positions `start..=end` (1-based) on pieces
/// joined 5'->3': an independent derivation of `genome_start` / `genome_end` from the U-Probe
/// columns `exon_name`, `start`, `end`.
fn genome_span(pieces: &[(String, i64, i64, char)], start: i64, end: i64) -> (i64, i64) {
    let at = |position: i64| -> i64 {
        let mut left = position - 1;
        for (_, a, b, strand) in pieces {
            let len = b - a + 1;
            if left < len {
                return if *strand == '-' { b - left } else { a + left };
            }
            left -= len;
        }
        panic!("position {position} outside the segment")
    };
    let (a, b) = (at(start), at(end));
    (a.min(b), a.max(b))
}

/// The provenance columns of UPL against the U-Probe columns (`yaml-mapping.md`, "Provenance").
fn compare_provenance(golden: &Tsv, ours: &Tsv, source: &str, r: &mut Report) {
    let our = |name: &str| ours.column(name);
    let rows = golden.rows.len();
    let targets = golden.column("target").unwrap();
    if source == "genome" {
        // U-Probe: only `sub_region` `s-e` along the region.
        let (Some(sub), Some(start), Some(end)) =
            (golden.column("sub_region"), our("start"), our("end"))
        else {
            r.differences
                .push("genome source: sub_region / start / end missing".into());
            return;
        };
        let (chrom, strand, gs, ge) = (
            our("chrom").unwrap(),
            our("strand").unwrap(),
            our("genome_start").unwrap(),
            our("genome_end").unwrap(),
        );
        for row in 0..rows {
            let expect = format!("{}-{}", start[row], end[row]);
            let (region_chrom, region_start, _) = upl_ref::parse_region(targets[row]).unwrap();
            let (s, e): (i64, i64) = (start[row].parse().unwrap(), end[row].parse().unwrap());
            let want = (region_start as i64 + s - 1, region_start as i64 + e - 1);
            let got = (gs[row].parse().unwrap(), ge[row].parse().unwrap());
            if sub[row] != expect || chrom[row] != region_chrom || strand[row] != "+" || want != got
            {
                r.differences.push(format!(
                    "provenance, row {}: U-Probe sub_region `{}` of `{}`, UPL start-end `{expect}`, \
                     {}:{}-{}({})",
                    row + 1,
                    sub[row],
                    targets[row],
                    chrom[row],
                    gs[row],
                    ge[row],
                    strand[row]
                ));
                return;
            }
        }
        r.compared += 5;
        return;
    }
    let name_column = if source == "utr" {
        "utr_name"
    } else {
        "exon_name"
    };
    let Some(golden_names) = golden.column(name_column) else {
        r.differences
            .push(format!("U-Probe table has no `{name_column}`"));
        return;
    };
    let golden_transcripts = golden.column("transcript_names").unwrap();
    let golden_n = golden.column("n_trans").unwrap();
    let (g_start, g_end) = (
        golden.column("start").unwrap(),
        golden.column("end").unwrap(),
    );
    let sub = golden.column("sub_region").unwrap();
    let (segment, seg_start, seg_end, transcripts, chrom, strand, gs, ge) = (
        our("segment").unwrap(),
        our("segment_start").unwrap(),
        our("segment_end").unwrap(),
        our("transcripts").unwrap(),
        our("chrom").unwrap(),
        our("strand").unwrap(),
        our("genome_start").unwrap(),
        our("genome_end").unwrap(),
    );
    let (o_start, o_end) = (our("start").unwrap(), our("end").unwrap());
    for row in 0..rows {
        let fail = |what: &str, g: &str, o: &str| {
            format!(
                "provenance `{what}`, row {}: U-Probe `{g}`, UPL `{o}`",
                row + 1
            )
        };
        if segment[row].is_empty() {
            // A literal sequence next to gene targets: U-Probe placeholders, positions equal.
            let same = golden_names[row] == "."
                && golden_transcripts[row] == "custom"
                && g_start[row] == o_start[row]
                && g_end[row] == o_end[row]
                && transcripts[row].is_empty()
                && chrom[row].is_empty();
            if !same {
                r.differences
                    .push(fail("literal row", golden_names[row], segment[row]));
                return;
            }
            continue;
        }
        let ps = pieces(segment[row]);
        // exon_name: `chr_start_end_strand` with every `chr` removed from the chromosome;
        // utr_name: `gene_start_end`.
        let expect_name = ps
            .iter()
            .map(|(c, a, b, s)| {
                if source == "utr" {
                    format!("{}_{a}_{b}", targets[row])
                } else {
                    format!("{}_{a}_{b}_{s}", bind::python_chromosome(c))
                }
            })
            .collect::<Vec<_>>()
            .join(";");
        if golden_names[row] != expect_name {
            r.differences
                .push(fail(name_column, golden_names[row], &expect_name));
            return;
        }
        if g_start[row] != seg_start[row] || g_end[row] != seg_end[row] {
            r.differences.push(fail(
                "start/end -> segment_start/segment_end",
                &format!("{}-{}", g_start[row], g_end[row]),
                &format!("{}-{}", seg_start[row], seg_end[row]),
            ));
            return;
        }
        if sub[row] != format!("{}_{}", seg_start[row], seg_end[row]) {
            r.differences
                .push(fail("sub_region", sub[row], seg_start[row]));
            return;
        }
        // The same names in the same (sorted) order; UPL joins them with `;`.
        let ours_names: Vec<String> = transcripts[row]
            .split(';')
            .filter(|n| !n.is_empty())
            .map(String::from)
            .collect();
        if names(golden_transcripts[row]) != ours_names {
            r.differences.push(fail(
                "transcript_names",
                golden_transcripts[row],
                transcripts[row],
            ));
            return;
        }
        if golden_n[row].parse::<usize>().ok() != Some(ours_names.len()) {
            r.differences
                .push(fail("n_trans", golden_n[row], transcripts[row]));
            return;
        }
        // chrom / strand / genome_start / genome_end, re-derived from the U-Probe columns.
        let (s, e): (i64, i64) = (g_start[row].parse().unwrap(), g_end[row].parse().unwrap());
        let want = genome_span(&ps, s, e);
        let got: (i64, i64) = (gs[row].parse().unwrap(), ge[row].parse().unwrap());
        let piece_ok = ps
            .iter()
            .all(|(c, _, _, st)| c == chrom[row] && st.to_string() == strand[row]);
        if want != got || !piece_ok {
            r.differences.push(fail(
                "genome_start/genome_end",
                &format!("{}-{}", want.0, want.1),
                &format!("{}:{}-{}({})", chrom[row], got.0, got.1, strand[row]),
            ));
            return;
        }
    }
    r.compared += 10;
}

fn compare(
    golden_dir: &Path,
    upl: &str,
    renamed: &BTreeMap<String, String>,
    run: &Run,
    source: &str,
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
    for key in [
        "requested_targets",
        "valid_targets",
        "invalid_targets",
        "transcripts",
    ] {
        let (g, o) = (&gsum["inputs"][key], &osum["inputs"][key]);
        if g != o {
            r.differences
                .push(format!("summary inputs.{key}: U-Probe {g}, UPL {o}"));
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
    if codes(&gsum) != codes(osum) {
        r.differences.push(format!(
            "summary warnings: U-Probe {:?}, UPL {:?}",
            codes(&gsum),
            codes(osum)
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
    let (gt, ot) = (
        gsum["targets"].as_object().unwrap(),
        osum["targets"].as_object().unwrap(),
    );
    if gt.keys().collect::<Vec<_>>() != ot.keys().collect::<Vec<_>>() {
        r.differences.push(format!(
            "summary targets: U-Probe {:?}, UPL {:?}",
            gt.keys().collect::<Vec<_>>(),
            ot.keys().collect::<Vec<_>>()
        ));
    }
    for (target, entry) in gt {
        let ours = &osum["targets"][target];
        for key in [
            "candidate_windows",
            "final",
            "requested_probes",
            "transcripts",
        ] {
            if entry[key] != ours[key] {
                r.differences.push(format!(
                    "summary targets.{target}.{key}: U-Probe {}, UPL {}",
                    entry[key], ours[key]
                ));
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
    for name in &golden.header {
        let g = golden.column(name).unwrap();
        let (target, shift): (String, i64) = match name.as_str() {
            "target_region" => ("site".into(), 0),
            "probe_index" => ("index".into(), 1),
            // Position on the transcript model: UPL `start` / `end`.
            "target_start" => ("start".into(), 0),
            "target_end" => ("end".into(), 0),
            "sub_region" | "exon_name" | "utr_name" | "transcript_names" | "n_trans" => continue,
            // Within the segment when the table has `target_start` (compared as provenance).
            "start" | "end" if on_model => continue,
            n if BOOKKEEPING.contains(&n) => {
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
    if r.differences.is_empty() {
        compare_provenance(&golden, &ours, source, &mut r);
    }
    r
}

fn plans_differ(optimised: &Run, literal: &Run) -> Option<String> {
    if optimised.exit != literal.exit {
        return Some("optimised and unoptimised plans exit differently".into());
    }
    let (o, l) = match (&optimised.tsv, &literal.tsv) {
        (None, None) => return None,
        (Some(o), Some(l)) => (parse_tsv(o), parse_tsv(l)),
        _ => return Some("only one of the optimised and unoptimised plans wrote a table".into()),
    };
    for name in &o.header {
        if o.column(name) != l.column(name) {
            return Some(format!(
                "optimised and unoptimised plans differ in column `{name}`"
            ));
        }
    }
    None
}

#[test]
fn reference_protocols_match_u_probe_or_are_explained() {
    let dir = root();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("ref_corpus"))
        .unwrap()
        .filter_map(|e| {
            let p = e.unwrap().path();
            (p.extension()? == "yaml")
                .then(|| p.file_stem().unwrap().to_string_lossy().into_owned())
        })
        .collect();
    names.sort();
    assert!(
        names.len() >= 60,
        "the corpus has {} protocols",
        names.len()
    );
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let mut table = String::new();
    let mut failures: Vec<String> = Vec::new();
    let (mut exact, mut documented, mut excluded) = (0, 0, 0);
    let (mut worst, mut cells) = (0f64, 0usize);
    for name in &names {
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let yaml =
            std::fs::read_to_string(dir.join("ref_corpus").join(format!("{name}.yaml"))).unwrap();
        let golden = dir.join("ref_golden").join(name);
        let meta: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(golden.join("meta.json")).unwrap())
                .unwrap();
        let continue_invalid = meta["args"]
            .as_array()
            .is_some_and(|a| a.iter().any(|v| v == "--continue-invalid"));
        // Through the front end, as `uprobe-upl run NAME.yaml --profile upl` reads it.
        let _ = &yaml;
        let (front_upl, front_diagnostics) =
            strict::front_upl(&dir.join("ref_corpus").join(format!("{name}.yaml")));
        let want = EXPECTED.iter().find(|e| e.0 == name).map(|e| (e.1, e.2));
        let outcome: Result<Report, String> = match &front_upl {
            None => Err(front_diagnostics
                .iter()
                .find(|d| d.severity == upl_migrate::Severity::Error)
                .map_or("migrate failed".into(), |d| {
                    format!("{}: {}", d.code, d.message)
                })),
            Some(upl) => run_upl(upl, true, continue_invalid).and_then(|optimised| {
                let literal = run_upl(upl, false, continue_invalid)?;
                let renamed = renames(&front_diagnostics);
                let source = optimised.summary["inputs"]["extract_source"]
                    .as_str()
                    .unwrap_or("")
                    .to_string();
                let mut report = compare(&golden, upl, &renamed, &literal, &source);
                let optimised_report = compare(&golden, upl, &renamed, &optimised, &source);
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
            (Ok(r), None) if r.differences.is_empty() && r.documented.is_empty() => {
                exact += 1;
                worst = worst.max(r.max_error);
                cells += r.rows * r.compared;
                format!("exact ({} rows, {} columns)", r.rows, r.compared)
            }
            (Ok(r), None) if r.differences.is_empty() => {
                documented += 1;
                worst = worst.max(r.max_error);
                cells += r.rows * r.compared;
                format!(
                    "documented difference ({}): {}; all else exact ({} rows, {} columns)",
                    r.documented[0].0, r.documented[0].1, r.rows, r.compared
                )
            }
            (Ok(r), Some((code, what))) if !r.differences.is_empty() => {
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
            (Ok(r), None) => {
                failures.push(format!("{name}: {:?}", r.differences));
                format!("MISMATCH: {}", r.differences[0])
            }
            (Ok(_), Some(_)) => {
                failures.push(format!("{name}: listed in EXPECTED but reproduced exactly"));
                "MISMATCH: listed as different, but exact".into()
            }
            (Err(e), Some((code, what))) if e.contains(what) => {
                excluded += 1;
                format!("excluded ({code}): {e}")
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
        writeln!(table, "{name:<30} {line}{extra}").unwrap();
    }
    let _ = std::fs::remove_dir_all(cache_dir());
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

const GENE_PROTOCOL: &str = r#"protocol bound
reference synth
targets {
  gene GPLUS
  gene Gminus
  region "chr1:99901-100100"
}
site = windows(mrna(), length: 30 nt, step: 10 nt)
oligo probe = rc(site)
measure g = gc(site)
require g in 0.1 .. 0.9
emit probe
"#;

fn bound_run(
    src: &str,
    genomes: Option<&Path>,
    continue_invalid: bool,
) -> Result<upl_exec::Outcome, Vec<upl_syntax::Diagnostic>> {
    bound_run_on(
        src,
        genomes,
        continue_invalid,
        upl_align::Backend::default(),
    )
}

fn bound_run_on(
    src: &str,
    genomes: Option<&Path>,
    continue_invalid: bool,
    backend: upl_align::Backend,
) -> Result<upl_exec::Outcome, Vec<upl_syntax::Diagnostic>> {
    let analysis = upl_check::analyze(src);
    let protocol = analysis
        .protocol
        .as_ref()
        .unwrap_or_else(|| panic!("{:?}", analysis.diagnostics));
    let plan = upl_plan::compile(protocol, None).unwrap();
    let spans: Vec<upl_syntax::Span> = protocol.targets.iter().map(|t| t.span).collect();
    let base = root();
    upl_exec::run(
        &plan,
        &upl_exec::Options {
            genomes,
            continue_invalid,
            base_dir: Some(&base),
            gtf_cache: upl_ref::CacheMode::Off,
            target_spans: &spans,
            backend,
            ..upl_exec::Options::default()
        },
    )
}

/// Binding diagnostics point at the target in the UPL source and suggest close gene names;
/// invalid targets stop the run unless `--continue-invalid`.
#[test]
fn binding_validates_targets_with_spans_and_suggestions() {
    let genomes = root().join("refs/genomes.yaml");
    let src = GENE_PROTOCOL.replace("  region \"chr1:99901-100100\"\n", "");
    let outcome = bound_run(&src, Some(&genomes), false).unwrap();
    assert_eq!(outcome.status, upl_exec::Status::Error);
    assert_eq!(outcome.status.exit_code(), 1);
    let d = outcome
        .notes
        .iter()
        .find(|d| d.code == bind::UNKNOWN_GENE)
        .expect("E0603");
    assert_eq!(&src[d.span.start..d.span.end], "gene Gminus");
    assert!(
        d.message.contains("did you mean `GMINUS`?"),
        "{}",
        d.message
    );
    assert_eq!(outcome.summary["stopped_at"], "validate_targets");
    assert_eq!(outcome.summary["warnings"][0]["code"], "invalid_targets");
    assert_eq!(outcome.summary["inputs"]["invalid_targets"][0], "Gminus");
    assert!(outcome.tsv.is_none());

    // The same with --continue-invalid: a warning with the span, the other target designed.
    let outcome = bound_run(&src, Some(&genomes), true).unwrap();
    assert_eq!(outcome.status, upl_exec::Status::Partial);
    let d = outcome
        .notes
        .iter()
        .find(|d| d.code == bind::NOTE_SKIPPED_TARGET)
        .expect("W0601");
    assert!(!d.is_error());
    assert_eq!(&src[d.span.start..d.span.end], "gene Gminus");
    assert_eq!(outcome.summary["inputs"]["valid_targets"][0], "GPLUS");
    assert!(outcome.summary["targets"].get("Gminus").is_none());

    // A region past the end of its contig (only `genome` takes regions).
    let region = GENE_PROTOCOL
        .replace("  gene GPLUS\n  gene Gminus\n", "")
        .replace("mrna()", "genome()");
    let outcome = bound_run(&region, Some(&genomes), false).unwrap();
    let d = outcome
        .notes
        .iter()
        .find(|d| d.code == bind::OUT_OF_CONTIG)
        .expect("E0604");
    assert_eq!(
        &region[d.span.start..d.span.end],
        "region \"chr1:99901-100100\""
    );
    assert!(
        d.message.contains("after the end of `chr1` (100000 bases)"),
        "{}",
        d.message
    );
}

/// The reference itself: registry, entry, files. Nothing runs, nothing is written.
#[test]
fn the_reference_is_resolved_before_any_work() {
    let src = GENE_PROTOCOL.replace("  gene Gminus\n  region \"chr1:99901-100100\"\n", "");
    let code = |r: Result<upl_exec::Outcome, Vec<upl_syntax::Diagnostic>>| r.unwrap_err()[0].code;
    assert_eq!(code(bound_run(&src, None, false)), bind::NO_REGISTRY);
    let genomes = root().join("refs/genomes.yaml");
    let other = src.replace("reference synth", "reference hg38");
    let diagnostics = bound_run(&other, Some(&genomes), false).unwrap_err();
    assert_eq!(diagnostics[0].code, bind::UNKNOWN_REFERENCE);
    assert!(diagnostics[0].message.contains("synth, toy, optimizer"));

    let dir = std::env::temp_dir().join(format!("upl-exec-registry-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let registry = dir.join("genomes.yaml");
    std::fs::write(
        &registry,
        "synth:\n  fasta: missing.fa\n  gtf: missing.gtf\n",
    )
    .unwrap();
    assert_eq!(
        code(bound_run(&src, Some(&registry), false)),
        bind::REFERENCE_FILE
    );
    // A gzip-compressed FASTA is rejected with a message that says what to do.
    std::fs::write(dir.join("genome.fa.gz"), [0x1f, 0x8b, 8, 0, 0, 0, 0, 0]).unwrap();
    std::fs::write(
        &registry,
        "synth: {fasta: genome.fa.gz, gtf: missing.gtf}\n",
    )
    .unwrap();
    let diagnostics = bound_run(&src, Some(&registry), false).unwrap_err();
    assert_eq!(diagnostics[0].code, bind::REFERENCE_FILE);
    assert!(diagnostics[0].message.contains("compressed FASTA"));
    let _ = std::fs::remove_dir_all(&dir);

    // A good run records the reference in the summary and in the lock file.
    let outcome = bound_run(&src, Some(&genomes), false).unwrap();
    assert_eq!(outcome.status, upl_exec::Status::Ok);
    let reference = &outcome.summary["reference"];
    assert_eq!(reference["name"], "synth");
    for file in ["fasta", "gtf"] {
        assert_eq!(reference[file]["sha256"].as_str().unwrap().len(), 64);
        assert_eq!(reference[file]["checksum_scope"], "full");
        assert!(reference[file]["size"].as_u64().unwrap() > 0);
        assert_eq!(outcome.lock["reference"][file], reference[file]);
    }
    assert_eq!(outcome.lock["lock_version"], 2);
    assert_eq!(outcome.lock["plan"]["sha256"].as_str().unwrap().len(), 64);
    assert_eq!(
        outcome.lock["reference"]["transcripts"]["GPLUS"]["ids"][0],
        "GPLUS-201"
    );
    assert!(outcome.lock["compiler"]
        .as_str()
        .unwrap()
        .starts_with("uprobe-upl "));
    assert_eq!(outcome.lock_name(), "bound.lock.json");
    // The registry entry has `align_index`: understood (it has no effect here), no note.
    assert!(!outcome
        .notes
        .iter()
        .any(|d| d.code == bind::NOTE_IGNORED_KEYS));
    // An unknown key is noted, and the note says which keys are read.
    let dir = std::env::temp_dir().join(format!("upl-ref-keys-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let registry = dir.join("genomes.yaml");
    let refs = genomes.parent().unwrap().join("synth");
    std::fs::write(
        &registry,
        format!(
            "synth:\n  fasta: {0}/synth.fa\n  gtf: {0}/synth.gtf\n  align_index: [bowtie]\n  \
             jellyfish: true\n  source: ensembl\n  colour: blue\n",
            refs.display()
        ),
    )
    .unwrap();
    let outcome = bound_run(&src, Some(&registry), false).unwrap();
    let notes: Vec<&str> = outcome
        .notes
        .iter()
        .filter(|d| d.code == bind::NOTE_IGNORED_KEYS)
        .map(|d| d.message.as_str())
        .collect();
    assert_eq!(notes.len(), 1);
    assert!(notes[0].contains("`colour`") && notes[0].contains("`index_dir`"));
    // `source` (a record of `genome fetch`) is understood.
    assert!(
        notes[0].contains("key(s) `colour` are not read"),
        "{}",
        notes[0]
    );
    assert!(!notes[0].contains("`align_index`, ") && !notes[0].contains("used yet"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Aligner-based measurements are bound to their back end before anything runs: this
/// registry has no index, so the run stops on the program (not installed) or the index
/// (not built). With the native back end (the default) `kmer_count` needs neither.
#[test]
fn aligner_measurements_need_their_back_end() {
    let genomes = root().join("refs/genomes.yaml");
    let base = GENE_PROTOCOL.replace("  gene Gminus\n  region \"chr1:99901-100100\"\n", "");
    for (measure, backend, fails) in [
        (
            "mapped_genes(site, method: local, strand: sense)",
            upl_align::Backend::External,
            true,
        ),
        (
            "mapped_genes(site, method: local, strand: sense)",
            upl_align::Backend::Native,
            true,
        ),
        ("mapped_sites(site)", upl_align::Backend::External, true),
        ("mapped_sites(site)", upl_align::Backend::Native, true),
        ("kmer_count(site)", upl_align::Backend::External, true),
        ("kmer_count(site)", upl_align::Backend::Native, false),
    ] {
        let code = "E075";
        let src = base
            .replace("measure g = gc(site)", &format!("measure g = {measure}"))
            .replace("require g in 0.1 .. 0.9", "require g <= 5");
        let result = bound_run_on(&src, Some(&genomes), false, backend);
        if !fails {
            assert!(
                result.is_ok(),
                "{measure} on {backend:?}: {:?}",
                result.err()
            );
            continue;
        }
        let diagnostics = result.unwrap_err();
        assert!(
            diagnostics
                .iter()
                .all(|d| d.code.starts_with(code) && (d.code == "E0750" || d.code == "E0751")),
            "{diagnostics:?}"
        );
    }
}

/// Protocols whose `uprobe` table is not the table of U-Probe: (name, a text the difference
/// or the error contains). `compiler/spec/yaml.md` explains each.
const STRICT_EXPECTED: &[(&str, &str)] = &[];

/// YAML mode: every protocol through the front end with the `uprobe` profile; the table
/// equals the golden TSV of U-Probe byte for byte, or but for last digits of floats.
#[test]
fn yaml_mode_uprobe_profile_writes_the_table_of_u_probe() {
    let dir = root();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("ref_corpus"))
        .unwrap()
        .filter_map(|e| {
            let p = e.unwrap().path();
            (p.extension()? == "yaml")
                .then(|| p.file_stem().unwrap().to_string_lossy().into_owned())
        })
        .collect();
    names.sort();
    let only = std::env::var("UPL_DIFF_ONLY").ok();
    let genomes = dir.join("refs/genomes.yaml");
    let mut tally = strict::Tally::default();
    for name in &names {
        if only.as_ref().is_some_and(|o| !name.contains(o.as_str())) {
            continue;
        }
        let golden_dir = dir.join("ref_golden").join(name);
        let golden = std::fs::read_to_string(golden_dir.join("probes.tsv")).ok();
        let meta: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(golden_dir.join("meta.json")).unwrap())
                .unwrap();
        let env = strict::Env {
            genomes: Some(&genomes),
            base: Some(&dir),
            cache: upl_ref::CacheMode::Dir(cache_dir()),
            continue_invalid: meta["args"]
                .as_array()
                .is_some_and(|a| a.iter().any(|v| v == "--continue-invalid")),
            threads: 1,
        };
        let ours = strict::uprobe_run(&dir.join("ref_corpus").join(format!("{name}.yaml")), &env);
        // A run U-Probe stops with an error writes no table: the same on both sides.
        let ours = match ours {
            Err(_) if golden.is_none() && meta["exit_code"] == 1 => Ok(None),
            other => other,
        };
        let expected = STRICT_EXPECTED.iter().find(|e| e.0 == name).map(|e| e.1);
        tally.record(name, golden.as_deref(), ours, expected);
    }
    tally.finish("reference-backed targets (tests/ref_corpus)");
}
