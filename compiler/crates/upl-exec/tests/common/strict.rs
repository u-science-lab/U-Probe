//! YAML mode of the differential suites: a protocol goes through the front end
//! (`upl_front::load`, no call of `migrate` here) and, with the `uprobe` profile, the table
//! is compared with the golden TSV of U-Probe byte for byte. A file that is not identical
//! must have the same header and the same text in every cell that is not a float; floats
//! must agree within [`FLOAT_TOLERANCE`] (last digits of a different summation order).

#![allow(dead_code)]

use std::path::Path;

pub const FLOAT_TOLERANCE: f64 = 1e-9;

pub enum Verdict {
    /// The same bytes (or no table on either side).
    Identical,
    /// Same header and rows; only floats differ, at most by this (relative to magnitude 1).
    FloatDigits(f64, usize, Vec<String>),
    Different(String),
}

pub fn verdict(golden: Option<&str>, ours: Option<&str>) -> Verdict {
    let (golden, ours) = match (golden, ours) {
        (None, None) => return Verdict::Identical,
        (Some(g), Some(o)) => (g, o),
        (g, _) => {
            return Verdict::Different(format!(
                "table: U-Probe {}, compiler {}",
                if g.is_some() { "written" } else { "none" },
                if g.is_some() { "none" } else { "written" }
            ))
        }
    };
    if golden == ours {
        return Verdict::Identical;
    }
    let (mut g, mut o) = (golden.lines(), ours.lines());
    let (gh, oh): (Vec<&str>, Vec<&str>) = (
        g.next().unwrap_or("").split('\t').collect(),
        o.next().unwrap_or("").split('\t').collect(),
    );
    if gh != oh {
        let at = gh
            .iter()
            .zip(&oh)
            .position(|(a, b)| a != b)
            .unwrap_or(gh.len().min(oh.len()));
        return Verdict::Different(format!(
            "header, column {}: U-Probe `{}`, compiler `{}` (U-Probe {:?}; compiler {:?})",
            at + 1,
            gh.get(at).unwrap_or(&"-"),
            oh.get(at).unwrap_or(&"-"),
            gh,
            oh
        ));
    }
    let (grows, orows): (Vec<&str>, Vec<&str>) = (g.collect(), o.collect());
    if grows.len() != orows.len() {
        return Verdict::Different(format!(
            "rows: U-Probe {}, compiler {}",
            grows.len(),
            orows.len()
        ));
    }
    let (mut worst, mut cells) = (0f64, 0usize);
    let mut columns: Vec<String> = Vec::new();
    for (row, (gl, ol)) in grows.iter().zip(&orows).enumerate() {
        if gl == ol {
            continue;
        }
        let (gc, oc): (Vec<&str>, Vec<&str>) = (gl.split('\t').collect(), ol.split('\t').collect());
        for (i, (a, b)) in gc.iter().zip(&oc).enumerate() {
            if a == b {
                continue;
            }
            let float = |c: &str| c.contains(['.', 'e']) && c.parse::<f64>().is_ok();
            match (a.parse::<f64>(), b.parse::<f64>()) {
                (Ok(x), Ok(y)) if float(a) && float(b) => {
                    let e = (x - y).abs() / x.abs().max(1.0);
                    if e > FLOAT_TOLERANCE {
                        return Verdict::Different(format!(
                            "column `{}`, row {}: U-Probe `{a}`, compiler `{b}`",
                            gh[i],
                            row + 1
                        ));
                    }
                    worst = worst.max(e);
                    cells += 1;
                    if !columns
                        .iter()
                        .any(|c| c.starts_with(&format!("{} (", gh[i])))
                    {
                        columns.push(format!("{} (row {}: `{a}` / `{b}`)", gh[i], row + 1));
                    }
                }
                _ => {
                    return Verdict::Different(format!(
                        "column `{}`, row {}: U-Probe `{a}`, compiler `{b}`",
                        gh[i],
                        row + 1
                    ))
                }
            }
        }
    }
    Verdict::FloatDigits(worst, cells, columns)
}

/// The UPL the front end checked for a YAML protocol read with the `upl` profile, and the
/// diagnostics of its translation (what the UPL-mode comparison of a suite runs).
pub fn front_upl(path: &Path) -> (Option<String>, Vec<upl_migrate::MDiag>) {
    let options = upl_front::Options {
        profile: Some(upl_front::Profile::Upl),
        ..upl_front::Options::default()
    };
    let source = upl_front::load(path, &options).expect("protocol readable");
    assert_eq!(source.format, upl_front::Format::Yaml);
    (source.upl.clone(), source.migration.clone())
}

thread_local! {
    /// The back end of the runs of this thread (`--backend`); external unless a test sets it.
    pub static BACKEND: std::cell::Cell<upl_align::Backend> =
        const { std::cell::Cell::new(upl_align::Backend::External) };
}

pub struct Env<'a> {
    pub genomes: Option<&'a Path>,
    pub base: Option<&'a Path>,
    pub cache: upl_ref::CacheMode,
    pub continue_invalid: bool,
    pub threads: usize,
}

/// Runs a YAML protocol with the `uprobe` profile through the front end: the table, or the
/// first error of the front end or the run.
pub fn uprobe_run(path: &Path, env: &Env) -> Result<Option<String>, String> {
    uprobe_table(path, env, false)
}

/// The raw table (`uprobe run --raw`) of a YAML protocol.
pub fn uprobe_raw(path: &Path, env: &Env) -> Result<Option<String>, String> {
    uprobe_table(path, env, true)
}

fn uprobe_table(path: &Path, env: &Env, raw: bool) -> Result<Option<String>, String> {
    let source =
        upl_front::load(path, &upl_front::Options::default()).map_err(|e| e.to_string())?;
    assert_eq!(source.profile, upl_front::Profile::Uprobe);
    let Some(protocol) = source.protocol() else {
        let shown = source.front(false);
        let first = shown.iter().find(|d| d.is_error());
        return Err(first.map_or("front end failed".into(), |d| {
            assert!(
                d.line_column().is_some()
                    || !d.path.is_empty()
                    || d.code == "M0001"
                    || d.code == "M0002",
                "{}: an error without a YAML position or path: {}",
                path.display(),
                d.message
            );
            format!("{}: {}", d.code, d.message)
        }));
    };
    let passes = source.passes(false);
    let plan = upl_plan::compile(protocol, passes.as_deref()).map_err(|e| format!("plan: {e}"))?;
    let spans = source.target_spans();
    let options = upl_exec::Options {
        genomes: env.genomes,
        base_dir: env.base,
        gtf_cache: env.cache.clone(),
        continue_invalid: env.continue_invalid,
        target_spans: &spans,
        threads: env.threads,
        raw,
        // As the command line sets it for the `uprobe` profile.
        build_missing: true,
        backend: BACKEND.with(|b| b.get()),
        ..upl_exec::Options::default()
    };
    let outcome = upl_exec::run(&plan, &options).map_err(|d| {
        d.iter()
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    let spec = upl_exec::uprobe::Spec {
        raw,
        ..source.uprobe_spec()
    };
    Ok(upl_exec::uprobe::table(&plan, &outcome, &spec))
}

/// The tally of a suite in YAML mode with the `uprobe` profile.
#[derive(Default)]
pub struct Tally {
    pub identical: usize,
    pub float_digits: usize,
    pub worst: f64,
    pub documented: usize,
    pub excluded: usize,
    pub failures: Vec<String>,
    pub lines: String,
}

impl Tally {
    /// Records one protocol. `expected`: the documented difference or exclusion of the
    /// protocol (a text its difference or error must contain), if it has one.
    pub fn record(
        &mut self,
        name: &str,
        golden: Option<&str>,
        ours: Result<Option<String>, String>,
        expected: Option<&str>,
    ) {
        let line = match (ours, expected) {
            (Err(e), Some(what)) if e.contains(what) => {
                self.excluded += 1;
                format!("excluded: {e}")
            }
            (Err(e), _) => {
                self.failures.push(format!("{name}: {e}"));
                format!("MISMATCH: {e}")
            }
            (Ok(table), expected) => match (verdict(golden, table.as_deref()), expected) {
                (Verdict::Identical, None) => {
                    self.identical += 1;
                    "byte-identical".to_string()
                }
                (Verdict::FloatDigits(worst, cells, columns), None) => {
                    self.float_digits += 1;
                    self.worst = self.worst.max(worst);
                    format!(
                        "identical but for the last digits of {cells} float(s) (largest relative difference {worst:e}) in {}",
                        columns.join(", ")
                    )
                }
                (Verdict::Different(d), Some(what)) if d.contains(what) => {
                    self.documented += 1;
                    format!("documented difference: {d}")
                }
                (Verdict::Different(d), _) => {
                    let short: String = d.chars().take(700).collect();
                    self.failures.push(format!("{name}: {short}"));
                    format!("MISMATCH: {short}")
                }
                (_, Some(what)) => {
                    self.failures.push(format!(
                        "{name}: listed as different (`{what}`) but matches"
                    ));
                    "MISMATCH: listed as different, but matches".to_string()
                }
            },
        };
        self.lines.push_str(&format!("{name:<36} {line}\n"));
    }

    pub fn finish(&self, suite: &str) {
        println!("{}", self.lines);
        let total = self.identical
            + self.float_digits
            + self.documented
            + self.excluded
            + self.failures.len();
        println!(
            "YAML mode, uprobe profile, {suite}: {total} protocols: {} byte-identical, {} identical but \
             for float last digits (largest relative difference {:e}, bound {FLOAT_TOLERANCE:e}), {} documented \
             difference, {} excluded",
            self.identical, self.float_digits, self.worst, self.documented, self.excluded
        );
        assert!(
            self.failures.is_empty(),
            "{} unexplained mismatch(es):\n{}",
            self.failures.len(),
            self.failures.join("\n")
        );
    }
}
