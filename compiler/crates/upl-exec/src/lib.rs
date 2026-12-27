//! The executor of the U-Probe compiler: binds a design plan (`upl-plan`) to its reference
//! ([`bind`]: registry, FASTA, annotation, target validation, transcript selection), runs it
//! end to end, and writes `<name>_probes.tsv`, `summary.json` and `<name>.lock.json`.
//!
//! The interpreter walks [`upl_plan::Plan::schedule`] over one columnar candidate table
//! ([`table::Table`]). Native measurements are the kernels of `upl-seq`, evaluated once per
//! distinct sequence; external ones go to registered plugins (`upl-plugin`) in batches.
//! Every selection step reproduces the algorithm of U-Probe 0.7.0, including the NumPy
//! random stream and sort it relies on ([`npy`]); `tests/differential.rs` compares whole runs
//! with golden outputs of the Python implementation. Formats and codes:
//! `compiler/spec/summary.md`, `compiler/spec/diagnostics.md` (`E0740`-`E0747`).
//!
//! What cannot run (an alignment measurement without a reference, an external function that
//! asks for the reference) is reported by [`preflight`] before any work, one diagnostic per
//! node. `fold`, `cross_hybridization` and `isoform_coverage` are in [`optimise`].

pub mod align;
pub mod audit;
pub mod bind;
pub mod conditions;
pub mod design;
pub mod eval;
pub mod extcache;
pub mod external;
mod modify;
pub mod npy;
pub mod offtarget;
pub mod optimise;
mod output;
pub mod reference_check;
mod relax;
pub mod select;
pub mod subject;
pub mod table;
pub mod thermo;
pub mod uprobe;

use external::Plugins;
use std::path::{Path, PathBuf};
use std::time::Instant;
use table::Table;
use upl_plan::{Action, Op, Plan, Rows};
use upl_plugin::Registry;
use upl_syntax::{Diagnostic, Span};

/// Reserved: until the reference readers existed, a source other than `literal()`.
pub const UNSUPPORTED_SOURCE: &str = "E0740";
/// A built-in measurement this executor cannot evaluate.
pub const UNSUPPORTED_MEASURE: &str = "E0741";
/// A built-in select step this executor cannot run.
pub const UNSUPPORTED_STEP: &str = "E0742";
/// An external function with the flag `reference`: there is no bound reference to send.
pub const NEEDS_REFERENCE: &str = "E0743";
/// A build, measurement or filter failed while running.
pub const RUNTIME: &str = "E0744";
/// A plugin failed, broke the wire protocol, or reported an error under `on_error: fail`.
pub const PLUGIN_RUN: &str = "E0745";
/// A select step could not run on the candidates it received.
pub const STEP_FAILED: &str = "E0746";
/// The output files could not be written.
pub const OUTPUT: &str = "E0747";
/// A program of an alignment back end is not installed.
pub const MISSING_PROGRAM: &str = "E0750";
/// An index of the reference is not built.
pub const MISSING_INDEX: &str = "E0751";
/// An index was built from other reference files than the bound ones.
pub const STALE_INDEX: &str = "E0752";
/// A back-end program failed while running.
pub const BACKEND_FAILED: &str = "E0753";
/// The expression table of a `sample` cannot be used.
pub const EXPRESSION_TABLE: &str = "E0754";
/// A transcriptome index not built by this program names its records otherwise than
/// `<gene_id>_<transcript_id>` after the annotation (built from a plain transcriptome FASTA).
pub const RECORD_NAMES: &str = "E0755";
/// An index without a record of the files it was built from is older than them.
pub const NOTE_UNVERIFIED_INDEX: &str = "W0750";
/// The record names of a transcriptome index not built by this program could not be checked
/// (`bowtie-inspect` / `bowtie2-inspect` missing or failing).
pub const NOTE_UNCHECKED_RECORDS: &str = "W0752";
/// `--backend native` or `auto`, and `cross_hybridization(search: seeded)` (the default) runs
/// on blastn (`spec/cross-hybridization.md` 5). Until native-local it was also given for
/// Bowtie 2 local alignment, which now has an in-process back end.
pub const NOTE_EXTERNAL_ONLY: &str = "W0751";
/// `exempt: copies(...)` exempted no gene for a target whose candidates hit other genes.
pub const NOTE_NO_COPIES: &str = "W0756";
/// `isoform_coverage` on literal targets: nothing to evaluate.
pub const NOTE_NO_ISOFORMS: &str = "W0740";
/// Candidates removed by `on_error: drop`.
pub const NOTE_DROPPED: &str = "W0741";

/// Every code of this crate with its one-line title.
pub const CODES: &[(&str, &str)] = &[
    (
        UNSUPPORTED_SOURCE,
        "source or target kind not executable yet",
    ),
    (UNSUPPORTED_MEASURE, "measurement not executable"),
    (UNSUPPORTED_STEP, "select step not executable"),
    (
        NEEDS_REFERENCE,
        "external function needs the bound reference",
    ),
    (
        RUNTIME,
        "a build, measurement or filter failed while running",
    ),
    (PLUGIN_RUN, "a plugin failed while running"),
    (STEP_FAILED, "a select step failed while running"),
    (OUTPUT, "the output could not be written"),
    (MISSING_PROGRAM, "a back-end program is not installed"),
    (MISSING_INDEX, "an index of the reference is not built"),
    (
        STALE_INDEX,
        "an index does not belong to the bound reference",
    ),
    (BACKEND_FAILED, "a back-end program failed while running"),
    (
        EXPRESSION_TABLE,
        "the expression table of a sample cannot be used",
    ),
    (
        RECORD_NAMES,
        "the records of a transcriptome index do not name genes of the annotation",
    ),
    (
        NOTE_UNVERIFIED_INDEX,
        "an index of unknown origin is older than the reference",
    ),
    (
        NOTE_UNCHECKED_RECORDS,
        "the record names of a transcriptome index could not be checked",
    ),
    (
        NOTE_NO_COPIES,
        "`exempt: copies(...)` exempts no gene for a target",
    ),
    (
        NOTE_EXTERNAL_ONLY,
        "cross_hybridization runs on blastn although an in-process back end was asked",
    ),
    (NOTE_NO_ISOFORMS, "isoform_coverage has nothing to evaluate"),
    (NOTE_DROPPED, "candidates dropped by on_error: drop"),
];

/// Items per plugin request unless [`Options::batch_size`] says otherwise.
pub const DEFAULT_BATCH: usize = 5_000;

/// A failure while running: the run stops, `summary.json` has status `error`.
#[derive(Debug, Clone, PartialEq)]
pub struct RunError {
    pub code: &'static str,
    pub message: String,
}

impl RunError {
    pub fn new(code: &'static str, message: impl Into<String>) -> RunError {
        RunError {
            code,
            message: message.into(),
        }
    }
}

impl std::fmt::Display for RunError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "error[{}]: {}", self.code, self.message)
    }
}

impl std::error::Error for RunError {}

/// How a run ended; the exit codes are those of `uprobe run` 0.7.0.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Ok,
    /// Probes were designed, but a target has none or fewer than requested.
    Partial,
    NoProbes,
    /// No target gave a candidate window (0.7.0 `no_target_sequences`).
    NoWindows,
    /// Every target was invalid and skipped (0.7.0 `no_valid_targets`).
    NoValidTargets,
    Error,
}

impl Status {
    pub fn as_str(self) -> &'static str {
        match self {
            Status::Ok => "ok",
            Status::Partial => "partial",
            Status::NoProbes => "no_probes",
            Status::NoWindows => "no_target_sequences",
            Status::NoValidTargets => "no_valid_targets",
            Status::Error => "error",
        }
    }
    /// 0 `ok`/`partial`, 1 `error`, 3 no probes (2 is a usage error of the command line).
    pub fn exit_code(self) -> u8 {
        match self {
            Status::Ok | Status::Partial => 0,
            Status::Error => 1,
            Status::NoProbes | Status::NoWindows | Status::NoValidTargets => 3,
        }
    }
}

#[derive(Default)]
pub struct Options<'a> {
    /// The registry external functions resolve against; needed only when the plan calls one.
    pub registry: Option<&'a Registry>,
    /// Items per plugin request; 0 means [`DEFAULT_BATCH`].
    pub batch_size: usize,
    /// Progress lines (one per schedule step).
    pub log: Option<&'a dyn Fn(&str)>,
    /// The reference registry (`--genomes FILE`, a 0.7.0 `genomes.yaml`); needed when the
    /// protocol has gene or region targets.
    pub genomes: Option<&'a Path>,
    /// Skip targets that are not in the reference instead of stopping (`--continue-invalid`).
    pub continue_invalid: bool,
    /// Relative paths written in the protocol (`mask:`) are taken from this directory.
    pub base_dir: Option<&'a Path>,
    /// Where the cache of the parsed annotation lives.
    pub gtf_cache: upl_ref::CacheMode,
    /// The span of each target in the UPL source, for binding diagnostics.
    pub target_spans: &'a [Span],
    /// Threads of the alignment back ends (`--threads`); 0 means 1. Results do not depend on it.
    pub threads: usize,
    /// Where the back-end programs are (`UPL_TOOLS_DIR`, then `PATH`, when `None`).
    pub tools_dir: Option<&'a Path>,
    /// The raw table of `uprobe run --raw`: every candidate with every attribute and no
    /// `require` or select step applied; oligos that read `index` are built with the
    /// provisional number of the candidate (its number within its target in extraction
    /// order), as 0.7.0 builds them before post-processing.
    pub raw: bool,
    /// Build an index the plan needs and the reference lacks, where 0.7.0 keeps it, instead
    /// of stopping with `E0751` (`uprobe run` does so; `--build-missing`, and the default of
    /// the `uprobe` profile).
    pub build_missing: bool,
    /// Where temporary files go (the locus index of `kmer_count(scope: locus)`): the output
    /// directory of the run; the system's temporary directory when `None`.
    pub work_dir: Option<&'a Path>,
    /// The directory of the cache of external measurement results (`extern.md` 7); `None`:
    /// results are neither read from a cache nor written to one.
    pub plugin_cache: Option<&'a Path>,
    /// Lock verification (`uprobe-upl run --locked`, `compiler/spec/lock.md`): called before
    /// any window is cut, first as `("inputs", lock)` once the reference, the targets and the
    /// plugins are bound (the lock without `backends`), then as `("backends", {"backends":
    /// [...]})` once the back ends are bound. `Err`: the run stops with these diagnostics and
    /// nothing is computed.
    pub verify: Option<&'a VerifyHook<'a>>,
    /// Which implementation answers `mapped_genes(method: end_to_end)` and `kmer_count`
    /// (`--backend`); the in-process back ends by default. The tables do not depend on it.
    pub backend: upl_align::Backend,
}

/// See [`Options::verify`].
pub type VerifyHook<'a> = dyn Fn(&str, &serde_json::Value) -> Result<(), Vec<Diagnostic>> + 'a;

/// SHA-256 of `bytes`, lower-case hex: the hash of the lock file's `source` and `output`.
pub fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// SHA-256 of a plan, lower-case hex: `plan.sha256` of the lock file a run of this plan
/// writes (`compiler/spec/lock.md` 2), and `sha256` of `uprobe-upl plan --json`.
pub fn plan_sha256(plan: &Plan) -> String {
    output::plan_hash(plan)
}

/// The stem of the output files of a protocol: its name with anything but word characters,
/// dots and hyphens replaced by `_` (0.7.0 `_file_stem`). The lock file is
/// `<stem>.lock.json`, the table `<stem>_probes.tsv`.
pub fn file_stem(protocol: &str) -> String {
    let stem: String = protocol
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || matches!(c, '_' | '.' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let stem = stem.trim_start_matches('.');
    if stem.is_empty() { "probes" } else { stem }.to_string()
}

/// One row-removing or reordering step, for `summary.json`.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Stage {
    /// `require`, `measure`, or the step's function.
    pub step: String,
    /// The requirement texts of a filter, or the measurement's name.
    pub detail: Vec<String>,
    pub select: bool,
    pub before: usize,
    pub after: usize,
    pub per_target: Vec<usize>,
}

/// The result of a run.
#[derive(Debug, Clone)]
pub struct Outcome {
    pub protocol: String,
    pub status: Status,
    /// The content of `<name>_probes.tsv`; `None` when no probe was designed.
    pub tsv: Option<String>,
    /// The content of `summary.json`.
    pub summary: serde_json::Value,
    /// Run-time notes (`W0740`, `W0741`) and, after a failure, the error.
    pub notes: Vec<Diagnostic>,
    /// The final table (empty after a failure).
    pub table: Table,
    /// The content of `<name>.lock.json` (`compiler/spec/lock.md`).
    pub lock: serde_json::Value,
    /// Wall-clock seconds of the run by phase and schedule step (`timings.json`,
    /// `compiler/spec/summary.md`). Not reproducible: never part of the summary or the lock.
    pub timings: serde_json::Value,
    /// Raw runs (`Options::raw`): per filter condition, whether each candidate would pass it
    /// (the HTML report's filter diagnostics). Empty otherwise.
    pub filter_checks: Vec<FilterCheck>,
    /// The design-level oligos (`upl.md` 21): `None` for a plan without one, for a raw run
    /// and after a failure.
    pub design: Option<design::Built>,
    /// The plan declares design-level oligos: their table is this run's to write or remove.
    pub design_declared: bool,
}

/// What one filter condition of a raw run would keep.
#[derive(Debug, Clone, PartialEq)]
pub struct FilterCheck {
    /// The `require` declarations the condition comes from: text and span.
    pub requires: Vec<(String, Span)>,
    /// Per candidate `(target, candidate number)` of the table when the filter was reached:
    /// whether it passes.
    pub keeps: Vec<((usize, i64), bool)>,
}

impl Outcome {
    /// The name of the probes table: the protocol name with anything but word characters,
    /// dots and hyphens replaced by `_` (0.7.0 `_file_stem`), without a time stamp.
    pub fn tsv_name(&self) -> String {
        format!("{}_probes.tsv", self.stem())
    }

    /// The name of the lock file.
    pub fn lock_name(&self) -> String {
        format!("{}.lock.json", self.stem())
    }

    /// The name of the table of the design-level oligos.
    pub fn design_name(&self) -> String {
        design::file_name(&self.protocol)
    }

    fn stem(&self) -> String {
        file_stem(&self.protocol)
    }

    /// Writes `summary.json` and, when there are probes, the probes table into `dir`
    /// (created if missing). A probes table of an earlier run is removed when this run has
    /// none. Returns the files written.
    pub fn write(&self, dir: &Path) -> Result<Vec<PathBuf>, RunError> {
        self.write_table(dir, self.tsv.as_deref(), &self.tsv_name())
    }

    /// The probes table of a profile under its file name: `<protocol>_probes.tsv`, or with
    /// `stamp` (a time stamp) `<protocol>_<stamp>_probes.tsv` as 0.7.0 names it.
    pub fn table_name(&self, stamp: Option<&str>) -> String {
        match stamp {
            Some(stamp) => format!("{}_{stamp}_probes.tsv", self.stem()),
            None => self.tsv_name(),
        }
    }

    /// [`Outcome::write`] with the probes table given (the table of another output profile).
    pub fn write_table(
        &self,
        dir: &Path,
        table: Option<&str>,
        name: &str,
    ) -> Result<Vec<PathBuf>, RunError> {
        let fail = |what: &Path, e: std::io::Error| {
            RunError::new(OUTPUT, format!("cannot write {}: {e}", what.display()))
        };
        std::fs::create_dir_all(dir).map_err(|e| fail(dir, e))?;
        let mut written = Vec::new();
        let tsv = dir.join(name);
        match table {
            Some(text) => {
                std::fs::write(&tsv, text).map_err(|e| fail(&tsv, e))?;
                written.push(tsv);
            }
            None => {
                let _ = std::fs::remove_file(&tsv);
            }
        }
        if self.design_declared {
            let path = dir.join(self.design_name());
            match &self.design {
                Some(design) => {
                    std::fs::write(&path, &design.tsv).map_err(|e| fail(&path, e))?;
                    written.push(path);
                }
                None => {
                    let _ = std::fs::remove_file(&path);
                }
            }
        }
        let summary = dir.join("summary.json");
        std::fs::write(&summary, self.summary_text()).map_err(|e| fail(&summary, e))?;
        written.push(summary);
        let lock = dir.join(self.lock_name());
        if self.status == Status::Error {
            // A failed run has no result to pin: no lock, and none left from an earlier
            // run next to a summary that says `error` (as the tables above are removed).
            let _ = std::fs::remove_file(&lock);
        } else {
            std::fs::write(&lock, format!("{:#}\n", self.lock)).map_err(|e| fail(&lock, e))?;
            written.push(lock);
        }
        Ok(written)
    }

    pub fn summary_text(&self) -> String {
        format!("{:#}\n", self.summary)
    }
}

const NATIVE_MEASURES: &[&str] = &[
    "gc",
    "length",
    "base_fraction",
    "max_homopolymer",
    "max_tandem_repeat",
    "max_window_count",
    "tm",
    "rna_dna_dg37",
    "self_match",
    "spread",
    "arith",
    "lookup",
    "matches",
    "start",
    "end",
    "junction_distance",
    "junction_overhang",
    "nearest_junction",
    "duplex_dg",
    "hairpin_dg",
    "bound_fraction",
    "dimer_dg",
    "cross_dg",
    "cross_bound",
    "complex_fraction",
    "complex_dg",
    "complex_occupancy",
    "subject_mismatches",
    "subject_dg",
    "subject_bound",
];

const NATIVE_STEPS: &[&str] = &[
    "spacing",
    "take_evenly",
    "take_uniform",
    "take_best",
    "order",
    "isoform_coverage",
    "pool_limit",
    "avoid_clusters",
    "cross_hybridization",
    "dimer_limit",
    "offtarget_pool",
];

/// Everything in the plan this executor cannot run, one diagnostic per node, each naming the
/// node and what is missing. Empty: the plan can run (plugins are bound separately).
pub fn preflight(plan: &Plan) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let mut reported: Vec<String> = Vec::new();
    let mut measure = |m: &upl_plan::Measure, node: usize, out: &mut Vec<Diagnostic>| {
        let name = plan.columns[m.out].name.clone();
        if reported.contains(&name) {
            return;
        }
        if let Some(x) = &m.external {
            if m.needs_reference {
                reported.push(name.clone());
                out.push(Diagnostic::error(
                    NEEDS_REFERENCE,
                    plan.spans.column(&name),
                    format!(
                        "node {node}, measurement `{name}` (`{}.{}`): the function has the flag \
                         `reference`, and this executor binds no reference yet (missing: the \
                         reference object of the wire protocol)",
                        x.plugin, x.function
                    ),
                ));
            }
            return;
        }
        if NATIVE_MEASURES.contains(&m.function.as_str()) {
            return;
        }
        if align::MEASURES.contains(&m.function.as_str()) {
            if plan.reference.as_deref().is_none_or(|r| r == "none") {
                reported.push(name.clone());
                out.push(Diagnostic::error(
                    UNSUPPORTED_MEASURE,
                    plan.spans.column(&name),
                    format!(
                        "node {node}, measurement `{name}` (`{}`): not executable without a \
                         reference (missing: `reference NAME`, whose index the measurement \
                         searches)",
                        m.function
                    ),
                ));
            }
            return;
        }
        if m.function == "fold" {
            return;
        }
        let missing = "an implementation";
        reported.push(name.clone());
        out.push(Diagnostic::error(
            UNSUPPORTED_MEASURE,
            plan.spans.column(&name),
            format!(
                "node {node}, measurement `{name}` (`{}`): not executable yet (missing: \
                 {missing}); a registered plugin can provide it as an external measurement",
                m.function
            ),
        ));
    };
    for n in &plan.nodes {
        match &n.op {
            Op::Measure(m) => measure(m, n.id, &mut out),
            Op::Finalize(f) => f.measures.iter().for_each(|m| measure(m, n.id, &mut out)),
            Op::Select(s) => {
                if let Some(x) = &s.external {
                    if s.needs_reference {
                        out.push(Diagnostic::error(
                            NEEDS_REFERENCE,
                            plan.spans.step(&s.function),
                            format!(
                                "node {}, step `{}.{}`: the function has the flag `reference`, \
                                 and this executor binds no reference yet",
                                n.id, x.plugin, x.function
                            ),
                        ));
                    }
                } else if !NATIVE_STEPS.contains(&s.function.as_str()) {
                    let missing = "an implementation";
                    out.push(Diagnostic::error(
                        UNSUPPORTED_STEP,
                        plan.spans.step(&s.function),
                        format!(
                            "node {}, select step `{}`: not executable yet (missing: {missing}); \
                             a registered plugin can provide it as an external step",
                            n.id, s.function
                        ),
                    ));
                }
            }
            _ => {}
        }
    }
    out
}

/// Seconds rounded to the millisecond.
fn millis(seconds: f64) -> f64 {
    (seconds * 1000.0).round() / 1000.0
}

struct Run<'a> {
    bound: &'a bind::Bound,
    plan: &'a Plan,
    options: &'a Options<'a>,
    table: Table,
    plugins: Plugins,
    stages: Vec<Stage>,
    notes: Vec<Diagnostic>,
    windows: Vec<usize>,
    doing: String,
    /// The declaration the step that is running comes from (`Span::default()`: none).
    at: Span,
    /// The alignment back ends, when the plan has an alignment measurement.
    align: Option<align::Context>,
    /// RNAfold, blastn and the optimiser reports, when the plan needs them.
    programs: Option<optimise::Programs>,
    /// One object per schedule step run, for `timings.json`.
    timings: Vec<serde_json::Value>,
    /// The state of staged re-evaluation, in a protocol with `relax`.
    relax: Option<relax::State>,
    /// `summary.json` `relax`, once the levels have run.
    relax_report: Option<serde_json::Value>,
    /// `summary.json` `optimizer` entries of the steps that need no program (`homogeneity`
    /// of `take_uniform`).
    select_reports: serde_json::Map<String, serde_json::Value>,
    /// Raw runs: what each filter would keep (`Outcome::filter_checks`).
    filter_checks: Vec<FilterCheck>,
}

impl Run<'_> {
    fn log(&self, line: &str) {
        if let Some(log) = self.options.log {
            log(line);
        }
    }

    fn record(&mut self, step: &str, detail: Vec<String>, select: bool, before: usize) {
        self.stages.push(Stage {
            step: step.to_string(),
            detail,
            select,
            before,
            after: self.table.rows(),
            per_target: self.table.per_target(self.plan.targets.len()),
        });
    }

    /// Whether a level of `relax` or the replay after the levels is running: its steps are
    /// not stages of the summary.
    fn relaxing(&self) -> bool {
        self.relax.as_ref().is_some_and(|r| r.level > 0 || r.replay)
    }

    fn walk(&mut self) -> Result<Option<String>, RunError> {
        let plan = self.plan;
        let schedule = plan.schedule();
        let mut tsv = None;
        let Some(relax) = plan.relax.as_ref().filter(|_| !self.options.raw) else {
            self.walk_part(plan, &schedule, &mut tsv)?;
            self.table.settle();
            return Ok(tsv);
        };
        // The steps up to the end of `select`, then numbering and output.
        let cut = |steps: &[upl_plan::ScheduleStep]| {
            steps
                .iter()
                .position(|s| s.slot != upl_plan::Slot::Node || s.action == "emit")
                .unwrap_or(steps.len())
        };
        let (pre, post) = schedule.split_at(cut(&schedule));
        let targets = plan.targets.len();
        self.relax = Some(relax::State::default());
        self.walk_part(plan, pre, &mut tsv)?;
        self.table.settle();
        let mut kept = std::mem::take(&mut self.table);
        kept.relaxed = vec![0; kept.rows()];
        // Targets stay in the order the plan left them.
        let mut rank = vec![usize::MAX; targets];
        for t in &kept.target {
            if rank[*t] == usize::MAX {
                rank[*t] = rank.iter().filter(|r| **r != usize::MAX).count();
            }
        }
        let mut reached = vec![0usize; targets];
        let mut counts = vec![kept.per_target(targets)];
        for (k, level) in relax.levels.iter().enumerate() {
            let have = kept.per_target(targets);
            let short: Vec<bool> = (0..targets)
                .map(|t| (have[t] as i64) < relax.threshold[t] && self.windows[t] > 0)
                .collect();
            if !short.iter().any(|s| *s) {
                break;
            }
            let pinned: std::collections::HashMap<relax::Key, i64> = relax::keys(&kept)
                .into_iter()
                .zip(kept.relaxed.iter().copied())
                .filter(|((t, _), _)| short[*t])
                .collect();
            if let Some(state) = &mut self.relax {
                state.level = k + 1;
                state.short = short.clone();
                state.pinned = pinned.clone();
            }
            self.table = Table::new(level.plan.columns.len());
            let steps = level.plan.schedule();
            self.log(&format!(
                "relax level {}: {} target(s) below the count",
                k + 1,
                short.iter().filter(|s| **s).count()
            ));
            self.walk_part(&level.plan, &steps[..cut(&steps)], &mut tsv)?;
            self.table.settle();
            let mut fresh = std::mem::take(&mut self.table);
            let now = relax::keys(&fresh);
            if pinned.keys().any(|key| !now.contains(key)) {
                self.at = Span::default();
                return Err(RunError::new(
                    RUNTIME,
                    format!(
                        "relax level {}: a unit of an earlier level was not kept",
                        k + 1
                    ),
                ));
            }
            fresh.relaxed = now
                .iter()
                .map(|key| pinned.get(key).copied().unwrap_or(k as i64 + 1))
                .collect();
            let stay: Vec<bool> = kept.target.iter().map(|t| !short[*t]).collect();
            kept.retain(&stay);
            kept = relax::concat(kept, fresh);
            for t in 0..targets {
                if short[t] {
                    reached[t] = k + 1;
                }
            }
            counts.push(kept.per_target(targets));
        }
        for (t, r) in rank.iter_mut().enumerate() {
            if *r == usize::MAX {
                *r = targets + t;
            }
        }
        let mut order: Vec<usize> = (0..kept.rows()).collect();
        order.sort_by_key(|r| rank[kept.target[*r]]);
        kept.take(&order);
        self.table = kept;
        // `order` and `isoform_coverage` see the merged table.
        let replay: Vec<upl_plan::ScheduleStep> = pre
            .iter()
            .filter(|s| match plan.action(s) {
                Action::Select(step) => {
                    matches!(step.function.as_str(), "order" | "isoform_coverage")
                }
                _ => false,
            })
            .cloned()
            .collect();
        if let Some(state) = &mut self.relax {
            state.level = 0;
            state.replay = true;
        }
        self.walk_part(plan, &replay, &mut tsv)?;
        let state = self.relax.take().unwrap_or_default();
        let final_counts = self.table.per_target(targets);
        let per_target: serde_json::Map<String, serde_json::Value> = (0..targets)
            .map(|t| {
                let admitted: Vec<usize> = (0..=relax.levels.len())
                    .map(|k| {
                        (0..self.table.rows())
                            .filter(|r| {
                                self.table.target[*r] == t && self.table.relaxed[*r] == k as i64
                            })
                            .count()
                    })
                    .collect();
                // The highest level a unit of the final table comes from; `reached` may be
                // higher: a level that was evaluated and admitted nothing.
                let used = admitted.iter().rposition(|n| *n > 0).unwrap_or(0);
                (
                    plan.targets[t].name.clone(),
                    serde_json::json!({
                        "threshold": relax.threshold[t],
                        "level_reached": reached[t],
                        "level_used": used,
                        "final": final_counts[t],
                        "by_level": admitted,
                        "reached_threshold": final_counts[t] as i64 >= relax.threshold[t],
                    }),
                )
            })
            .collect();
        self.relax_report = Some(serde_json::json!({
            "threshold": relax.threshold_text,
            "levels": relax.levels.iter().enumerate().map(|(i, l)| serde_json::json!({
                "level": i + 1,
                "changes": l.changes.iter().map(|(now, _)| now.clone()).collect::<Vec<_>>(),
                "targets": (0..targets).filter(|t| reached[*t] > i)
                    .map(|t| plan.targets[t].name.clone()).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "targets": per_target,
            "measurements": { "computed": state.computed, "reused": state.reused },
        }));
        let _ = counts;
        self.walk_part(plan, post, &mut tsv)?;
        self.table.settle();
        Ok(tsv)
    }

    fn walk_part(
        &mut self,
        plan: &Plan,
        steps: &[upl_plan::ScheduleStep],
        tsv: &mut Option<String>,
    ) -> Result<(), RunError> {
        let batch = match self.options.batch_size {
            0 => DEFAULT_BATCH,
            n => n,
        };
        let protected: Vec<usize> = match &plan.nodes[0].op {
            Op::Extract(x) => Op::Extract(x.clone()).defines(),
            _ => Vec::new(),
        };
        let mut counts_noted = false;
        for step in steps {
            let step = step.clone();
            let started = Instant::now();
            let before = self.table.rows();
            let action = plan.action(&step);
            self.at = match action {
                Action::Extract(_) => plan.spans.column("site"),
                Action::Build(b) => plan.spans.column(&plan.columns[b.out].name),
                Action::Measure(m) => plan.spans.column(&plan.columns[m.out].name),
                Action::Filter(f) => f.requires.first().map(|r| r.span).unwrap_or_default(),
                Action::Select(s) => plan.spans.step(&s.function),
                // Numbering and writing the table come from no declaration.
                Action::AssignIndex(_) | Action::Emit(_) => Span::default(),
            };
            // Text written on demand (`table::Cells::Later`) is written now for the steps
            // that read whole text columns or hand the table on; rows removed before that
            // never get theirs.
            let reads_text = match action {
                Action::Emit(_) => true,
                Action::Measure(m) => m.external.is_some(),
                Action::Select(s) => {
                    s.external.is_some()
                        || matches!(s.function.as_str(), "pool_limit" | "avoid_clusters")
                }
                _ => false,
            };
            if reads_text {
                self.table.settle();
            }
            if !counts_noted
                && self.align.is_some()
                && matches!(action, Action::Filter(_) | Action::Select(_))
            {
                counts_noted = true;
                align::Context::note_undefined_counts(plan, &mut self.table);
            }
            match action {
                Action::Extract(x) => {
                    self.doing = "extract".into();
                    self.table = eval::extract(plan, x, self.bound)?;
                    if let Some(state) = self.relax.as_ref().filter(|r| r.level > 0) {
                        // A level evaluates only the targets still below their count.
                        let keep: Vec<bool> =
                            self.table.target.iter().map(|t| state.short[*t]).collect();
                        self.table.retain(&keep);
                    } else {
                        self.windows = self.table.per_target(plan.targets.len());
                        if let Some(ctx) = &mut self.align {
                            ctx.capture_coverage(plan, &self.table, x);
                        }
                    }
                }
                Action::Build(b) => {
                    self.doing = format!("build `{}`", plan.columns[b.out].name);
                    eval::build(plan, &mut self.table, b)?;
                }
                Action::Measure(m) => {
                    let name = plan.columns[m.out].name.clone();
                    self.doing = format!("measure `{name}`");
                    // With `relax`: only the rows without a value of an earlier walk.
                    let held = self
                        .relax
                        .as_mut()
                        .filter(|_| step.slot == upl_plan::Slot::Node)
                        .map(|state| state.before(&mut self.table, m.out));
                    let asked = self.table.rows();
                    if asked == 0 && held.as_ref().is_some_and(relax::Held::partial) {
                        // Every value is known.
                    } else {
                        let dropped = measure_any(
                            plan,
                            &mut self.table,
                            m,
                            &mut self.plugins,
                            self.programs.as_mut(),
                            self.align.as_mut(),
                            batch,
                        )?;
                        if m.external.is_some() && step.rows == Rows::Remove && !self.relaxing() {
                            self.record("measure", vec![name.clone()], false, before);
                        }
                        if let Some(d) = dropped {
                            self.notes.push(dropped_note(&name, m, &d, self.at));
                        }
                    }
                    if let (Some(state), Some(held)) = (self.relax.as_mut(), held) {
                        state.after(&mut self.table, m.out, held);
                    }
                }
                Action::Filter(f) if self.options.raw => {
                    // Not applied; what it would keep is recorded for the report's
                    // filter diagnostics, one condition at a time where the plan has them.
                    self.doing = "skipped (raw table)".into();
                    let items: Vec<(&upl_plan::Cond, Vec<&upl_plan::Require>)> = match &f.cond {
                        upl_plan::Cond::And(items) if items.len() == f.requires.len() => items
                            .iter()
                            .zip(f.requires.iter().map(|r| vec![r]))
                            .collect(),
                        cond => vec![(cond, f.requires.iter().collect())],
                    };
                    for (cond, requires) in items {
                        let keeps = (0..self.table.rows())
                            .map(|row| {
                                (
                                    (self.table.target[row], self.table.candidate[row]),
                                    eval::holds(plan, &self.table, cond, row),
                                )
                            })
                            .collect();
                        self.filter_checks.push(FilterCheck {
                            requires: requires.iter().map(|r| (r.text.clone(), r.span)).collect(),
                            keeps,
                        });
                    }
                }
                Action::Select(_) if self.options.raw => {
                    self.doing = "skipped (raw table)".into();
                }
                Action::Filter(f) => {
                    self.doing = "filter".into();
                    eval::filter(plan, &mut self.table, f);
                    let texts = f.requires.iter().map(|r| r.text.clone()).collect();
                    if !self.relaxing() {
                        self.record("require", texts, false, before);
                    }
                }
                Action::Select(s) => {
                    self.doing = format!("select step `{}`", s.function);
                    let mut added: Option<[table::Cells; 3]> = None;
                    // A level of `relax` keeps the units of the earlier levels.
                    let pinned: Option<Vec<bool>> =
                        self.relax.as_ref().filter(|r| r.level > 0).map(|state| {
                            relax::keys(&self.table)
                                .iter()
                                .map(|key| state.pinned.contains_key(key))
                                .collect()
                        });
                    let waits = self.relax.as_ref().is_some_and(|r| !r.replay);
                    let kept = if s.function == "isoform_coverage" && waits {
                        // Evaluated once, on the table the levels leave.
                        None
                    } else if let (Some(pinned), "spacing") = (&pinned, s.function.as_str()) {
                        Some(select::spacing_pinned(plan, &self.table, s, pinned)?)
                    } else if let (Some(pinned), "take_evenly") = (&pinned, s.function.as_str()) {
                        Some(select::take_evenly_pinned(plan, &self.table, s, pinned)?)
                    } else if let (Some(pinned), "take_best") = (&pinned, s.function.as_str()) {
                        Some(select::take_best(plan, &self.table, s, Some(pinned))?)
                    } else if s.external.is_some() {
                        Some(select::Kept {
                            rows: external::step(plan, &self.table, s, &mut self.plugins)?,
                            sites: None,
                            units: None,
                        })
                    } else {
                        match s.function.as_str() {
                            "spacing" => {
                                select::merge_transcripts(plan, &mut self.table, false);
                                Some(select::spacing(plan, &self.table, s)?)
                            }
                            "take_evenly" => {
                                select::merge_transcripts(plan, &mut self.table, true);
                                Some(select::take_evenly(plan, &self.table, s)?)
                            }
                            "take_uniform" => {
                                let (kept, report) = select::take_uniform(plan, &self.table, s)?;
                                self.select_reports.insert(
                                    "homogeneity".into(),
                                    serde_json::Value::Object(report),
                                );
                                Some(kept)
                            }
                            "take_best" => Some(select::take_best(plan, &self.table, s, None)?),
                            "order" => Some(select::order(&self.table, s)?),
                            "pool_limit" => Some(align::pool_limit(plan, &self.table, s)?),
                            "offtarget_pool" => {
                                let ctx = self.align.as_mut().ok_or_else(|| {
                                    RunError::new(
                                        BACKEND_FAILED,
                                        "the native index of the recall is not bound",
                                    )
                                })?;
                                Some(ctx.offtarget_pool(plan, &self.table, s)?)
                            }
                            "avoid_clusters" => {
                                let c = align::avoid_clusters(plan, &self.table, s)?;
                                added = Some([
                                    table::Cells::Int(c.on_target),
                                    table::Cells::Int(c.off_target),
                                    table::Cells::Num(c.ratio),
                                ]);
                                Some(c.kept)
                            }
                            "cross_hybridization" => {
                                let programs = self.programs.as_mut().ok_or_else(|| {
                                    RunError::new(BACKEND_FAILED, "blastn is not bound")
                                })?;
                                Some(programs.cross_hybridization(plan, &self.table, s)?)
                            }
                            "dimer_limit" => {
                                let programs = self.programs.as_mut().ok_or_else(|| {
                                    RunError::new(
                                        BACKEND_FAILED,
                                        "the thermodynamic model is not bound",
                                    )
                                })?;
                                Some(programs.dimer_limit(plan, &self.table, s)?)
                            }
                            "isoform_coverage" => {
                                if !plan.targets.iter().any(upl_plan::Target::annotated) {
                                    self.notes.push(Diagnostic::warning(
                                        NOTE_NO_ISOFORMS,
                                        self.at,
                                        "`isoform_coverage`: the targets have no transcript \
                                         definition; every target is reported as \
                                         `not_applicable`, as 0.7.0 does",
                                    ));
                                }
                                if let Some(programs) = self.programs.as_mut() {
                                    programs.isoform_coverage(plan, &self.table, s, self.bound);
                                }
                                None
                            }
                            other => {
                                return Err(RunError::new(
                                    STEP_FAILED,
                                    format!("the select step `{other}` is not available"),
                                ))
                            }
                        }
                    };
                    if let Some(mut kept) = kept {
                        if let Some(units) = kept.units.take() {
                            let annotated = self.table.sites.iter().any(Option::is_some);
                            kept.sites =
                                select::collapse_units(plan, &mut self.table, &units, &kept.rows);
                            if kept.sites.is_some() && !annotated {
                                self.table.sites_unfilled = true;
                            }
                        }
                        self.table.take(&kept.rows);
                        if let Some(cells) = added {
                            for (column, cells) in s.adds.iter().zip(cells) {
                                self.table.cols[*column] = Some(cells);
                            }
                        }
                        if let Some(sites) = kept.sites {
                            self.table.sites = sites;
                            // `spacing` and `take_evenly` name the site of every kept row.
                            if matches!(s.function.as_str(), "spacing" | "take_evenly") {
                                self.table.sites_unfilled = false;
                            }
                        }
                        // 0.7.0 `oligo_sites.settle`: the annotation exists only while a
                        // kept oligo has several sites.
                        if !self.table.sites.iter().flatten().any(|s| s.len() > 1) {
                            self.table.sites.iter_mut().for_each(|s| *s = None);
                        }
                        if self.table.sites.iter().all(Option::is_none) {
                            self.table.sites_unfilled = false;
                        }
                        if !self.relaxing() {
                            self.record(&s.function, Vec::new(), true, before);
                        }
                    }
                }
                Action::AssignIndex(column) => {
                    self.doing = "number the units".into();
                    self.table.provisional_index = self.options.raw;
                    let index = if self.options.raw {
                        self.table.candidate.iter().map(|c| Some(*c)).collect()
                    } else {
                        select::assign_index(plan, &self.table)
                    };
                    self.table.cols[column] = Some(table::Cells::Int(index));
                }
                Action::Emit(e) => {
                    self.doing = "emit".into();
                    modify::annotate(plan, &mut self.table, &e.oligos)?;
                    *tsv = (self.table.rows() > 0).then(|| output::tsv(plan, &self.table, e));
                }
            }
            let seconds = started.elapsed().as_secs_f64();
            let parts = self
                .align
                .as_mut()
                .map(align::Context::take_parts)
                .unwrap_or_default();
            self.log(&format!(
                "{:>3} {:<12} {:<28} rows {} -> {}  {seconds:.3} s",
                step.seq,
                step.action,
                self.doing,
                before,
                self.table.rows()
            ));
            if !parts.is_empty() {
                let listed: Vec<String> = parts
                    .iter()
                    .map(|(name, s)| format!("{name} {s:.3}"))
                    .collect();
                self.log(&format!("{:17}({} s)", "", listed.join(", ")));
            }
            let cache_use = self.plugins.cache.take_last();
            if let Some(used) = &cache_use {
                self.log(&format!("{:17}({})", "", used.line()));
            }
            let mut entry = serde_json::json!({
                "seq": step.seq, "action": step.action, "step": self.doing,
                "rows_before": before, "rows_after": self.table.rows(),
                "seconds": millis(seconds),
            });
            if !parts.is_empty() {
                entry["parts"] = serde_json::Value::Object(
                    parts
                        .iter()
                        .map(|(name, s)| (name.to_string(), serde_json::json!(millis(*s))))
                        .collect(),
                );
            }
            if let Some(used) = &cache_use {
                entry["cache"] = used.json();
            }
            self.timings.push(entry);
            if step.action != "emit" {
                for c in 0..self.table.cols.len() {
                    if !step.alive.contains(&c) && !protected.contains(&c) {
                        self.table.cols[c] = None;
                    }
                }
            }
        }
        Ok(())
    }
}

/// The plugins the plan calls, bound to the registry, with their result cache opened.
pub(crate) fn bind_plugins(plan: &Plan, options: &Options) -> Result<Plugins, Vec<Diagnostic>> {
    if external::plugin_names(plan).is_empty() {
        return Ok(Plugins::default());
    }
    let empty;
    let registry = match options.registry {
        Some(r) => r,
        None => {
            empty = Registry::load().map_err(|e| {
                vec![Diagnostic::error(
                    upl_check::codes::binding::PLUGIN_FAILED,
                    Span::default(),
                    format!("the plugin registry cannot be read: {e}"),
                )]
            })?;
            &empty
        }
    };
    let mut plugins = Plugins::bind(plan, registry)?;
    plugins.cache.open(options.plugin_cache);
    Ok(plugins)
}

/// Evaluates one measurement with the implementation that answers it: a plugin, the folding
/// back end, the alignment back ends or a native kernel. The one place `run` and `audit`
/// compute a measurement. Returns the rows an external measurement dropped (`on_error: drop`).
pub(crate) fn measure_any(
    plan: &Plan,
    table: &mut Table,
    m: &upl_plan::Measure,
    plugins: &mut Plugins,
    programs: Option<&mut optimise::Programs>,
    align: Option<&mut align::Context>,
    batch: usize,
) -> Result<Option<external::Dropped>, RunError> {
    if m.external.is_some() {
        external::measure(plan, table, m, plugins, batch)
    } else if m.function == "fold" {
        let programs = programs
            .ok_or_else(|| RunError::new(BACKEND_FAILED, "the folding back end is not bound"))?;
        programs.fold(plan, table, m).map(|()| None)
    } else if thermo::MEASURES.contains(&m.function.as_str()) {
        let programs = programs
            .ok_or_else(|| RunError::new(BACKEND_FAILED, "the thermodynamic model is not bound"))?;
        programs.thermo_measure(plan, table, m).map(|()| None)
    } else if subject::MEASURES.contains(&m.function.as_str()) {
        let programs =
            programs.ok_or_else(|| RunError::new(BACKEND_FAILED, "the subjects are not bound"))?;
        programs.subject_measure(plan, table, m).map(|()| None)
    } else if align::MEASURES.contains(&m.function.as_str()) {
        let ctx = align.ok_or_else(|| {
            RunError::new(BACKEND_FAILED, "the alignment back ends are not bound")
        })?;
        ctx.measure(plan, table, m).map(|()| None)
    } else {
        eval::measure(plan, table, m).map(|()| None)
    }
}

/// `W0741` for the rows an external measurement dropped.
pub(crate) fn dropped_note(
    name: &str,
    m: &upl_plan::Measure,
    d: &external::Dropped,
    at: Span,
) -> Diagnostic {
    Diagnostic::warning(
        NOTE_DROPPED,
        at,
        format!(
            "`{name}` (`{}`, `on_error: drop`): {} candidate(s) dropped; first message of the \
             plugin: {}",
            m.function, d.count, d.message
        ),
    )
}

/// Runs a plan. `Err`: the plan cannot run here (unsupported nodes, or plugins that do not
/// bind); nothing was computed. `Ok`: the run happened; a failure while running gives an
/// outcome with status `error`, whose summary names the step and the error.
pub fn run(plan: &Plan, options: &Options) -> Result<Outcome, Vec<Diagnostic>> {
    let run_started = Instant::now();
    let unsupported = preflight(plan);
    if !unsupported.is_empty() {
        return Err(unsupported);
    }
    let plugins = bind_plugins(plan, options)?;
    let inputs = bind::Inputs {
        genomes: options.genomes,
        continue_invalid: options.continue_invalid,
        base_dir: options.base_dir,
        gtf_cache: options.gtf_cache.clone(),
        target_spans: options.target_spans,
    };
    // Binding: the reference, the targets, the transcripts, the sequences to tile.
    let bind_started = Instant::now();
    let (bound, stopped) = match bind::bind(plan, &inputs) {
        Ok(bound) => (bound, None),
        Err(bind::Failure::Fatal(diagnostics)) => {
            plugins.shutdown();
            return Err(diagnostics);
        }
        Err(bind::Failure::Stopped {
            step,
            diagnostics,
            bound,
        }) => {
            // 0.7.0 reports no transcripts per target when the run stops before windows.
            let mut bound = *bound;
            bound.transcripts.iter_mut().for_each(|t| *t = None);
            (bound, Some((step, diagnostics)))
        }
    };
    // The design-level oligos need no reference and no window: they are built and checked
    // first, and an instance that fails a requirement stops the run here (`upl.md` 21.4).
    let design_declared = !plan.design.is_empty() && !options.raw;
    let mut design_built = None;
    let stopped = match stopped {
        None if design_declared => match design::run(plan, options) {
            Ok(built) => {
                design_built = Some(built);
                None
            }
            Err(design::Failure::Fatal(diagnostics)) => {
                plugins.shutdown();
                return Err(diagnostics);
            }
            Err(design::Failure::Unmet(diagnostics)) => Some((design::STEP, diagnostics)),
        },
        other => other,
    };
    if let (Some(log), Some(r)) = (options.log, &bound.reference) {
        log(&format!(
            "bound reference `{}`: {} sequence(s), {} gene(s){}, {} transcript(s); annotation {} in {:.3} s",
            r.name,
            r.contigs,
            r.genes,
            match r.unnamed_genes {
                0 => String::new(),
                n => format!(" ({n} without a name)"),
            },
            r.transcripts,
            if r.gtf_from_cache { "read from its cache" } else { "parsed" },
            r.gtf_seconds
        ));
    }
    let bind_seconds = bind_started.elapsed().as_secs_f64();
    if let (Some(verify), None) = (options.verify, &stopped) {
        let inputs = output::lock(plan, &bound, &plugins.identities);
        if let Err(diagnostics) = verify("inputs", &inputs) {
            plugins.shutdown();
            return Err(diagnostics);
        }
    }
    // Binding of the alignment back ends: programs installed, indexes built and fresh.
    let backends_started = Instant::now();
    let align = if stopped.is_some() {
        None
    } else {
        match align::Context::open(plan, &bound, options) {
            Ok(ctx) => ctx,
            Err(diagnostics) => {
                plugins.shutdown();
                return Err(diagnostics);
            }
        }
    };
    let programs = if stopped.is_some() {
        None
    } else {
        match optimise::Programs::open(plan, options.tools_dir, options.threads, options.backend) {
            Ok(mut p) => {
                if let Some(p) = p.as_mut() {
                    p.bind_subjects(&bound.subjects);
                }
                p
            }
            Err(diagnostics) => {
                plugins.shutdown();
                return Err(diagnostics);
            }
        }
    };
    let backends_seconds = backends_started.elapsed().as_secs_f64();
    if let (Some(verify), None) = (options.verify, &stopped) {
        let mut backends = align
            .as_ref()
            .and_then(|ctx| ctx.lock().as_array().cloned())
            .unwrap_or_default();
        if let Some(programs) = &programs {
            backends.extend(programs.lock());
        }
        if let Some(design) = &design_built {
            backends.extend(design.backends.iter().cloned());
        }
        let current = serde_json::json!({ "backends": backends });
        if let Err(diagnostics) = verify("backends", &current) {
            plugins.shutdown();
            return Err(diagnostics);
        }
    }
    let identities = plugins.identities.clone();
    let mut plugins = plugins;
    if let Some(r) = &bound.reference {
        plugins.cache.set_reference(&r.json());
    }
    let none_valid = !bound.invalid.is_empty() && bound.invalid.iter().all(|i| *i);
    let mut run = Run {
        bound: &bound,
        plan,
        options,
        table: Table::new(plan.columns.len()),
        plugins,
        stages: Vec::new(),
        notes: bound.notes.clone(),
        windows: Vec::new(),
        doing: String::new(),
        at: Span::default(),
        align,
        programs,
        timings: Vec::new(),
        relax: None,
        relax_report: None,
        select_reports: serde_json::Map::new(),
        filter_checks: Vec::new(),
    };
    let walk_started = Instant::now();
    let mut bind_diagnostics = Vec::new();
    let (result, ran) = match stopped {
        Some((step, diagnostics)) => {
            run.doing = step.to_string();
            let message = diagnostics
                .iter()
                .map(|d| d.message.clone())
                .collect::<Vec<_>>()
                .join("; ");
            let code = diagnostics.first().map_or(RUNTIME, |d| d.code);
            bind_diagnostics = diagnostics;
            (Err(RunError::new(code, message)), false)
        }
        None if none_valid => (Ok(None), false),
        None => (run.walk(), true),
    };
    let Run {
        table,
        plugins,
        stages,
        mut notes,
        windows,
        doing,
        at,
        align,
        programs,
        timings,
        relax_report,
        select_reports,
        filter_checks,
        ..
    } = run;
    let walk_seconds = walk_started.elapsed().as_secs_f64();
    let report_started = Instant::now();
    let mut plugins = plugins;
    let cache_report = plugins.cache.report();
    let cache_warnings = std::mem::take(&mut plugins.cache.warnings);
    plugins.shutdown();
    let error_free = result.is_ok();
    let (tsv, error) = match result {
        Ok(tsv) => (tsv, None),
        Err(e) => (None, Some((doing, e))),
    };
    let table = if error.is_some() {
        Table::new(plan.columns.len())
    } else {
        table
    };
    let mut outcome = Outcome {
        protocol: plan.protocol.clone(),
        status: Status::Error,
        tsv,
        summary: serde_json::Value::Null,
        notes: Vec::new(),
        table,
        lock: output::lock(plan, &bound, &identities),
        timings: serde_json::Value::Null,
        filter_checks,
        design: design_built.filter(|_| error_free),
        design_declared,
    };
    let file = outcome.tsv_name();
    let (status, summary) = output::summary(
        plan,
        &outcome.table,
        &stages,
        ran.then_some(windows.as_slice()),
        &notes,
        error.as_ref(),
        outcome.tsv.as_ref().map(|_| file.as_str()),
        &bound,
        &outcome.lock_name(),
    );
    if let Some((doing, e)) = error {
        if bind_diagnostics.is_empty() {
            // At the declaration the failing step comes from; none for a failure that
            // belongs to no declaration (writing the output).
            notes.push(Diagnostic::error(
                e.code,
                if e.code == OUTPUT {
                    Span::default()
                } else {
                    at
                },
                format!("{} (while running: {doing})", e.message),
            ));
        } else {
            // Binding errors keep their spans in the UPL source.
            notes.append(&mut bind_diagnostics);
        }
    }
    let mut summary = summary;
    outcome.lock["backends"] = serde_json::json!([]);
    if let Some(ctx) = &align {
        outcome.lock["backends"] = ctx.lock();
        notes.extend(ctx.notes.iter().cloned());
        let (seconds, calls) = ctx.external_seconds();
        summary["external_programs"] = serde_json::json!({
            "seconds": (seconds * 1000.0).round() / 1000.0, "calls": calls,
        });
        if let Some(report) = ctx.summary() {
            summary["off_targets"] = report;
        }
        if let Some(warnings) = summary["warnings"].as_array_mut() {
            warnings.extend(ctx.warnings.iter().cloned());
        }
    }
    if let Some(programs) = &programs {
        notes.extend(programs.notes.iter().cloned());
        if let Some(list) = outcome.lock["backends"].as_array_mut() {
            list.extend(programs.lock());
        }
        let (seconds, calls) = programs.external_seconds();
        if calls > 0 {
            let before = &summary["external_programs"];
            let total = before["seconds"].as_f64().unwrap_or(0.0) + seconds;
            let calls = before["calls"].as_u64().unwrap_or(0) + calls;
            summary["external_programs"] = serde_json::json!({
                "seconds": (total * 1000.0).round() / 1000.0, "calls": calls,
            });
        }
        if !programs.reports.is_empty() && error_free {
            if programs.reports.contains_key("isoform_coverage") {
                summary["inputs"]["isoform_coverage"] = serde_json::json!({
                    "scope": "all_annotated_transcripts",
                    "sequence_source": "reference_fasta_and_gtf",
                });
            }
            summary["optimizer"] = serde_json::Value::Object(programs.reports.clone());
        }
    }
    if let Some(backends) = outcome.lock["backends"].as_array() {
        for backend in backends {
            if let Some(stages) = backend["parameters"]["salt_by_stage"].as_object() {
                summary["thermo"]["salt_by_stage"][backend["backend"].as_str().unwrap()] =
                    serde_json::json!(stages);
            }
        }
    }
    if let Some(design) = &outcome.design {
        let name = outcome.design_name();
        if let Some(list) = outcome.lock["backends"].as_array_mut() {
            list.extend(design.backends.iter().cloned());
        }
        notes.extend(design.notes.iter().cloned());
        outcome.lock["design_oligos"] = serde_json::json!({
            "table": name,
            "sha256": sha256_hex(design.tsv.as_bytes()),
            "rows": design.rows.len(),
        });
        summary["design_oligos"] = design.summary.clone();
        summary["design_oligos"]["file"] = serde_json::json!(name);
        summary["output_files"]["design_oligos"] = serde_json::json!(name);
    }
    if !select_reports.is_empty() && error_free {
        if !summary["optimizer"].is_object() {
            summary["optimizer"] = serde_json::json!({});
        }
        if let Some(optimizer) = summary["optimizer"].as_object_mut() {
            optimizer.extend(select_reports);
        }
    }
    if let Some(report) = align
        .as_ref()
        .and_then(|ctx| ctx.offtarget_report())
        .filter(|_| error_free)
    {
        if !summary["optimizer"].is_object() {
            summary["optimizer"] = serde_json::json!({});
        }
        summary["optimizer"]["offtarget_pool"] = report.clone();
    }
    if let Some(report) = relax_report.filter(|_| error_free) {
        for (name, entry) in report["targets"].as_object().into_iter().flatten() {
            if summary["targets"][name].is_object() {
                summary["targets"][name]["relax_level_reached"] = entry["level_reached"].clone();
                summary["targets"][name]["relax_level_used"] = entry["level_used"].clone();
            }
        }
        summary["relax"] = report;
    }
    // After the summary: the cache is not part of the result.
    notes.extend(
        cache_warnings
            .into_iter()
            .map(|(code, message)| Diagnostic::warning(code, Span::default(), message)),
    );
    outcome.status = status;
    outcome.summary = summary;
    outcome.notes = notes;
    outcome.timings = serde_json::json!({
        "unit": "seconds (wall clock)",
        "threads": options.threads.max(1),
        "total": millis(run_started.elapsed().as_secs_f64()),
        "phases": {
            "bind_reference": millis(bind_seconds),
            "bind_backends": millis(backends_seconds),
            "schedule": millis(walk_seconds),
            "report": millis(report_started.elapsed().as_secs_f64()),
        },
        "steps": timings,
    });
    if !cache_report.is_null() {
        outcome.timings["plugin_cache"] = cache_report;
    }
    Ok(outcome)
}
