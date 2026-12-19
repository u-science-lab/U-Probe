//! `upl-migrate`: translation of U-Probe 0.7.0 protocol YAML into UPL.
//!
//! [`migrate`] reads a protocol, reproduces what 0.7.0 does with it (normalisation and
//! generated defaults of `uprobe/core/cli.py`, the fixed step order of
//! `uprobe/core/process/__init__.py`, the expression language of `gen/expression.py`) and
//! writes the UPL that means the same, following `compiler/spec/yaml-mapping.md`. Everything
//! that could not be carried over exactly is reported as a migration diagnostic (`M0001`...,
//! `compiler/spec/diagnostics.md`) with the YAML path and line.
//!
//! The output is canonical UPL: the text is generated, printed by the formatter of
//! `upl-syntax` and checked by `upl-check`; a result that does not check is not returned.
//!
//! ```
//! let yaml = "
//! genome: hg38
//! targets: [GAPDH]
//! encoding: {}
//! extracts: {target_region: {source: mRNA, length: 20}}
//! probes: {p: {template: '{b}', parts: {b: {expr: rc(target_region)}}}}
//! attributes: {gc: {target: target_region, type: gc_content}}
//! post_process: {filters: {gc: {condition: gc >= 0.4 & gc <= 0.6}}}
//! summary: {report_name: rna_report, attributes: [gc]}
//! ";
//! let m = upl_migrate::migrate(yaml, &upl_migrate::Options::default());
//! let upl = m.output.unwrap();
//! assert!(upl.contains("require gc in 0.4 .. 0.6"));
//! assert!(upl.contains("oligo p = rc(site)"));
//! ```

pub mod barcodes;
mod defaults;
mod migrate;
pub mod pattern;
mod post;
pub mod pyexpr;
pub mod yaml;

use serde::Serialize;

/// How much a diagnostic says about the translation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    /// The UPL means what 0.7.0 does; something was written out, renamed or dropped without
    /// effect on the design.
    Note,
    /// The construct was not translated exactly; the UPL needs review.
    Warning,
    /// The protocol could not be translated.
    Error,
}

/// A migration diagnostic.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MDiag {
    pub code: &'static str,
    pub severity: Severity,
    /// YAML path, dotted (`post_process.filters.tm1`).
    pub path: String,
    /// 1-based YAML line; 0 when the construct is absent from the file.
    pub line: usize,
    pub message: String,
}

/// Inputs besides the protocol text.
#[derive(Debug, Clone, Default)]
pub struct Options {
    /// The text of `genomes.yaml`, when given (`--genomes`).
    pub genomes: Option<String>,
    /// Translate for the `uprobe` output profile (YAML as a first-class input): every part of
    /// a probe gets a name (0.7.0 writes one column per part) and the automatic `tm_diff`
    /// column is always declared.
    pub uprobe: bool,
    /// `migrate --codebook`: when the per-target readout lists (`encoding.*.readouts`) are
    /// drawn from one readout set, also write that set as a `readouts` table, the lists as the
    /// words of a written codebook and the `codebook` (`spec/encoding.md` 4.5, 11). The probe
    /// expressions keep reading the encoding table.
    pub codebook: bool,
}

/// The columns 0.7.0 writes for the protocol, in its order, each with the UPL column that
/// holds the same values (the reverse of the `M0031` / `M0033` renames).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PyColumns {
    /// Layout parts: 0.7.0 name (`target_parts.<name>`) and UPL name (`site.<name>`).
    pub layout: Vec<(String, String)>,
    /// Probes and their parts, children before their parent (`probe.bind`, `probe`).
    pub probes: Vec<(String, String)>,
    /// Attributes in declaration order, generated ones included, then `tm_diff`.
    pub attributes: Vec<(String, String)>,
    /// `mapped_sites` attributes: 0.7.0 writes `<name>` (the sites) and `<name>_num`.
    pub mapped_sites: Vec<String>,
    /// Literal targets as written (0.7.0 keeps their case in its output).
    pub literals: Vec<(String, String)>,
    /// A probe or part reads `probe_index`: 0.7.0 then writes the `probe_index` column.
    pub probe_index: bool,
}

/// The result of a migration.
#[derive(Debug, Clone)]
pub struct Migration {
    /// Canonical UPL that passes `check`; `None` when the protocol could not be translated.
    pub output: Option<String>,
    pub diagnostics: Vec<MDiag>,
    /// The output exists and every diagnostic is a note.
    pub exact: bool,
    /// The source map: for each declaration, target and select step of `output`, the byte
    /// offset where it starts and the YAML path it was generated from, by offset. A span of
    /// the UPL belongs to the last entry at or before its start.
    pub origins: Vec<(usize, String)>,
    /// The 0.7.0 columns of the protocol.
    pub columns: PyColumns,
}

impl Migration {
    /// `{"output": ..., "diagnostics": [...], "exact": ...}`.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "output": self.output,
            "diagnostics": self.diagnostics,
            "exact": self.exact,
        })
    }

    /// The report as text, one diagnostic per line: `file:line: severity[code]: path: message`.
    pub fn render(&self, file: &str) -> String {
        let mut out = String::new();
        for d in &self.diagnostics {
            let severity = match d.severity {
                Severity::Note => "note",
                Severity::Warning => "warning",
                Severity::Error => "error",
            };
            let path = if d.path.is_empty() {
                String::new()
            } else {
                format!("{}: ", d.path)
            };
            out.push_str(&format!(
                "{file}:{}: {severity}[{}]: {path}{}\n",
                d.line, d.code, d.message
            ));
        }
        out
    }
}

pub use migrate::migrate;

/// The comment that carries a YAML path through the formatter (removed from the output).
pub(crate) const ORIGIN_MARK: &str = "//@origin ";

/// The migration diagnostic codes with their one-line meaning (`diagnostics.md`).
pub const CODES: &[(&str, &str)] = &[
    ("M0001", "the YAML cannot be read"),
    ("M0002", "the protocol is invalid in 0.7.0 as well"),
    ("M0003", "unknown key, ignored by 0.7.0"),
    ("M0004", "generated block written out"),
    ("M0005", "default depends on the environment"),
    ("M0006", "legacy hybridization value written out"),
    (
        "M0007",
        "attribute hybridization override became a second conditions",
    ),
    (
        "M0008",
        "step stub, `enabled: false` or step without effect dropped",
    ),
    ("M0009", "`avoid_otp` dropped from an RNA protocol"),
    ("M0010", "step order made explicit"),
    (
        "M0011",
        "filter, sort key or summary column that is not a column",
    ),
    ("M0012", "expression that fails at run time in 0.7.0"),
    ("M0013", "encoding value that a typed table cannot hold"),
    ("M0014", "index-dependent attribute read before selection"),
    ("M0015", "`source: exon` written as `cds`"),
    ("M0016", "option ignored by 0.7.0 for this source"),
    ("M0017", "`gene_expression` named on every `mapped_genes`"),
    ("M0018", "automatic `tm_diff` column"),
    (
        "M0019",
        "`rna_dna_dg37` reads a sense sequence as the probe",
    ),
    ("M0020", "back-end and run settings dropped"),
    ("M0021", "`homogeneity` without `random_seed`"),
    ("M0022", "regular expression rewritten as a base pattern"),
    ("M0023", "regular expression without a base pattern"),
    ("M0024", "Python index or slice without a UPL form"),
    ("M0025", "expression without a UPL form"),
    ("M0026", "sequence text normalised or not a sequence"),
    ("M0027", "`blocks` attribute dropped"),
    ("M0028", "declared part `length` dropped"),
    ("M0029", "filter comparison that can never hold for a count"),
    ("M0030", "summary option without a UPL form"),
    ("M0031", "output column renamed"),
    (
        "M0032",
        "invalid `barcode_generation` or HTTP API keys dropped",
    ),
    ("M0033", "name changed to a UPL identifier"),
    ("M0034", "not expressible in UPL"),
    ("M0035", "`meta` entry kept as a header comment only"),
    ("M0036", "legacy `overlap` written as `step`"),
    ("M0037", "`genome` not carried: nothing reads a reference"),
    (
        "M0038",
        "targets reordered: genes and regions before literal sequences",
    ),
    ("M0039", "`mask` without `masked: drop` dropped"),
    ("M0099", "the generated UPL does not pass `check`"),
];
