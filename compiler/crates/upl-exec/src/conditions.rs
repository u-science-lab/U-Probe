//! The condition sweep of `uprobe-upl conditions` (`compiler/spec/conditions.md`): a probe
//! set measured over a grid of hybridisation conditions (temperature, formamide, sodium,
//! probe concentration), with the executor's own measurements, and the grid point with the
//! widest margin recommended.
//!
//! **Measurements.** Per probe and grid point:
//!
//! - on-target: `bound_fraction` of `thermo.md` 11 ([`crate::thermo::occupancy`]: the perfect
//!   duplex of the binding region with its target, the binding region's DNA hairpin as
//!   competitor, the wash rule);
//! - off-target: the sites of the recall of `thermo.md` 12 and the load of `offtarget_load`
//!   ([`crate::align::recall::gene_terms`]), with the recall run once for the whole grid
//!   (section 4 of the specification);
//! - dimers: the bound fraction of the most stable DNA/DNA duplex of each pair of binding
//!   regions (or whole oligos), as `dimer_limit`;
//! - the oligo's hairpin (`hairpin_dg`).
//!
//! With an expression sample the off-target genes are weighted by their abundance relative to
//! the target's; the copies of a target are detected and reported, counted unless asked. The
//! grid varies the hybridisation with the wash fixed, or the wash with the hybridisation
//! fixed ([`Stage`]). The margin is a distance in C-equivalents ([`Axis::scale`]).
//!
//! **Formamide.** The formamide term of the model (Yilmaz 2012) is one constant per duplex at
//! given conditions, the same for every alignment, so the most stable duplex of two strands
//! does not depend on the formamide: duplex searches are run once per temperature and salt
//! (an *energy key*) at 0 % formamide, and the engine's formamide term at each grid point is
//! added (tested: `best_duplex` at any formamide equals the duplex at 0 % plus the term).

use crate::align::recall::{gene_terms, model_spec};
use crate::offtarget::{dg_threshold, recall_sets, RecallSet, Seeds, Work};
use crate::thermo::{hairpin, occupancy, par_map};
use std::collections::{BTreeMap, BTreeSet};
use upl_index::Index;
use upl_thermo::{bound_fraction, Conditions, Engine, Model, Spec, Target};

/// A grid axis that does not parse (`conditions.md` 7).
pub const INVALID_AXIS: &str = "E0840";
/// A grid value outside what the model accepts.
pub const OUT_OF_RANGE: &str = "E0841";
/// More grid points than [`MAX_POINTS`].
pub const GRID_TOO_LARGE: &str = "E0842";
/// A criterion outside its range.
pub const BAD_CRITERION: &str = "E0843";
/// Wash conditions that do not parse.
pub const BAD_WASH: &str = "E0844";
/// No grid point meets the criteria.
pub const NO_FEASIBLE: &str = "W0840";
/// The declared conditions lie outside the grid.
pub const DECLARED_OUTSIDE: &str = "W0841";
/// No off-target reference: the off-target criterion is not applied.
pub const NO_OFFTARGET: &str = "W0842";
/// The recall is truncated by the seed floor for some probes (`thermo.md` 12.4).
pub const TRUNCATED: &str = "W0843";
/// The binding region is the whole given sequence.
pub const WHOLE_SEQUENCE: &str = "W0844";
/// A sequence with letters outside `ACGT`: no value.
pub const NOT_ACGT: &str = "W0845";
/// The feasible region reaches the edge of the grid.
pub const AT_EDGE: &str = "W0846";
/// The expression sample cannot be used (unreadable, no listed gene, a genome reference).
pub const BAD_SAMPLE: &str = "E0845";
/// The wash sweep lacks the hybridisation it holds fixed, or varies the probe concentration.
pub const BAD_MODE: &str = "E0846";
/// Off-target genes absent from the sample: counted as not expressed.
pub const ABSENT_FROM_SAMPLE: &str = "W0847";
/// A target not expressed in the sample: its off-targets count at equal abundance.
pub const TARGET_NOT_EXPRESSED: &str = "W0848";
/// No point meets the criteria with the copies of a target counted, some would without.
pub const COPIES_DOMINATE: &str = "W0849";

/// The diagnostic codes of the sweep and their meaning.
pub const CODES: &[(&str, &str)] = &[
    (INVALID_AXIS, "a grid axis does not parse"),
    (OUT_OF_RANGE, "a grid value outside what the model accepts"),
    (GRID_TOO_LARGE, "too many grid points"),
    (BAD_CRITERION, "a criterion outside its range"),
    (BAD_WASH, "the wash conditions do not parse"),
    (BAD_SAMPLE, "the expression sample cannot be used"),
    (
        BAD_MODE,
        "the wash sweep lacks its fixed hybridisation or varies the probe concentration",
    ),
    (
        ABSENT_FROM_SAMPLE,
        "off-target genes absent from the sample count as not expressed",
    ),
    (
        TARGET_NOT_EXPRESSED,
        "a target not expressed in the sample: equal abundance",
    ),
    (
        COPIES_DOMINATE,
        "no point is feasible with the copies of a target counted",
    ),
    (NO_FEASIBLE, "no grid point meets the criteria"),
    (
        DECLARED_OUTSIDE,
        "the declared conditions lie outside the grid",
    ),
    (NO_OFFTARGET, "no off-target reference"),
    (TRUNCATED, "the recall is truncated by the seed floor"),
    (
        WHOLE_SEQUENCE,
        "the binding region is the whole given sequence",
    ),
    (NOT_ACGT, "a sequence with letters outside ACGT"),
    (AT_EDGE, "the feasible region reaches the edge of the grid"),
];

/// The most grid points of one sweep.
pub const MAX_POINTS: usize = 20_000;

/// The bound fraction from which a pair of oligos counts as a dimer (`dimer_limit`'s default
/// `max_bound`).
pub const DIMER_COUNTED: f64 = 0.01;

/// An error of the sweep's input: a code of [`CODES`] and a message.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepError {
    pub code: &'static str,
    pub message: String,
}

fn fail(code: &'static str, message: impl Into<String>) -> SweepError {
    SweepError {
        code,
        message: message.into(),
    }
}

/// The four axes of the grid, in the order of [`Grid::axes`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Axis {
    /// C.
    Temperature,
    /// % (v/v).
    Formamide,
    /// Na+, mM.
    Sodium,
    /// Probe concentration (per oligo), nM.
    Probe,
}

impl Axis {
    pub const ALL: [Axis; 4] = [
        Axis::Temperature,
        Axis::Formamide,
        Axis::Sodium,
        Axis::Probe,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Axis::Temperature => "temperature",
            Axis::Formamide => "formamide",
            Axis::Sodium => "sodium",
            Axis::Probe => "probe",
        }
    }

    pub fn unit(self) -> &'static str {
        match self {
            Axis::Temperature => "C",
            Axis::Formamide => "%",
            Axis::Sodium => "mM",
            Axis::Probe => "nM",
        }
    }

    /// The axis is measured in tenfold changes (decades) for the margin, not linearly.
    pub fn logarithmic(self) -> bool {
        matches!(self, Axis::Sodium | Axis::Probe)
    }

    /// The scale of the margin (`conditions.md` 5): C-equivalents per unit of the axis (per
    /// C, per % formamide, per tenfold of sodium or probe concentration), the shift of the
    /// model's on-target midpoint (theta = 0.5) per unit for 20- to 30-mers (midpoints 46-77
    /// C at 10 %, 390 mM, 2.6 nM): formamide 0.22-0.49 C per %, sodium 9-15 C per tenfold, probe 2-4 C per
    /// tenfold; rounded to a 20-mer's.
    pub fn scale(self) -> f64 {
        match self {
            Axis::Temperature => 1.0,
            Axis::Formamide => 0.4,
            Axis::Sodium => 11.0,
            Axis::Probe => 3.0,
        }
    }

    /// The position of a value on the margin's scale (C-equivalents).
    pub fn scaled(self, v: f64) -> f64 {
        if self.logarithmic() {
            self.scale() * v.max(1e-300).log10()
        } else {
            self.scale() * v
        }
    }

    /// A margin of `r` C-equivalents in the axis' units: C and % for temperature and
    /// formamide (plus or minus), a fold factor for sodium and probe (times or divided by).
    pub fn extent(self, r: f64) -> f64 {
        if self.logarithmic() {
            10f64.powf(r / self.scale())
        } else {
            r / self.scale()
        }
    }

    /// Whether `v` (in the axis unit) is a value the model accepts.
    fn check(self, v: f64) -> Result<(), String> {
        let ok = match self {
            Axis::Temperature => (0.0..=100.0).contains(&v),
            Axis::Formamide => (0.0..=100.0).contains(&v),
            Axis::Sodium => v > 0.0 && v <= 5000.0,
            Axis::Probe => v > 0.0 && v <= 1e6,
        };
        if ok {
            Ok(())
        } else {
            Err(match self {
                Axis::Temperature => format!("temperature {v} C is outside 0 .. 100 C"),
                Axis::Formamide => format!("formamide {v} % is outside 0 .. 100 %"),
                Axis::Sodium => format!("sodium {v} mM is outside (0, 5000] mM"),
                Axis::Probe => format!("probe concentration {v} nM is outside (0, 1e6] nM"),
            })
        }
    }
}

/// Parses one axis: `FROM:TO:STEP` (both ends included), a list `A,B,C`, or one value, in
/// the axis unit (a trailing unit, `C`, `%`, `mM`, `nM`, may be written). The values are
/// sorted and distinct.
pub fn parse_axis(text: &str, axis: Axis) -> Result<Vec<f64>, SweepError> {
    let what = axis.name();
    let number = |t: &str| -> Result<f64, SweepError> {
        let t = t.trim();
        let t = t.strip_suffix(axis.unit()).unwrap_or(t).trim();
        t.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| fail(INVALID_AXIS, format!("--{what}: `{t}` is not a number")))
    };
    let text = text.trim();
    if text.is_empty() {
        return Err(fail(INVALID_AXIS, format!("--{what}: no value")));
    }
    let mut values: Vec<f64> = if text.contains(':') {
        let parts: Vec<&str> = text.split(':').collect();
        if parts.len() != 3 {
            return Err(fail(
                INVALID_AXIS,
                format!("--{what}: `{text}` is not FROM:TO:STEP"),
            ));
        }
        let (from, to, step) = (number(parts[0])?, number(parts[1])?, number(parts[2])?);
        if step <= 0.0 {
            return Err(fail(
                INVALID_AXIS,
                format!("--{what}: the step of `{text}` must be above 0"),
            ));
        }
        if to < from {
            return Err(fail(
                INVALID_AXIS,
                format!("--{what}: `{text}` ends below its start"),
            ));
        }
        let count = ((to - from) / step + 1e-9).floor() as usize + 1;
        if count > MAX_POINTS {
            return Err(fail(
                GRID_TOO_LARGE,
                format!("--{what}: `{text}` has {count} values (at most {MAX_POINTS})"),
            ));
        }
        (0..count)
            .map(|i| ((from + i as f64 * step) * 1e9).round() / 1e9)
            .collect()
    } else {
        text.split(',')
            .map(number)
            .collect::<Result<Vec<f64>, SweepError>>()?
    };
    for v in &values {
        axis.check(*v)
            .map_err(|m| fail(OUT_OF_RANGE, format!("--{what}: {m}")))?;
    }
    values.sort_by(f64::total_cmp);
    values.dedup();
    Ok(values)
}

/// The grid: every combination of the axis values.
#[derive(Debug, Clone, PartialEq)]
pub struct Grid {
    /// C.
    pub temperature: Vec<f64>,
    /// %.
    pub formamide: Vec<f64>,
    /// mM.
    pub sodium: Vec<f64>,
    /// nM.
    pub probe: Vec<f64>,
    /// Fixed, mol/L.
    pub magnesium_m: f64,
    pub dntp_m: f64,
}

impl Grid {
    /// The values of an axis.
    pub fn values(&self, axis: Axis) -> &[f64] {
        match axis {
            Axis::Temperature => &self.temperature,
            Axis::Formamide => &self.formamide,
            Axis::Sodium => &self.sodium,
            Axis::Probe => &self.probe,
        }
    }

    pub fn len(&self) -> usize {
        Axis::ALL.iter().map(|a| self.values(*a).len()).product()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Checks the size of the grid.
    pub fn check(&self) -> Result<(), SweepError> {
        let n = self.len();
        if n == 0 {
            return Err(fail(INVALID_AXIS, "an axis of the grid has no value"));
        }
        if n > MAX_POINTS {
            return Err(fail(
                GRID_TOO_LARGE,
                format!("the grid has {n} points (at most {MAX_POINTS})"),
            ));
        }
        Ok(())
    }

    /// The position of point `i` on each axis ([`Axis::ALL`] order). Temperature varies
    /// fastest, then formamide, sodium, probe concentration.
    pub fn position(&self, mut i: usize) -> [usize; 4] {
        let mut out = [0; 4];
        for (k, a) in Axis::ALL.iter().enumerate() {
            let n = self.values(*a).len();
            out[k] = i % n;
            i /= n;
        }
        out
    }

    /// The point at a position.
    pub fn point(&self, pos: [usize; 4]) -> usize {
        let mut i = 0;
        for k in (0..4).rev() {
            i = i * self.values(Axis::ALL[k]).len() + pos[k];
        }
        i
    }

    /// The conditions of point `i`.
    pub fn conditions(&self, i: usize) -> Conditions {
        let p = self.position(i);
        Conditions {
            temperature_c: self.temperature[p[0]],
            formamide_pct: self.formamide[p[1]],
            monovalent_m: self.sodium[p[2]] * 1e-3,
            strand_m: self.probe[p[3]] * 1e-9,
            magnesium_m: self.magnesium_m,
            dntp_m: self.dntp_m,
        }
    }
}

/// The value of an axis in conditions, in the axis unit.
pub fn axis_value(c: &Conditions, axis: Axis) -> f64 {
    match axis {
        Axis::Temperature => c.temperature_c,
        Axis::Formamide => c.formamide_pct,
        Axis::Sodium => c.monovalent_m * 1e3,
        Axis::Probe => c.strand_m * 1e9,
    }
}

/// What a grid point must meet to be feasible (`conditions.md` 5). Uncalibrated defaults.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Criteria {
    /// A probe counts as bound at this on-target bound fraction.
    pub on_bound: f64,
    /// The fraction of a target's probes that must be bound.
    pub on_fraction: f64,
    /// The largest off-target ratio: expected probes on the worst off-target gene over
    /// expected probes on the target.
    pub max_off_ratio: f64,
    /// The largest dimer bound fraction of any pair of oligos.
    pub max_dimer: f64,
}

impl Default for Criteria {
    fn default() -> Self {
        Criteria {
            on_bound: 0.5,
            on_fraction: 0.8,
            max_off_ratio: 0.1,
            max_dimer: 0.1,
        }
    }
}

impl Criteria {
    pub fn dimers_pass(&self, dimer_max: f64) -> bool {
        dimer_max <= self.max_dimer + 1e-12
    }

    pub fn check(&self) -> Result<(), SweepError> {
        let unit = |v: f64| v > 0.0 && v <= 1.0;
        for (name, v) in [
            ("--on-bound", self.on_bound),
            ("--on-fraction", self.on_fraction),
            ("--max-off-ratio", self.max_off_ratio),
            ("--max-dimer", self.max_dimer),
        ] {
            if !unit(v) {
                return Err(fail(
                    BAD_CRITERION,
                    format!("{name}: {v} is outside (0, 100 %]"),
                ));
            }
        }
        Ok(())
    }
}

/// One probe of the sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepProbe {
    pub name: String,
    /// The target (gene) it is for; empty: none stated.
    pub target: String,
    /// The binding region, 5'->3' as synthesised (the reverse complement of an RNA site).
    pub binding: Vec<u8>,
    /// The whole oligo (dimers, hairpin).
    pub oligo: Vec<u8>,
}

/// The off-target reference: a native index and the gene of each record.
pub struct OffTargets<'a> {
    pub index: &'a Index,
    /// Both strands of the records are targets (a genome; DNA targets).
    pub genome: bool,
    /// The gene key of a record.
    pub gene_of: &'a dyn Fn(u32) -> String,
    /// The gene keys that are a target's own.
    pub own_keys: &'a dyn Fn(&str) -> BTreeSet<String>,
    /// Gene keys whose sites count neither as the target's nor as off-target (copies the
    /// user accepts, such as unexpressed pseudogenes; `--exempt`).
    pub exempt: &'a dyn Fn(&str) -> bool,
    /// The expression sample that weights the off-target genes (`conditions.md` 3.1); `None`:
    /// equal abundance. Transcriptome only.
    pub abundance: Option<Abundance<'a>>,
}

/// The values of an expression sample (TPM or any linear abundance): `None` for an
/// identifier the sample does not list.
pub struct Abundance<'a> {
    /// The sample is per transcript (else per gene).
    pub transcripts: bool,
    /// Per transcript: the value of a record's transcript.
    pub record: &'a dyn Fn(u32) -> Option<f64>,
    /// Per gene: the value of a gene key.
    pub gene: &'a dyn Fn(&str) -> Option<f64>,
    /// The abundance of a target (its gene, or the sum over its transcripts); `None`: not
    /// listed.
    pub target: &'a dyn Fn(&str) -> Option<f64>,
}

/// Which stage the grid varies (`conditions.md` 3.2); the other is held fixed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    Hybridisation,
    Wash,
}

/// Which strands the dimer criterion pairs (`conditions.md` 3).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Dimers {
    /// No dimers measured.
    None,
    /// The binding regions (default).
    Binding,
    /// The whole oligos (readouts, flanks).
    Whole,
}

/// The share of a target's probes that makes an off-target gene a copy of the target when
/// `Settings::copies` does not say (detection for the report; the copies are counted).
pub const COPY_SHARE: f64 = 0.5;

/// How the sweep measures.
#[derive(Debug, Clone)]
pub struct Settings {
    /// DNA duplex salt policy for both grid and fixed stages, including dimers.
    pub dna_salt: upl_thermo::SaltModel,
    /// The probe/target duplex model.
    pub target: Target,
    /// The stage the grid varies.
    pub stage: Stage,
    /// The other stage, held fixed: the wash when the hybridisation varies (optional), the
    /// hybridisation when the wash varies. Bound = min(theta at the point, theta here).
    pub fixed: Option<Conditions>,
    /// The occupancy floor of the off-target sites (`min_bound`).
    pub min_bound: f64,
    pub seeds: Seeds,
    pub criteria: Criteria,
    pub dimers: Dimers,
    /// Off-target genes on which at least this fraction of a target's probes have a site
    /// with at most [`COPY_MISMATCHES`] unpaired probe bases are copies of the target
    /// (pseudogenes, haplotype copies, transcripts that contain it): not counted by the
    /// criterion. `None`: copies are detected at [`COPY_SHARE`] and counted.
    pub copies: Option<f64>,
    /// Recall every grid point at its own threshold (as `offtarget_load` at those
    /// conditions) instead of once per temperature and salt at the loosest (`conditions.md`
    /// 4).
    pub exact_recall: bool,
    pub threads: usize,
}

/// One probe at one grid point.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ProbeAt {
    /// On-target bound fraction (`bound_fraction`, wash rule); NaN: not measurable.
    pub on: f64,
    /// `offtarget_load` of the probe; NaN without a reference.
    pub off_load: f64,
    /// The largest bound fraction of one off-target site.
    pub off_max: f64,
    /// The largest dimer bound fraction with an oligo of the set (itself included).
    pub dimer_max: f64,
    /// `hairpin_dg` of the oligo (kcal/mol, at most 0).
    pub hairpin_dg: f64,
}

/// One target at one grid point.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct TargetAt {
    pub target: String,
    pub probes: usize,
    pub on_median: f64,
    /// The fraction of the target's probes bound at `on_bound` or more.
    pub on_fraction: f64,
    /// Expected probes bound per target molecule: the sum of the on-target fractions.
    pub signal: f64,
    /// The off-target load of the target's probes as one pool (`offtarget_load` over the
    /// pooled sites): expected probes bound to off-target molecules, summed over genes; with a
    /// sample, each gene weighted by its abundance relative to the target's. As the criterion
    /// counts it (copies included unless `Settings::copies`).
    pub off_load: f64,
    /// The largest per-gene term of `off_load`: expected probes on one molecule of the worst
    /// off-target gene (with a sample: on its molecules per target molecule), and that gene.
    pub off_worst: f64,
    pub off_worst_gene: Option<String>,
    /// The worst gene is a copy of the target.
    pub off_worst_copy: bool,
    /// `off_worst / signal` (NaN without a reference; infinite without signal): the
    /// criterion's.
    pub off_ratio: f64,
    /// The ratio with the copies of the target counted, and without them (the worst gene
    /// that is not a copy); one of them is `off_ratio`.
    pub off_ratio_copies: f64,
    pub off_ratio_no_copies: f64,
    pub off_worst_gene_no_copies: Option<String>,
    /// The criteria this target fails here: `on`, `off`.
    pub fails: Vec<&'static str>,
}

/// One grid point (or the declared conditions).
#[derive(Debug, Clone, PartialEq)]
pub struct Point {
    pub conditions: Conditions,
    pub probes: Vec<ProbeAt>,
    pub targets: Vec<TargetAt>,
    /// The largest dimer bound fraction of the set, and the pairs at [`DIMER_COUNTED`] or more.
    pub dimer_max: f64,
    pub dimer_pairs: usize,
    pub feasible: bool,
    /// Feasible with the copies of the targets not counted.
    pub feasible_no_copies: bool,
    /// Feasible: the margin, C-equivalents (`conditions.md` 5): the distance, in the scaled
    /// maximum norm, to the nearest infeasible grid cell or the grid's edge.
    pub radius: Option<f64>,
}

/// The contiguous feasible run of one axis through the recommended point.
#[derive(Debug, Clone, PartialEq)]
pub struct Range {
    pub axis: Axis,
    pub low: f64,
    pub high: f64,
    /// The run reaches the lowest or highest value of the grid on this axis.
    pub at_low_edge: bool,
    pub at_high_edge: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Recommendation {
    pub point: usize,
    /// The margin, C-equivalents ([`Axis::extent`] converts it per axis).
    pub radius: f64,
    /// The largest margin of the grid, and the resolution within which margins are not told
    /// apart (`conditions.md` 5).
    pub widest: f64,
    pub resolution: f64,
    /// Per axis with more than one value: the distance along that axis alone to the nearest
    /// infeasible cell or the edge, C-equivalents (the tie-break of `conditions.md` 5).
    pub room: Vec<(Axis, f64)>,
    /// Per axis with more than one value.
    pub ranges: Vec<Range>,
    pub feasible_points: usize,
    /// Grid points feasible with the copies of the targets not counted.
    pub feasible_points_no_copies: usize,
}

/// What the recall did over the probes.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RecallStats {
    pub probes: usize,
    pub truncated: usize,
    pub diagonals: usize,
    pub windows: usize,
    /// Sites kept over all energy keys.
    pub sites: usize,
    pub energy_keys: usize,
    pub seconds: f64,
}

/// The result of a sweep.
#[derive(Debug, Clone)]
pub struct Sweep {
    pub grid: Grid,
    /// In grid order ([`Grid::position`]).
    pub points: Vec<Point>,
    /// The declared conditions, measured.
    pub declared: Option<Point>,
    /// The grid point nearest the declared conditions (per axis, the nearest value).
    pub declared_nearest: Option<usize>,
    /// Whether every value of the declared conditions lies inside the recommended ranges.
    pub declared_in_ranges: Option<bool>,
    pub recommended: Option<Recommendation>,
    pub recall: Option<RecallStats>,
    /// The targets, in first-seen order of the probes.
    pub targets: Vec<String>,
    /// Per target, the off-target genes detected as its copies (gene keys;
    /// `Settings::copies`, else [`COPY_SHARE`]); not counted only with `Settings::copies`.
    pub copies: Vec<(String, Vec<String>)>,
    /// Per target, its abundance in the sample (`None`: not listed); empty without a sample.
    pub abundance: Vec<(String, Option<f64>)>,
    /// Grid points feasible with the copies not counted.
    pub feasible_no_copies: usize,
    /// Notes: code and message.
    pub notes: Vec<(&'static str, String)>,
    pub seconds: f64,
}

/// An energy key: temperature and sodium (the duplex searches do not depend on formamide or
/// probe concentration; module documentation).
fn key_of(c: &Conditions) -> (u64, u64) {
    (c.temperature_c.to_bits(), c.monovalent_m.to_bits())
}

fn at_zero_formamide(c: &Conditions) -> Conditions {
    Conditions {
        formamide_pct: 0.0,
        ..*c
    }
}

fn engine<'m>(m: &'m Model, c: Conditions) -> Result<Engine<'m>, SweepError> {
    m.at(c).map_err(|e| fail(OUT_OF_RANGE, e.to_string()))
}

fn acgt(s: &[u8]) -> bool {
    !s.is_empty() && s.iter().all(|b| b"ACGT".contains(&b.to_ascii_uppercase()))
}

/// The kept sites of one probe under one energy key: record, forward, start, dG at 0 %
/// formamide, dG at the wash, perfect, and a near copy (every probe base paired but at most
/// [`COPY_MISMATCHES`]).
pub type KeySites = Vec<(u32, bool, u64, f64, f64, bool, bool)>;

/// The most unpaired probe bases of a site that makes its gene a copy of the target
/// (`Settings::copies`), as `mapped_genes(mismatches: 2)` of the smFISH templates.
pub const COPY_MISMATCHES: usize = 2;

/// Sweeps `grid` (and the `declared` hybridisation conditions, when given) over `probes`.
pub fn sweep(
    probes: &[SweepProbe],
    grid: &Grid,
    declared: Option<Conditions>,
    settings: &Settings,
    off: Option<&OffTargets>,
) -> Result<Sweep, SweepError> {
    let started = std::time::Instant::now();
    grid.check()?;
    settings.criteria.check()?;
    let threads = settings.threads.max(1);
    if settings.stage == Stage::Wash {
        if settings.fixed.is_none() {
            return Err(fail(
                BAD_MODE,
                "the wash sweep holds the hybridisation fixed: give it (--declared, or the \
                 protocol's conditions)",
            ));
        }
        if grid.probe.len() > 1 {
            return Err(fail(
                BAD_MODE,
                "the wash sweep takes one probe concentration (the hybridisation's)",
            ));
        }
    }
    if let Some(off) = off {
        if off.genome && off.abundance.is_some() {
            return Err(fail(
                BAD_SAMPLE,
                "an expression sample weights transcripts: not with a genome (DNA target)",
            ));
        }
    }
    let mut notes: Vec<(&'static str, String)> = Vec::new();
    // Every hybridisation condition measured: the grid, then the declared one.
    let mut conds: Vec<Conditions> = (0..grid.len()).map(|i| grid.conditions(i)).collect();
    if let Some(d) = declared {
        conds.push(d);
    }
    let mut keys: Vec<(u64, u64)> = conds.iter().map(key_of).collect();
    keys.sort_unstable();
    keys.dedup();
    let key_index = |c: &Conditions| keys.binary_search(&key_of(c)).expect("every key listed");
    let key_conds: Vec<Conditions> = keys
        .iter()
        .map(|k| {
            let c = conds
                .iter()
                .find(|c| key_of(c) == *k)
                .expect("a condition per key");
            at_zero_formamide(c)
        })
        .collect();

    let dna_spec = Spec {
        salt: settings.dna_salt,
        ..Spec::dna()
    };
    let on_model = Model::new(match settings.target {
        Target::Dna => dna_spec,
        Target::Rna => Spec::rna(),
    });
    let dna = Model::new(dna_spec);
    let off_model = Model::new(model_spec(settings.target));
    // Validate every condition once (the engines refuse what the equations do not accept).
    for c in conds.iter().chain(settings.fixed.iter()) {
        engine(&on_model, *c)?;
    }
    for p in probes {
        if !acgt(&p.binding) || !acgt(&p.oligo) {
            notes.push((
                NOT_ACGT,
                format!(
                    "probe `{}`: a letter outside ACGT; its values are undefined",
                    p.name
                ),
            ));
        }
    }

    // On-target bound fraction: the measurement itself, at every condition.
    let on: Vec<Vec<f64>> = {
        let wash = settings.fixed;
        let rows: Vec<Result<Vec<f64>, SweepError>> = par_map(&conds, threads, |c| {
            let e = engine(&on_model, *c)?;
            let d = engine(&dna, *c)?;
            let w = match wash {
                Some(w) => Some((engine(&on_model, w)?, engine(&dna, w)?)),
                None => None,
            };
            Ok(probes
                .iter()
                .map(|p| {
                    let first = occupancy(&e, &d, &p.binding, c, None).map(|x| x.0);
                    let theta = match (&w, first) {
                        (Some((ew, dw)), Some(t)) => {
                            occupancy(ew, dw, &p.binding, &wash.unwrap(), None).map(|x| t.min(x.0))
                        }
                        (_, first) => first,
                    };
                    theta.unwrap_or(f64::NAN)
                })
                .collect())
        });
        rows.into_iter().collect::<Result<_, _>>()?
    };
    // Hairpins of the oligos and of the binding regions, per energy key.
    let (hp_oligo, hp_binding): (Vec<Vec<f64>>, Vec<Vec<f64>>) = {
        let rows = par_map(&key_conds, threads, |c| {
            let d = dna.at(*c).expect("validated");
            let fold = |s: &[u8]| hairpin(&d, s).map_or(f64::NAN, |x| x.0);
            (
                probes.iter().map(|p| fold(&p.oligo)).collect::<Vec<_>>(),
                probes.iter().map(|p| fold(&p.binding)).collect::<Vec<_>>(),
            )
        });
        rows.into_iter().unzip()
    };
    let hp_binding_wash: Vec<f64> = match settings.fixed {
        Some(w) => {
            let d = engine(&dna, w)?;
            probes
                .iter()
                .map(|p| hairpin(&d, &p.binding).map_or(0.0, |x| x.0))
                .collect()
        }
        None => Vec::new(),
    };
    // The formamide term of every condition (module documentation).
    let fa: Vec<f64> = conds
        .iter()
        .map(|c| off_model.at(*c).expect("validated").formamide_dg())
        .collect();

    // Off-target sites: one recall per probe for every energy key.
    let mut recall: Option<RecallStats> = None;
    let mut sites: Vec<Vec<KeySites>> = Vec::new();
    let mut genes: BTreeMap<u32, String> = BTreeMap::new();
    let mut exempt: BTreeSet<u32> = BTreeSet::new();
    match off {
        None => notes.push((
            NO_OFFTARGET,
            "no off-target reference (--reference or --index): the off-target criterion is not \
             applied"
                .into(),
        )),
        Some(off) => {
            let t0 = std::time::Instant::now();
            // The loosest threshold of each key: the largest probe concentration and the
            // smallest formamide term among its conditions.
            // The declared conditions (and with `exact_recall` every grid point) have a set of
            // their own, at their exact threshold.
            let mut limits = vec![f64::NEG_INFINITY; keys.len()];
            let key_engines: Vec<Engine> = key_conds
                .iter()
                .map(|c| engine(&off_model, *c))
                .collect::<Result<_, _>>()?;
            let mut own_sets: Vec<(usize, f64)> = Vec::new();
            for (i, c) in conds.iter().enumerate() {
                let k = key_index(c);
                let t = dg_threshold(&key_engines[k], settings.min_bound, c.strand_m) - fa[i];
                if i < grid.len() {
                    limits[k] = limits[k].max(t);
                }
                if i >= grid.len() || settings.exact_recall {
                    own_sets.push((k, t));
                }
            }
            let mut sets: Vec<(usize, f64)> = limits.iter().copied().enumerate().collect();
            sets.extend(own_sets);
            let wash_engine = match settings.fixed {
                Some(w) => Some(engine(&off_model, w)?),
                None => None,
            };
            let (index, genome) = (off.index, off.genome);
            let per_probe: Vec<(Vec<KeySites>, Work)> = match (settings.stage, &wash_engine) {
                // The wash sweep: one recall at the fixed hybridisation's own threshold, every
                // site scored at every wash key (`conditions.md` 3.2).
                (Stage::Wash, Some(hyb)) => {
                    let h = settings.fixed.expect("checked");
                    let limit = dg_threshold(hyb, settings.min_bound, h.strand_m);
                    par_map(probes, threads, |p| {
                        recall_wash(
                            index,
                            hyb,
                            limit,
                            &key_engines,
                            &p.binding,
                            genome,
                            settings.seeds,
                        )
                    })
                }
                _ => par_map(probes, threads, |p| {
                    recall_grid(
                        index,
                        &key_engines,
                        wash_engine.as_ref(),
                        &sets,
                        &p.binding,
                        genome,
                        settings.seeds,
                    )
                }),
            };
            let mut stats = RecallStats {
                probes: probes.len(),
                energy_keys: keys.len(),
                ..RecallStats::default()
            };
            for (s, w) in per_probe {
                stats.truncated += usize::from(w.truncated);
                stats.diagonals += w.diagonals;
                stats.windows += w.windows;
                stats.sites += match settings.stage {
                    // The same sites under every key.
                    Stage::Wash => s.first().map_or(0, Vec::len),
                    Stage::Hybridisation => s.iter().map(Vec::len).sum::<usize>(),
                };
                for k in &s {
                    for site in k {
                        genes.entry(site.0).or_default();
                    }
                }
                sites.push(s);
            }
            if !off.genome {
                for (r, g) in genes.iter_mut() {
                    *g = (off.gene_of)(*r);
                    if (off.exempt)(g) {
                        exempt.insert(*r);
                    }
                }
            }
            stats.seconds = t0.elapsed().as_secs_f64();
            if stats.truncated > 0 {
                notes.push((
                    TRUNCATED,
                    format!(
                        "the recall is truncated by the seed floor for {} of {} probes \
                         (thermo.md 12.4): off-target loads are lower bounds",
                        stats.truncated, stats.probes
                    ),
                ));
            }
            recall = Some(stats);
        }
    }

    // Dimers: the most stable duplex of every pair of distinct strands (the binding regions,
    // or the whole oligos), per energy key.
    let mut distinct: Vec<Vec<u8>> = Vec::new();
    let mut oligo_of: Vec<Option<usize>> = Vec::new();
    for p in probes {
        let strand = match settings.dimers {
            Dimers::None => None,
            Dimers::Binding => Some(&p.binding),
            Dimers::Whole => Some(&p.oligo),
        };
        let Some(strand) = strand.filter(|s| acgt(s)) else {
            oligo_of.push(None);
            continue;
        };
        let s = strand.to_ascii_uppercase();
        let at = distinct.iter().position(|d| *d == s).unwrap_or_else(|| {
            distinct.push(s);
            distinct.len() - 1
        });
        oligo_of.push(Some(at));
    }
    let pairs: Vec<(usize, usize)> = (0..distinct.len())
        .flat_map(|i| (i..distinct.len()).map(move |j| (i, j)))
        .collect();
    // dimer_dg[key][pair] at 0 % formamide; the wash energy per pair.
    let mut dimer_dg: Vec<Vec<f64>> = Vec::new();
    let mut dimer_wash: Vec<f64> = Vec::new();
    if !pairs.is_empty() {
        let dg_of = |e: &Engine, (i, j): (usize, usize)| -> f64 {
            match e.best_duplex(&distinct[i], &distinct[j]) {
                Ok(Some(d)) => d.energy.dg,
                _ => f64::INFINITY,
            }
        };
        for c in &key_conds {
            let e = engine(&dna, *c)?;
            dimer_dg.push(par_map(&pairs, threads, |p| dg_of(&e, *p)));
        }
        if let Some(w) = settings.fixed {
            let e = engine(&dna, w)?;
            dimer_wash = par_map(&pairs, threads, |p| dg_of(&e, *p));
        }
    }

    // The targets, in first-seen order.
    let mut targets: Vec<String> = Vec::new();
    for p in probes {
        if !targets.contains(&p.target) {
            targets.push(p.target.clone());
        }
    }
    let own: Vec<BTreeSet<String>> = match off {
        Some(off) => targets.iter().map(|t| (off.own_keys)(t)).collect(),
        None => Vec::new(),
    };
    let target_of: Vec<usize> = probes
        .iter()
        .map(|p| targets.iter().position(|t| *t == p.target).expect("listed"))
        .collect();
    // Copies of a target (`conditions.md` 3): off-target genes on which at least the
    // fraction `copies` (else COPY_SHARE) of the target's probes have a site with at most
    // COPY_MISMATCHES unpaired probe bases, in any set. Always listed; not counted by the
    // criterion only with `copies`.
    let mut copies: Vec<(String, Vec<String>)> = Vec::new();
    let mut copy_genes: Vec<BTreeSet<String>> = vec![BTreeSet::new(); targets.len()];
    let fraction = settings.copies.unwrap_or(COPY_SHARE);
    if off.is_some_and(|o| !o.genome) {
        for (t, name) in targets.iter().enumerate() {
            let members: Vec<usize> = (0..probes.len()).filter(|p| target_of[*p] == t).collect();
            let mut count: BTreeMap<&String, usize> = BTreeMap::new();
            for p in &members {
                let hit: BTreeSet<&String> = sites[*p]
                    .iter()
                    .flatten()
                    .filter(|site| site.6)
                    .map(|site| &genes[&site.0])
                    .filter(|g| !own[t].contains(*g))
                    .collect();
                for g in hit {
                    *count.entry(g).or_insert(0) += 1;
                }
            }
            let found: Vec<String> = count
                .into_iter()
                .filter(|(_, n)| *n as f64 >= fraction * members.len() as f64)
                .map(|(g, _)| g.clone())
                .collect();
            if !found.is_empty() {
                copy_genes[t].extend(found.iter().cloned());
                copies.push((name.clone(), found));
            }
        }
    }

    // Expression weights (`conditions.md` 3.1): per recalled record its value (per transcript,
    // or its gene's), per target its abundance; a target without a positive abundance keeps
    // equal abundance.
    let mut abundance: Vec<(String, Option<f64>)> = Vec::new();
    let mut record_value: BTreeMap<u32, f64> = BTreeMap::new();
    let mut relative: Vec<Option<f64>> = vec![None; targets.len()];
    if let Some(a) = off.and_then(|o| o.abundance.as_ref()) {
        let mut absent: BTreeMap<usize, BTreeSet<&String>> = BTreeMap::new();
        let mut gene_value: BTreeMap<&String, Option<f64>> = BTreeMap::new();
        let mut hit: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); targets.len()];
        for (p, s) in sites.iter().enumerate() {
            hit[target_of[p]].extend(s.iter().flatten().map(|site| site.0));
        }
        for (r, g) in &genes {
            let v = if a.transcripts {
                (a.record)(*r)
            } else {
                *gene_value.entry(g).or_insert_with(|| (a.gene)(g))
            };
            record_value.insert(*r, v.unwrap_or(0.0));
            if v.is_none() && !exempt.contains(r) {
                for (t, keys) in own.iter().enumerate() {
                    if hit[t].contains(r) && !keys.contains(g) {
                        absent.entry(t).or_default().insert(g);
                    }
                }
            }
        }
        for (t, name) in targets.iter().enumerate() {
            let x = (a.target)(name);
            abundance.push((name.clone(), x));
            match x {
                Some(x) if x > 0.0 => relative[t] = Some(x),
                _ => notes.push((
                    TARGET_NOT_EXPRESSED,
                    format!(
                        "target `{name}` is {} in the sample: its off-target genes count at \
                         equal abundance",
                        if x.is_some() { "at 0" } else { "not listed" }
                    ),
                )),
            }
        }
        for (t, genes) in absent {
            if relative[t].is_none() {
                continue;
            }
            let shown: Vec<&str> = genes.iter().take(5).map(|g| g.as_str()).collect();
            notes.push((
                ABSENT_FROM_SAMPLE,
                format!(
                    "{} off-target gene(s) of `{}` are absent from the sample and count as not \
                     expressed ({}{})",
                    genes.len(),
                    targets[t],
                    shown.join(", "),
                    if genes.len() > shown.len() {
                        ", ..."
                    } else {
                        ""
                    }
                ),
            ));
        }
    }

    let ctx = PointCtx {
        probes,
        settings,
        on: &on,
        hp_oligo: &hp_oligo,
        hp_binding: &hp_binding,
        hp_binding_wash: &hp_binding_wash,
        fa: &fa,
        sites: &sites,
        genes: &genes,
        exempt: &exempt,
        off_genome: off.map(|o| o.genome),
        own: &own,
        copy_genes: &copy_genes,
        transcripts: off
            .and_then(|o| o.abundance.as_ref())
            .is_some_and(|a| a.transcripts),
        record_value: &record_value,
        relative: &relative,
        targets: &targets,
        target_of: &target_of,
        oligo_of: &oligo_of,
        pairs: &pairs,
        dimer_dg: &dimer_dg,
        dimer_wash: &dimer_wash,
    };
    let indices: Vec<usize> = (0..conds.len()).collect();
    let mut measured: Vec<Point> = par_map(&indices, threads, |&i| {
        // The recall set of a grid point is its key's; the declared conditions' is the last.
        let set = if settings.stage == Stage::Wash {
            // One recall at the fixed hybridisation, scored per wash key.
            key_index(&conds[i])
        } else if settings.exact_recall {
            keys.len() + i
        } else if i < grid.len() {
            key_index(&conds[i])
        } else {
            keys.len()
        };
        ctx.point(i, &conds[i], key_index(&conds[i]), set)
    });
    let declared_point = declared.map(|_| measured.pop().expect("measured last"));
    let mut points = measured;
    radii(grid, &mut points);
    let recommended = recommend(grid, &points, declared.as_ref());
    let feasible_no_copies = points.iter().filter(|p| p.feasible_no_copies).count();
    match &recommended {
        None => {
            notes.push((
                NO_FEASIBLE,
                "no grid point meets the criteria: no recommendation (see the curves for the \
                 nearest points)"
                    .into(),
            ));
            if feasible_no_copies > 0 && settings.copies.is_none() {
                let targets: Vec<&str> = copies.iter().map(|(t, _)| t.as_str()).collect();
                notes.push((
                    COPIES_DOMINATE,
                    format!(
                        "the copies of {} decide: {feasible_no_copies} grid point(s) would \
                         meet the criteria without them (listed under copies); --copies or \
                         --exempt leave them out when they are harmless (e.g. not expressed)",
                        targets.join(", ")
                    ),
                ));
            }
        }
        Some(r) => {
            for range in &r.ranges {
                if range.at_low_edge || range.at_high_edge {
                    notes.push((
                        AT_EDGE,
                        format!(
                            "the feasible {} range reaches the {} edge of the grid: widen \
                             --{}",
                            range.axis.name(),
                            if range.at_low_edge { "low" } else { "high" },
                            if range.axis == Axis::Probe {
                                "probe-conc"
                            } else {
                                range.axis.name()
                            }
                        ),
                    ));
                }
            }
        }
    }
    let (declared_nearest, declared_in_ranges) = match declared {
        Some(d) => {
            let mut pos = [0; 4];
            let mut outside = Vec::new();
            for (k, a) in Axis::ALL.iter().enumerate() {
                let v = axis_value(&d, *a);
                let vals = grid.values(*a);
                pos[k] = (0..vals.len())
                    .min_by(|x, y| (vals[*x] - v).abs().total_cmp(&(vals[*y] - v).abs()))
                    .expect("an axis has values");
                let (lo, hi) = (vals[0], vals[vals.len() - 1]);
                if v < lo - 1e-9 || v > hi + 1e-9 {
                    outside.push(format!("{} {} {}", a.name(), v, a.unit()));
                }
            }
            if !outside.is_empty() {
                notes.push((
                    DECLARED_OUTSIDE,
                    format!(
                        "the declared conditions lie outside the grid ({})",
                        outside.join(", ")
                    ),
                ));
            }
            let within = recommended.as_ref().map(|r| {
                r.ranges.iter().all(|range| {
                    let v = axis_value(&d, range.axis);
                    v >= range.low - 1e-9 && v <= range.high + 1e-9
                }) && Axis::ALL.iter().all(|a| {
                    r.ranges.iter().any(|x| x.axis == *a) || {
                        let c = grid.conditions(r.point);
                        (axis_value(&c, *a) - axis_value(&d, *a)).abs() < 1e-9
                    }
                })
            });
            (Some(grid.point(pos)), within)
        }
        None => (None, None),
    };
    Ok(Sweep {
        grid: grid.clone(),
        points,
        declared: declared_point,
        declared_nearest,
        declared_in_ranges,
        recommended,
        recall,
        targets,
        copies,
        abundance,
        feasible_no_copies,
        notes,
        seconds: started.elapsed().as_secs_f64(),
    })
}

/// The recall of one probe for several thresholds at once (section 4 of the specification):
/// `sets[j] = (k, limit)` asks for the sites at or below `limit` (kcal/mol, the formamide
/// term subtracted) under the off-target engine `keys[k]` (at 0 % formamide). Each set is
/// recalled with its own envelope (seed and target gap), as [`crate::offtarget::recall`]
/// would at that threshold, the seed search shared between sets of the same seed length.
/// `wash`: the engine of the wash, scoring the same windows. Per set, the sites kept.
pub fn recall_grid(
    index: &Index,
    keys: &[Engine],
    wash: Option<&Engine>,
    sets: &[(usize, f64)],
    probe: &[u8],
    genome: bool,
    seeds: Seeds,
) -> (Vec<KeySites>, Work) {
    let mut out: Vec<KeySites> = vec![Vec::new(); sets.len()];
    if !acgt(probe) {
        return (out, Work::default());
    }
    let probe = probe.to_ascii_uppercase();
    let engine_sets: Vec<Vec<&Engine>> = keys
        .iter()
        .map(|e| {
            let mut v = vec![e];
            if let Some(w) = wash {
                v.push(w);
            }
            v
        })
        .collect();
    // The sets with an envelope (a set no duplex of the probe reaches has no site).
    let mut asked: Vec<RecallSet> = Vec::new();
    let mut slot: Vec<usize> = Vec::new();
    for (j, &(k, limit)) in sets.iter().enumerate() {
        let Ok(env) = keys[k].envelope(&probe, limit, None) else {
            continue;
        };
        let proven = match seeds.mismatches {
            0 => env.seed,
            _ => env.window,
        };
        if let Some(proven) = proven {
            asked.push(RecallSet {
                engines: &engine_sets[k],
                dg_max: limit,
                proven,
                target_gap: env.target_gap,
            });
            slot.push(j);
        }
    }
    let (found, work) = recall_sets(index, &asked, &probe, genome, seeds);
    for (j, list) in slot.into_iter().zip(found) {
        out[j] = list
            .into_iter()
            .map(|s| {
                let wash_dg = s.dg.get(1).copied().unwrap_or(f64::INFINITY);
                let near = s.pairs + COPY_MISMATCHES >= probe.len();
                (
                    s.record, s.forward, s.start, s.dg[0], wash_dg, s.perfect, near,
                )
            })
            .collect();
    }
    (out, work)
}

/// The wash sweep's recall of one probe (`conditions.md` 3.2): the sites at or below `limit`
/// under the fixed hybridisation's engine `hyb` (its own threshold and envelope, as
/// [`crate::offtarget::recall`] at those conditions), each scored at every wash key
/// (`keys`, at 0 % formamide). Per key the same sites, with the key's energy first and the
/// hybridisation's second (the order of [`KeySites`]: the varying stage, then the fixed).
pub fn recall_wash(
    index: &Index,
    hyb: &Engine,
    limit: f64,
    keys: &[Engine],
    probe: &[u8],
    genome: bool,
    seeds: Seeds,
) -> (Vec<KeySites>, Work) {
    let mut out: Vec<KeySites> = vec![Vec::new(); keys.len()];
    if !acgt(probe) {
        return (out, Work::default());
    }
    let probe = probe.to_ascii_uppercase();
    let Ok(env) = hyb.envelope(&probe, limit, None) else {
        return (out, Work::default());
    };
    let proven = match seeds.mismatches {
        0 => env.seed,
        _ => env.window,
    };
    let Some(proven) = proven else {
        return (out, Work::default());
    };
    let engines: Vec<&Engine> = std::iter::once(hyb).chain(keys.iter()).collect();
    let set = RecallSet {
        engines: &engines,
        dg_max: limit,
        proven,
        target_gap: env.target_gap,
    };
    let (found, work) = recall_sets(index, &[set], &probe, genome, seeds);
    for s in found.into_iter().flatten() {
        let near = s.pairs + COPY_MISMATCHES >= probe.len();
        for (k, list) in out.iter_mut().enumerate() {
            list.push((
                s.record,
                s.forward,
                s.start,
                s.dg[1 + k],
                s.dg[0],
                s.perfect,
                near,
            ));
        }
    }
    (out, work)
}

/// What every point reads.
struct PointCtx<'a> {
    probes: &'a [SweepProbe],
    settings: &'a Settings,
    on: &'a [Vec<f64>],
    hp_oligo: &'a [Vec<f64>],
    hp_binding: &'a [Vec<f64>],
    hp_binding_wash: &'a [f64],
    fa: &'a [f64],
    sites: &'a [Vec<KeySites>],
    genes: &'a BTreeMap<u32, String>,
    exempt: &'a BTreeSet<u32>,
    off_genome: Option<bool>,
    own: &'a [BTreeSet<String>],
    /// Per target, the genes detected as its copies.
    copy_genes: &'a [BTreeSet<String>],
    /// The sample is per transcript.
    transcripts: bool,
    /// The sample's value of each recalled record (its transcript's or its gene's).
    record_value: &'a BTreeMap<u32, f64>,
    /// Per target, its abundance when the weights apply (a sample, a positive abundance).
    relative: &'a [Option<f64>],
    targets: &'a [String],
    target_of: &'a [usize],
    oligo_of: &'a [Option<usize>],
    pairs: &'a [(usize, usize)],
    dimer_dg: &'a [Vec<f64>],
    dimer_wash: &'a [f64],
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    match v.len() {
        0 => f64::NAN,
        n if n % 2 == 1 => v[n / 2],
        n => (v[n / 2 - 1] + v[n / 2]) / 2.0,
    }
}

/// `worst / signal`: NaN without a reference, infinite without signal and some load.
fn ratio(worst: f64, signal: f64) -> f64 {
    if worst.is_nan() {
        f64::NAN
    } else if signal > 0.0 {
        worst / signal
    } else if worst > 0.0 {
        f64::INFINITY
    } else {
        0.0
    }
}

impl PointCtx<'_> {
    /// The per-gene terms of a target's pooled per-record sums (`conditions.md` 3.1): without
    /// weights, per gene the largest summed theta of one of its transcripts; with a gene-level
    /// sample that term times the gene's value over the target's; with a transcript-level
    /// sample, per gene the sum over its transcripts of the summed theta times the
    /// transcript's value over the target's.
    fn terms(&self, t: usize, pooled: &BTreeMap<u32, f64>) -> BTreeMap<String, f64> {
        let gene = |r: u32| self.genes[&r].clone();
        match self.relative[t] {
            None => gene_terms(pooled, gene),
            Some(x) if self.transcripts => {
                let mut out: BTreeMap<String, f64> = BTreeMap::new();
                for (r, sum) in pooled {
                    *out.entry(gene(*r)).or_insert(0.0) += self.record_value[r] / x * sum;
                }
                out
            }
            Some(x) => {
                let mut value: BTreeMap<String, f64> = BTreeMap::new();
                for r in pooled.keys() {
                    value.insert(gene(*r), self.record_value[r]);
                }
                gene_terms(pooled, gene)
                    .into_iter()
                    .map(|(g, v)| {
                        let w = value[&g] / x;
                        (g, w * v)
                    })
                    .collect()
            }
        }
    }

    fn point(&self, i: usize, c: &Conditions, k: usize, set: usize) -> Point {
        let s = self.settings;
        let crit = s.criteria;
        let exclude_copies = s.copies.is_some();
        let theta = |dg: f64, hp: f64, at: &Conditions| {
            bound_fraction(dg, hp, at.temperature_c, at.strand_m)
        };
        let mut probes: Vec<ProbeAt> = self
            .probes
            .iter()
            .enumerate()
            .map(|(p, _)| ProbeAt {
                on: self.on[i][p],
                off_load: f64::NAN,
                off_max: f64::NAN,
                dimer_max: 0.0,
                hairpin_dg: self.hp_oligo[k][p],
            })
            .collect();
        // Off-target: the kept sites of each probe, own and off-target, and the pooled
        // per-record sums of each target (copies included; they are split at the target).
        let mut pooled: Vec<BTreeMap<u32, f64>> = vec![BTreeMap::new(); self.targets.len()];
        let mut pooled_genome = vec![0.0; self.targets.len()];
        if let Some(genome) = self.off_genome {
            for (p, probe_sites) in self.sites.iter().enumerate() {
                let t = self.target_of[p];
                let hp = self.hp_binding[k][p];
                let mut per_record: BTreeMap<u32, f64> = BTreeMap::new();
                let mut total = 0.0;
                let mut best = 0.0f64;
                let mut designed = false;
                for &(record, _, _, dg0, dg_wash, perfect, _) in &probe_sites[set] {
                    let mut th = theta(dg0 + self.fa[i], hp, c);
                    if let Some(w) = &s.fixed {
                        th = th.min(theta(dg_wash, self.hp_binding_wash[p], w));
                    }
                    if th < s.min_bound || self.exempt.contains(&record) {
                        continue;
                    }
                    let mine = if genome {
                        let first = perfect && !designed;
                        designed |= first;
                        first
                    } else {
                        self.own[t].contains(&self.genes[&record])
                    };
                    if mine {
                        continue;
                    }
                    if !genome {
                        *pooled[t].entry(record).or_insert(0.0) += th;
                        if exclude_copies && self.copy_genes[t].contains(&self.genes[&record]) {
                            continue;
                        }
                    }
                    best = best.max(th);
                    total += th;
                    *per_record.entry(record).or_insert(0.0) += th;
                }
                let load = if genome {
                    pooled_genome[t] += total;
                    total
                } else {
                    gene_terms(&per_record, |r| self.genes[&r].clone())
                        .values()
                        .sum()
                };
                probes[p].off_load = load;
                probes[p].off_max = best;
            }
        }
        // Dimers.
        let mut dimer_max = 0.0f64;
        let mut dimer_pairs = 0usize;
        let mut per_oligo: BTreeMap<usize, f64> = BTreeMap::new();
        for (n, &(a, b)) in self.pairs.iter().enumerate() {
            let mut th = theta(self.dimer_dg[k][n] + self.fa[i], 0.0, c);
            if let Some(w) = &s.fixed {
                th = th.min(theta(self.dimer_wash[n], 0.0, w));
            }
            dimer_max = dimer_max.max(th);
            dimer_pairs += usize::from(th >= DIMER_COUNTED);
            for o in [a, b] {
                let e = per_oligo.entry(o).or_insert(0.0);
                *e = e.max(th);
            }
        }
        for (p, o) in self.oligo_of.iter().enumerate() {
            probes[p].dimer_max = o.and_then(|o| per_oligo.get(&o).copied()).unwrap_or(0.0);
        }
        // Targets.
        let mut targets = Vec::new();
        let dimers_pass = crit.dimers_pass(dimer_max);
        let mut feasible_no_copies = dimers_pass;
        for (t, name) in self.targets.iter().enumerate() {
            let mine: Vec<usize> = (0..probes.len())
                .filter(|p| self.target_of[*p] == t)
                .collect();
            let mut ons: Vec<f64> = mine.iter().map(|p| probes[*p].on).collect();
            let defined: Vec<f64> = ons.iter().copied().filter(|v| v.is_finite()).collect();
            let signal: f64 = defined.iter().sum();
            let bound = defined.iter().filter(|v| **v >= crit.on_bound).count();
            let on_fraction = bound as f64 / mine.len().max(1) as f64;
            // (load, worst, worst gene) with the copies counted and without them.
            type Off = (f64, f64, Option<String>);
            let (all, no_copies): (Off, Off) = match self.off_genome {
                None => ((f64::NAN, f64::NAN, None), (f64::NAN, f64::NAN, None)),
                Some(true) => {
                    let g = (pooled_genome[t], pooled_genome[t], None);
                    (g.clone(), g)
                }
                Some(false) => {
                    let terms = self.terms(t, &pooled[t]);
                    let summary = |copies: bool| -> Off {
                        let kept = terms
                            .iter()
                            .filter(|(g, _)| copies || !self.copy_genes[t].contains(*g));
                        let worst = kept
                            .clone()
                            .max_by(|a, b| a.1.total_cmp(b.1).then_with(|| b.0.cmp(a.0)));
                        (
                            kept.map(|(_, v)| *v).sum(),
                            worst.map_or(0.0, |w| *w.1),
                            worst.map(|w| w.0.clone()),
                        )
                    };
                    (summary(true), summary(false))
                }
            };
            let off_ratio_copies = ratio(all.1, signal);
            let off_ratio_no_copies = ratio(no_copies.1, signal);
            let (off_load, off_worst, off_worst_gene) = if exclude_copies {
                no_copies.clone()
            } else {
                all
            };
            let off_ratio = ratio(off_worst, signal);
            let on_fails = on_fraction + 1e-12 < crit.on_fraction;
            let mut fails = Vec::new();
            if on_fails {
                fails.push("on");
            }
            // NaN (no reference) fails nothing; infinite (no signal, some load) fails.
            if off_ratio > crit.max_off_ratio + 1e-12 {
                fails.push("off");
            }
            let off_fails_no_copies = off_ratio_no_copies > crit.max_off_ratio + 1e-12;
            feasible_no_copies &= !on_fails && !off_fails_no_copies;
            targets.push(TargetAt {
                target: name.clone(),
                probes: mine.len(),
                on_median: median(&mut ons),
                on_fraction,
                signal,
                off_load,
                off_worst,
                off_worst_copy: off_worst_gene
                    .as_ref()
                    .is_some_and(|g| self.copy_genes[t].contains(g)),
                off_worst_gene,
                off_ratio,
                off_ratio_copies,
                off_ratio_no_copies,
                off_worst_gene_no_copies: no_copies.2,
                fails,
            });
        }
        let feasible = targets.iter().all(|t| t.fails.is_empty()) && dimers_pass;
        Point {
            conditions: *c,
            probes,
            targets,
            dimer_max,
            dimer_pairs,
            feasible,
            feasible_no_copies,
            radius: None,
        }
    }
}

/// The grid on the margin's scale: per axis its values in C-equivalents ([`Axis::scaled`])
/// and the boundaries between the cells of neighbouring values (midpoints).
struct Scaled {
    u: Vec<Vec<f64>>,
}

impl Scaled {
    fn of(grid: &Grid) -> Scaled {
        Scaled {
            u: Axis::ALL
                .iter()
                .map(|a| grid.values(*a).iter().map(|v| a.scaled(*v)).collect())
                .collect(),
        }
    }

    /// The distance along axis `k` from the value `i` to the cell of the value `j`: 0 for the
    /// same value, else to the midpoint between `j` and its neighbour towards `i`.
    fn to_cell(&self, k: usize, i: usize, j: usize) -> f64 {
        let u = &self.u[k];
        match j.cmp(&i) {
            std::cmp::Ordering::Equal => 0.0,
            std::cmp::Ordering::Greater => (u[j - 1] + u[j]) / 2.0 - u[i],
            std::cmp::Ordering::Less => u[i] - (u[j] + u[j + 1]) / 2.0,
        }
    }

    /// The distance along axis `k` from the value `i` to the nearer end of the axis (an axis
    /// of one value has no end: infinite).
    fn to_edge(&self, k: usize, i: usize) -> f64 {
        let u = &self.u[k];
        if u.len() < 2 {
            return f64::INFINITY;
        }
        (u[i] - u[0]).min(u[u.len() - 1] - u[i])
    }
}

/// The margin of every feasible point (`conditions.md` 5): the distance in C-equivalents, in
/// the maximum norm over the axes, to the nearest infeasible grid cell (a value's cell
/// reaches halfway to its neighbours) or to the grid's edge on an axis of several values.
/// Beyond the grid nothing is known, so a point on the edge has margin 0; a grid whose axes
/// all have one value gives 0.
fn radii(grid: &Grid, points: &mut [Point]) {
    let scaled = Scaled::of(grid);
    let infeasible: Vec<[usize; 4]> = points
        .iter()
        .enumerate()
        .filter(|(_, p)| !p.feasible)
        .map(|(i, _)| grid.position(i))
        .collect();
    for (i, point) in points.iter_mut().enumerate() {
        if !point.feasible {
            continue;
        }
        let at = grid.position(i);
        let mut r = (0..4)
            .map(|k| scaled.to_edge(k, at[k]))
            .fold(f64::INFINITY, f64::min);
        if r.is_infinite() {
            r = 0.0;
        }
        for y in &infeasible {
            let d = (0..4)
                .map(|k| scaled.to_cell(k, at[k], y[k]))
                .fold(0.0, f64::max);
            r = r.min(d);
        }
        point.radius = Some(r);
    }
}

/// Per axis of several values, the distance along that axis alone from `at` to the nearest
/// infeasible cell or the edge (C-equivalents).
fn room(grid: &Grid, scaled: &Scaled, points: &[Point], at: [usize; 4]) -> Vec<(Axis, f64)> {
    let mut out = Vec::new();
    for (k, a) in Axis::ALL.iter().enumerate() {
        let n = grid.values(*a).len();
        if n < 2 {
            continue;
        }
        let mut d = scaled.to_edge(k, at[k]);
        for j in 0..n {
            let mut pos = at;
            pos[k] = j;
            if !points[grid.point(pos)].feasible {
                d = d.min(scaled.to_cell(k, at[k], j));
            }
        }
        out.push((*a, d));
    }
    out
}

/// Margins within this many C-equivalents are equal (rounding).
const MARGIN_TIE: f64 = 1e-6;

impl Scaled {
    /// The resolution of a margin: half the widest step of an axis of several values, in
    /// C-equivalents (where the boundary falls between two grid values is not known closer);
    /// 0 when no axis varies.
    fn resolution(&self) -> f64 {
        self.u
            .iter()
            .flat_map(|u| u.windows(2).map(|w| (w[1] - w[0]) / 2.0))
            .fold(0.0, f64::max)
    }
}

/// The recommended point (`conditions.md` 5): among the feasible points whose margin is within
/// the grid's resolution ([`Scaled::resolution`]) of the largest, the one nearest the declared
/// conditions (in C-equivalents: the least change from the protocol on a ridge of equal
/// margins); without declared conditions, or equally near, the one nearest the centroid of
/// those points (the middle of the widest region); then the first in grid order. The
/// resolution makes the choice independent of the step sizes: margins that differ by less
/// than where a boundary falls between grid values are not told apart.
fn recommend(
    grid: &Grid,
    points: &[Point],
    declared: Option<&Conditions>,
) -> Option<Recommendation> {
    let scaled = Scaled::of(grid);
    let at_scale = |c: &Conditions| -> [f64; 4] {
        let mut u = [0.0; 4];
        for (k, a) in Axis::ALL.iter().enumerate() {
            u[k] = a.scaled(axis_value(c, *a));
        }
        u
    };
    let between =
        |a: &[f64; 4], b: &[f64; 4]| -> f64 { (0..4).map(|k| (a[k] - b[k]).powi(2)).sum() };
    let feasible: Vec<usize> = (0..points.len()).filter(|i| points[*i].feasible).collect();
    let widest = feasible
        .iter()
        .filter_map(|i| points[*i].radius)
        .fold(f64::NEG_INFINITY, f64::max);
    let tied: Vec<(usize, [f64; 4])> = feasible
        .iter()
        .copied()
        .filter(|i| points[*i].radius.unwrap_or(0.0) >= widest - scaled.resolution() - MARGIN_TIE)
        .map(|i| (i, at_scale(&grid.conditions(i))))
        .collect();
    let mut centroid = [0.0; 4];
    for (_, u) in &tied {
        for k in 0..4 {
            centroid[k] += u[k] / tied.len() as f64;
        }
    }
    let declared = declared.map(at_scale);
    let best = tied
        .iter()
        .map(|(i, u)| {
            let to_declared = declared.as_ref().map_or(0.0, |d| between(u, d));
            (*i, to_declared, between(u, &centroid))
        })
        .min_by(|a, b| {
            let near = |x: f64, y: f64| {
                if (x - y).abs() <= MARGIN_TIE {
                    std::cmp::Ordering::Equal
                } else {
                    x.total_cmp(&y)
                }
            };
            near(a.1, b.1)
                .then_with(|| near(a.2, b.2))
                .then_with(|| a.0.cmp(&b.0))
        })?
        .0;
    let at = grid.position(best);
    let mut ranges = Vec::new();
    for (k, a) in Axis::ALL.iter().enumerate() {
        let vals = grid.values(*a);
        if vals.len() < 2 {
            continue;
        }
        let ok = |v: usize| {
            let mut pos = at;
            pos[k] = v;
            points[grid.point(pos)].feasible
        };
        let (mut lo, mut hi) = (at[k], at[k]);
        while lo > 0 && ok(lo - 1) {
            lo -= 1;
        }
        while hi + 1 < vals.len() && ok(hi + 1) {
            hi += 1;
        }
        ranges.push(Range {
            axis: *a,
            low: vals[lo],
            high: vals[hi],
            at_low_edge: lo == 0,
            at_high_edge: hi == vals.len() - 1,
        });
    }
    Some(Recommendation {
        point: best,
        radius: points[best].radius.unwrap_or(0.0),
        widest,
        resolution: scaled.resolution(),
        room: room(grid, &scaled, points, at),
        ranges,
        feasible_points: feasible.len(),
        feasible_points_no_copies: points.iter().filter(|p| p.feasible_no_copies).count(),
    })
}

/// What a sweep reads from a protocol (`conditions.md` 2).
#[derive(Debug, Clone, Default)]
pub struct FromPlan {
    /// The column that is the binding region: the first part or oligo built from the site
    /// alone (`rc(site)`, or `site` for a protocol that carries the site as itself).
    pub binding: Option<String>,
    /// The emitted oligos.
    pub oligos: Vec<String>,
    /// The first emitted oligo is built from the site alone (an smFISH oligo): a given
    /// oligo is its own binding region.
    pub oligo_is_binding: bool,
    /// The target type: the `target` of a thermodynamic measurement (the experiment block's
    /// or the call's), else from the source (`genome` DNA; `mrna`, `cds`, `utr` RNA).
    pub target: Option<Target>,
    /// A thermodynamic measurement states `target: cdna` (first-strand cDNA): the sweep
    /// does not model it (`conditions.md` 1).
    pub cdna: bool,
    /// The hybridisation and wash conditions of the thermodynamic measurements and steps
    /// (`at`, `wash`), else the declared `conditions` named `hyb` (or the only one).
    pub hyb: Option<Conditions>,
    pub wash: Option<Conditions>,
    /// Where `hyb` comes from: `measurement` or `declaration <name>`.
    pub hyb_from: Option<String>,
    /// The expression sample of the first thermodynamic measurement that has one
    /// (`expression:`): its name and fields.
    pub sample: Option<(String, Vec<(String, upl_plan::Value)>)>,
}

/// Reads [`FromPlan`] from a plan and the protocol's `conditions` declarations
/// ([`upl_plan::declared_conditions`]).
pub fn from_plan(plan: &upl_plan::Plan, declared: &[upl_plan::Value]) -> FromPlan {
    use upl_plan::{Op, Origin, SeqExpr, Value};
    let mut out = FromPlan::default();
    let exprs = crate::audit::build_exprs(plan);
    fn pure(
        plan: &upl_plan::Plan,
        exprs: &std::collections::HashMap<upl_plan::ColumnId, &SeqExpr>,
        e: &SeqExpr,
    ) -> bool {
        match e {
            SeqExpr::Column(c) => match plan.columns[*c].origin {
                Origin::Site => true,
                _ => exprs.get(c).is_some_and(|inner| pure(plan, exprs, inner)),
            },
            SeqExpr::Rc(inner) => pure(plan, exprs, inner),
            _ => false,
        }
    }
    let mut built: Vec<_> = exprs.keys().copied().collect();
    built.sort_unstable();
    out.binding = built
        .into_iter()
        .find(|c| {
            matches!(plan.columns[*c].origin, Origin::Part | Origin::Oligo)
                && pure(plan, &exprs, exprs[c])
        })
        .map(|c| plan.columns[c].name.clone());
    out.oligos = plan
        .emit()
        .map(|e| e.oligos.iter().map(|o| o.name.clone()).collect())
        .unwrap_or_default();
    out.oligo_is_binding = plan
        .emit()
        .and_then(|e| e.oligos.first())
        .and_then(|o| exprs.get(&o.column))
        .is_some_and(|e| pure(plan, &exprs, e));
    // A complex measurement (`upl.md` 23) is not swept, and its conditions are those of
    // the step the complex forms at, not necessarily the probe hybridisation: not read here.
    let thermo = |f: &str| {
        (crate::thermo::MEASURES.contains(&f) && !crate::thermo::COMPLEX.contains(&f))
            || crate::align::recall::FUNCTIONS.contains(&f)
            || f == "dimer_limit"
    };
    let mut args: Vec<&Vec<(String, Value)>> = plan
        .measures()
        .into_iter()
        .filter(|m| m.external.is_none() && thermo(&m.function))
        .map(|m| &m.args)
        .collect();
    for n in &plan.nodes {
        if let Op::Select(s) = &n.op {
            if s.external.is_none() && thermo(&s.function) {
                args.push(&s.args);
            }
        }
    }
    let record = |v: Option<&Value>| crate::thermo::conditions(v, "conditions").ok();
    for a in &args {
        out.cdna |= crate::thermo::is_cdna(a);
        if out.target.is_none() {
            out.target = match crate::eval::arg(a, "target") {
                Some(Value::Word(w)) if w == "rna" => Some(Target::Rna),
                Some(Value::Word(w)) if w == "dna" => Some(Target::Dna),
                _ => None,
            };
        }
        if out.hyb.is_none() {
            out.hyb = record(crate::eval::arg(a, "at"));
            if out.hyb.is_some() {
                out.hyb_from = Some("measurement".into());
            }
        }
        if out.wash.is_none() {
            out.wash = record(crate::eval::arg(a, "wash"));
        }
        if out.sample.is_none() {
            if let Some(Value::Record { name, fields, .. }) = crate::eval::arg(a, "expression") {
                out.sample = Some((name.clone().unwrap_or_default(), fields.clone()));
            }
        }
    }
    if out.target.is_none() {
        out.target = match crate::audit::extract_node(plan).source.as_str() {
            "genome" => Some(Target::Dna),
            "mrna" | "cds" | "utr" => Some(Target::Rna),
            _ => None,
        };
    }
    if out.hyb.is_none() {
        let named = |v: &&Value| matches!(v, Value::Record { name: Some(n), .. } if n == "hyb");
        let pick = declared
            .iter()
            .find(named)
            .or_else(|| (declared.len() == 1).then(|| &declared[0]));
        if let Some(v) = pick {
            // A declaration without `probe` (the measurements that read it need it) takes
            // the grid's probe concentration: `strand_m` is then the engine's placeholder.
            let has_probe = matches!(v, Value::Record { fields, .. }
                if crate::eval::arg(fields, "probe").is_some());
            out.hyb = record(Some(v)).map(|mut c| {
                if !has_probe {
                    c.strand_m = f64::NAN;
                }
                c
            });
            if let Value::Record { name: Some(n), .. } = v {
                out.hyb_from = Some(format!("declaration {n}"));
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axes_parse() {
        assert_eq!(
            parse_axis("30:40:5", Axis::Temperature).unwrap(),
            vec![30.0, 35.0, 40.0]
        );
        assert_eq!(parse_axis("0:50:5%", Axis::Formamide).unwrap().len(), 11);
        // The end is included when it is a whole number of steps away, despite rounding.
        assert_eq!(
            parse_axis("0.1:0.3:0.1", Axis::Formamide).unwrap(),
            vec![0.1, 0.2, 0.3]
        );
        assert_eq!(
            parse_axis("42, 37,37", Axis::Temperature).unwrap(),
            vec![37.0, 42.0]
        );
        assert_eq!(parse_axis("390 mM", Axis::Sodium).unwrap(), vec![390.0]);
        assert_eq!(parse_axis("2.6nM", Axis::Probe).unwrap(), vec![2.6]);
        let code = |t: &str, a: Axis| parse_axis(t, a).unwrap_err().code;
        assert_eq!(code("30:60", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("30:60:0", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("60:30:2", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("abc", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("nan", Axis::Temperature), INVALID_AXIS);
        assert_eq!(code("0:120:10", Axis::Formamide), OUT_OF_RANGE);
        assert_eq!(code("0", Axis::Sodium), OUT_OF_RANGE);
        assert_eq!(code("-1", Axis::Probe), OUT_OF_RANGE);
        assert_eq!(code("0:1:0.00001", Axis::Temperature), GRID_TOO_LARGE);
    }

    fn grid(t: usize, f: usize) -> Grid {
        Grid {
            temperature: (0..t).map(|i| 30.0 + i as f64).collect(),
            formamide: (0..f).map(|i| i as f64 * 5.0).collect(),
            sodium: vec![390.0],
            probe: vec![2.6],
            magnesium_m: 0.0,
            dntp_m: 0.0,
        }
    }

    #[test]
    fn grid_positions() {
        let g = grid(4, 3);
        assert_eq!(g.len(), 12);
        for i in 0..g.len() {
            assert_eq!(g.point(g.position(i)), i);
        }
        assert_eq!(g.position(5), [1, 1, 0, 0]);
        let c = g.conditions(5);
        assert_eq!((c.temperature_c, c.formamide_pct), (31.0, 5.0));
        assert!((c.monovalent_m - 0.39).abs() < 1e-12 && (c.strand_m - 2.6e-9).abs() < 1e-20);
        let mut big = grid(200, 200);
        big.sodium = vec![1.0, 2.0];
        assert_eq!(big.check().unwrap_err().code, GRID_TOO_LARGE);
    }

    fn points(g: &Grid, feasible: impl Fn(usize, usize) -> bool) -> Vec<Point> {
        (0..g.len())
            .map(|i| {
                let p = g.position(i);
                let ok = feasible(p[0], p[1]);
                Point {
                    conditions: g.conditions(i),
                    probes: Vec::new(),
                    targets: Vec::new(),
                    dimer_max: 0.0,
                    dimer_pairs: 0,
                    feasible: ok,
                    feasible_no_copies: ok,
                    radius: None,
                }
            })
            .collect()
    }

    #[test]
    fn margin_scales() {
        // Formamide 0.4 C per %, sodium 11 C and probe 3 C per tenfold.
        assert!((Axis::Formamide.extent(4.0) - 10.0).abs() < 1e-12);
        assert!((Axis::Sodium.extent(11.0) - 10.0).abs() < 1e-12);
        assert!((Axis::Probe.scaled(26.0) - Axis::Probe.scaled(2.6) - 3.0).abs() < 1e-12);
        assert!((Axis::Temperature.extent(2.5) - 2.5).abs() < 1e-12);
    }

    #[test]
    fn objective_widest_margin() {
        // Temperature 30..39 by 1 C, formamide 0..25 by 5 % (2 C-equivalents). Feasible: a
        // band of temperatures 32..38 at every formamide, except a hole at (35, 10 %).
        let g = grid(10, 6);
        let mut ps = points(&g, |t, f| (2..=8).contains(&t) && !(t == 5 && f == 2));
        radii(&g, &mut ps);
        let r = |t: usize, f: usize| ps[g.point([t, f, 0, 0])].radius;
        assert_eq!(r(0, 0), None);
        assert_eq!(r(5, 2), None);
        // On the edge of the grid (formamide 0 or 25 %): 0.
        assert_eq!(r(5, 5), Some(0.0));
        assert_eq!(r(4, 0), Some(0.0));
        // On the band's edge (32 C): halfway to the infeasible 31 C.
        assert_eq!(r(2, 1), Some(0.5));
        // (33 C, 5 %): 1.5 C to the cell of 31 C and of the hole (34.5 C).
        assert_eq!(r(3, 1), Some(1.5));
        // Next to the hole: halfway.
        assert_eq!(r(4, 2), Some(0.5));
        let widest = ps.iter().filter_map(|p| p.radius).fold(0.0, f64::max);
        let rec = recommend(&g, &ps, None).unwrap();
        // Within the resolution (half the widest step: 5 % = 2 C-equivalents) of the widest.
        assert_eq!(Scaled::of(&g).resolution(), 1.0);
        assert!(rec.radius >= widest - 1.0);
        assert!(ps[rec.point].feasible);
        let t = rec
            .ranges
            .iter()
            .find(|x| x.axis == Axis::Temperature)
            .unwrap();
        assert!(!t.at_low_edge && !t.at_high_edge);
        assert_eq!(rec.ranges.len(), 2, "single-valued axes have no range");
        // Everything feasible: the middle of the grid is 4 C-equivalents from every edge (34 or
        // 35 C, 10 or 15 %); within the resolution (3 or more), the point nearest the declared
        // conditions (37.2 C, 10 %): 36 C, 10 %.
        let mut flat = points(&g, |_, _| true);
        radii(&g, &mut flat);
        let declared = Conditions {
            temperature_c: 37.2,
            formamide_pct: 10.0,
            ..g.conditions(0)
        };
        let rec = recommend(&g, &flat, Some(&declared)).unwrap();
        assert_eq!(rec.radius, 3.0);
        assert_eq!(g.position(rec.point), [6, 2, 0, 0]);
        assert_eq!(
            rec.room,
            vec![(Axis::Temperature, 3.0), (Axis::Formamide, 4.0)]
        );
        // Without declared conditions: the centroid of those points, the middle.
        let rec = recommend(&g, &flat, None).unwrap();
        assert_eq!(rec.radius, 4.0);
        // Nothing feasible: no recommendation.
        let none = points(&g, |_, _| false);
        assert!(recommend(&g, &none, None).is_none());
    }

    fn grid_of(temperature: Vec<f64>, formamide: Vec<f64>) -> Grid {
        Grid {
            temperature,
            formamide,
            sodium: vec![390.0],
            probe: vec![2.6],
            magnesium_m: 0.0,
            dntp_m: 0.0,
        }
    }

    fn one() -> Grid {
        grid_of(vec![37.0], vec![10.0])
    }

    fn steps(from: f64, to: f64, step: f64) -> Vec<f64> {
        let n = ((to - from) / step).round() as usize;
        (0..=n).map(|i| from + i as f64 * step).collect()
    }

    /// The recommendation does not depend on the step sizes: on a feasible region given in
    /// physical units (a box, a diagonal limit, a region open to the grid's edge), the coarse
    /// recommendation is the coarse grid point nearest the fine one or its neighbour, and the
    /// margins differ by at most one coarse step.
    #[test]
    fn refining_the_grid_keeps_the_recommendation() {
        type Region = Box<dyn Fn(f64, f64) -> bool>;
        let regions: Vec<(&str, Region)> = vec![
            (
                "box",
                Box::new(|t, f| (41.0..=53.0).contains(&t) && (12.0..=44.0).contains(&f)),
            ),
            (
                "diagonal",
                Box::new(|t, f| t >= 38.0 && t + 0.4 * f <= 60.0 && f <= 40.0),
            ),
            (
                "open to the edge",
                Box::new(|t, f| (44.0..=52.0).contains(&t) && f >= 20.0),
            ),
        ];
        let protocol = Conditions {
            temperature_c: 37.0,
            formamide_pct: 10.0,
            ..one().conditions(0)
        };
        for ((name, region), declared) in regions
            .iter()
            .flat_map(|r| [(r, None), (r, Some(protocol))])
        {
            let at = |g: &Grid| {
                let mut ps: Vec<Point> = (0..g.len())
                    .map(|i| {
                        let c = g.conditions(i);
                        let ok = region(c.temperature_c, c.formamide_pct);
                        Point {
                            conditions: c,
                            probes: Vec::new(),
                            targets: Vec::new(),
                            dimer_max: 0.0,
                            dimer_pairs: 0,
                            feasible: ok,
                            feasible_no_copies: ok,
                            radius: None,
                        }
                    })
                    .collect();
                radii(g, &mut ps);
                let r = recommend(g, &ps, declared.as_ref()).unwrap();
                let c = g.conditions(r.point);
                (c.temperature_c, c.formamide_pct, r.radius)
            };
            let coarse = at(&grid_of(steps(30.0, 70.0, 2.0), steps(0.0, 50.0, 5.0)));
            for (dt, df) in [(1.0, 2.5), (0.5, 1.0), (0.25, 0.5)] {
                let fine = at(&grid_of(steps(30.0, 70.0, dt), steps(0.0, 50.0, df)));
                // The coarse point is the coarse grid point nearest the fine recommendation
                // or one of its neighbours (one coarse step on each axis).
                let snap = |v: f64, step: f64| (v / step).round() * step;
                assert!(
                    (coarse.0 - snap(fine.0, 2.0)).abs() <= 2.0 + 1e-9
                        && (coarse.1 - snap(fine.1, 5.0)).abs() <= 5.0 + 1e-9,
                    "{name} {declared:?}: coarse {coarse:?}, fine ({dt} C, {df} %) {fine:?}"
                );
                // One coarse step (2 C; 5 % = 2 C-equivalents): half a step from where the
                // point falls between grid values, half from where the boundary does.
                assert!(
                    (coarse.2 - fine.2).abs() <= 2.0 + 1e-9,
                    "{name}: coarse {coarse:?}, fine {fine:?}"
                );
            }
        }
    }

    #[test]
    fn criteria_ranges() {
        assert!(Criteria::default().check().is_ok());
        let bad = Criteria {
            on_fraction: 1.5,
            ..Criteria::default()
        };
        assert_eq!(bad.check().unwrap_err().code, BAD_CRITERION);
    }
}
