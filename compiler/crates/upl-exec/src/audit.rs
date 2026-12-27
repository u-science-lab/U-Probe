//! Probe audit (`uprobe-upl audit`, `compiler/spec/audit.md`): a given probe set is checked
//! with the measurements, requirements and select steps of a protocol instead of being
//! selected by them.
//!
//! Every given sequence is placed on a target (seed and ungapped extension against the
//! sequences the protocol tiles), the protocol's windows around that place are cut with the
//! same extraction as a design ([`eval::extract_where`]) and the protocol's oligos and parts
//! are built from them; the window, layout and unit number whose built sequence equals the
//! given one (up to substitutions) is the probe's site. From there the schedule of the plan
//! runs as in a design (the same builds, the same measurement code, [`crate::measure_any`]),
//! except that a requirement reports the probes that fail it instead of removing them and a
//! select step reports conflicts (overlaps, cross-hybridising pairs, an exceeded pool limit)
//! instead of resolving them.

use crate::bind::{self, Bound, Tile};
use crate::external::{self, Plugins};
use crate::table::{Cells, Seq, Table};
use crate::{align, eval, optimise, output, relax, select, Options, RunError};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::rc::Rc;
use upl_plan::{
    Action, Cmp, ColumnId, Cond, Extract, Filter, Len, Op, Operand, Origin, Plan, Require, SeqExpr,
    Step, Value,
};
use upl_syntax::{Diagnostic, Span};

/// The probe does not bind any target it was searched on.
pub const NOT_FOUND: &str = "E0820";
/// The probe is the target's sense sequence (not complementary): it cannot hybridise.
pub const ORIENTATION: &str = "E0821";
/// A requirement of the protocol fails (error level).
pub const REQUIREMENT: &str = "E0822";
/// A select step of the protocol finds a conflict in the set (error level).
pub const CONFLICT: &str = "E0823";
/// The probe binds another target of the protocol than the one stated for it.
pub const OTHER_TARGET: &str = "E0824";
/// The target stated for a probe is not a target of the protocol, or not in the reference.
pub const NO_TARGET: &str = "E0825";
/// The given sequence is empty or has letters that are not nucleotides.
pub const BAD_SEQUENCE: &str = "E0826";
/// The binding region differs from the reverse complement of the target.
pub const BINDING_MISMATCH: &str = "W0820";
/// The given sequence differs from the protocol's construction outside the binding region,
/// or matches no oligo or part of the protocol in length.
pub const STRUCTURE: &str = "W0821";
/// A requirement fails (warning or note level: the default checks).
pub const REQUIREMENT_WARNING: &str = "W0822";
/// A select step finds a conflict (warning or note level: the default checks).
pub const CONFLICT_WARNING: &str = "W0823";
/// A target has more or fewer probes than the protocol's count step selects.
pub const COUNT: &str = "W0824";
/// Two given probes have the same sequence.
pub const DUPLICATE: &str = "W0825";
/// A probe could not be measured (no layout of the protocol's parts fits its length, or a
/// plugin dropped it).
pub const NOT_MEASURED: &str = "W0826";
/// `relax` is not evaluated by an audit: the base requirements are checked.
pub const RELAX_IGNORED: &str = "W0827";
/// The probe's binding site occurs at several places of its target (a repeat).
pub const SEVERAL_SITES: &str = "W0828";

/// Every code of the audit with its one-line title.
pub const CODES: &[(&str, &str)] = &[
    (NOT_FOUND, "the probe binds none of the targets searched"),
    (ORIENTATION, "the probe is the target's sense sequence"),
    (REQUIREMENT, "a requirement fails"),
    (CONFLICT, "a select step finds a conflict in the set"),
    (OTHER_TARGET, "the probe binds another target than stated"),
    (NO_TARGET, "the stated target is not available"),
    (
        BAD_SEQUENCE,
        "the given sequence is not a nucleotide sequence",
    ),
    (
        BINDING_MISMATCH,
        "the binding region has mismatches to the target",
    ),
    (
        STRUCTURE,
        "the probe differs from the protocol's construction",
    ),
    (
        REQUIREMENT_WARNING,
        "a requirement fails (warning or note level)",
    ),
    (
        CONFLICT_WARNING,
        "a select step finds a conflict (warning or note level)",
    ),
    (COUNT, "a target has another probe count than selected"),
    (DUPLICATE, "two probes have the same sequence"),
    (NOT_MEASURED, "a probe could not be measured"),
    (RELAX_IGNORED, "relax levels are not evaluated"),
    (
        SEVERAL_SITES,
        "the binding site occurs several times on the target",
    ),
];

/// How serious a finding is. `Error` makes `uprobe-upl audit` exit with 1.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Level {
    Error,
    Warning,
    Note,
}

impl Level {
    pub fn as_str(self) -> &'static str {
        match self {
            Level::Error => "error",
            Level::Warning => "warning",
            Level::Note => "note",
        }
    }
}

/// One given probe.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Probe {
    pub name: String,
    /// As given (any case, `U` allowed).
    pub seq: String,
    /// The targets stated for it; empty: every target of the protocol is searched.
    pub targets: Vec<String>,
    /// Its unit number (`index`), when given.
    pub index: Option<i64>,
    /// Where its window starts on the target (1-based), when given: chooses among the copies
    /// of a repeated site.
    pub start: Option<i64>,
    /// The protocol column (an emitted oligo or a part) the sequence is; `None`: the emitted
    /// oligos, then the parts built from the site, whichever matches.
    pub column: Option<String>,
    /// Further protocol columns given for the probe (`(column, sequence)`): they replace the
    /// built sequences of those columns.
    pub parts: Vec<(String, String)>,
}

/// What the caller decides about the checks.
#[derive(Debug, Clone, Default)]
pub struct Settings {
    /// Level of a failing requirement (by the name of the measurement it reads), of a select
    /// step's conflict (by the step's function) and of `structure` findings; `Error` for
    /// anything not listed.
    pub levels: Vec<(String, Level)>,
    /// No reference: the probes are not placed; each is measured on its own reverse complement.
    pub no_reference: bool,
    /// The site of a probe is the stretch of target it pairs with (the default checks, whose
    /// oligo is the given sequence), not a window whose built oligo matches it.
    pub by_alignment: bool,
}

impl Settings {
    fn level(&self, key: &str) -> Level {
        self.level_or(key, Level::Error)
    }
    fn level_or(&self, key: &str, otherwise: Level) -> Level {
        self.levels
            .iter()
            .find(|(k, _)| k == key)
            .map_or(otherwise, |(_, l)| *l)
    }
}

/// One finding: a probe (or a group of probes) and what is wrong with it.
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub code: &'static str,
    pub level: Level,
    /// What was checked: `target`, `orientation`, `structure`, `require`, the select step's
    /// function, `sequence`, `duplicate`.
    pub check: String,
    /// The requirement or step as written (`target_gc in 0.40 .. 0.60`, `spacing(3 nt)`).
    pub rule: Option<String>,
    /// The probes concerned (positions in the input).
    pub probes: Vec<usize>,
    pub message: String,
    /// The measured value, in the unit of the bound.
    pub value: Option<f64>,
    /// The bound as written (`<= 1`, `in 0.40 .. 0.60`).
    pub bound: Option<String>,
    /// By how much the value misses the bound (positive), in `unit`.
    pub margin: Option<f64>,
    pub unit: Option<String>,
    pub suggestion: Option<String>,
    /// The declaration in the protocol the finding comes from (`Span::default()`: none).
    pub span: Span,
}

/// Where a probe was found and how it matches the protocol.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Placement {
    /// `placed`, `other_target` (placed on a target not stated for it), `orientation`,
    /// `not_found`, `no_target` (none of its stated targets is available) or `unplaced` (no
    /// reference).
    pub status: &'static str,
    pub target: Option<String>,
    /// 1-based window on the target.
    pub start: Option<i64>,
    pub end: Option<i64>,
    /// The protocol column the given sequence was matched to.
    pub matched_as: Option<String>,
    /// The unit number the probe was measured with.
    pub index: Option<i64>,
    /// 1-based positions of the given sequence that bind the target with a mismatch.
    pub mismatches: Vec<usize>,
    /// 1-based positions that differ from the protocol's constant sequence.
    pub differences: Vec<usize>,
    /// Whether the measurements were taken.
    pub measured: bool,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ProbeResult {
    pub name: String,
    /// Upper case, `U` read as `T`.
    pub sequence: String,
    pub targets: Vec<String>,
    pub placement: Placement,
    /// Every measurement (and detail column) of the protocol: `(column, value)`.
    pub values: Vec<(String, serde_json::Value)>,
    /// The built parts and oligos of the measured row: `(column, sequence)` (for
    /// `uprobe-upl conditions`, which reads the binding region).
    pub sequences: Vec<(String, String)>,
}

#[derive(Debug, Clone)]
pub struct Report {
    pub protocol: String,
    pub probes: Vec<ProbeResult>,
    pub findings: Vec<Finding>,
    /// The given probes as a design table (`<name>_probes.tsv` columns), measured.
    pub table: Option<String>,
    /// Run-time notes of the executor (`W07xx`) and of the audit (`W0827`).
    pub notes: Vec<Diagnostic>,
    /// The reports of `cross_hybridization` and `isoform_coverage`, as in `summary.json`.
    pub optimizer: serde_json::Value,
}

impl Report {
    /// Findings per level.
    pub fn count(&self, level: Level) -> usize {
        self.findings.iter().filter(|f| f.level == level).count()
    }
}

// ---------------------------------------------------------------------------------------------
// Default checks

/// What the default checks are generated from (`audit.md` 4).
#[derive(Debug, Clone, Default)]
pub struct Defaults {
    /// `None`: no reference; the off-target and k-mer measurements are left out.
    pub reference: Option<String>,
    pub targets: Vec<String>,
    /// Shortest and longest given sequence.
    pub min_len: usize,
    pub max_len: usize,
    /// The fields of `conditions hyb(...)`, as UPL text.
    pub conditions: String,
    /// `seeded` (blastn) or `exhaustive` (in process).
    pub cross_search: String,
}

/// The conditions of the default checks: those of the Stellaris smFISH template.
pub const DEFAULT_CONDITIONS: &str =
    "temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %";

fn quoted(name: &str) -> String {
    format!("\"{}\"", name.replace('\\', "\\\\").replace('"', "\\\""))
}

/// The default checks as a UPL protocol: the audit runs it as it runs any protocol.
pub fn default_protocol(d: &Defaults) -> String {
    let mut out = String::new();
    let max = d.max_len.max(12);
    let min = 12.min(max);
    out.push_str(
        "// The default checks of `uprobe-upl audit` (compiler/spec/audit.md, section 4).\n\
         // Each given probe is the oligo `probe`; its binding region is where it pairs with the\n\
         // target, so `site` is the target sequence under it.\n\
         protocol audit_default \"default checks of uprobe-upl audit\"\n\n",
    );
    match &d.reference {
        Some(r) => {
            out.push_str(&format!("reference {r}\n\ntargets {{\n"));
            for t in &d.targets {
                out.push_str(&format!("  gene {}\n", quoted(t)));
            }
            out.push_str("}\n\n");
        }
        None => {
            // A placeholder target: without a reference nothing is placed.
            out.push_str(&format!(
                "reference none\n\ntargets {{\n  sequence given = \"{}\"\n}}\n\n",
                "A".repeat(max)
            ));
        }
    }
    out.push_str(&format!(
        "conditions hyb({}) from \"Stellaris RNA FISH protocol; Raj et al. 2008\"\n\n",
        d.conditions
    ));
    let source = if d.reference.is_some() {
        "mrna(transcripts: all)"
    } else {
        "literal()"
    };
    out.push_str(&format!(
        "site = windows({source}, length: {min} nt .. {max} nt)\n\n\
         part binding = rc(site)\n\
         oligo probe = binding\n\n\
         measure binding_gc = gc(binding)\n\
         measure binding_tm = tm(binding, at: hyb)\n\
         measure binding_homopolymer = max_homopolymer(binding)\n\
         measure probe_fold = fold(probe, at: hyb)\n"
    ));
    if d.reference.is_some() {
        out.push_str(
            "measure mapped_genes_end_to_end = mapped_genes(site, method: end_to_end, \
             mismatches: 2, strand: sense)\n",
        );
        if d.min_len >= 22 {
            out.push_str(
                "measure mapped_genes_local = mapped_genes(site, method: local, strand: sense)\n",
            );
        }
        let k = d.min_len.clamp(12, 18);
        out.push_str(&format!(
            "measure site_kmer_count = kmer_count(site, k: {k} nt)\n"
        ));
    }
    out.push('\n');
    out.push_str(
        "require binding_gc in 0.35 .. 0.65 from \"common FISH design window (Raj 2008: 45 %)\"\n\
         require binding_tm >= 37 C from \"the hybridization temperature\"\n\
         require binding_homopolymer <= 4 from \"no run of 5 or more identical bases\"\n\
         require probe_fold <= 5 kcal/mol from \"heuristic, not from a paper\"\n",
    );
    if d.reference.is_some() {
        out.push_str("require mapped_genes_end_to_end <= 1 from \"U-Probe\"\n");
        if d.min_len >= 22 {
            out.push_str("require mapped_genes_local <= 1 from \"U-Probe\"\n");
        }
        out.push_str(
            "require site_kmer_count <= 4 from \"OligoMiner kmerFilter (Beliveau 2018)\"\n",
        );
    }
    out.push_str(&format!(
        "\nselect {{\n  spacing(0 nt)\n  cross_hybridization(oligos: [probe], search: {})\n}}\n\n\
         emit probe\n",
        d.cross_search
    ));
    out
}

/// The levels of the default checks (`audit.md` 4).
pub fn default_levels() -> Vec<(String, Level)> {
    [
        ("binding_gc", Level::Warning),
        ("binding_tm", Level::Warning),
        ("binding_homopolymer", Level::Warning),
        ("probe_fold", Level::Note),
        ("mapped_genes_end_to_end", Level::Error),
        ("mapped_genes_local", Level::Warning),
        ("site_kmer_count", Level::Warning),
        ("spacing", Level::Warning),
        ("cross_hybridization", Level::Warning),
        ("structure", Level::Note),
    ]
    .into_iter()
    .map(|(k, l)| (k.to_string(), l))
    .collect()
}

// ---------------------------------------------------------------------------------------------
// Sequences and placement

fn clean(seq: &str) -> Vec<u8> {
    seq.bytes()
        .filter(|b| !b.is_ascii_whitespace())
        .map(|b| match b.to_ascii_uppercase() {
            b'U' => b'T',
            other => other,
        })
        .collect()
}

fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|b| upl_seq::complement(*b)).collect()
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// An ungapped alignment of a query to a tile: query bases `q0..q1` pair with tile bases
/// `q0 + d .. q1 + d`; `mismatches` are query positions.
#[derive(Debug, Clone)]
struct Segment {
    d: i64,
    q0: usize,
    q1: usize,
    mismatches: Vec<usize>,
}

impl Segment {
    fn t0(&self) -> i64 {
        self.q0 as i64 + self.d
    }
    fn t1(&self) -> i64 {
        self.q1 as i64 + self.d
    }
    fn matched(&self) -> usize {
        self.q1 - self.q0 - self.mismatches.len()
    }
}

const SEED: usize = 8;
/// Bases a probe must pair with (without gaps, mismatches allowed) to be on a target.
const PAIRED: usize = 15;

/// The segments of every query on `text`: seeds of [`SEED`] bases, each diagonal with two
/// seeds (one for a query shorter than 24 nt) extended without gaps to its best-scoring
/// stretch (match +1, mismatch -3). Returns `(query, segment)`.
fn segments(queries: &[Vec<u8>], text: &[u8], min_match: &[usize]) -> Vec<(usize, Segment)> {
    let mut seeds: HashMap<u64, Vec<(usize, usize)>> = HashMap::new();
    for (qi, q) in queries.iter().enumerate() {
        if q.len() < SEED {
            continue;
        }
        for start in 0..=q.len() - SEED {
            let mut key = 0u64;
            let mut ok = true;
            for b in &q[start..start + SEED] {
                match code(*b) {
                    Some(c) => key = key << 2 | c,
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                seeds.entry(key).or_default().push((qi, start));
            }
        }
    }
    let mut diagonals: HashMap<(usize, i64), usize> = HashMap::new();
    let mask = (1u64 << (2 * SEED)) - 1;
    let (mut key, mut valid) = (0u64, 0usize);
    for (i, b) in text.iter().enumerate() {
        match code(*b) {
            Some(c) => {
                key = (key << 2 | c) & mask;
                valid += 1;
            }
            None => valid = 0,
        }
        if valid >= SEED {
            if let Some(hits) = seeds.get(&key) {
                let t = i + 1 - SEED;
                for &(qi, qs) in hits {
                    *diagonals.entry((qi, t as i64 - qs as i64)).or_insert(0) += 1;
                }
            }
        }
    }
    let mut out = Vec::new();
    let mut keys: Vec<((usize, i64), usize)> = diagonals.into_iter().collect();
    keys.sort_unstable();
    for ((qi, d), count) in keys {
        let q = &queries[qi];
        if count < 2 && q.len() >= 24 {
            continue;
        }
        let from = (-d).max(0) as usize;
        let to = (q.len() as i64).min(text.len() as i64 - d).max(0) as usize;
        let (mut best, mut best_range) = (0i64, (0usize, 0usize));
        let (mut score, mut begin) = (0i64, from);
        for i in from..to {
            let t = text[(i as i64 + d) as usize];
            let hit = q[i] == t && code(q[i]).is_some();
            score += if hit { 1 } else { -3 };
            if score <= 0 {
                score = 0;
                begin = i + 1;
            } else if score > best {
                best = score;
                best_range = (begin, i + 1);
            }
        }
        let (q0, q1) = best_range;
        if q1 <= q0 {
            continue;
        }
        let mismatches: Vec<usize> = (q0..q1)
            .filter(|i| q[*i] != text[(*i as i64 + d) as usize])
            .collect();
        let seg = Segment {
            d,
            q0,
            q1,
            mismatches,
        };
        if seg.matched() >= min_match[qi] {
            out.push((qi, seg));
        }
    }
    out
}

/// Segments of one query on one tile that lie close together: one binding site (a split
/// binding region, as of a padlock, gives two segments).
#[derive(Debug, Clone)]
struct Cluster {
    target: usize,
    tile: usize,
    /// The query is the given sequence itself (it pairs with the target only if it were
    /// reversed and complemented: an orientation error).
    sense: bool,
    t0: i64,
    t1: i64,
    segments: Vec<Segment>,
}

impl Cluster {
    fn score(&self) -> usize {
        self.segments.iter().map(Segment::matched).sum()
    }
}

fn clusters(mut segs: Vec<(usize, usize, bool, Segment)>, reach: i64) -> Vec<Cluster> {
    segs.sort_by_key(|(t, tile, sense, s)| (*t, *tile, *sense, s.t0()));
    let mut out: Vec<Cluster> = Vec::new();
    for (target, tile, sense, s) in segs {
        if let Some(c) = out.last_mut() {
            if c.target == target && c.tile == tile && c.sense == sense && s.t0() <= c.t1 + reach {
                // One query base pairs with one tile base: a segment that overlaps one of the
                // cluster in the query is another placement (a copy of a repeat), its own
                // cluster.
                let clash = c.segments.iter().any(|o| o.q0 < s.q1 && s.q0 < o.q1);
                if !clash {
                    c.segments.push(s);
                    c.t0 = c.segments.iter().map(Segment::t0).min().unwrap_or(c.t0);
                    c.t1 = c.segments.iter().map(Segment::t1).max().unwrap_or(c.t1);
                    continue;
                }
            }
        }
        out.push(Cluster {
            target,
            tile,
            sense,
            t0: s.t0(),
            t1: s.t1(),
            segments: vec![s],
        });
    }
    out
}

/// Whether a built column carries bases of the site.
fn from_site(plan: &Plan, exprs: &HashMap<ColumnId, &SeqExpr>, e: &SeqExpr) -> bool {
    match e {
        SeqExpr::Column(c) => match plan.columns[*c].origin {
            Origin::Site | Origin::SitePart { .. } => true,
            _ => exprs
                .get(c)
                .is_some_and(|inner| from_site(plan, exprs, inner)),
        },
        SeqExpr::Concat(items) => items.iter().any(|i| from_site(plan, exprs, i)),
        SeqExpr::Rc(inner) | SeqExpr::Reverse(inner) => from_site(plan, exprs, inner),
        SeqExpr::Slice { base, .. } => from_site(plan, exprs, base),
        SeqExpr::If {
            then, otherwise, ..
        } => from_site(plan, exprs, then) || from_site(plan, exprs, otherwise),
        _ => false,
    }
}

pub(crate) fn build_exprs(plan: &Plan) -> HashMap<ColumnId, &SeqExpr> {
    let mut out = HashMap::new();
    for n in &plan.nodes {
        match &n.op {
            Op::Build(b) => {
                out.insert(b.out, &b.expr);
            }
            Op::Finalize(f) => {
                for b in &f.builds {
                    out.entry(b.out).or_insert(&b.expr);
                }
            }
            _ => {}
        }
    }
    out
}

/// How an expression carries the site: `Some(true)` as the site's own sequence (a DNA probe
/// such as an Oligopaint homology), `Some(false)` as its reverse complement (the usual binding
/// region), `None` not at all.
fn site_orientation(plan: &Plan, exprs: &HashMap<ColumnId, &SeqExpr>, e: &SeqExpr) -> Option<bool> {
    match e {
        SeqExpr::Column(c) => match plan.columns[*c].origin {
            Origin::Site | Origin::SitePart { .. } => Some(true),
            _ => exprs
                .get(c)
                .and_then(|inner| site_orientation(plan, exprs, inner)),
        },
        SeqExpr::Concat(items) => items.iter().find_map(|i| site_orientation(plan, exprs, i)),
        SeqExpr::Rc(inner) => site_orientation(plan, exprs, inner).map(|s| !s),
        SeqExpr::Reverse(inner) => site_orientation(plan, exprs, inner),
        SeqExpr::Slice { base, .. } => site_orientation(plan, exprs, base),
        SeqExpr::If {
            then, otherwise, ..
        } => {
            site_orientation(plan, exprs, then).or_else(|| site_orientation(plan, exprs, otherwise))
        }
        _ => None,
    }
}

/// Whether the protocol's oligos carry the site as it is (rather than its reverse complement):
/// the orientation in which a given probe must pair with the target.
fn site_sense(plan: &Plan) -> bool {
    let exprs = build_exprs(plan);
    candidate_columns(plan)
        .iter()
        .find_map(|c| exprs.get(c).and_then(|e| site_orientation(plan, &exprs, e)))
        .unwrap_or(false)
}

/// The columns a given sequence may be: the emitted oligos, then the named parts and oligos
/// built from the site, in plan order.
fn candidate_columns(plan: &Plan) -> Vec<ColumnId> {
    let exprs = build_exprs(plan);
    let mut out: Vec<ColumnId> = plan
        .emit()
        .map(|e| e.oligos.iter().map(|o| o.column).collect())
        .unwrap_or_default();
    let mut built: Vec<ColumnId> = exprs.keys().copied().collect();
    built.sort_unstable();
    for c in built {
        let named = matches!(plan.columns[c].origin, Origin::Part | Origin::Oligo);
        if named && !out.contains(&c) && from_site(plan, &exprs, exprs[&c]) {
            out.push(c);
        }
    }
    out
}

pub(crate) fn extract_node(plan: &Plan) -> &Extract {
    match &plan.nodes[0].op {
        Op::Extract(x) => x,
        _ => unreachable!("a verified plan starts with extract"),
    }
}

/// Runs every build of the plan, in schedule order, on `table`.
fn build_all(plan: &Plan, table: &mut Table) -> Result<(), RunError> {
    for step in plan.schedule() {
        if let Action::Build(b) = plan.action(&step) {
            eval::build(plan, table, b)?;
        }
    }
    Ok(())
}

/// Every base changed (A->C->G->T->A): the positions of a built sequence that change with
/// the site are those it takes from the site.
fn shifted(seq: &[u8]) -> Seq {
    Rc::from(
        seq.iter()
            .map(|b| match b {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                b'T' => b'A',
                other => *other,
            })
            .collect::<Vec<u8>>(),
    )
}

/// Hamming distance with `N` on either side matching anything; `None` for unequal lengths.
fn distance(built: &[u8], given: &[u8]) -> Option<Vec<usize>> {
    (built.len() == given.len()).then(|| {
        built
            .iter()
            .zip(given)
            .enumerate()
            .filter(|(_, (a, b))| {
                let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
                a != b && a != b'N' && b != b'N'
            })
            .map(|(i, _)| i)
            .collect()
    })
}

/// A row of the audit table that does not come from the protocol's windows: the site is
/// given (the target under an orientation error, the reverse complement of a probe that was
/// not placed).
fn literal_row(
    plan: &Plan,
    x: &Extract,
    target: usize,
    site: &[u8],
) -> Result<Option<Table>, RunError> {
    if site.is_empty() {
        return Ok(None);
    }
    let mut bound = Bound {
        tiles: vec![Vec::new(); plan.targets.len()],
        ..Bound::default()
    };
    bound.tiles[target] = vec![Tile {
        seq: site.to_vec(),
        ..Tile::default()
    }];
    let x = Extract {
        length: Len::exact(site.len() as u64),
        step: 1,
        ..x.clone()
    };
    let mut table = eval::extract_where(plan, &x, &bound, &mut |_, _, s, _| s == 0)?;
    if table.rows() == 0 {
        return Ok(None);
    }
    table.take(&[0]);
    Ok(Some(table))
}

/// Provenance columns of `like`, empty, for the rows of `table` (which has none).
fn pad_provenance(table: &mut Table, like: &[(String, Cells)]) {
    let n = table.rows();
    table.provenance = like
        .iter()
        .map(|(name, cells)| {
            let empty = match cells {
                Cells::Int(_) => Cells::Int(vec![None; n]),
                _ => Cells::Text(vec![String::new(); n]),
            };
            (name.clone(), empty)
        })
        .collect();
}

fn diagnostics(e: RunError, span: Span) -> Vec<Diagnostic> {
    vec![Diagnostic::error(e.code, span, e.message)]
}

fn positions_text(positions: &[usize]) -> String {
    let shown: Vec<String> = positions.iter().take(12).map(usize::to_string).collect();
    let more = positions.len().saturating_sub(12);
    if more > 0 {
        format!("{} and {more} more", shown.join(", "))
    } else {
        shown.join(", ")
    }
}

/// A number for a message: integers without decimals, else at most 3 decimals.
pub fn number_text(v: f64) -> String {
    if !v.is_finite() {
        return "undefined".into();
    }
    if v == v.round() && v.abs() < 1e15 {
        return format!("{}", v as i64);
    }
    let s = format!("{v:.3}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

fn with_unit(v: f64, unit: Option<&str>) -> String {
    match unit {
        Some("%") => format!("{} %", number_text(v)),
        Some(u) => format!("{} {u}", number_text(v)),
        None => number_text(v),
    }
}

// ---------------------------------------------------------------------------------------------
// Retargeting

/// The plan's targets for this probe set: those the probes state (every protocol target
/// when a probe states none), and a stated gene the protocol does not list, when the
/// protocol can take it (no per-target table, a transcript source). Returns the spans of the
/// new targets.
fn retarget(plan: &mut Plan, probes: &[Probe], spans: &[Span]) -> Vec<Span> {
    let x = extract_node(plan);
    let can_add = plan.params.is_empty()
        && matches!(x.source.as_str(), "mrna" | "cds" | "utr")
        && plan.reference.as_deref().is_some_and(|r| r != "none");
    let mut stated: Vec<&str> = Vec::new();
    for p in probes {
        for t in &p.targets {
            if !stated.contains(&t.as_str()) {
                stated.push(t);
            }
        }
    }
    let all_stated = !stated.is_empty() && probes.iter().all(|p| !p.targets.is_empty());
    // A target that a `subject_*` measurement names stays, also when no probe states it: its
    // sequence is what the probes are measured against (`upl.md` 9.1).
    let subjects = crate::subject::named_targets(plan);
    let mut targets = Vec::new();
    let mut out_spans = Vec::new();
    for (i, t) in plan.targets.iter().enumerate() {
        if !all_stated || stated.contains(&t.name.as_str()) || subjects.contains(&t.name) {
            targets.push(t.clone());
            out_spans.push(spans.get(i).copied().unwrap_or_default());
        }
    }
    if can_add {
        for name in stated {
            if !targets.iter().any(|t| t.name == name) {
                targets.push(upl_plan::Target {
                    name: name.to_string(),
                    kind: "gene",
                    sequence: None,
                    transcript: None,
                    gene: None,
                    rows: Vec::new(),
                    values: Vec::new(),
                });
                out_spans.push(Span::default());
            }
        }
    }
    if !targets.is_empty() {
        plan.targets = targets;
    }
    out_spans
}

// ---------------------------------------------------------------------------------------------
// The audit

/// Where a probe's row comes from.
enum Row {
    /// A window of the protocol (a row of the extraction).
    Window(usize),
    /// A given site, at these positions on the target (`None`: not on the target).
    Literal(usize, Vec<u8>, Option<(i64, i64)>),
}

struct Placed {
    placement: Placement,
    row: Option<Row>,
    /// `(column, sequence)` that replace the built sequences of this probe.
    overrides: Vec<(ColumnId, Seq)>,
}

/// Audits `probes` against `plan`. `Err`: the audit cannot run (the plan has nodes this
/// executor cannot run, the reference or an index is missing, a plugin does not bind).
pub fn audit(
    plan: &Plan,
    options: &Options,
    probes: &[Probe],
    settings: &Settings,
) -> Result<Report, Vec<Diagnostic>> {
    let mut plan = plan.clone();
    let mut notes = Vec::new();
    if let Some(r) = plan.relax.take() {
        let _ = r;
        notes.push(Diagnostic::warning(
            RELAX_IGNORED,
            Span::default(),
            "`relax`: an audit checks the base requirements; the relaxed levels are not \
             evaluated",
        ));
    }
    let spans = if settings.no_reference {
        options.target_spans.to_vec()
    } else {
        retarget(&mut plan, probes, options.target_spans)
    };
    let unsupported = crate::preflight(&plan);
    if !unsupported.is_empty() {
        return Err(unsupported);
    }
    let plugins = crate::bind_plugins(&plan, options)?;
    let inputs = bind::Inputs {
        genomes: options.genomes,
        continue_invalid: true,
        base_dir: options.base_dir,
        gtf_cache: options.gtf_cache.clone(),
        target_spans: &spans,
    };
    let bound = match bind::bind(&plan, &inputs) {
        Ok(b) => b,
        Err(bind::Failure::Fatal(d)) | Err(bind::Failure::Stopped { diagnostics: d, .. }) => {
            plugins.shutdown();
            return Err(d);
        }
    };
    notes.extend(bound.notes.iter().cloned());
    let align = match align::Context::open(&plan, &bound, options) {
        Ok(a) => a,
        Err(d) => {
            plugins.shutdown();
            return Err(d);
        }
    };
    let programs = match optimise::Programs::open(
        &plan,
        options.tools_dir,
        options.threads,
        options.backend,
    ) {
        Ok(mut p) => {
            if let Some(p) = p.as_mut() {
                p.bind_subjects(&bound.subjects);
            }
            p
        }
        Err(d) => {
            plugins.shutdown();
            return Err(d);
        }
    };
    let mut auditor = Auditor {
        plan: &plan,
        bound: &bound,
        settings,
        probes,
        seqs: probes.iter().map(|p| clean(&p.seq)).collect(),
        table: Table::new(plan.columns.len()),
        plugins,
        align,
        programs,
        findings: Vec::new(),
        notes,
        overrides: HashMap::new(),
        index: HashMap::new(),
        on_target: HashSet::new(),
        site_sense: site_sense(&plan),
        batch: match options.batch_size {
            0 => crate::DEFAULT_BATCH,
            n => n,
        },
    };
    let result = auditor.run();
    let Auditor {
        plugins,
        findings,
        notes,
        programs,
        table,
        ..
    } = auditor;
    plugins.shutdown();
    let (placements, tsv) = result?;
    let mut table = table;
    table.settle();
    let measured: Vec<ColumnId> = plan
        .columns
        .iter()
        .filter(|c| {
            matches!(
                c.origin,
                Origin::Measure | Origin::Detail { .. } | Origin::Step { .. }
            )
        })
        .map(|c| c.id)
        .collect();
    let mut rows: HashMap<usize, usize> = HashMap::new();
    for (row, p) in table.tag.iter().enumerate() {
        rows.entry(*p).or_insert(row);
    }
    let results = probes
        .iter()
        .enumerate()
        .zip(placements)
        .map(|((i, p), placement)| {
            let values = rows
                .get(&i)
                .map(|row| {
                    measured
                        .iter()
                        .filter_map(|c| {
                            table
                                .col(*c)
                                .map(|cells| (plan.columns[*c].name.clone(), cells.json(*row)))
                        })
                        .collect()
                })
                .unwrap_or_default();
            let sequences = rows
                .get(&i)
                .map(|row| {
                    plan.columns
                        .iter()
                        .filter(|c| matches!(c.origin, Origin::Part | Origin::Oligo))
                        .filter_map(|c| match table.col(c.id) {
                            Some(Cells::Seq(cells)) => Some((
                                c.name.clone(),
                                String::from_utf8_lossy(&cells[*row]).into_owned(),
                            )),
                            _ => None,
                        })
                        .collect()
                })
                .unwrap_or_default();
            ProbeResult {
                name: p.name.clone(),
                sequence: String::from_utf8_lossy(&clean(&p.seq)).into_owned(),
                targets: p.targets.clone(),
                placement,
                values,
                sequences,
            }
        })
        .collect();
    let optimizer = programs
        .as_ref()
        .map(|p| serde_json::Value::Object(p.reports.clone()))
        .unwrap_or(serde_json::Value::Null);
    let mut notes = notes;
    if let Some(p) = &programs {
        notes.extend(p.notes.iter().cloned());
    }
    Ok(Report {
        protocol: plan.protocol.clone(),
        probes: results,
        findings,
        table: tsv,
        notes,
        optimizer,
    })
}

struct Auditor<'a> {
    plan: &'a Plan,
    bound: &'a Bound,
    settings: &'a Settings,
    probes: &'a [Probe],
    seqs: Vec<Vec<u8>>,
    table: Table,
    plugins: Plugins,
    align: Option<align::Context>,
    programs: Option<optimise::Programs>,
    findings: Vec<Finding>,
    notes: Vec<Diagnostic>,
    /// By column: `(probe, sequence)` that replace what the build gives.
    overrides: HashMap<ColumnId, Vec<(usize, Seq)>>,
    /// The unit number of each probe.
    index: HashMap<usize, i64>,
    /// The probes found on a target (placed, on another target, or in the wrong orientation).
    on_target: HashSet<usize>,
    /// The protocol's oligos carry the site itself, not its reverse complement.
    site_sense: bool,
    batch: usize,
}

type Walked = (Vec<Placement>, Option<String>);

impl Auditor<'_> {
    fn finding(&mut self, f: Finding) {
        self.findings.push(f);
    }

    fn simple(
        &mut self,
        code: &'static str,
        level: Level,
        check: &str,
        probes: Vec<usize>,
        message: String,
        suggestion: Option<String>,
    ) {
        self.finding(Finding {
            code,
            level,
            check: check.into(),
            rule: None,
            probes,
            message,
            value: None,
            bound: None,
            margin: None,
            unit: None,
            suggestion,
            span: Span::default(),
        });
    }

    fn target_index(&self, name: &str) -> Option<usize> {
        self.plan.targets.iter().position(|t| t.name == name)
    }

    fn run(&mut self) -> Result<Walked, Vec<Diagnostic>> {
        let plan = self.plan;
        let x = extract_node(plan).clone();
        self.check_sequences();
        if let Some(ctx) = &mut self.align {
            let needs = plan
                .measures()
                .iter()
                .any(|m| eval::arg(&m.args, "exempt").is_some());
            if needs {
                // What `exempt: copies` compares other genes with: every window of the target.
                let full = eval::extract(plan, &x, self.bound)
                    .map_err(|e| diagnostics(e, plan.spans.column("site")))?;
                ctx.capture_coverage(plan, &full, &x);
            }
        }
        let placed = self.place(&x)?;
        let walked = self.assemble(&x, placed)?;
        self.where_else();
        Ok(walked)
    }

    /// The site a probe pairs with, as the protocol's oligos carry it.
    fn site_of(&self, i: usize) -> Vec<u8> {
        if self.site_sense {
            self.seqs[i].clone()
        } else {
            rc(&self.seqs[i])
        }
    }

    /// For a probe found on no target: where its site occurs, from the protocol's first
    /// `mapped_genes` measurement.
    fn where_else(&mut self) {
        let plan = self.plan;
        let Some((name, column)) = plan
            .measures()
            .into_iter()
            .find(|m| m.function == "mapped_genes")
            .and_then(|m| {
                align::detail_of(plan, m.out, "off_targets")
                    .map(|c| (plan.columns[m.out].name.clone(), c))
            })
        else {
            return;
        };
        for f in &mut self.findings {
            if f.code != NOT_FOUND {
                continue;
            }
            let Some(row) = f
                .probes
                .first()
                .and_then(|p| self.table.tag.iter().position(|t| t == p))
            else {
                continue;
            };
            let text = self
                .table
                .col(column)
                .map(|c| c.text(row))
                .unwrap_or_default();
            f.suggestion = Some(if text.is_empty() {
                format!(
                    "its site occurs in no transcript within the mismatches of `{name}`: check \
                     the sequence"
                )
            } else {
                format!("its site occurs in {text} (`{name}`, gene:mismatches): check the target")
            });
        }
    }

    fn check_sequences(&mut self) {
        let mut seen: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
        for (i, s) in self.seqs.clone().iter().enumerate() {
            if s.is_empty() {
                self.simple(
                    BAD_SEQUENCE,
                    Level::Error,
                    "sequence",
                    vec![i],
                    "the sequence is empty".into(),
                    None,
                );
                continue;
            }
            if let Some(at) = s.iter().position(|b| !b"ACGTNRYSWKMBDHV".contains(b)) {
                self.simple(
                    BAD_SEQUENCE,
                    Level::Error,
                    "sequence",
                    vec![i],
                    format!(
                        "letter `{}` at position {} is not a nucleotide",
                        s[at] as char,
                        at + 1
                    ),
                    None,
                );
            }
            seen.entry(s.clone()).or_default().push(i);
        }
        let mut groups: Vec<Vec<usize>> = seen.into_values().filter(|v| v.len() > 1).collect();
        groups.sort();
        for g in groups {
            let names: Vec<&str> = g.iter().map(|i| self.probes[*i].name.as_str()).collect();
            self.simple(
                DUPLICATE,
                Level::Warning,
                "duplicate",
                g.clone(),
                format!(
                    "{} probes have the same sequence: {}",
                    g.len(),
                    names.join(", ")
                ),
                Some("keep one of them".into()),
            );
        }
    }

    /// Finds every probe's site and how it matches the protocol.
    fn place(&mut self, x: &Extract) -> Result<Vec<Placed>, Vec<Diagnostic>> {
        let plan = self.plan;
        let n = self.probes.len();
        let mut out: Vec<Placed> = (0..n)
            .map(|_| Placed {
                placement: Placement::default(),
                row: None,
                overrides: Vec::new(),
            })
            .collect();
        let emitted: Option<ColumnId> =
            plan.emit().and_then(|e| e.oligos.first()).map(|o| o.column);
        // Columns given for the probes.
        for (i, p) in self.probes.iter().enumerate() {
            for (name, seq) in &p.parts {
                if let Some(c) = plan.column_named(name) {
                    out[i].overrides.push((c.id, Rc::from(clean(seq))));
                }
            }
        }
        if self.settings.no_reference {
            for (i, o) in out.iter_mut().enumerate() {
                o.placement.status = "unplaced";
                if !self.seqs[i].is_empty() {
                    o.row = Some(Row::Literal(0, self.site_of(i), None));
                    if let Some(c) = emitted {
                        o.overrides.push((c, Rc::from(self.seqs[i].clone())));
                    }
                }
            }
            return Ok(out);
        }
        let lengths = eval::window_lengths(x);
        let longest = lengths.last().map_or(0, |(l, _)| *l) as i64;
        // Seed search of every probe, both orientations, on every target's tiles.
        let mut queries: Vec<Vec<u8>> = Vec::new();
        let mut min_match: Vec<usize> = Vec::new();
        for s in &self.seqs {
            // One segment of a split binding region (the arms of a padlock) may be short; the
            // segments of one site together must pair over `PAIRED` bases.
            let segment = 10.min(s.len().saturating_sub(2)).max(SEED);
            queries.push(rc(s));
            queries.push(s.clone());
            min_match.extend([segment, segment]);
        }
        let mut found: Vec<Vec<(usize, usize, bool, Segment)>> = vec![Vec::new(); n];
        for (t, tiles) in self.bound.tiles.iter().enumerate() {
            if self.bound.invalid.get(t).copied().unwrap_or(false) {
                continue;
            }
            for (ti, tile) in tiles.iter().enumerate() {
                for (q, seg) in segments(&queries, &tile.seq, &min_match) {
                    found[q / 2].push((t, ti, q % 2 == 1, seg));
                }
            }
        }
        let mut chosen: Vec<Option<Cluster>> = vec![None; n];
        for i in 0..n {
            let p = &self.probes[i];
            if self.seqs[i].is_empty() {
                out[i].placement.status = "not_found";
                continue;
            }
            let stated: Vec<usize> = p
                .targets
                .iter()
                .filter_map(|t| self.target_index(t))
                .filter(|t| !self.bound.invalid.get(*t).copied().unwrap_or(false))
                .collect();
            if !p.targets.is_empty() && stated.is_empty() {
                let why: Vec<String> = p
                    .targets
                    .iter()
                    .map(|t| match self.target_index(t) {
                        Some(_) => format!("`{t}` is not in the reference"),
                        None => format!("`{t}` is not a target of the protocol"),
                    })
                    .collect();
                self.simple(
                    NO_TARGET,
                    Level::Error,
                    "target",
                    vec![i],
                    why.join("; "),
                    Some(
                        "name a gene of the reference, or a target of the protocol (a protocol \
                         with a per-target table takes only its own targets)"
                            .into(),
                    ),
                );
                out[i].placement.status = "no_target";
                out[i].row = Some(Row::Literal(0, self.site_of(i), None));
                if let Some(c) = emitted {
                    out[i].overrides.push((c, Rc::from(self.seqs[i].clone())));
                }
                continue;
            }
            let all = clusters(std::mem::take(&mut found[i]), longest.max(1));
            let enough = PAIRED.min(self.seqs[i].len().saturating_sub(2)).max(SEED);
            let tiles = &self.bound.tiles;
            // Where a cluster starts on its target, and how far that is from the given start.
            let at = |c: &Cluster| tiles[c.target][c.tile].offset + c.t0 + 1;
            let off = |c: &Cluster| p.start.map_or(0, |s| (at(c) - s).abs());
            let best = |sense: bool, on: &dyn Fn(usize) -> bool| {
                all.iter()
                    .filter(|c| c.sense == sense && on(c.target) && c.score() >= enough)
                    .max_by_key(|c| {
                        (
                            c.score(),
                            std::cmp::Reverse(off(c)),
                            std::cmp::Reverse((c.target, c.tile, c.t0)),
                        )
                    })
                    .cloned()
            };
            // Further places of the target with the same pairing: a repeat.
            let others = |c: &Cluster| -> Vec<i64> {
                let mut v: Vec<i64> = all
                    .iter()
                    .filter(|o| {
                        o.sense == c.sense
                            && o.target == c.target
                            && o.score() == c.score()
                            && at(o) != at(c)
                    })
                    .map(at)
                    .collect();
                v.sort_unstable();
                v.dedup();
                v
            };
            let on_stated = |t: usize| stated.is_empty() || stated.contains(&t);
            let anywhere = |_: usize| true;
            let names = |ts: &[usize]| -> String {
                ts.iter()
                    .map(|t| self.plan.targets[*t].name.clone())
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            let proper = self.site_sense;
            if let Some(c) = best(proper, &anywhere) {
                let more = others(&c);
                if !more.is_empty() {
                    let shown: Vec<String> = more.iter().take(6).map(i64::to_string).collect();
                    self.simple(
                        SEVERAL_SITES,
                        Level::Note,
                        "target",
                        vec![i],
                        format!(
                            "its binding site occurs {} more time(s) on {} (starting at {}{}); \
                             measured at {}",
                            more.len(),
                            self.plan.targets[c.target].name,
                            shown.join(", "),
                            if more.len() > 6 { ", ..." } else { "" },
                            at(&c)
                        ),
                        Some(if p.start.is_some() {
                            "the probe binds every copy".into()
                        } else {
                            "the probe binds every copy; a `start` column chooses the one to \
                             measure"
                                .into()
                        }),
                    );
                }
            }
            if let Some(c) = best(proper, &on_stated) {
                out[i].placement.status = "placed";
                chosen[i] = Some(c);
            } else if let Some(c) = best(proper, &anywhere) {
                let other = self.plan.targets[c.target].name.clone();
                self.simple(
                    OTHER_TARGET,
                    Level::Error,
                    "target",
                    vec![i],
                    format!(
                        "does not bind {}; it binds {other} (protocol target)",
                        names(&stated)
                    ),
                    Some(format!("state {other} as its target, or replace the probe")),
                );
                out[i].placement.status = "other_target";
                chosen[i] = Some(c);
            } else if let Some(c) = best(!proper, &on_stated).or_else(|| best(!proper, &anywhere)) {
                let target = self.plan.targets[c.target].name.clone();
                let tile = &self.bound.tiles[c.target][c.tile];
                let (s, e) = (tile.offset + c.t0 + 1, tile.offset + c.t1);
                self.simple(
                    ORIENTATION,
                    Level::Error,
                    "orientation",
                    vec![i],
                    if proper {
                        format!(
                            "the probe is the reverse complement of {target} at {s}-{e}, but \
                             the protocol's oligos carry the site itself: the opposite strand"
                        )
                    } else {
                        format!(
                            "the probe is the sense sequence of {target} at {s}-{e}, not its \
                             reverse complement: it cannot hybridise to the RNA"
                        )
                    },
                    Some("use the reverse complement of this sequence".into()),
                );
                out[i].placement = Placement {
                    status: "orientation",
                    target: Some(target),
                    start: Some(s),
                    end: Some(e),
                    ..Placement::default()
                };
                let site =
                    tile.seq[c.t0.max(0) as usize..(c.t1 as usize).min(tile.seq.len())].to_vec();
                out[i].row = Some(Row::Literal(c.target, site, Some((s, e))));
                if let Some(col) = emitted {
                    out[i].overrides.push((col, Rc::from(self.seqs[i].clone())));
                }
            } else {
                let searched = if stated.is_empty() {
                    (0..self.plan.targets.len())
                        .filter(|t| !self.bound.invalid.get(*t).copied().unwrap_or(false))
                        .collect::<Vec<_>>()
                } else {
                    stated.clone()
                };
                self.simple(
                    NOT_FOUND,
                    Level::Error,
                    "target",
                    vec![i],
                    format!(
                        "binds none of the targets searched ({}): no stretch of 15 nt or more \
                         pairs with them, in either orientation",
                        names(&searched)
                    ),
                    Some(
                        "check the target and the sequence; the off-target measurements below \
                         say where its reverse complement occurs"
                            .into(),
                    ),
                );
                out[i].placement.status = "not_found";
                let t = stated.first().copied().unwrap_or(0);
                out[i].row = Some(Row::Literal(t, self.site_of(i), None));
                if let Some(c) = emitted {
                    out[i].overrides.push((c, Rc::from(self.seqs[i].clone())));
                }
            }
        }
        self.match_windows(x, &lengths, &chosen, &mut out, emitted)?;
        Ok(out)
    }

    /// Cuts the protocol's windows around each placed probe, builds its oligos and parts, and
    /// keeps the window, layout and unit number whose sequence matches the given one best.
    fn match_windows(
        &mut self,
        x: &Extract,
        lengths: &[(usize, Vec<Vec<u64>>)],
        chosen: &[Option<Cluster>],
        out: &mut [Placed],
        emitted: Option<ColumnId>,
    ) -> Result<(), Vec<Diagnostic>> {
        let plan = self.plan;
        let site_span = plan.spans.column("site");
        let layouts: HashMap<usize, usize> =
            lengths.iter().map(|(l, c)| (*l, c.len().max(1))).collect();
        // Windows per probe.
        let mut wanted: Vec<Vec<(usize, usize, usize, usize)>> = vec![Vec::new(); chosen.len()];
        let mut all: HashSet<(usize, usize, usize, usize)> = HashSet::new();
        for (i, c) in chosen.iter().enumerate() {
            let Some(c) = c else { continue };
            let n = self.bound.tiles[c.target][c.tile].seq.len() as i64;
            for (len, _) in lengths {
                let l = *len as i64;
                let (lo, hi) = (c.t0.min(c.t1 - l) - 6, c.t0.max(c.t1 - l) + 6);
                let (lo, hi) = (lo.max(0), hi.min(n - l));
                let mut starts: Vec<i64> = (lo..=hi).collect();
                if starts.len() > 400 {
                    let mid = (c.t0 + c.t1 - l) / 2;
                    starts.sort_by_key(|s| (s - mid).abs());
                    starts.truncate(400);
                }
                for s in starts {
                    let key = (c.target, c.tile, s as usize, *len);
                    wanted[i].push(key);
                    all.insert(key);
                }
            }
        }
        if all.is_empty() {
            return self.fallback_rows(chosen, out, emitted, &HashMap::new(), None);
        }
        let x1 = Extract {
            step: 1,
            ..x.clone()
        };
        let mut seen: Vec<(usize, usize, usize, usize)> = Vec::new();
        let ext = eval::extract_where(plan, &x1, self.bound, &mut |t, tile, s, len| {
            let key = (t, tile, s, len);
            let keep = all.contains(&key);
            if keep {
                seen.push(key);
            }
            keep
        })
        .map_err(|e| diagnostics(e, site_span))?;
        let mut rows_of: HashMap<(usize, usize, usize, usize), (usize, usize)> = HashMap::new();
        let mut next = 0usize;
        for key in seen {
            let count = layouts.get(&key.3).copied().unwrap_or(1);
            rows_of.insert(key, (next, next + count));
            next += count;
        }
        // The rank by start of each placed probe within its target: its unit number in a
        // design (`select::assign_index`), unless one is given.
        let mut ordinal: HashMap<usize, i64> = HashMap::new();
        let mut per_target: BTreeMap<usize, Vec<(i64, usize)>> = BTreeMap::new();
        for (i, c) in chosen.iter().enumerate() {
            if let Some(c) = c {
                let tile = &self.bound.tiles[c.target][c.tile];
                per_target
                    .entry(c.target)
                    .or_default()
                    .push((tile.offset + c.t0, i));
            }
        }
        for list in per_target.values_mut() {
            list.sort_unstable();
            for (k, (_, i)) in list.iter().enumerate() {
                ordinal.insert(*i, k as i64 + 1);
            }
        }
        let reads_index = plan
            .finalize()
            .is_some_and(|f| f.builds.iter().any(|b| b.expr.reads_index()));
        let columns = candidate_columns(plan);
        // The candidate table: every window of every probe, at every unit number tried.
        let (mut order, mut owner, mut tried) = (Vec::new(), Vec::new(), Vec::new());
        for (i, keys) in wanted.iter().enumerate() {
            let Some(c) = &chosen[i] else { continue };
            let given = self.probes[i].index;
            let own = ordinal.get(&i).copied().unwrap_or(1);
            let mut indexes: Vec<i64> = given.into_iter().chain([own]).collect();
            if reads_index && given.is_none() {
                let count = per_target.get(&c.target).map_or(1, Vec::len).min(200) as i64;
                indexes.extend(1..=count.max(1));
            }
            let mut uniq = Vec::new();
            for k in indexes {
                if !uniq.contains(&k) {
                    uniq.push(k);
                }
            }
            for key in keys {
                let Some(&(a, b)) = rows_of.get(key) else {
                    continue;
                };
                for row in a..b {
                    for k in &uniq {
                        order.push(row);
                        owner.push(i);
                        tried.push(*k);
                    }
                }
            }
        }
        let mut cand = ext.clone();
        cand.take(&order);
        cand.tag = owner.clone();
        // Unit numbers are tried, not assigned: `distinct` wraps here instead of stopping.
        cand.provisional_index = true;
        if let Some(f) = plan.finalize() {
            cand.cols[f.index] = Some(Cells::Int(tried.iter().map(|k| Some(*k)).collect()));
        }
        build_all(plan, &mut cand).map_err(|e| diagnostics(e, Span::default()))?;
        // The best candidate of each probe: fewest differences, then the earlier column, then
        // the given or own unit number, then the earlier window.
        type Key = (usize, usize, usize, i64, usize);
        let cand_start: Vec<i64> = match cand.col(x.start) {
            Some(Cells::Int(v)) => v.iter().map(|s| s.unwrap_or(0)).collect(),
            _ => vec![0; cand.rows()],
        };
        let mut best: HashMap<usize, (Key, usize, ColumnId, Vec<usize>)> = HashMap::new();
        // The default checks have no construction to match: the site is where the probe pairs.
        let rows_to_match = if self.settings.by_alignment {
            0
        } else {
            cand.rows()
        };
        for r in 0..rows_to_match {
            let i = owner[r];
            let p = &self.probes[i];
            let own = ordinal.get(&i).copied().unwrap_or(1);
            let rank_index = if Some(tried[r]) == p.index || tried[r] == own {
                0
            } else {
                1
            };
            for (ci, c) in columns.iter().enumerate() {
                if let Some(name) = &p.column {
                    if plan.column_named(name).map(|col| col.id) != Some(*c) {
                        continue;
                    }
                }
                let Some(cells) = cand.col(*c) else { continue };
                let Some(diffs) = distance(cells.seq(r), &self.seqs[i]) else {
                    continue;
                };
                let off = p.start.map_or(0, |s| (cand_start[r] - s).abs());
                let key = (diffs.len(), ci, rank_index, off, r);
                if best.get(&i).is_none_or(|(k, ..)| key < *k) {
                    best.insert(i, (key, r, *c, diffs));
                }
            }
        }
        let mut fallback: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, keys) in wanted.iter().enumerate() {
            let Some(c) = &chosen[i] else { continue };
            let target = self.plan.targets[c.target].name.clone();
            let Some((_, r, col, diffs)) = best.remove(&i) else {
                let rows: Vec<usize> = keys
                    .iter()
                    .filter_map(|k| rows_of.get(k))
                    .flat_map(|(a, b)| *a..*b)
                    .collect();
                fallback.insert(i, rows);
                continue;
            };
            let ext_row = order[r];
            let index = tried[r];
            // Which positions of the matched column come from the site.
            let mut probe_row = ext.clone();
            probe_row.take(&[ext_row]);
            probe_row.provisional_index = true;
            let mut moved = probe_row.clone();
            for (id, cells) in moved.cols.iter_mut().enumerate() {
                let is_site = matches!(
                    plan.columns[id].origin,
                    Origin::Site | Origin::SitePart { .. }
                );
                if let (true, Some(Cells::Seq(v))) = (is_site, cells.as_mut()) {
                    v[0] = shifted(&v[0]);
                }
            }
            let mut site_bases: Vec<bool> = Vec::new();
            if let Some(f) = plan.finalize() {
                probe_row.cols[f.index] = Some(Cells::Int(vec![Some(index)]));
                moved.cols[f.index] = Some(Cells::Int(vec![Some(index)]));
            }
            if build_all(plan, &mut probe_row).is_ok() && build_all(plan, &mut moved).is_ok() {
                if let (Some(a), Some(b)) = (probe_row.col(col), moved.col(col)) {
                    site_bases = a.seq(0).iter().zip(b.seq(0)).map(|(x, y)| x != y).collect();
                }
            }
            let (mut mism, mut other) = (Vec::new(), Vec::new());
            for d in &diffs {
                if site_bases.get(*d).copied().unwrap_or(false) {
                    mism.push(d + 1);
                } else {
                    other.push(d + 1);
                }
            }
            let start = match ext.col(x.start) {
                Some(Cells::Int(v)) => v[ext_row],
                _ => None,
            };
            let end = match ext.col(x.end) {
                Some(Cells::Int(v)) => v[ext_row],
                _ => None,
            };
            let name = plan.columns[col].name.clone();
            if !mism.is_empty() {
                self.simple(
                    BINDING_MISMATCH,
                    Level::Warning,
                    "target",
                    vec![i],
                    format!(
                        "{} mismatch(es) to {target} at position(s) {} of the probe (site \
                         {}-{})",
                        mism.len(),
                        positions_text(&mism),
                        start.map_or("?".into(), |v| v.to_string()),
                        end.map_or("?".into(), |v| v.to_string())
                    ),
                    Some(
                        "a mismatch weakens the duplex; check the reference (a SNP, another \
                         assembly) or replace the probe"
                            .into(),
                    ),
                );
            }
            if !other.is_empty() {
                let level = self.settings.level_or("structure", Level::Warning);
                self.simple(
                    STRUCTURE,
                    level,
                    "structure",
                    vec![i],
                    format!(
                        "differs from `{name}` as the protocol builds it at {} position(s) \
                         outside the binding region: {}",
                        other.len(),
                        positions_text(&other)
                    ),
                    Some(
                        "check the readout, primer or backbone sequences against the \
                         protocol's tables"
                            .into(),
                    ),
                );
            }
            out[i].placement = Placement {
                status: out[i].placement.status,
                target: Some(target),
                start,
                end,
                matched_as: Some(name),
                index: Some(index),
                mismatches: mism,
                differences: other,
                measured: false,
            };
            out[i].row = Some(Row::Window(ext_row));
            out[i].overrides.push((col, Rc::from(self.seqs[i].clone())));
            self.index.insert(i, index);
        }
        self.fallback_rows(chosen, out, emitted, &fallback, Some((&ext, x, &ordinal)))?;
        // The rows of the extraction stay with the table assembled next.
        self.table = ext;
        Ok(())
    }

    /// Probes placed on a target whose length matches no oligo or part of the protocol: the
    /// window that covers the binding site best (exactly, when the protocol has a window of
    /// that length), with the given sequence as the emitted oligo.
    fn fallback_rows(
        &mut self,
        chosen: &[Option<Cluster>],
        out: &mut [Placed],
        emitted: Option<ColumnId>,
        rows: &HashMap<usize, Vec<usize>>,
        ext: Option<(&Table, &Extract, &HashMap<usize, i64>)>,
    ) -> Result<(), Vec<Diagnostic>> {
        for (i, c) in chosen.iter().enumerate() {
            let Some(c) = c else { continue };
            if out[i].row.is_some() {
                continue;
            }
            let tile = &self.bound.tiles[c.target][c.tile];
            let target = self.plan.targets[c.target].name.clone();
            let (s, e) = (tile.offset + c.t0 + 1, tile.offset + c.t1);
            let mut picked: Option<usize> = None;
            if let (Some((ext, x, _)), Some(candidates)) = (ext, rows.get(&i)) {
                let (starts, ends) = match (ext.col(x.start), ext.col(x.end)) {
                    (Some(Cells::Int(a)), Some(Cells::Int(b))) => (a, b),
                    _ => return Ok(()),
                };
                picked = candidates.iter().copied().max_by_key(|r| {
                    let (a, b) = (starts[*r].unwrap_or(0), ends[*r].unwrap_or(0));
                    let overlap = (b.min(e) - a.max(s) + 1).max(0);
                    let off = (a - s).abs() + (b - e).abs();
                    (overlap, std::cmp::Reverse(off), std::cmp::Reverse(*r))
                });
            }
            let len = self.seqs[i].len();
            let level = self.settings.level_or("structure", Level::Warning);
            let message = match self.plan.emit().and_then(|e| e.oligos.first()) {
                Some(o) => format!(
                    "its length ({len} nt) matches neither the oligo `{}` nor a part built \
                     from the site; it is measured at the window that covers its binding site \
                     ({target}:{s}-{e}), with the given sequence as `{}`",
                    o.name, o.name
                ),
                None => format!("its length ({len} nt) matches no oligo of the protocol"),
            };
            if !self.settings.by_alignment {
                self.simple(STRUCTURE, level, "structure", vec![i], message, None);
            }
            let mismatches: Vec<usize> = {
                let mut v: Vec<usize> = c
                    .segments
                    .iter()
                    .flat_map(|seg| seg.mismatches.iter().map(|q| len - q))
                    .collect();
                v.sort_unstable();
                v
            };
            if !mismatches.is_empty() {
                self.simple(
                    BINDING_MISMATCH,
                    Level::Warning,
                    "target",
                    vec![i],
                    format!(
                        "{} mismatch(es) to {target} at position(s) {} of the probe",
                        mismatches.len(),
                        positions_text(&mismatches)
                    ),
                    None,
                );
            }
            let (start, end, row) = match (picked, ext) {
                (Some(r), Some((ext, x, _))) => {
                    let get = |col: ColumnId| match ext.col(col) {
                        Some(Cells::Int(v)) => v[r],
                        _ => None,
                    };
                    (get(x.start), get(x.end), Row::Window(r))
                }
                _ => {
                    let site = tile.seq[c.t0.max(0) as usize..(c.t1 as usize).min(tile.seq.len())]
                        .to_vec();
                    (Some(s), Some(e), Row::Literal(c.target, site, Some((s, e))))
                }
            };
            let own = ext.and_then(|(_, _, o)| o.get(&i).copied()).unwrap_or(1);
            let index = self.probes[i].index.unwrap_or(own);
            out[i].placement = Placement {
                status: out[i].placement.status,
                target: Some(target),
                start,
                end,
                matched_as: None,
                index: Some(index),
                mismatches,
                differences: Vec::new(),
                measured: false,
            };
            self.index.insert(i, index);
            out[i].row = Some(row);
            if let Some(col) = emitted {
                out[i].overrides.push((col, Rc::from(self.seqs[i].clone())));
            }
        }
        Ok(())
    }

    /// The audit table (one row per measured probe, in input order), then the schedule.
    fn assemble(&mut self, x: &Extract, placed: Vec<Placed>) -> Result<Walked, Vec<Diagnostic>> {
        let plan = self.plan;
        let ext = std::mem::replace(&mut self.table, Table::new(plan.columns.len()));
        let like = ext.provenance.clone();
        let (mut rows, mut tags) = (Vec::new(), Vec::new());
        // Per probe: its table of one row and where on the target it lies, when known.
        type Literal = (usize, Table, Option<(i64, i64)>);
        let mut literal: Vec<Literal> = Vec::new();
        let mut placements = Vec::new();
        for (i, p) in placed.into_iter().enumerate() {
            let mut placement = p.placement;
            if placement.status.is_empty() {
                placement.status = "not_found";
            }
            for (c, s) in p.overrides {
                self.overrides.entry(c).or_default().push((i, s));
            }
            match p.row {
                Some(Row::Window(r)) => {
                    rows.push(r);
                    tags.push(i);
                    placement.measured = true;
                }
                Some(Row::Literal(t, site, at)) => {
                    match literal_row(plan, x, t, &site)
                        .map_err(|e| diagnostics(e, Span::default()))?
                    {
                        Some(mut table) => {
                            table.tag = vec![i];
                            pad_provenance(&mut table, &like);
                            literal.push((i, table, at));
                            placement.measured = true;
                        }
                        None => self.simple(
                            NOT_MEASURED,
                            Level::Warning,
                            "structure",
                            vec![i],
                            format!(
                                "not measured: no layout of the protocol's site parts has \
                                 {} nt",
                                site.len()
                            ),
                            None,
                        ),
                    }
                }
                None => {}
            }
            if !self.index.contains_key(&i) {
                let own = self.probes[i].index.unwrap_or(1);
                self.index.insert(i, own);
                if placement.measured && placement.index.is_none() {
                    placement.index = Some(own);
                }
            }
            if matches!(placement.status, "placed" | "other_target" | "orientation") {
                self.on_target.insert(i);
            }
            placements.push(placement);
        }
        let mut table = ext;
        table.take(&rows);
        table.tag = tags;
        let mut positions: Vec<(usize, Option<(i64, i64)>)> = Vec::new();
        for (i, t, at) in literal {
            positions.push((i, at));
            table = relax::concat(table, t);
        }
        // A literal row's window is not on the target (or lies where the probe was found).
        let (starts, ends) = (x.start, x.end);
        for (i, at) in positions {
            if let Some(row) = table.tag.iter().position(|t| *t == i) {
                for (col, v) in [(starts, at.map(|a| a.0)), (ends, at.map(|a| a.1))] {
                    if let Some(Cells::Int(cells)) = table.cols[col].as_mut() {
                        cells[row] = v;
                    }
                }
            }
        }
        let mut order: Vec<usize> = (0..table.rows()).collect();
        order.sort_by_key(|r| table.tag[*r]);
        table.take(&order);
        table.sites = vec![None; table.rows()];
        self.table = table;
        let tsv = self.walk()?;
        Ok((placements, tsv))
    }

    fn apply_overrides(&mut self, column: ColumnId) {
        let Some(list) = self.overrides.get(&column) else {
            return;
        };
        let Some(Cells::Seq(cells)) = self.table.cols[column].as_mut() else {
            return;
        };
        for (row, tag) in self.table.tag.iter().enumerate() {
            if let Some((_, s)) = list.iter().find(|(p, _)| p == tag) {
                cells[row] = s.clone();
            }
        }
    }

    /// The schedule of the plan on the audit table: builds and measurements as in a design;
    /// requirements and select steps report instead of removing.
    fn walk(&mut self) -> Result<Option<String>, Vec<Diagnostic>> {
        let plan = self.plan;
        let mut tsv = None;
        let mut counts_noted = false;
        for step in plan.schedule() {
            let action = plan.action(&step);
            let at = match action {
                Action::Extract(_) => plan.spans.column("site"),
                Action::Build(b) => plan.spans.column(&plan.columns[b.out].name),
                Action::Measure(m) => plan.spans.column(&plan.columns[m.out].name),
                Action::Filter(f) => f.requires.first().map(|r| r.span).unwrap_or_default(),
                Action::Select(s) => plan.spans.step(&s.function),
                Action::AssignIndex(_) | Action::Emit(_) => Span::default(),
            };
            if !counts_noted
                && self.align.is_some()
                && matches!(action, Action::Filter(_) | Action::Select(_))
            {
                counts_noted = true;
                align::Context::note_undefined_counts(plan, &mut self.table);
            }
            match action {
                Action::Extract(_) => {}
                Action::Build(b) => {
                    eval::build(plan, &mut self.table, b).map_err(|e| diagnostics(e, at))?;
                    self.apply_overrides(b.out);
                }
                Action::Measure(m) => {
                    let before: Vec<usize> = self.table.tag.clone();
                    let dropped = crate::measure_any(
                        plan,
                        &mut self.table,
                        m,
                        &mut self.plugins,
                        self.programs.as_mut(),
                        self.align.as_mut(),
                        self.batch,
                    )
                    .map_err(|e| diagnostics(e, at))?;
                    self.table.settle();
                    if let Some(d) = dropped {
                        let name = plan.columns[m.out].name.clone();
                        self.notes.push(crate::dropped_note(&name, m, &d, at));
                        let gone: Vec<usize> = before
                            .into_iter()
                            .filter(|p| !self.table.tag.contains(p))
                            .collect();
                        for p in gone {
                            self.finding(Finding {
                                code: NOT_MEASURED,
                                level: Level::Warning,
                                check: "measure".into(),
                                rule: Some(name.clone()),
                                probes: vec![p],
                                message: format!(
                                    "`{name}` could not be measured (the plugin reported an \
                                     error; `on_error: drop`): {}",
                                    d.message
                                ),
                                value: None,
                                bound: None,
                                margin: None,
                                unit: None,
                                suggestion: None,
                                span: at,
                            });
                        }
                    }
                }
                Action::Filter(f) => self.requirements(f),
                Action::Select(s) => {
                    self.table.settle();
                    self.step(s, at).map_err(|e| diagnostics(e, at))?;
                }
                Action::AssignIndex(column) => {
                    // The numbers are those the given probes were matched at.
                    self.table.provisional_index = true;
                    let index: Vec<Option<i64>> = self
                        .table
                        .tag
                        .iter()
                        .map(|p| self.index.get(p).copied())
                        .collect();
                    self.table.cols[column] = Some(Cells::Int(index));
                }
                Action::Emit(e) => {
                    self.table.settle();
                    tsv = (self.table.rows() > 0).then(|| output::tsv(plan, &self.table, e));
                }
            }
        }
        Ok(tsv)
    }

    // -----------------------------------------------------------------------------------------
    // Requirements

    fn requirements(&mut self, f: &Filter) {
        let plan = self.plan;
        let items: Vec<(&Cond, Option<&Require>)> = match &f.cond {
            Cond::And(items) if items.len() == f.requires.len() => {
                items.iter().zip(f.requires.iter().map(Some)).collect()
            }
            c => vec![(c, f.requires.first())],
        };
        let mut found = Vec::new();
        for (cond, require) in items {
            let text = require.map_or_else(|| "a requirement".to_string(), |r| r.text.clone());
            let span = require.map(|r| r.span).unwrap_or_default();
            let columns = cond.columns();
            let first = columns.first().map(|c| plan.columns[*c].name.clone());
            let level = first
                .as_deref()
                .map_or(Level::Error, |name| self.settings.level(name));
            for row in 0..self.table.rows() {
                if eval::holds(plan, &self.table, cond, row) {
                    continue;
                }
                let probe = self.table.tag[row];
                let detail = explain(plan, &self.table, cond, row);
                let suggestion = detail
                    .as_ref()
                    .and_then(|d| self.suggest(d.column, row, probe));
                let (message, value, bound, margin, unit) = match detail {
                    Some(d) => {
                        let how = match (d.value.is_finite(), d.direction) {
                            (false, _) => "is undefined (it could not be measured on this \
                                           sequence)"
                                .to_string(),
                            (true, Direction::Above) => format!(
                                "= {}: {} above the bound",
                                with_unit(d.value, d.unit),
                                with_unit(d.margin, d.unit)
                            ),
                            (true, Direction::Below) => format!(
                                "= {}: {} below the bound",
                                with_unit(d.value, d.unit),
                                with_unit(d.margin, d.unit)
                            ),
                            (true, Direction::Off) => format!(
                                "= {}: {} off the bound",
                                with_unit(d.value, d.unit),
                                with_unit(d.margin, d.unit)
                            ),
                        };
                        (
                            format!("`{}` {how} (`require {text}`)", d.name),
                            d.value.is_finite().then_some(d.value),
                            Some(d.bound),
                            d.value.is_finite().then_some(d.margin),
                            d.unit.map(str::to_string),
                        )
                    }
                    None => (format!("fails `require {text}`"), None, None, None, None),
                };
                found.push(Finding {
                    code: if level == Level::Error {
                        REQUIREMENT
                    } else {
                        REQUIREMENT_WARNING
                    },
                    level,
                    check: "require".into(),
                    rule: Some(text.clone()),
                    probes: vec![probe],
                    message,
                    value,
                    bound,
                    margin,
                    unit,
                    suggestion,
                    span,
                });
            }
        }
        self.findings.extend(found);
    }

    /// A factual suggestion for a failing measurement, from its own detail columns.
    fn suggest(&self, column: ColumnId, row: usize, probe: usize) -> Option<String> {
        let plan = self.plan;
        let m = plan.measures().into_iter().find(|m| m.out == column)?;
        let detail = |suffix: &str| -> String {
            align::detail_of(plan, column, suffix)
                .and_then(|c| self.table.col(c))
                .map(|cells| cells.text(row))
                .unwrap_or_default()
        };
        match m.function.as_str() {
            "mapped_genes" => {
                let own: Vec<&str> = self.probes[probe]
                    .targets
                    .iter()
                    .map(String::as_str)
                    .chain(
                        self.plan
                            .targets
                            .get(self.table.target[row])
                            .into_iter()
                            .flat_map(|t| [t.name.as_str(), t.gene_name()]),
                    )
                    .collect();
                let hits: Vec<String> = detail("off_targets")
                    .split(',')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .filter(|s| {
                        let gene = s.rsplit_once(':').map_or(*s, |(g, _)| g);
                        !own.contains(&gene)
                    })
                    .map(|s| match s.rsplit_once(':') {
                        Some((gene, mm)) if mm.chars().all(|c| c.is_ascii_digit()) => {
                            let mm: usize = mm.parse().unwrap_or(0);
                            match mm {
                                0 => format!("{gene} (perfect match)"),
                                1 => format!("{gene} (1 mismatch)"),
                                n => format!("{gene} ({n} mismatches)"),
                            }
                        }
                        _ => s.to_string(),
                    })
                    .collect();
                (!hits.is_empty()).then(|| {
                    format!(
                        "its site also occurs in {}; replace this probe",
                        hits.join(", ")
                    )
                })
            }
            "kmer_count" => Some(
                "a k-mer of its site is repeated in the genome; replace this probe".to_string(),
            ),
            "mapped_sites" => Some(format!(
                "its site aligns at several genome sites: {}",
                detail("sites")
            )),
            _ => None,
        }
    }

    // -----------------------------------------------------------------------------------------
    // Select steps

    /// A finding of a select step: the fields of a `Finding` that vary between steps.
    #[allow(clippy::too_many_arguments)]
    fn conflict(
        &mut self,
        s: &Step,
        span: Span,
        probes: Vec<usize>,
        message: String,
        value: Option<f64>,
        bound: Option<String>,
        margin: Option<f64>,
        suggestion: Option<String>,
    ) {
        let level = self.settings.level(&s.function);
        self.finding(Finding {
            code: if level == Level::Error {
                CONFLICT
            } else {
                CONFLICT_WARNING
            },
            level,
            check: s.function.clone(),
            rule: Some(step_text(self.plan, s)),
            probes,
            message,
            value,
            bound,
            margin,
            unit: value
                .map(|_| "nt".to_string())
                .filter(|_| s.function == "spacing"),
            suggestion,
            span,
        });
    }

    fn name(&self, probe: usize) -> &str {
        &self.probes[probe].name
    }

    fn step(&mut self, s: &Step, span: Span) -> Result<(), RunError> {
        let plan = self.plan;
        let x = extract_node(plan);
        let rows = self.table.rows();
        let target_name = |t: usize| plan.targets[t].name.clone();
        if s.external.is_some() {
            let kept = external::step(plan, &self.table, s, &mut self.plugins)?;
            for row in (0..rows).filter(|r| !kept.contains(r)) {
                let p = self.table.tag[row];
                let fx = s
                    .external
                    .as_ref()
                    .map(|e| format!("{}.{}", e.plugin, e.function));
                self.conflict(
                    s,
                    span,
                    vec![p],
                    format!(
                        "the step `{}` would remove this probe",
                        fx.unwrap_or_else(|| s.function.clone())
                    ),
                    None,
                    None,
                    None,
                    None,
                );
            }
            return Ok(());
        }
        match s.function.as_str() {
            "spacing" => {
                let ints = |c: ColumnId| -> Vec<Option<i64>> {
                    match self.table.col(c) {
                        Some(Cells::Int(v)) => v.clone(),
                        _ => vec![None; rows],
                    }
                };
                let (start, end) = (ints(x.start), ints(x.end));
                let site = self.table.col(x.site).cloned();
                let mut by_target: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
                for r in 0..rows {
                    if start[r].is_some() && end[r].is_some() {
                        by_target.entry(self.table.target[r]).or_default().push(r);
                    }
                }
                let mut found = Vec::new();
                for (t, mut list) in by_target {
                    let gap = select::spacing_gap(plan, s, t);
                    list.sort_by_key(|r| (start[*r], end[*r]));
                    for (k, &b) in list.iter().enumerate() {
                        for &a in &list[..k] {
                            let (sa, ea, sb, eb) = (
                                start[a].unwrap_or(0),
                                end[a].unwrap_or(0),
                                start[b].unwrap_or(0),
                                end[b].unwrap_or(0),
                            );
                            // Bases between the two windows (negative: they overlap).
                            let between = sb - ea - 1;
                            if between >= gap || (eb < sa) {
                                continue;
                            }
                            let same_site = sa == sb
                                && ea == eb
                                && site.as_ref().is_some_and(|c| c.seq(a) == c.seq(b));
                            let (pa, pb) = (self.table.tag[a], self.table.tag[b]);
                            if same_site && self.seqs[pa] != self.seqs[pb] {
                                // Two oligos of one unit (a split probe given as two records).
                                continue;
                            }
                            let what = if between < 0 {
                                format!("overlap by {} nt", -between)
                            } else {
                                format!("are {between} nt apart")
                            };
                            found.push((
                                vec![pa, pb],
                                format!(
                                    "`{}` ({sa}-{ea}) and `{}` ({sb}-{eb}) on {} {what}; the \
                                     protocol keeps windows at least {gap} nt apart",
                                    self.name(pa),
                                    self.name(pb),
                                    target_name(t)
                                ),
                                between,
                                gap,
                            ));
                        }
                    }
                }
                for (probes, message, between, gap) in found {
                    self.conflict(
                        s,
                        span,
                        probes,
                        message,
                        Some(between as f64),
                        Some(format!(">= {gap}")),
                        Some((gap - between) as f64),
                        Some("drop or move one of the two probes".into()),
                    );
                }
            }
            // A count per group (`per:`) is not a count per target: nothing to compare.
            "take_evenly" | "take_best" if select::grouped(s) => {}
            "take_evenly" | "take_uniform" | "take_best" => {
                let mut have = vec![0usize; plan.targets.len()];
                for r in 0..rows {
                    if self.on_target.contains(&self.table.tag[r]) {
                        have[self.table.target[r]] += 1;
                    }
                }
                for (t, n) in have.iter().enumerate() {
                    let Some(want) = select::desired(plan, s, t) else {
                        continue;
                    };
                    let n = *n as i64;
                    if n == want || n == 0 {
                        continue;
                    }
                    // A note about the target, not about a probe.
                    let probes = Vec::new();
                    let message = if n > want {
                        format!(
                            "{} has {n} probes; the protocol selects {want} (`{}`)",
                            target_name(t),
                            s.function
                        )
                    } else {
                        format!(
                            "{} has {n} probes; the protocol asks for {want} (`{}`)",
                            target_name(t),
                            s.function
                        )
                    };
                    self.finding(Finding {
                        code: COUNT,
                        level: Level::Note,
                        check: s.function.clone(),
                        rule: Some(step_text(plan, s)),
                        probes,
                        message,
                        value: Some(n as f64),
                        bound: Some(format!("{want}")),
                        margin: Some((n - want).abs() as f64),
                        unit: None,
                        suggestion: None,
                        span,
                    });
                }
            }
            "order" => {}
            "pool_limit" => {
                let kept = align::pool_limit(plan, &self.table, s)?;
                let limit = eval::arg(&s.args, "max_per_gene")
                    .and_then(Value::number)
                    .unwrap_or(0.0) as usize;
                let lists: Vec<Vec<String>> = align::measure_columns(s, "m")
                    .into_iter()
                    .map(|c| {
                        align::texts(plan, &self.table, c, "off_targets", "pool_limit")
                            .map(<[String]>::to_vec)
                    })
                    .collect::<Result<_, _>>()?;
                let genes_of = |r: usize| -> HashSet<String> {
                    lists
                        .iter()
                        .flat_map(|l| align::parse_gene_hits(&l[r]))
                        .collect()
                };
                let mut found = Vec::new();
                for r in (0..rows).filter(|r| !kept.rows.contains(r)) {
                    let t = self.table.target[r];
                    let mine = genes_of(r);
                    let mut genes: Vec<(String, Vec<usize>)> = Vec::new();
                    for g in &mine {
                        let others: Vec<usize> = kept
                            .rows
                            .iter()
                            .copied()
                            .filter(|k| self.table.target[*k] == t && genes_of(*k).contains(g))
                            .collect();
                        if others.len() >= limit {
                            genes.push((g.clone(), others));
                        }
                    }
                    genes.sort();
                    let text: Vec<String> = genes
                        .iter()
                        .map(|(g, others)| {
                            let names: Vec<&str> = others
                                .iter()
                                .map(|k| self.name(self.table.tag[*k]))
                                .collect();
                            format!("{g} (also hit by {})", names.join(", "))
                        })
                        .collect();
                    let mut probes = vec![self.table.tag[r]];
                    for (_, others) in &genes {
                        for k in others {
                            if !probes.contains(&self.table.tag[*k]) {
                                probes.push(self.table.tag[*k]);
                            }
                        }
                    }
                    found.push((
                        probes,
                        format!(
                            "`{}`: off-target gene(s) of {} already hit by {limit} probe(s) of \
                             the set: {}",
                            self.name(self.table.tag[r]),
                            target_name(t),
                            text.join("; ")
                        ),
                    ));
                }
                for (probes, message) in found {
                    self.conflict(
                        s,
                        span,
                        probes,
                        message,
                        None,
                        Some(format!("max_per_gene: {limit}")),
                        None,
                        Some("replace the first probe named".into()),
                    );
                }
            }
            "offtarget_pool" => {
                let ctx = self.align.as_mut().ok_or_else(|| {
                    RunError::new(
                        crate::BACKEND_FAILED,
                        "the native index of the recall is not bound",
                    )
                })?;
                // The same visit as the step (`thermo.md` 12): each probe it drops, with the
                // off-target transcript whose summed bound fraction it would push over.
                let (_, refused) = ctx.offtarget_conflicts(plan, &self.table, s)?;
                let limit = eval::arg(&s.args, "max_probes")
                    .and_then(Value::number)
                    .unwrap_or(2.0);
                let mut found = Vec::new();
                for (r, transcript) in refused {
                    found.push((
                        vec![self.table.tag[r]],
                        format!(
                            "`{}` binds the off-target transcript {transcript}, which the probes \
                             kept before it already bind up to the limit",
                            self.name(self.table.tag[r])
                        ),
                    ));
                }
                for (probes, message) in found {
                    self.conflict(
                        s,
                        span,
                        probes,
                        message,
                        None,
                        Some(format!("max_probes: {limit}")),
                        None,
                        Some("replace the probe".into()),
                    );
                }
            }
            "avoid_clusters" => {
                let c = align::avoid_clusters(plan, &self.table, s)?;
                for r in (0..rows).filter(|r| !c.kept.rows.contains(r)) {
                    let p = self.table.tag[r];
                    self.conflict(
                        s,
                        span,
                        vec![p],
                        format!(
                            "`{}`: its off-target genome hits cluster with those of other \
                             probes (`avoid_clusters` would remove it)",
                            self.name(p)
                        ),
                        None,
                        None,
                        None,
                        None,
                    );
                }
            }
            "dimer_limit" => {
                let programs = self.programs.as_mut().ok_or_else(|| {
                    RunError::new(
                        crate::BACKEND_FAILED,
                        "the thermodynamic model is not bound",
                    )
                })?;
                // The same conflict search as the step (`thermo.md` 11.4).
                let conflicts = programs.cross_conflicts(plan, &self.table, s)?;
                let bound = eval::arg(&s.args, "max_bound")
                    .and_then(Value::number)
                    .map(|b| format!("max_bound: {} %", b * 100.0));
                let mut found = Vec::new();
                for (a, b) in &conflicts.edges {
                    let (ra, rb) = (conflicts.unit_rows[*a], conflicts.unit_rows[*b]);
                    let (pa, pb) = (self.table.tag[ra], self.table.tag[rb]);
                    if a == b {
                        found.push((
                            vec![pa],
                            format!(
                                "`{}` forms a dimer with another copy of itself, bound at or \
                                 above the limit at the protocol's conditions",
                                self.name(pa)
                            ),
                        ));
                    } else {
                        found.push((
                            vec![pa, pb],
                            format!(
                                "`{}` and `{}` form a dimer bound at or above the limit at the \
                                 protocol's conditions",
                                self.name(pa),
                                self.name(pb)
                            ),
                        ));
                    }
                }
                for (probes, message) in found {
                    self.conflict(
                        s,
                        span,
                        probes,
                        message,
                        None,
                        bound.clone(),
                        None,
                        Some("replace one probe of the pair".into()),
                    );
                }
            }
            "cross_hybridization" => {
                let programs = self
                    .programs
                    .as_mut()
                    .ok_or_else(|| RunError::new(crate::BACKEND_FAILED, "blastn is not bound"))?;
                let conflicts = programs.cross_conflicts(plan, &self.table, s)?;
                let mut found = Vec::new();
                for (a, b) in &conflicts.edges {
                    let (ra, rb) = (conflicts.unit_rows[*a], conflicts.unit_rows[*b]);
                    let (pa, pb) = (self.table.tag[ra], self.table.tag[rb]);
                    if a == b {
                        found.push((
                            vec![pa],
                            format!(
                                "`{}` pairs with another copy of itself (a self-complementary \
                                 stretch)",
                                self.name(pa)
                            ),
                        ));
                    } else {
                        found.push((
                            vec![pa, pb],
                            format!(
                                "`{}` and `{}` can hybridise to each other",
                                self.name(pa),
                                self.name(pb)
                            ),
                        ));
                    }
                }
                for (probes, message) in found {
                    self.conflict(
                        s,
                        span,
                        probes,
                        message,
                        None,
                        None,
                        None,
                        Some("replace one probe of the pair".into()),
                    );
                }
            }
            "isoform_coverage" => {
                if let Some(programs) = self.programs.as_mut() {
                    programs.isoform_coverage(plan, &self.table, s, self.bound);
                }
            }
            other => {
                return Err(RunError::new(
                    crate::STEP_FAILED,
                    format!("the select step `{other}` is not available"),
                ))
            }
        }
        Ok(())
    }
}

/// A select step for the report: its function with the argument that sets the bound
/// (`spacing(gap: 3 nt)`, `take_evenly(count: 12)`); the protocol excerpt shows the rest.
fn step_text(plan: &Plan, s: &Step) -> String {
    let key = match s.function.as_str() {
        "spacing" if eval::arg(&s.args, "overlap").is_some() => "overlap",
        "spacing" => "gap",
        "take_evenly" | "take_uniform" | "take_best" => "count",
        "pool_limit" => "max_per_gene",
        "offtarget_pool" => "max_probes",
        _ => return s.function.clone(),
    };
    match eval::arg(&s.args, key).and_then(|v| value_text(plan, v)) {
        Some(v) => format!("{}({key}: {v})", s.function),
        None => s.function.clone(),
    }
}

fn value_text(plan: &Plan, v: &Value) -> Option<String> {
    Some(match v {
        Value::Column(c) => plan.columns[*c].name.clone(),
        Value::Param(p) => plan.params[*p].name.clone(),
        Value::Int(i) => i.to_string(),
        Value::Float { value, exact } | Value::Quantity { value, exact, .. } => match exact {
            Some(e) => match e.unit {
                Some(u) => format!("{} {u}", e.number),
                None => e.number.clone(),
            },
            None => number_text(*value),
        },
        Value::Bool(b) => b.to_string(),
        Value::Word(w) => w.clone(),
        Value::Str(s) => format!("\"{s}\""),
        Value::List(items) => format!(
            "[{}]",
            items
                .iter()
                .filter_map(|i| value_text(plan, i))
                .collect::<Vec<_>>()
                .join(", ")
        ),
        _ => return None,
    })
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Direction {
    Above,
    Below,
    Off,
}

struct Explained {
    column: ColumnId,
    name: String,
    /// In `unit`.
    value: f64,
    bound: String,
    margin: f64,
    direction: Direction,
    unit: Option<&'static str>,
}

fn operand_text(plan: &Plan, o: &Operand, row_target: usize) -> String {
    match o {
        Operand::Column(c) => plan.columns[*c].name.clone(),
        Operand::Param(p) => {
            let v = plan.targets[row_target].values[*p].number();
            format!(
                "{} ({})",
                plan.params[*p].name,
                v.map_or("undefined".into(), number_text)
            )
        }
        Operand::Number { value, exact, .. } => match exact {
            Some(e) => match e.unit {
                Some(u) => format!("{} {u}", e.number),
                None => e.number.clone(),
            },
            None => number_text(*value),
        },
    }
}

fn unit_of(o: &Operand) -> Option<Option<&'static str>> {
    match o {
        Operand::Number { exact: Some(e), .. } => Some(e.unit),
        _ => None,
    }
}

fn flip(op: Cmp) -> Cmp {
    match op {
        Cmp::Lt => Cmp::Gt,
        Cmp::Le => Cmp::Ge,
        Cmp::Gt => Cmp::Lt,
        Cmp::Ge => Cmp::Le,
        Cmp::Eq => Cmp::Eq,
    }
}

/// The value, bound and margin of a failing comparison of one measurement with a constant
/// or a per-target parameter; `None` for any other condition.
fn explain(plan: &Plan, table: &Table, cond: &Cond, row: usize) -> Option<Explained> {
    let t = table.target[row];
    let base = |o: &Operand| eval::operand(plan, table, o, row);
    match cond {
        Cond::Compare { lhs, op, rhs } => {
            let (column, op, other) = match (lhs, rhs) {
                (Operand::Column(c), o) if !matches!(o, Operand::Column(_)) => (*c, *op, o),
                (o, Operand::Column(c)) if !matches!(o, Operand::Column(_)) => (*c, flip(*op), o),
                _ => return None,
            };
            let unit = unit_of(other).unwrap_or(plan.columns[column].unit);
            let v = upl_plan::to_unit(base(&Operand::Column(column)), unit);
            let b = upl_plan::to_unit(base(other), unit);
            let (margin, direction) = match op {
                Cmp::Le | Cmp::Lt => (v - b, Direction::Above),
                Cmp::Ge | Cmp::Gt => (b - v, Direction::Below),
                Cmp::Eq => ((v - b).abs(), Direction::Off),
            };
            Some(Explained {
                column,
                name: plan.columns[column].name.clone(),
                value: v,
                bound: format!("{} {}", op.as_str(), operand_text(plan, other, t)),
                margin,
                direction,
                unit,
            })
        }
        Cond::In { value, low, high } => {
            let Operand::Column(column) = value else {
                return None;
            };
            let unit = unit_of(low)
                .or_else(|| unit_of(high))
                .unwrap_or(plan.columns[*column].unit);
            let v = upl_plan::to_unit(base(value), unit);
            let (lo, hi) = (
                upl_plan::to_unit(base(low), unit),
                upl_plan::to_unit(base(high), unit),
            );
            let (margin, direction) = if v < lo {
                (lo - v, Direction::Below)
            } else {
                (v - hi, Direction::Above)
            };
            Some(Explained {
                column: *column,
                name: plan.columns[*column].name.clone(),
                value: v,
                bound: format!(
                    "in {} .. {}",
                    operand_text(plan, low, t),
                    operand_text(plan, high, t)
                ),
                margin,
                direction,
                unit,
            })
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every code is in the table of `spec/audit.md` 7, in the audit range, once.
    #[test]
    fn every_code_is_documented() {
        let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../spec/audit.md");
        let doc = std::fs::read_to_string(path).unwrap();
        let mut seen = HashSet::new();
        for (code, title) in CODES {
            assert!(seen.insert(*code), "{code} twice");
            assert!(!title.is_empty());
            let n: u32 = code[1..].parse().unwrap();
            assert!((820..840).contains(&n), "{code} outside the audit range");
            assert!(
                doc.contains(&format!("| `{code}` |")),
                "{code} not in audit.md"
            );
        }
    }

    #[test]
    fn a_probe_is_found_with_its_mismatches() {
        let target = b"GATGGCCAGAGACATTCTGGAACGTTCTGATCCCCGATTTATACGGAGATGTATCATGGCTGGCGATAGC";
        let mut probe = rc(&target[20..50]);
        probe[10] = if probe[10] == b'A' { b'C' } else { b'A' };
        // The query of a probe that pairs with the target is its reverse complement.
        let queries = vec![rc(&probe)];
        let found = segments(&queries, target, &[15]);
        assert_eq!(found.len(), 1, "{found:?}");
        let (_, s) = &found[0];
        assert_eq!((s.t0(), s.t1()), (20, 50));
        assert_eq!(s.mismatches, vec![19]);
        assert!(segments(&[b"ACGTACGTTTGCAAGT".to_vec()], target, &[15]).is_empty());
    }

    #[test]
    fn distance_treats_n_as_a_placeholder() {
        assert_eq!(distance(b"NNNNACGT", b"GGCCACGA"), Some(vec![7]));
        assert_eq!(distance(b"ACGT", b"ACG"), None);
    }

    #[test]
    fn the_default_protocol_names_every_check() {
        let text = default_protocol(&Defaults {
            reference: Some("offt".into()),
            targets: vec!["PARA1".into()],
            min_len: 20,
            max_len: 30,
            conditions: DEFAULT_CONDITIONS.into(),
            cross_search: "exhaustive".into(),
        });
        for (name, _) in default_levels() {
            if name != "mapped_genes_local" && name != "structure" {
                assert!(text.contains(&name), "{name}: {text}");
            }
        }
        assert!(!text.contains("mapped_genes_local"));
        let analysis = upl_check::analyze(&text);
        assert!(analysis.protocol.is_some(), "{:?}", analysis.diagnostics);
    }

    #[test]
    fn numbers_are_short() {
        assert_eq!(number_text(0.6500000001), "0.65");
        assert_eq!(number_text(3.0), "3");
        assert_eq!(with_unit(48.25, Some("C")), "48.25 C");
    }
}
