//! Encoding, amplification and imaging in the language (`spec/encoding.md`, phase B).
//!
//! The encoding declarations are checked and **lowered** before the main checker runs
//! ([`lower`]): a `codebook` becomes a table named after the codebook, with one column
//! `readouts: seq[W]` (the readouts of the target's word, in slot order) and one row per encoded
//! target, which every encoded target binds; `CODE.readout(k)` becomes
//! `cycle(CODE.readouts, k)`. Everything after the checker (planner, executor) therefore sees
//! only tables and `cycle`, and the encoding itself is kept in [`Encoding`] for the outputs of
//! `run` (`spec/encoding.md` 8). `imaging` declarations and the `image` / `amplify` lines of
//! `experiment` are checked here and removed from what the main checker sees.
//!
//! The checks of `spec/encoding.md` 7 that need no reference are reported here (codes in
//! [`codes`]); `W0851`/`W0852` need the expression of a sample and are reported by the front
//! end through [`Encoding::rebalance`], `W0853` after the design, `W0610` by `run`.

mod generated;
use crate::hir;
use std::collections::{HashMap, HashSet};
use upl_code::{Code, Imaging, Kind};
use upl_syntax::ast::{self, BaseType, CellKind, Component, DeclKind, ExperimentItemKind};
use upl_syntax::{Diagnostic, Span};

/// Diagnostic codes of the encoding checks (`spec/encoding.md` 7, 9).
pub mod codes {
    pub const DISTANCE: &str = "E0850";
    pub const CHANNEL_CONFLICT: &str = "E0851";
    pub const UNIMAGED: &str = "E0852";
    pub const OUT_OF_PLAN: &str = "E0853";
    pub const NOT_ORTHOGONAL: &str = "E0854";
    pub const PAIRING: &str = "E0855";
    pub const PLACEHOLDER: &str = "E0856";
    pub const CODE: &str = "E0857";
    pub const READOUTS: &str = "E0858";
    pub const NO_SOURCE: &str = "E0859";
    pub const ORTHO_ARG: &str = "E0860";
    pub const ORTHO_TYPE: &str = "E0861";
    pub const ORTHO_SPACE: &str = "E0862";
    pub const ORTHO_ALPHABET: &str = "E0863";
    pub const ORTHO_CYCLE: &str = "E0864";
    pub const NOTICE: &str = "W0850";
    pub const LOAD: &str = "W0851";
    pub const DENSITY: &str = "W0852";
    pub const UNDER_PROBED: &str = "W0853";
    pub const REFERENCE_HIT: &str = "W0610";
    pub const ACCEPTED_NO_HIT: &str = "W0611";

    /// Every encoding code with its one-line title.
    pub const ALL: &[(&str, &str)] = &[
        (
            DISTANCE,
            "code words closer than the declared distance, or of unequal weight",
        ),
        (
            CHANNEL_CONFLICT,
            "two slots or amplifiers imaged in one round and channel",
        ),
        (
            UNIMAGED,
            "a slot or bound amplifier that the imaging plan does not image",
        ),
        (
            OUT_OF_PLAN,
            "a slot mapped to a round or channel the plan does not have",
        ),
        (
            NOT_ORTHOGONAL,
            "two auxiliary sequences sharing or pairing over a long run",
        ),
        (PAIRING, "an amplifier component without its partner"),
        (PLACEHOLDER, "a standard-library placeholder used"),
        (
            CODE,
            "a code that cannot be built, or fewer words than encoded targets",
        ),
        (
            READOUTS,
            "`CODE.readout` without a codebook with readouts, or too few readouts",
        ),
        (NO_SOURCE, "a component table without `from`"),
        (
            ORTHO_ARG,
            "unknown, duplicate or missing orthogonal argument",
        ),
        (ORTHO_TYPE, "invalid orthogonal argument value or unit"),
        (ORTHO_SPACE, "too few orthogonal sequences found"),
        (ORTHO_ALPHABET, "invalid orthogonal alphabet"),
        (ORTHO_CYCLE, "cycle between orthogonal tables"),
        (NOTICE, "patent notice of HCR or SABER"),
        (
            LOAD,
            "a slot whose expression load exceeds 1.5 times the mean",
        ),
        (DENSITY, "expected spots in a round above `max_spots`"),
        (
            UNDER_PROBED,
            "an encoded target with fewer probes than `min_probes`",
        ),
        (
            REFERENCE_HIT,
            "an auxiliary sequence with a hit in the reference",
        ),
        (
            ACCEPTED_NO_HIT,
            "`accept reference_hits` on a declaration without a hit in the reference",
        ),
    ];
}

/// Default of `max_shared:` between auxiliary sequences (`spec/encoding.md` 7): inferred from
/// Moffitt 2016's rule of no cross-homology over 11 contiguous nt (SI).
pub const MAX_SHARED_AUX: usize = 12;
/// The shortest run the reference check reports (`W0610`), inferred from the same rule: the
/// threshold on a small reference. A larger reference raises it
/// (`upl_exec::reference_check::threshold`).
pub const MAX_SHARED_REFERENCE: usize = 14;
/// `W0851`: a slot load above this factor times the mean.
pub const LOAD_FACTOR: f64 = 1.5;

/// How targets were matched to words.
#[derive(Debug, Clone, PartialEq)]
pub enum Assign {
    Declaration,
    Seeded(u64),
    /// Balanced by the expression of a sample; `applied` once the front end read the sample.
    Balanced {
        sample: String,
        applied: bool,
    },
    /// A written codebook: the target's row of the words table.
    Written,
}

impl Assign {
    pub fn describe(&self) -> String {
        match self {
            Assign::Declaration => "declaration".into(),
            Assign::Seeded(s) => format!("seeded({s})"),
            Assign::Balanced { sample, .. } => format!("balanced({sample})"),
            Assign::Written => "written".into(),
        }
    }
}

/// One encoded target.
#[derive(Debug, Clone, PartialEq)]
pub struct EncodedTarget {
    /// The target's name (its row in the codebook table).
    pub name: String,
    /// The channel the target was dealt to (0-based; 0 without `channels:`).
    pub channel: u32,
    /// Its word in the code.
    pub word: usize,
    /// Expression from the sample of `balanced(...)`, once read.
    pub expression: Option<f64>,
}

/// A readout of the codebook: the readout probe of one slot.
#[derive(Debug, Clone, PartialEq)]
pub struct Readout {
    /// Row name in the readouts table.
    pub name: String,
    /// The readout probe, 5'-3'.
    pub sequence: String,
}

/// A blank word: no target has it.
#[derive(Debug, Clone, PartialEq)]
pub struct Blank {
    pub name: String,
    pub channel: u32,
    pub word: usize,
}

/// The imaging plan tied to a codebook or an amplifier table by `image X with PLAN`.
#[derive(Debug, Clone, PartialEq)]
pub struct ImagingPlan {
    pub name: String,
    /// The channel names, in order.
    pub channels: Vec<String>,
    /// Over the global slots (`channel * slots + slot`) of the codebook, or the rows of the
    /// amplifier table.
    pub map: Imaging,
    pub max_spots: Option<f64>,
    pub from: Vec<String>,
}

/// A codebook (`spec/encoding.md` 4).
#[derive(Debug, Clone, PartialEq)]
pub struct Codebook {
    pub name: String,
    pub span: Span,
    /// The name in `codebook NAME(...)`: where its diagnostics point.
    pub name_span: Span,
    pub from: Vec<String>,
    /// The code of one channel.
    pub code: Code,
    /// `lexicode`, `syndrome class 5`, `written`, `pseudocolour`, `shipped row 3`...
    pub construction: String,
    /// The size is proven maximal (binary codes); `None` when not known.
    pub optimal: Option<bool>,
    /// Johnson bound (binary codes).
    pub upper_bound: Option<u64>,
    /// `channels:`, at least 1: the targets are dealt to this many copies of the code.
    pub channels: u32,
    pub targets: Vec<EncodedTarget>,
    pub blanks: Vec<Blank>,
    /// `blanks:` as written: `None` for `all`.
    pub blanks_kept: Option<usize>,
    /// One per global slot (channel-major); empty without `readouts:`.
    pub readouts: Vec<Readout>,
    /// The readouts table.
    pub readouts_table: Option<String>,
    pub assign: Assign,
    /// `sum_s L_s^2` of a balanced assignment.
    pub objective: Option<f64>,
    pub min_probes: Option<usize>,
    pub max_shared: usize,
    pub imaging: Option<ImagingPlan>,
}

impl Codebook {
    /// Slots of one channel's code.
    pub fn slots(&self) -> usize {
        self.code.slots()
    }

    /// Global slots of a target's (or blank's) word: `channel * slots + slot`.
    pub fn global_slots(&self, channel: u32, word: usize) -> Vec<u32> {
        let base = channel * self.slots() as u32;
        self.code.words[word].iter().map(|s| s + base).collect()
    }

    /// The word as written in codebooks (`0110...` or `3-17-4-2`).
    pub fn word_string(&self, word: usize) -> String {
        self.code.word_string(word)
    }

    /// The code over all channels, as one code over the global slots (for the imaging
    /// checks and densities): every word of every channel.
    pub fn flat_code(&self) -> Code {
        let total = self.slots() as u32 * self.channels;
        let weight = self.code.words.first().map_or(0, |w| w.len() as u32);
        Code {
            kind: Kind::Binary {
                bits: total.max(1),
                weight: weight.max(1),
            },
            words: (0..self.channels)
                .flat_map(|ch| (0..self.code.len()).map(move |w| (ch, w)))
                .map(|(ch, w)| self.global_slots(ch, w))
                .collect(),
            distance: self.code.distance,
        }
    }

    /// Index into [`Self::flat_code`] of a (channel, word).
    pub fn flat_word(&self, channel: u32, word: usize) -> usize {
        channel as usize * self.code.len() + word
    }

    /// The loads of the global slots (sum of the expression of the targets whose word has the
    /// slot); `None` before the expression is known.
    pub fn loads(&self) -> Option<Vec<f64>> {
        let mut loads = vec![0.0; self.slots() * self.channels as usize];
        for t in &self.targets {
            let e = t.expression?;
            for s in self.global_slots(t.channel, t.word) {
                loads[s as usize] += e;
            }
        }
        Some(loads)
    }

    /// Expected spots per imaging round (with expression and imaging).
    pub fn spots_per_round(&self) -> Option<Vec<f64>> {
        let imaging = self.imaging.as_ref()?;
        let expression: Option<Vec<f64>> = self.targets.iter().map(|t| t.expression).collect();
        let expression = expression?;
        let words: Vec<usize> = self
            .targets
            .iter()
            .map(|t| self.flat_word(t.channel, t.word))
            .collect();
        Some(
            imaging
                .map
                .round_density(&self.flat_code(), &words, &expression),
        )
    }

    /// Re-assigns the words by expression (one value per encoded target, in declaration
    /// order), updates the blanks and the codebook table of `protocol` (and of its `relax`
    /// levels). Returns the warnings `W0851`/`W0852`.
    pub fn rebalance(
        &mut self,
        expression: &[f64],
        protocol: Option<&mut hir::Protocol>,
    ) -> Vec<Diagnostic> {
        if expression.len() != self.targets.len() {
            return Vec::new();
        }
        for (t, &e) in self.targets.iter_mut().zip(expression) {
            t.expression = Some(e.max(0.0));
        }
        let mut objective = 0.0;
        for ch in 0..self.channels {
            let members: Vec<usize> = (0..self.targets.len())
                .filter(|&i| self.targets[i].channel == ch)
                .collect();
            let values: Vec<f64> = members
                .iter()
                .map(|&i| self.targets[i].expression.unwrap_or(0.0))
                .collect();
            let Ok(a) = upl_code::assign(
                &self.code,
                members.len(),
                upl_code::Order::Expression(&values),
            ) else {
                return Vec::new();
            };
            objective += a.objective.unwrap_or(0.0);
            for (k, &i) in members.iter().enumerate() {
                self.targets[i].word = a.word_of_gene[k];
            }
        }
        self.objective = Some(objective);
        if let Assign::Balanced { applied, .. } = &mut self.assign {
            *applied = true;
        }
        self.blanks = blanks(&self.code, self.channels, &self.targets, self.blanks_kept);
        if let Some(p) = protocol {
            self.patch(p);
        }
        self.sample_findings()
    }

    /// Writes the readouts of the current words into the codebook table of `p`.
    fn patch(&self, p: &mut hir::Protocol) {
        if self.readouts.is_empty() {
            return;
        }
        if let Some(table) = p.tables.iter_mut().find(|t| t.name == self.name) {
            for row in &mut table.rows {
                if let Some(t) = self.targets.iter().find(|t| t.name == row.name) {
                    row.cells = vec![hir::Cell::List(
                        self.global_slots(t.channel, t.word)
                            .iter()
                            .map(|&s| hir::Cell::Seq(self.readouts[s as usize].sequence.clone()))
                            .collect(),
                    )];
                }
            }
        }
        if let Some(relax) = &mut p.relax {
            for level in &mut relax.levels {
                self.patch(&mut level.protocol);
            }
        }
    }

    /// `W0851` and `W0852`, once the expression is known: one warning each, listing the
    /// slots or rounds concerned.
    pub fn sample_findings(&self) -> Vec<Diagnostic> {
        let mut out = Vec::new();
        if let Some(loads) = self.loads() {
            let heavy: Vec<(u32, f64, f64)> = upl_code::check::load_imbalance(&loads, LOAD_FACTOR)
                .into_iter()
                .filter_map(|f| match f {
                    upl_code::Finding::LoadImbalance { slot, load, mean } => {
                        Some((slot, load, mean))
                    }
                    _ => None,
                })
                .collect();
            if let Some(&(_, _, mean)) = heavy.first() {
                let listed: Vec<String> = heavy
                    .iter()
                    .take(5)
                    .map(|(s, load, _)| format!("{} ({load:.1})", self.slot_name(*s)))
                    .collect();
                let more = if heavy.len() > 5 {
                    format!(" and {} more", heavy.len() - 5)
                } else {
                    String::new()
                };
                out.push(Diagnostic::warning(
                    codes::LOAD,
                    self.name_span,
                    format!(
                        "{}{more} carry an expression load above {LOAD_FACTOR} x the mean slot load {mean:.1}: their spots will be brighter or denser than the others'; a larger code, or the highly expressed targets `not encoded`, lowers it",
                        listed.join(", ")
                    ),
                ));
            }
        }
        if let (Some(spots), Some(limit)) = (
            self.spots_per_round(),
            self.imaging.as_ref().and_then(|i| i.max_spots),
        ) {
            let im = &self.imaging.as_ref().unwrap().map;
            let crowded: Vec<(usize, f64)> = spots
                .iter()
                .copied()
                .enumerate()
                .filter(|(_, n)| *n > limit)
                .collect();
            if !crowded.is_empty() {
                let mut carriers: Vec<(&str, f64)> =
                    self.targets
                        .iter()
                        .filter(|t| {
                            self.global_slots(t.channel, t.word).iter().any(|&s| {
                                im.map.get(s as usize).copied().flatten().is_some_and(|x| {
                                    crowded.iter().any(|(r, _)| x.0 == *r as u32 + 1)
                                })
                            })
                        })
                        .map(|t| (t.name.as_str(), t.expression.unwrap_or(0.0)))
                        .collect();
                carriers.sort_by(|a, b| b.1.total_cmp(&a.1));
                let names: Vec<String> = carriers
                    .iter()
                    .take(3)
                    .map(|c| format!("`{}`", c.0))
                    .collect();
                let rounds: Vec<String> = crowded
                    .iter()
                    .map(|(r, n)| format!("round {} ({n:.0})", r + 1))
                    .collect();
                out.push(Diagnostic::warning(
                    codes::DENSITY,
                    self.name_span,
                    format!(
                        "expected spots per cell above `max_spots` {limit} in {}: {} carry most; balance with a sample, or image them in a round of their own (`not encoded`)",
                        rounds.join(", "),
                        names.join(", ")
                    ),
                ));
            }
        }
        out
    }

    /// `bit 3`, `round 2 colour 5`, with the channel when there are several.
    pub fn slot_name(&self, global: u32) -> String {
        let slots = self.slots() as u32;
        let (ch, s) = (global / slots, global % slots);
        let local = match self.code.kind {
            Kind::Binary { .. } => format!("bit {}", s + 1),
            Kind::Pseudocolour { colours, .. } => {
                format!("round {} colour {}", s / colours + 1, s % colours + 1)
            }
        };
        if self.channels > 1 {
            format!("channel {} {local}", ch + 1)
        } else {
            local
        }
    }

    /// `W0853`: targets with fewer probes than `min_probes` (`probes` by target name).
    pub fn under_probed(&self, probes: &HashMap<String, usize>) -> Vec<(String, usize, usize)> {
        let Some(min) = self.min_probes else {
            return Vec::new();
        };
        self.targets
            .iter()
            .filter_map(|t| {
                let n = probes.get(&t.name).copied().unwrap_or(0);
                (n < min).then(|| (t.name.clone(), n, min))
            })
            .collect()
    }
}

/// The imaging of an amplifier table (`image TABLE with PLAN`, spec open question 5).
#[derive(Debug, Clone, PartialEq)]
pub struct AmplifierImaging {
    pub table: String,
    pub plan: ImagingPlan,
    /// Row names of the table, in the order of `plan.map`.
    pub rows: Vec<String>,
    /// `(target, row)` of every target that binds a row.
    pub bound: Vec<(String, String)>,
}

/// What the encoding declarations of a protocol give.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Encoding {
    pub generated: Vec<generated::Generated>,
    pub codebook: Option<Codebook>,
    pub amplifiers: Vec<AmplifierImaging>,
    /// Amplifier tables named by `amplify`.
    pub amplify: Vec<String>,
    /// Patent notices (`W0850`), once per family: `(family, text)`.
    pub notices: Vec<(String, String)>,
    /// Auxiliary sequences of the protocol: `(name, sequence)` (readouts of used slots,
    /// component cells read for bound rows), for the reference check `W0610`.
    pub auxiliary: Vec<(String, String)>,
    /// The table each entry of `auxiliary` is read from, in the same order: the table whose
    /// `accept reference_hits` covers it (`upl.md` 21.8).
    pub auxiliary_tables: Vec<String>,
}

/// The result of [`lower`].
pub(crate) struct Lowered {
    /// The file the main checker sees; `None` when nothing was lowered.
    pub file: Option<ast::File>,
    pub encoding: Option<Encoding>,
    pub diagnostics: Vec<Diagnostic>,
    /// Tables read by the encoding declarations: not reported unused (`W0003`).
    pub consumed: Vec<String>,
    /// Samples read by `balanced(...)`: not reported unused (`W0004`).
    pub samples: Vec<String>,
}

/// Whether the file uses any encoding construct.
fn concerns(file: &ast::File) -> bool {
    file.decls.iter().any(|d| match &d.kind {
        DeclKind::Codebook(_) | DeclKind::Imaging(_) => true,
        DeclKind::Table(t) => {
            t.orthogonal.is_some()
                || t.columns
                    .iter()
                    .any(|c| matches!(c.ty.base, BaseType::Component(_)))
        }
        DeclKind::Experiment(e) => e.items.iter().any(|i| {
            matches!(
                i.kind,
                ExperimentItemKind::Image { .. } | ExperimentItemKind::Amplify(_)
            )
        }),
        _ => false,
    }) || {
        let mut found = false;
        let mut file = file.clone();
        for d in &mut file.decls {
            each_expr(&mut d.kind, &mut |e| {
                visit(e, &mut |e| {
                    if let ast::ExprKind::Call(c) = &e.kind {
                        if c.plugin.is_some() && c.name.name == "readout" {
                            found = true;
                        }
                    }
                })
            });
        }
        found
    }
}

/// Every expression root of a declaration, mutably.
fn each_expr(kind: &mut DeclKind, f: &mut dyn FnMut(&mut ast::Expr)) {
    fn value(v: &mut ast::Value, f: &mut dyn FnMut(&mut ast::Expr)) {
        match &mut v.kind {
            ast::ValueKind::Expr(e) => f(e),
            ast::ValueKind::Range { start, end } => {
                f(start);
                f(end);
            }
            ast::ValueKind::List(items) => items.iter_mut().for_each(|i| value(i, f)),
            ast::ValueKind::Map(entries) => entries.iter_mut().for_each(|m| value(&mut m.value, f)),
            ast::ValueKind::PartSpec { .. } | ast::ValueKind::SortKey { .. } => {}
        }
    }
    fn args(a: &mut ast::Args, f: &mut dyn FnMut(&mut ast::Expr)) {
        for arg in &mut a.args {
            value(&mut arg.value, f);
        }
    }
    fn cond(c: &mut ast::Cond, f: &mut dyn FnMut(&mut ast::Expr)) {
        match &mut c.kind {
            ast::CondKind::Or { lhs, rhs } | ast::CondKind::And { lhs, rhs } => {
                cond(lhs, f);
                cond(rhs, f);
            }
            ast::CondKind::Not(c) | ast::CondKind::Paren(c) => cond(c, f),
            ast::CondKind::Expr(e) => f(e),
            ast::CondKind::Compare { lhs, rhs, .. } => {
                f(lhs);
                f(rhs);
            }
            ast::CondKind::In { value, low, high } => {
                f(value);
                f(low);
                f(high);
            }
        }
    }
    match kind {
        DeclKind::Part(d) | DeclKind::Oligo(d) => f(&mut d.expr),
        DeclKind::Measure(m) => match &mut m.body.kind {
            ast::ExprKind::Call(c) => args(&mut c.args, f),
            _ => visit(&mut m.body, f),
        },
        DeclKind::Site(s) => args(&mut s.call.args, f),
        DeclKind::Require(r) => cond(&mut r.cond, f),
        DeclKind::Select(s) => s.steps.iter_mut().for_each(|s| args(&mut s.call.args, f)),
        DeclKind::Modify(r)
        | DeclKind::Conditions(r)
        | DeclKind::Sample(r)
        | DeclKind::Complex(r) => args(&mut r.args, f),
        DeclKind::Summary(s) => args(&mut s.args, f),
        DeclKind::Relax(r) => {
            f(&mut r.threshold);
            for level in &mut r.levels {
                for item in &mut level.items {
                    match &mut item.kind {
                        ast::LevelItemKind::Require(c) => cond(c, f),
                        ast::LevelItemKind::Step(call) => args(&mut call.args, f),
                    }
                }
            }
        }
        _ => {}
    }
}

/// Visits an expression and its sub-expressions (pre-order), mutably.
fn visit(e: &mut ast::Expr, f: &mut dyn FnMut(&mut ast::Expr)) {
    f(e);
    match &mut e.kind {
        ast::ExprKind::Call(c) => {
            for a in &mut c.args.args {
                visit_value(&mut a.value, f);
            }
        }
        ast::ExprKind::Paren(x) | ast::ExprKind::Neg(x) => visit(x, f),
        ast::ExprKind::Add { lhs, rhs } | ast::ExprKind::Binary { lhs, rhs, .. } => {
            visit(lhs, f);
            visit(rhs, f);
        }
        ast::ExprKind::Count(conds) => conds.iter_mut().for_each(|c| visit_cond(c, f)),
        ast::ExprKind::Field { base, .. } => visit(base, f),
        ast::ExprKind::Index { base, index } => {
            visit(base, f);
            visit(index, f);
        }
        ast::ExprKind::Slice { base, start, end } => {
            visit(base, f);
            visit(start, f);
            visit(end, f);
        }
        ast::ExprKind::If {
            cond,
            then,
            otherwise,
        } => {
            visit_cond(cond, f);
            visit(then, f);
            visit(otherwise, f);
        }
        ast::ExprKind::Join {
            low, high, body, ..
        } => {
            visit(low, f);
            visit(high, f);
            visit(body, f);
        }
        _ => {}
    }
}

fn visit_cond(c: &mut ast::Cond, f: &mut dyn FnMut(&mut ast::Expr)) {
    match &mut c.kind {
        ast::CondKind::Or { lhs, rhs } | ast::CondKind::And { lhs, rhs } => {
            visit_cond(lhs, f);
            visit_cond(rhs, f);
        }
        ast::CondKind::Not(x) | ast::CondKind::Paren(x) => visit_cond(x, f),
        ast::CondKind::Expr(e) => visit(e, f),
        ast::CondKind::Compare { lhs, rhs, .. } => {
            visit(lhs, f);
            visit(rhs, f);
        }
        ast::CondKind::In { value, low, high } => {
            visit(value, f);
            visit(low, f);
            visit(high, f);
        }
    }
}

fn visit_value(v: &mut ast::Value, f: &mut dyn FnMut(&mut ast::Expr)) {
    match &mut v.kind {
        ast::ValueKind::Expr(e) => visit(e, f),
        ast::ValueKind::Range { start, end } => {
            visit(start, f);
            visit(end, f);
        }
        ast::ValueKind::List(items) => items.iter_mut().for_each(|i| visit_value(i, f)),
        ast::ValueKind::Map(entries) => entries
            .iter_mut()
            .for_each(|m| visit_value(&mut m.value, f)),
        _ => {}
    }
}

// ---------------------------------------------------------------------------------------------
// Argument readers

fn arg<'a>(args: &'a ast::Args, name: &str) -> Option<&'a ast::Arg> {
    args.args
        .iter()
        .find(|a| a.name.as_ref().is_some_and(|n| n.name == name))
}

fn expr_of(v: &ast::Value) -> Option<&ast::Expr> {
    match &v.kind {
        ast::ValueKind::Expr(e) => Some(strip(e)),
        _ => None,
    }
}

fn strip(e: &ast::Expr) -> &ast::Expr {
    match &e.kind {
        ast::ExprKind::Paren(x) => strip(x),
        _ => e,
    }
}

fn int_of(v: &ast::Value) -> Option<i64> {
    match &expr_of(v)?.kind {
        ast::ExprKind::Number(n) if !n.float => n.text.replace('_', "").parse().ok(),
        _ => None,
    }
}

fn float_of(v: &ast::Value) -> Option<f64> {
    match &expr_of(v)?.kind {
        ast::ExprKind::Number(n) => n.text.replace('_', "").parse().ok(),
        _ => None,
    }
}

fn word_of(v: &ast::Value) -> Option<&str> {
    match &expr_of(v)?.kind {
        ast::ExprKind::Name(n) => Some(n),
        _ => None,
    }
}

fn call_of(v: &ast::Value) -> Option<&ast::Call> {
    match &expr_of(v)?.kind {
        ast::ExprKind::Call(c) if c.plugin.is_none() => Some(c),
        _ => None,
    }
}

fn bool_of(v: &ast::Value) -> Option<bool> {
    match word_of(v)? {
        "true" => Some(true),
        "false" => Some(false),
        _ => None,
    }
}

fn nt_of(v: &ast::Value) -> Option<usize> {
    match &expr_of(v)?.kind {
        ast::ExprKind::Quantity(q) if q.unit == ast::Unit::Nt && !q.number.float => {
            q.number.text.replace('_', "").parse().ok()
        }
        ast::ExprKind::Number(n) if !n.float => n.text.replace('_', "").parse().ok(),
        _ => None,
    }
}

fn target_name(t: &ast::Target) -> &ast::Name {
    match &t.kind {
        ast::TargetKind::Gene(n) => n,
        ast::TargetKind::Sequence { name, .. } | ast::TargetKind::Transcript { name, .. } => name,
        ast::TargetKind::Region(_) => unreachable!("regions are named by their string"),
    }
}

fn target_text(t: &ast::Target) -> String {
    match &t.kind {
        ast::TargetKind::Region(r) => r.value.clone(),
        _ => target_name(t).text().to_string(),
    }
}

fn target_row_name(t: &ast::Target) -> ast::Name {
    match &t.kind {
        ast::TargetKind::Region(r) => ast::Name::Str(r.clone()),
        _ => target_name(t).clone(),
    }
}

/// The blanks of a code dealt over channels (`blanks: N` per channel).
fn blanks(
    code: &Code,
    channels: u32,
    targets: &[EncodedTarget],
    keep: Option<usize>,
) -> Vec<Blank> {
    let mut out = Vec::new();
    for ch in 0..channels {
        let words: Vec<usize> = targets
            .iter()
            .filter(|t| t.channel == ch)
            .map(|t| t.word)
            .collect();
        let used: HashSet<usize> = words.iter().copied().collect();
        let assignment = upl_code::Assignment {
            word_of_gene: words,
            unused: (0..code.len()).filter(|w| !used.contains(w)).collect(),
            objective: None,
        };
        for w in upl_code::select_blanks(code, &assignment, keep) {
            out.push(Blank {
                name: String::new(),
                channel: ch,
                word: w,
            });
        }
    }
    let width = out.len().to_string().len().max(2);
    for (i, b) in out.iter_mut().enumerate() {
        b.name = format!("Blank-{:0width$}", i + 1);
    }
    out
}

fn construction_name(c: upl_code::Construction) -> String {
    use upl_code::Construction as C;
    match c {
        C::AllWords => "all words".into(),
        C::Syndrome { syndrome } => format!("syndrome class {syndrome}"),
        C::SumMod { residue } => format!("sum class {residue}"),
        C::Lexicode => "lexicode".into(),
        C::Exact => "exact search".into(),
        C::Single => "single word".into(),
        C::Shipped { row } => format!("shipped code {} (stdlib/encoding/codes.tsv)", row + 1),
    }
}

// ---------------------------------------------------------------------------------------------
// The lowering

struct Lowering<'a> {
    file: &'a ast::File,
    diags: Vec<Diagnostic>,
    tables: HashMap<&'a str, (&'a ast::Decl, &'a ast::Table)>,
    targets: Vec<&'a ast::Target>,
    consumed: Vec<String>,
}

impl<'a> Lowering<'a> {
    fn error(&mut self, code: &'static str, span: Span, message: impl Into<String>) {
        self.diags.push(Diagnostic::error(code, span, message));
    }

    fn table(&mut self, name: &str, span: Span, what: &str) -> Option<&'a ast::Table> {
        match self.tables.get(name) {
            Some((_, t)) => {
                self.consumed.push(name.to_string());
                Some(*t)
            }
            None => {
                let mut known: Vec<&str> = self.tables.keys().copied().collect();
                known.sort_unstable();
                self.error(
                    crate::codes::UNKNOWN_NAME,
                    span,
                    format!(
                        "{what}: there is no table `{name}`{}",
                        if known.is_empty() {
                            String::new()
                        } else {
                            format!(" (tables: {})", known.join(", "))
                        }
                    ),
                );
                None
            }
        }
    }

    /// The rows of the targets that bind a row of `table`: `(target, row)`.
    fn bound(&self, table: &str) -> Vec<(String, String)> {
        self.targets
            .iter()
            .flat_map(|t| {
                t.bindings
                    .iter()
                    .filter(|b| b.table.name == table)
                    .map(|b| (target_text(t), b.row.text().to_string()))
            })
            .collect()
    }
}

/// Checks and lowers the encoding declarations of a file (module documentation).
pub(crate) fn lower(file: &ast::File) -> Result<Lowered, Vec<Diagnostic>> {
    if !concerns(file) {
        return Ok(Lowered {
            file: None,
            encoding: None,
            diagnostics: Vec::new(),
            consumed: Vec::new(),
            samples: Vec::new(),
        });
    }
    let mut encoding = Encoding::default();
    let mut diags = Vec::new();
    let mut consumed = Vec::new();
    let expanded = generated::expand(file, &mut encoding.generated, &mut diags, &mut consumed);
    // Without the rows, checking the codebook and its consumers would produce spurious
    // missing-column, imaging and plugin diagnostics.
    if !diags.is_empty() {
        diags.sort_by_key(|d| d.span.start);
        return Err(diags);
    }
    let file = expanded.as_ref().unwrap_or(file);
    let mut lw = Lowering {
        file,
        diags,
        tables: HashMap::new(),
        targets: Vec::new(),
        consumed,
    };
    for d in &file.decls {
        match &d.kind {
            DeclKind::Table(t) => {
                lw.tables.entry(t.name.name.as_str()).or_insert((d, t));
            }
            DeclKind::Targets(ts) => lw.targets.extend(ts.targets.iter()),
            _ => {}
        }
    }
    let mut out = file.clone();
    components(&mut lw, &mut out, &mut encoding);
    let imagings: Vec<(&ast::Decl, &ast::Record)> = file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Imaging(r) => Some((d, r)),
            _ => None,
        })
        .collect();
    let codebook = file.decls.iter().find_map(|d| match &d.kind {
        DeclKind::Codebook(r) => Some((d, r)),
        _ => None,
    });
    let mut cb = codebook.and_then(|(d, r)| build_codebook(&mut lw, d, r));
    let image_lines: Vec<&ast::ExperimentItem> = file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Experiment(e) => Some(e.items.iter()),
            _ => None,
        })
        .flatten()
        .collect();
    let mut imaged: HashMap<String, Span> = HashMap::new();
    for item in &image_lines {
        match &item.kind {
            ExperimentItemKind::Image { subject, with } => {
                if let Some(first) = imaged.get(&subject.name) {
                    lw.diags.push(
                        Diagnostic::error(
                            crate::codes::EXPERIMENT_ITEM,
                            item.span,
                            format!(
                                "`{}` is imaged twice in `experiment`; write one `image` line for it",
                                subject.name
                            ),
                        )
                        .with_label(*first, "first imaged here"),
                    );
                    continue;
                }
                imaged.insert(subject.name.clone(), item.span);
                let Some(&(_, plan)) = imagings.iter().find(|(_, r)| r.name.name == with.name)
                else {
                    lw.error(
                        crate::codes::UNKNOWN_NAME,
                        with.span,
                        format!(
                            "`image {} with {}`: there is no `imaging {}(...)` declaration",
                            subject.name, with.name, with.name
                        ),
                    );
                    continue;
                };
                if let Some(c) = cb.as_mut().filter(|c| c.name == subject.name) {
                    if let Some(p) = image_codebook(&mut lw, c, plan, item.span) {
                        c.imaging = Some(p);
                    }
                } else if lw.tables.contains_key(subject.name.as_str()) {
                    if let Some(a) = image_table(&mut lw, &subject.name, plan, item.span) {
                        encoding.amplifiers.push(a);
                    }
                } else {
                    lw.error(
                        crate::codes::UNKNOWN_NAME,
                        subject.span,
                        format!(
                            "`image {}`: `{}` is neither the codebook nor a table of amplifiers",
                            subject.name, subject.name
                        ),
                    );
                }
            }
            ExperimentItemKind::Amplify(t) => {
                if lw.table(&t.name, t.span, "`amplify`").is_some() {
                    encoding.amplify.push(t.name.clone());
                }
            }
            _ => {}
        }
    }
    // Pairing and notices read `amplify`: after the experiment lines.
    pairing(&mut lw, &encoding);
    notices(&mut lw, &mut encoding);

    // `CODE.readout(k)` -> `cycle(CODE.readouts, k)`; a codebook becomes a table.
    rewrite_readouts(&mut lw, &mut out, cb.as_ref());
    if let Some(c) = &cb {
        if !c.readouts.is_empty() {
            synthesize_table(&mut lw, &mut out, c);
        }
        orthogonality(&mut lw, c);
        for t in &c.targets {
            for s in c.global_slots(t.channel, t.word) {
                if let Some(r) = c.readouts.get(s as usize) {
                    if !encoding.auxiliary.iter().any(|(n, _)| *n == r.name) {
                        encoding
                            .auxiliary
                            .push((r.name.clone(), r.sequence.clone()));
                        encoding
                            .auxiliary_tables
                            .push(c.readouts_table.clone().unwrap_or_default());
                    }
                }
            }
        }
    }
    let samples: Vec<String> = cb
        .iter()
        .filter_map(|c| match &c.assign {
            Assign::Balanced { sample, .. } => Some(sample.clone()),
            _ => None,
        })
        .collect();
    encoding.codebook = cb;

    // The main checker sees neither the encoding declarations nor the experiment lines.
    out.decls
        .retain(|d| !matches!(d.kind, DeclKind::Codebook(_) | DeclKind::Imaging(_)));
    for d in &mut out.decls {
        if let DeclKind::Experiment(e) = &mut d.kind {
            e.items.retain(|i| {
                !matches!(
                    i.kind,
                    ExperimentItemKind::Image { .. } | ExperimentItemKind::Amplify(_)
                )
            });
        }
    }
    // An `experiment` left empty, and the tables only the encoding declarations read
    // (readouts, words, maps), are not part of the probe design.
    out.decls
        .retain(|d| !matches!(&d.kind, DeclKind::Experiment(e) if e.items.is_empty()));
    let mut read: HashSet<String> = HashSet::new();
    for d in &mut out.decls {
        each_expr(&mut d.kind, &mut |e| {
            visit(e, &mut |e| {
                if let ast::ExprKind::Name(n) = &e.kind {
                    read.insert(n.clone());
                }
            })
        });
        if let DeclKind::Targets(ts) = &d.kind {
            for t in &ts.targets {
                read.extend(t.bindings.iter().map(|b| b.table.name.clone()));
            }
        }
    }
    out.decls.retain(|d| match &d.kind {
        DeclKind::Table(t) => !lw.consumed.contains(&t.name.name) || read.contains(&t.name.name),
        _ => true,
    });
    lw.diags.sort_by_key(|d| (d.span.start, d.span.end));
    Ok(Lowered {
        file: Some(out),
        encoding: Some(encoding),
        diagnostics: lw.diags,
        consumed: lw.consumed,
        samples,
    })
}

/// The component columns read by expressions: `(table, column)`, with the first span.
fn component_reads(
    file: &ast::File,
    tables: &HashMap<&str, (&ast::Decl, &ast::Table)>,
) -> Vec<(String, String, Span)> {
    let mut out: Vec<(String, String, Span)> = Vec::new();
    let mut file = file.clone();
    for d in &mut file.decls {
        if !matches!(d.kind, DeclKind::Part(_) | DeclKind::Oligo(_)) {
            continue;
        }
        each_expr(&mut d.kind, &mut |e| {
            visit(e, &mut |e| {
                if let ast::ExprKind::Field { base, name } = &e.kind {
                    if let ast::ExprKind::Name(t) = &strip(base).kind {
                        if let Some((_, table)) = tables.get(t.as_str()) {
                            if table.columns.iter().any(|c| c.name.name == name.name)
                                && !out.iter().any(|(a, b, _)| a == t && *b == name.name)
                            {
                                out.push((t.clone(), name.name.clone(), e.span));
                            }
                        }
                    }
                }
            })
        });
    }
    out
}

/// Component tables: `from` (`E0859`), placeholders (`E0856` when used; the cells become `N`
/// for the main checker).
fn components(lw: &mut Lowering<'_>, out: &mut ast::File, encoding: &mut Encoding) {
    let reads = component_reads(lw.file, &lw.tables);
    let amplified: Vec<(String, Span)> = lw
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Experiment(e) => Some(e.items.iter()),
            _ => None,
        })
        .flatten()
        .filter_map(|i| match &i.kind {
            ExperimentItemKind::Amplify(t) => Some((t.name.clone(), i.span)),
            _ => None,
        })
        .collect();
    let tables: Vec<(&ast::Decl, &ast::Table)> = lw.tables.values().copied().collect();
    let mut sorted = tables;
    sorted.sort_by_key(|(d, _)| d.span.start);
    for (decl, t) in sorted {
        let typed: Vec<(usize, Component)> = t
            .columns
            .iter()
            .enumerate()
            .filter_map(|(i, c)| match c.ty.base {
                BaseType::Component(k) => Some((i, k)),
                _ => None,
            })
            .collect();
        if typed.is_empty() {
            continue;
        }
        if t.from.is_empty() {
            lw.diags.push(
                Diagnostic::error(
                    codes::NO_SOURCE,
                    t.name.span,
                    format!(
                        "table `{}` holds components ({}) but has no `from`: the provenance of an auxiliary sequence is what the lab checks before ordering it; add `from \"...\"` after the table",
                        t.name.name,
                        typed
                            .iter()
                            .map(|(_, k)| k.as_str())
                            .collect::<Vec<_>>()
                            .join(", ")
                    ),
                )
                .with_label(decl.span, "this table"),
            );
        }
        let bound: Vec<String> = lw.bound(&t.name.name).into_iter().map(|(_, r)| r).collect();
        for (c, kind) in &typed {
            let column = &t.columns[*c].name.name;
            let read = reads
                .iter()
                .find(|(tb, col, _)| *tb == t.name.name && col == column)
                .map(|r| r.2);
            // `amplify` adds the hairpins and imagers of the bound rows.
            let added = amplified.iter().any(|(n, _)| *n == t.name.name)
                && matches!(
                    kind,
                    Component::HcrHairpin | Component::SaberImager | Component::SaberHairpin
                );
            for row in &t.rows {
                let placeholder = row
                    .cells
                    .get(*c)
                    .is_some_and(|cell| matches!(&cell.kind, CellKind::Str(s) if s == "TODO"));
                if !placeholder {
                    if (read.is_some() || added) && bound.iter().any(|b| b == row.name.text()) {
                        if let Some(CellKind::Str(s)) = row.cells.get(*c).map(|c| &c.kind) {
                            let name = format!("{}.{column}", row.name.text());
                            if !encoding.auxiliary.iter().any(|(n, _)| *n == name) && s.len() >= 8 {
                                encoding.auxiliary.push((name, s.clone()));
                                encoding.auxiliary_tables.push(t.name.name.clone());
                            }
                        }
                    }
                    continue;
                }
                let used = (read.is_some() || added) && bound.iter().any(|b| b == row.name.text());
                if used {
                    let at = read
                        .or_else(|| {
                            amplified
                                .iter()
                                .find(|(n, _)| *n == t.name.name)
                                .map(|a| a.1)
                        })
                        .unwrap_or(row.name.span());
                    // The source of the component itself when it is a library row.
                    let library = upl_code::stdlib::get(&format!("{}.{column}", row.name.text()))
                        .map(|c| c.source.clone());
                    let source = library
                        .or_else(|| {
                            row.from
                                .first()
                                .or(t.from.first())
                                .map(|f| f.source.value.clone())
                        })
                        .map_or(String::new(), |f| format!(" ({f})"));
                    lw.diags.push(Diagnostic::error(
                        codes::PLACEHOLDER,
                        at,
                        format!(
                            "`{}.{column}` is a placeholder{}{source}: its sequence has not been transcribed; give the {} in a table with its source",
                            row.name.text(),
                            if t.from.iter().any(|f| f.source.value.contains("std:encoding")) { " in std:encoding v1" } else { "" },
                            kind.as_str().replace('_', " "),
                        ),
                    ));
                }
            }
        }
        // The placeholders become `N` for the main checker.
        for d in &mut out.decls {
            if let DeclKind::Table(ot) = &mut d.kind {
                if ot.name.name == t.name.name && d.span == decl.span {
                    for row in &mut ot.rows {
                        for (c, _) in &typed {
                            if let Some(cell) = row.cells.get_mut(*c) {
                                if matches!(&cell.kind, CellKind::Str(s) if s == "TODO") {
                                    cell.kind = CellKind::Str("N".into());
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// `E0855`: an initiator half without the other half, an amplifier component without the
/// hairpins (or imagers) that `amplify` adds, when its table declares them.
fn pairing(lw: &mut Lowering<'_>, encoding: &Encoding) {
    let reads = component_reads(lw.file, &lw.tables);
    let mut tables: Vec<&ast::Table> = lw.tables.values().map(|(_, t)| *t).collect();
    tables.sort_by_key(|t| t.name.span.start);
    for t in tables {
        let kind_of = |col: &str| {
            t.columns
                .iter()
                .find(|c| c.name.name == col)
                .and_then(|c| match c.ty.base {
                    BaseType::Component(k) => Some(k),
                    _ => None,
                })
        };
        let read: Vec<(&str, Component, Span)> = reads
            .iter()
            .filter(|(tb, _, _)| *tb == t.name.name)
            .filter_map(|(_, col, span)| kind_of(col).map(|k| (col.as_str(), k, *span)))
            .collect();
        if read.is_empty() {
            continue;
        }
        let has = |k: Component| {
            t.columns
                .iter()
                .any(|c| c.ty.base == BaseType::Component(k))
        };
        let amplified = encoding.amplify.contains(&t.name.name);
        for &(col, kind, span) in &read {
            if kind == Component::HcrInitiator {
                let halves: Vec<&str> = t
                    .columns
                    .iter()
                    .filter(|c| c.ty.base == BaseType::Component(Component::HcrInitiator))
                    .map(|c| c.name.name.as_str())
                    .collect();
                for other in halves.iter().filter(|h| **h != col) {
                    if !read.iter().any(|(c, _, _)| c == other) {
                        lw.error(
                            codes::PAIRING,
                            span,
                            format!(
                                "`{}.{col}` is emitted but `{}.{other}`, the other half of the split initiator, is not: a split HCR probe pair needs both halves; emit an oligo with `{}.{other}`",
                                t.name.name, t.name.name, t.name.name
                            ),
                        );
                    }
                }
            }
            let (partner, what, word) = match kind {
                Component::HcrInitiator => (Component::HcrHairpin, "hairpins", "amplify"),
                Component::SaberPrimer => (Component::SaberImager, "imagers", "amplify"),
                _ => continue,
            };
            if has(partner) && !amplified {
                lw.error(
                    codes::PAIRING,
                    span,
                    format!(
                        "`{}.{col}` is emitted but the experiment does not add the {what} of `{}`: add `{word} {}` to `experiment`",
                        t.name.name, t.name.name, t.name.name
                    ),
                );
            }
        }
    }
}

/// `W0850`: the patent notice, once per family, at the first place a component of the family
/// is emitted or amplified.
fn notices(lw: &mut Lowering<'_>, encoding: &mut Encoding) {
    let reads = component_reads(lw.file, &lw.tables);
    let mut places: Vec<(Span, &'static str)> = Vec::new();
    for (t, col, span) in &reads {
        if let Some((_, table)) = lw.tables.get(t.as_str()) {
            if let Some(BaseType::Component(k)) = table
                .columns
                .iter()
                .find(|c| c.name.name == *col)
                .map(|c| c.ty.base)
            {
                if let Some(f) = k.family() {
                    places.push((*span, f));
                }
            }
        }
    }
    for d in &lw.file.decls {
        if let DeclKind::Experiment(e) = &d.kind {
            for i in &e.items {
                if let ExperimentItemKind::Amplify(t) = &i.kind {
                    if let Some((_, table)) = lw.tables.get(t.name.as_str()) {
                        for c in &table.columns {
                            if let BaseType::Component(k) = c.ty.base {
                                if let Some(f) = k.family() {
                                    places.push((i.span, f));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    places.sort_by_key(|(s, _)| s.start);
    for (span, family) in places {
        if encoding.notices.iter().any(|(f, _)| f == family) {
            continue;
        }
        let text = if family == "hcr" {
            upl_code::stdlib::HCR_NOTICE
        } else {
            upl_code::stdlib::SABER_NOTICE
        };
        encoding
            .notices
            .push((family.to_string(), text.to_string()));
        lw.diags.push(Diagnostic::warning(
            codes::NOTICE,
            span,
            format!("notice: {text}"),
        ));
    }
}

/// Builds the codebook: the code, the assignment, the readouts.
fn build_codebook(lw: &mut Lowering<'_>, decl: &ast::Decl, r: &ast::Record) -> Option<Codebook> {
    const KNOWN: [&str; 10] = [
        "words",
        "distance",
        "readouts",
        "assign",
        "blanks",
        "min_probes",
        "channels",
        "max_shared",
        "bits",
        "weight",
    ];
    let span = r.name.span;
    let mut ok = true;
    for a in &r.args.args {
        if let Some(n) = &a.name {
            if !KNOWN[..8].contains(&n.name.as_str()) {
                lw.error(
                    crate::codes::UNKNOWN_ARGUMENT,
                    n.span,
                    format!(
                        "`codebook` has no argument `{}`; it takes a code (`binary(...)`, `pseudocolour(...)`) or `words:`, and `readouts:`, `assign:`, `blanks:`, `min_probes:`, `channels:`, `distance:`, `max_shared:`",
                        n.name
                    ),
                );
                ok = false;
            }
        }
    }
    let positional: Vec<&ast::Arg> = r.args.args.iter().filter(|a| a.name.is_none()).collect();
    let channels = match arg(&r.args, "channels") {
        Some(a) => match int_of(&a.value) {
            Some(n) if (1..=64).contains(&n) => n as u32,
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`channels:` is a count from 1 to 64",
                );
                return None;
            }
        },
        None => 1,
    };
    let max_shared = match arg(&r.args, "max_shared") {
        Some(a) => match nt_of(&a.value) {
            Some(n) if n >= 4 => n,
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`max_shared:` is a length such as `12 nt` (at least 4 nt)",
                );
                return None;
            }
        },
        None => MAX_SHARED_AUX,
    };
    let min_probes = match arg(&r.args, "min_probes") {
        Some(a) => match int_of(&a.value) {
            Some(n) if n >= 1 => Some(n as usize),
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`min_probes:` is a count of at least 1",
                );
                return None;
            }
        },
        None => select_take(lw.file),
    };
    let blanks_kept = match arg(&r.args, "blanks") {
        None => None,
        Some(a) if word_of(&a.value) == Some("all") => None,
        Some(a) => match int_of(&a.value) {
            Some(n) if n >= 0 => Some(n as usize),
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`blanks:` is `all` or a count",
                );
                return None;
            }
        },
    };
    // The encoded targets, dealt to the channels in declaration order.
    let encoded: Vec<&ast::Target> = lw
        .targets
        .iter()
        .copied()
        .filter(|t| t.not_encoded.is_none())
        .collect();
    // The code.
    let words_arg = arg(&r.args, "words");
    let (code, construction, optimal, upper_bound, written): (
        Code,
        String,
        Option<bool>,
        Option<u64>,
        Option<&ast::Table>,
    ) = if let Some(wa) = words_arg {
        let Some(name) = word_of(&wa.value) else {
            lw.error(
                crate::codes::TYPE_MISMATCH,
                wa.value.span,
                "`words:` names a table with one column `bits: int[N]`",
            );
            return None;
        };
        let table = lw.table(name, wa.value.span, "`words:`")?;
        let distance = match arg(&r.args, "distance").map(|a| (a, int_of(&a.value))) {
            Some((_, Some(d))) if d >= 1 => d as u32,
            Some((a, _)) => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`distance:` is a count of at least 1",
                );
                return None;
            }
            None => {
                lw.error(crate::codes::MISSING_ARGUMENT, span, "a written codebook (`words:`) needs `distance:`, the minimum Hamming distance the words keep");
                return None;
            }
        };
        let code = written_code(lw, table, distance)?;
        (code, "written".into(), None, None, Some(table))
    } else {
        let Some(call) = positional.first().and_then(|a| call_of(&a.value)) else {
            lw.error(
                    crate::codes::MISSING_ARGUMENT,
                    span,
                    "`codebook` needs a code: `binary(bits: 16, weight: 4, distance: 4)`, `pseudocolour(rounds: 4, colours: 20, parity: true)` or `words: TABLE`",
                );
            return None;
        };
        match call.name.name.as_str() {
            "binary" => {
                let get = |n: &str| arg(&call.args, n).and_then(|a| int_of(&a.value));
                let (Some(bits), Some(weight), Some(distance)) =
                    (get("bits"), get("weight"), get("distance"))
                else {
                    lw.error(
                        crate::codes::MISSING_ARGUMENT,
                        call.span,
                        "`binary(...)` needs `bits:`, `weight:` and `distance:` (whole numbers)",
                    );
                    return None;
                };
                if bits < 1 || weight < 1 || distance < 0 || bits > 64 || weight > bits {
                    lw.error(codes::CODE, call.span, format!("a constant-weight code needs 1 to 64 bits and a weight from 1 to the bits; got {bits} bits, weight {weight}"));
                    return None;
                }
                match upl_code::best_constant_weight(
                    bits as u32,
                    weight as u32,
                    distance as u32,
                    upl_code::Search::default(),
                ) {
                    Ok(b) => (
                        b.code,
                        construction_name(b.construction),
                        Some(b.optimal),
                        Some(b.upper_bound),
                        None,
                    ),
                    Err(e) => {
                        lw.error(codes::CODE, call.span, format!("{e}"));
                        return None;
                    }
                }
            }
            "pseudocolour" | "pseudocolor" => {
                let get = |n: &str| arg(&call.args, n).and_then(|a| int_of(&a.value));
                let parity = arg(&call.args, "parity").map(|a| bool_of(&a.value));
                let (Some(rounds), Some(colours)) =
                    (get("rounds"), get("colours").or(get("colors")))
                else {
                    lw.error(crate::codes::MISSING_ARGUMENT, call.span, "`pseudocolour(...)` needs `rounds:` and `colours:` (whole numbers) and may take `parity: true`");
                    return None;
                };
                let parity = match parity {
                    None => false,
                    Some(Some(p)) => p,
                    Some(None) => {
                        lw.error(
                            crate::codes::TYPE_MISMATCH,
                            call.span,
                            "`parity:` is `true` or `false`",
                        );
                        return None;
                    }
                };
                if rounds < 1 || colours < 1 {
                    lw.error(
                        codes::CODE,
                        call.span,
                        "a pseudocolour code needs at least 1 round and 1 colour",
                    );
                    return None;
                }
                match upl_code::pseudocolour(rounds as u32, colours as u32, parity) {
                    Ok(c) => (
                        c,
                        if parity {
                            "pseudocolour with parity round".into()
                        } else {
                            "pseudocolour".into()
                        },
                        None,
                        None,
                        None,
                    ),
                    Err(e) => {
                        lw.error(codes::CODE, call.span, format!("{e}"));
                        return None;
                    }
                }
            }
            other => {
                lw.error(crate::codes::UNKNOWN_NAME, call.name.span, format!("unknown code `{other}`: a codebook takes `binary(...)`, `pseudocolour(...)` or `words: TABLE`"));
                return None;
            }
        }
    };
    if !ok {
        return None;
    }
    // The assignment.
    let assign = match arg(&r.args, "assign") {
        None if written.is_some() => Assign::Written,
        None => Assign::Declaration,
        Some(a) => match (word_of(&a.value), call_of(&a.value)) {
            (Some("declaration"), _) => Assign::Declaration,
            (_, Some(c)) if c.name.name == "seeded" => {
                match c.args.args.first().and_then(|x| int_of(&x.value)) {
                    Some(s) if s >= 0 => Assign::Seeded(s as u64),
                    _ => {
                        lw.error(
                            crate::codes::TYPE_MISMATCH,
                            c.span,
                            "`seeded(N)` takes a whole number",
                        );
                        return None;
                    }
                }
            }
            (_, Some(c)) if c.name.name == "balanced" => {
                let sample = c.args.args.first().and_then(|x| word_of(&x.value));
                let known = sample.is_some_and(|s| {
                    lw.file
                        .decls
                        .iter()
                        .any(|d| matches!(&d.kind, DeclKind::Sample(r) if r.name.name == s))
                });
                match sample {
                    Some(s) if known => Assign::Balanced {
                        sample: s.to_string(),
                        applied: false,
                    },
                    _ => {
                        lw.error(
                            crate::codes::UNKNOWN_NAME,
                            c.span,
                            "`balanced(SAMPLE)` names a `sample` declaration of this protocol",
                        );
                        return None;
                    }
                }
            }
            _ => {
                lw.error(
                    crate::codes::UNKNOWN_WORD,
                    a.value.span,
                    "`assign:` is `declaration`, `seeded(N)` or `balanced(SAMPLE)`",
                );
                return None;
            }
        },
    };
    if written.is_some() && !matches!(assign, Assign::Written) {
        lw.error(
            crate::codes::TYPE_MISMATCH,
            span,
            "a written codebook (`words:`) gives each target its own row: `assign:` does not apply",
        );
        return None;
    }
    let mut targets: Vec<EncodedTarget> = Vec::new();
    if let Some(table) = written {
        if channels != 1 {
            lw.error(
                crate::codes::TYPE_MISMATCH,
                span,
                "`channels:` applies to a generated code, not to a written one",
            );
            return None;
        }
        for t in &encoded {
            let name = target_text(t);
            match table.rows.iter().position(|r| r.name.text() == name) {
                Some(w) => targets.push(EncodedTarget { name, channel: 0, word: w, expression: None }),
                None => lw.error(
                    codes::CODE,
                    t.span,
                    format!("target `{name}` has no row in the words table `{}`: every encoded target needs a word (or `not encoded`)", table.name.name),
                ),
            }
        }
    } else {
        for ch in 0..channels {
            let members: Vec<&&ast::Target> = encoded
                .iter()
                .enumerate()
                .filter(|(i, _)| *i as u32 % channels == ch)
                .map(|(_, t)| t)
                .collect();
            let order = match &assign {
                Assign::Seeded(s) => upl_code::Order::Seeded(*s),
                _ => upl_code::Order::Declaration,
            };
            match upl_code::assign(&code, members.len(), order) {
                Ok(a) => {
                    for (k, t) in members.iter().enumerate() {
                        targets.push(EncodedTarget {
                            name: target_text(t),
                            channel: ch,
                            word: a.word_of_gene[k],
                            expression: None,
                        });
                    }
                }
                Err(_) => {
                    let what = match code.kind {
                        Kind::Binary { bits, weight } => format!("`binary(bits: {bits}, weight: {weight}, distance: {})`", code.distance),
                        Kind::Pseudocolour { rounds, colours, parity } => format!("`pseudocolour(rounds: {rounds}, colours: {colours}, parity: {parity})`"),
                    };
                    let per = if channels > 1 {
                        format!(" in channel {} of {channels}", ch + 1)
                    } else {
                        String::new()
                    };
                    lw.error(
                        codes::CODE,
                        span,
                        format!(
                            "{} encoded targets{per} but {what} has {} words; use more bits or rounds, a smaller distance, more channels, or mark controls `not encoded`",
                            members.len(),
                            code.len()
                        ),
                    );
                    return None;
                }
            }
        }
        // Declaration order of the targets, whatever the channel.
        let order: Vec<String> = encoded.iter().map(|t| target_text(t)).collect();
        targets.sort_by_key(|t| order.iter().position(|n| *n == t.name));
    }
    // A written code: distance and weight among all its words.
    if let Some(table) = written {
        let all: Vec<usize> = (0..code.len()).collect();
        let mut count = 0;
        for f in upl_code::distance_violations(&code, &all, code.distance) {
            if let upl_code::Finding::Distance {
                a,
                b,
                distance,
                required,
            } = f
            {
                count += 1;
                if count > 5 {
                    continue;
                }
                let (ra, rb) = (&table.rows[a], &table.rows[b]);
                lw.diags.push(
                    Diagnostic::error(
                        codes::DISTANCE,
                        rb.name.span(),
                        format!(
                            "words `{}` ({}) and `{}` ({}) are at distance {distance}; the codebook declares distance {required}",
                            ra.name.text(),
                            code.word_string(a),
                            rb.name.text(),
                            code.word_string(b)
                        ),
                    )
                    .with_label(ra.name.span(), "the other word"),
                );
            }
        }
    }
    // The readouts.
    let mut readouts = Vec::new();
    let mut readouts_table = None;
    if let Some(ra) = arg(&r.args, "readouts") {
        let Some(name) = word_of(&ra.value) else {
            lw.error(crate::codes::TYPE_MISMATCH, ra.value.span, "`readouts:` names a table whose first `readout` or `seq` column holds the readout probes, one row per slot");
            return None;
        };
        let table = lw.table(name, ra.value.span, "`readouts:`")?;
        readouts_table = Some(name.to_string());
        let column = table
            .columns
            .iter()
            .position(|c| {
                matches!(c.ty.base, BaseType::Component(Component::Readout)) && c.ty.count.is_none()
            })
            .or_else(|| {
                table
                    .columns
                    .iter()
                    .position(|c| c.ty.base == BaseType::Seq && c.ty.count.is_none())
            });
        let Some(column) = column else {
            lw.error(
                codes::READOUTS,
                ra.value.span,
                format!(
                    "table `{name}` has no `readout` or `seq` column to read the readouts from"
                ),
            );
            return None;
        };
        let need = code.slots() * channels as usize;
        if table.rows.len() < need {
            lw.error(
                codes::READOUTS,
                ra.value.span,
                format!(
                    "the code has {need} slots{} but table `{name}` has {} readouts: add readouts or use a smaller code",
                    if channels > 1 { format!(" ({channels} channels x {})", code.slots()) } else { String::new() },
                    table.rows.len()
                ),
            );
            return None;
        }
        let slots = code.slots() as u32;
        let used: HashSet<u32> = targets
            .iter()
            .flat_map(|t| {
                code.words[t.word]
                    .iter()
                    .map(move |s| s + t.channel * slots)
            })
            .collect();
        for (i, row) in table.rows.iter().take(need).enumerate() {
            let seq = match row.cells.get(column).map(|c| &c.kind) {
                Some(CellKind::Str(s)) => s.clone(),
                _ => String::new(),
            };
            if seq == "TODO" && used.contains(&(i as u32)) {
                lw.error(
                    codes::PLACEHOLDER,
                    ra.value.span,
                    format!("readout `{}` of table `{name}` is a placeholder: its sequence has not been transcribed; give the readouts in a table with their source", row.name.text()),
                );
            }
            readouts.push(Readout {
                name: row.name.text().to_string(),
                sequence: seq,
            });
        }
    }
    let mut cb = Codebook {
        name: r.name.name.clone(),
        span: decl.span,
        name_span: r.name.span,
        from: r.from.iter().map(|f| f.source.value.clone()).collect(),
        code,
        construction,
        optimal,
        upper_bound,
        channels,
        targets,
        blanks: Vec::new(),
        blanks_kept,
        readouts,
        readouts_table,
        assign,
        objective: None,
        min_probes,
        max_shared,
        imaging: None,
    };
    cb.blanks = blanks(&cb.code, cb.channels, &cb.targets, cb.blanks_kept);
    if lw.tables.contains_key(cb.name.as_str()) {
        let (d, _) = lw.tables[cb.name.as_str()];
        lw.diags.push(
            Diagnostic::error(
                crate::codes::DUPLICATE_NAME,
                r.name.span,
                format!("`{}` is the name of a codebook and of a table: `{}.readout(k)` reads the codebook; rename one of them", cb.name, cb.name),
            )
            .with_label(d.span, "the table"),
        );
        return None;
    }
    Some(cb)
}

/// The `take` of the select step `take_evenly(N)`, `take(N)`... : the default `min_probes`.
fn select_take(file: &ast::File) -> Option<usize> {
    file.decls.iter().find_map(|d| match &d.kind {
        DeclKind::Select(s) => s.steps.iter().find_map(|st| {
            if !st.call.name.name.starts_with("take") {
                return None;
            }
            st.call
                .args
                .args
                .iter()
                .find(|a| a.name.is_none() || a.name.as_ref().is_some_and(|n| n.name == "count"))
                .and_then(|a| int_of(&a.value))
                .filter(|n| *n > 0)
                .map(|n| n as usize)
        }),
        _ => None,
    })
}

/// A code written as a table: one column `bits: int[N]`, a row per word (0/1 cells).
fn written_code(lw: &mut Lowering<'_>, table: &ast::Table, distance: u32) -> Option<Code> {
    let Some(column) = table
        .columns
        .iter()
        .position(|c| c.ty.base == BaseType::Int && c.ty.count.is_some())
    else {
        lw.error(
            codes::CODE,
            table.name.span,
            format!(
                "the words table `{}` needs a column `bits: int[N]` with one 0/1 list per word",
                table.name.name
            ),
        );
        return None;
    };
    let mut words = Vec::new();
    let mut bits = 0usize;
    let mut weight: Option<(usize, &ast::Row)> = None;
    for row in &table.rows {
        let Some(CellKind::List(cells)) = row.cells.get(column).map(|c| &c.kind) else {
            return None;
        };
        let mut on = Vec::new();
        for (i, c) in cells.iter().enumerate() {
            match &c.kind {
                CellKind::Number {
                    negative: false,
                    number,
                } if number.text == "1" => on.push(i as u32),
                CellKind::Number {
                    negative: false,
                    number,
                } if number.text == "0" => {}
                _ => {
                    lw.error(codes::CODE, c.span, "a word is a list of 0 and 1");
                    return None;
                }
            }
        }
        bits = bits.max(cells.len());
        match weight {
            Some((w, first)) if w != on.len() => {
                lw.diags.push(
                    Diagnostic::error(
                        codes::DISTANCE,
                        row.name.span(),
                        format!(
                            "word `{}` has {} on-bits but `{}` has {w}: the words of a code have one weight",
                            row.name.text(),
                            on.len(),
                            first.name.text()
                        ),
                    )
                    .with_label(first.name.span(), "the first word"),
                );
                return None;
            }
            None => weight = Some((on.len(), row)),
            _ => {}
        }
        words.push(on);
    }
    Some(Code {
        kind: Kind::Binary {
            bits: bits as u32,
            weight: weight.map_or(0, |w| w.0) as u32,
        },
        words,
        distance,
    })
}

/// The imaging plan of a codebook.
fn image_codebook(
    lw: &mut Lowering<'_>,
    cb: &Codebook,
    plan: &ast::Record,
    at: Span,
) -> Option<ImagingPlan> {
    let (rounds, channels, max_spots) = plan_args(lw, plan)?;
    let total = cb.slots() * cb.channels as usize;
    let map_arg = arg(&plan.args, "map");
    let map: Vec<Option<(u32, u32)>> = match map_arg.map(|a| (a, word_of(&a.value))) {
        None | Some((_, Some("sequential"))) => {
            if cb.channels > 1 {
                if channels.len() as u32 != cb.channels {
                    lw.error(
                        codes::OUT_OF_PLAN,
                        at,
                        format!(
                            "codebook `{}` deals its targets to {} channels but `{}` images {} channels; `map: sequential` images channel k of the code in channel k",
                            cb.name, cb.channels, plan.name.name, channels.len()
                        ),
                    );
                    return None;
                }
                (0..total as u32)
                    .map(|g| {
                        let s = g % cb.slots() as u32;
                        Some((s + 1, g / cb.slots() as u32 + 1))
                    })
                    .collect()
            } else {
                match cb.code.kind {
                    Kind::Binary { .. } => Imaging::sequential(total, channels.len() as u32).map,
                    Kind::Pseudocolour { .. } => {
                        (0..total as u32).map(|s| Some((s + 1, 1))).collect()
                    }
                }
            }
        }
        Some((a, Some(table))) => {
            let t = lw.table(table, a.value.span, "`map:`")?;
            let col = |n: &str| {
                t.columns.iter().position(|c| {
                    c.name.name == n
                        && c.ty.base == BaseType::Int
                        && c.ty.count.is_none()
                        && !c.ty.open
                })
            };
            let (Some(rc), Some(cc)) = (col("round"), col("channel")) else {
                lw.error(codes::OUT_OF_PLAN, a.value.span, format!("the map table `{table}` needs the columns `round: int, channel: int`, one row per slot in slot order"));
                return None;
            };
            let int = |row: &ast::Row, c: usize| match row.cells.get(c).map(|c| &c.kind) {
                Some(CellKind::Number {
                    negative: false,
                    number,
                }) if !number.float => number.text.parse::<u32>().ok(),
                _ => None,
            };
            (0..total)
                .map(|s| {
                    t.rows
                        .get(s)
                        .and_then(|row| Some((int(row, rc)?, int(row, cc)?)))
                })
                .collect()
        }
        Some((a, None)) => {
            lw.error(codes::OUT_OF_PLAN, a.value.span, "the `map:` of a codebook is `sequential` or a table with the columns `round: int, channel: int`");
            return None;
        }
    };
    let imaging = Imaging {
        rounds,
        channels: channels.len() as u32,
        map,
    };
    for f in imaging.check(&cb.flat_code()) {
        let channel_name = |c: u32| {
            channels
                .get(c as usize - 1)
                .cloned()
                .unwrap_or_else(|| c.to_string())
        };
        match f {
            upl_code::Finding::ChannelConflict { a, b, round, channel } => lw.error(
                codes::CHANNEL_CONFLICT,
                at,
                format!(
                    "{} and {} are both imaged in round {round}, channel `{}`: their spots cannot be told apart; map one of them to another round or channel",
                    cb.slot_name(a), cb.slot_name(b), channel_name(channel)
                ),
            ),
            upl_code::Finding::UnmappedSlot { slot } => lw.error(
                codes::UNIMAGED,
                at,
                format!("{} is used by the code but `{}` does not image it; add it to the map", cb.slot_name(slot), plan.name.name),
            ),
            upl_code::Finding::SlotOutOfRange { slot, round, channel } => lw.error(
                codes::OUT_OF_PLAN,
                at,
                format!(
                    "{} is mapped to round {round}, channel {channel}, but `{}` has {rounds} rounds and {} channels; raise `rounds:` or change the map",
                    cb.slot_name(slot), plan.name.name, channels.len()
                ),
            ),
            _ => {}
        }
    }
    Some(ImagingPlan {
        name: plan.name.name.clone(),
        channels,
        map: imaging,
        max_spots,
        from: plan.from.iter().map(|f| f.source.value.clone()).collect(),
    })
}

/// `rounds:`, `channels:`, `max_spots:` of an `imaging` declaration.
fn plan_args(lw: &mut Lowering<'_>, plan: &ast::Record) -> Option<(u32, Vec<String>, Option<f64>)> {
    for a in &plan.args.args {
        let known = a
            .name
            .as_ref()
            .is_some_and(|n| ["rounds", "channels", "map", "max_spots"].contains(&n.name.as_str()));
        if !known {
            lw.error(
                crate::codes::UNKNOWN_ARGUMENT,
                a.span,
                "`imaging` takes `rounds:`, `channels:`, `map:` and `max_spots:`",
            );
            return None;
        }
    }
    let rounds = match arg(&plan.args, "rounds").map(|a| (a, int_of(&a.value))) {
        Some((_, Some(n))) if n >= 1 => n as u32,
        Some((a, _)) => {
            lw.error(
                crate::codes::TYPE_MISMATCH,
                a.value.span,
                "`rounds:` is a count of at least 1",
            );
            return None;
        }
        None => {
            lw.error(
                crate::codes::MISSING_ARGUMENT,
                plan.name.span,
                "`imaging` needs `rounds:`",
            );
            return None;
        }
    };
    let channels: Vec<String> = match arg(&plan.args, "channels").map(|a| &a.value) {
        Some(v) => match &v.kind {
            ast::ValueKind::List(items) => {
                let names: Option<Vec<String>> = items
                    .iter()
                    .map(|i| match &expr_of(i)?.kind {
                        ast::ExprKind::Str(s) => Some(s.clone()),
                        _ => None,
                    })
                    .collect();
                match names {
                    Some(n) if !n.is_empty() => n,
                    _ => {
                        lw.error(crate::codes::TYPE_MISMATCH, v.span, "`channels:` is a list of channel names such as `[\"Cy5\", \"Alexa750\"]`");
                        return None;
                    }
                }
            }
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    v.span,
                    "`channels:` is a list of channel names such as `[\"Cy5\", \"Alexa750\"]`",
                );
                return None;
            }
        },
        None => {
            lw.error(
                crate::codes::MISSING_ARGUMENT,
                plan.name.span,
                "`imaging` needs `channels:`, the list of channel names",
            );
            return None;
        }
    };
    let max_spots = match arg(&plan.args, "max_spots") {
        None => None,
        Some(a) => match float_of(&a.value) {
            Some(x) if x > 0.0 => Some(x),
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    a.value.span,
                    "`max_spots:` is a number of spots per cell",
                );
                return None;
            }
        },
    };
    Some((rounds, channels, max_spots))
}

/// `image TABLE with PLAN`: the rows of an amplifier table to round and channel.
fn image_table(
    lw: &mut Lowering<'_>,
    table: &str,
    plan: &ast::Record,
    at: Span,
) -> Option<AmplifierImaging> {
    let (rounds, channels, max_spots) = plan_args(lw, plan)?;
    let t = lw.table(table, at, "`image`")?;
    let rows: Vec<String> = t.rows.iter().map(|r| r.name.text().to_string()).collect();
    let mut map: Vec<Option<(u32, u32)>> = vec![None; rows.len()];
    match arg(&plan.args, "map").map(|a| &a.value) {
        Some(v) => match &v.kind {
            ast::ValueKind::Map(entries) => {
                for e in entries {
                    let key = e.key.text();
                    let pair = match &e.value.kind {
                        ast::ValueKind::List(xs) if xs.len() == 2 => {
                            int_of(&xs[0]).zip(int_of(&xs[1]))
                        }
                        _ => None,
                    };
                    let Some((r, c)) = pair.filter(|(r, c)| *r >= 0 && *c >= 0) else {
                        lw.error(
                            crate::codes::TYPE_MISMATCH,
                            e.value.span,
                            "a map entry is `ROW: [round, channel]`",
                        );
                        return None;
                    };
                    match rows.iter().position(|x| x == key) {
                        Some(i) => map[i] = Some((r as u32, c as u32)),
                        None => {
                            lw.error(
                                crate::codes::UNKNOWN_NAME,
                                e.key.span(),
                                format!("table `{table}` has no row `{key}`"),
                            );
                            return None;
                        }
                    }
                }
            }
            _ => {
                lw.error(
                    crate::codes::TYPE_MISMATCH,
                    v.span,
                    "the `map:` of an amplifier table is `{ROW: [round, channel], ...}`",
                );
                return None;
            }
        },
        None => {
            lw.error(
                crate::codes::MISSING_ARGUMENT,
                plan.name.span,
                "imaging an amplifier table needs `map: {ROW: [round, channel], ...}`",
            );
            return None;
        }
    }
    let bound = lw.bound(table);
    let mut seen: Vec<((u32, u32), &str)> = Vec::new();
    let mut checked: HashSet<&str> = HashSet::new();
    for (target, row) in &bound {
        if !checked.insert(row.as_str()) {
            continue;
        }
        let i = rows.iter().position(|x| x == row).unwrap_or(0);
        match map.get(i).copied().flatten() {
            None => lw.error(
                codes::UNIMAGED,
                at,
                format!("`{row}` (bound by `{target}`) is not in the map of `{}`; add `{row}: [round, channel]`", plan.name.name),
            ),
            Some((r, c)) if r == 0 || r > rounds || c == 0 || c as usize > channels.len() => lw.error(
                codes::OUT_OF_PLAN,
                at,
                format!("`{row}` is mapped to round {r}, channel {c}, but `{}` has {rounds} rounds and {} channels", plan.name.name, channels.len()),
            ),
            Some(rc) => {
                if let Some((_, other)) = seen.iter().find(|(x, _)| *x == rc) {
                    lw.error(
                        codes::CHANNEL_CONFLICT,
                        at,
                        format!(
                            "amplifiers `{other}` and `{row}` are both imaged in round {}, channel `{}`: their spots cannot be told apart; map one of them to another round or channel",
                            rc.0,
                            channels[rc.1 as usize - 1]
                        ),
                    );
                } else {
                    seen.push((rc, row.as_str()));
                }
            }
        }
    }
    Some(AmplifierImaging {
        table: table.to_string(),
        plan: ImagingPlan {
            name: plan.name.name.clone(),
            channels: channels.clone(),
            map: Imaging {
                rounds,
                channels: channels.len() as u32,
                map,
            },
            max_spots,
            from: plan.from.iter().map(|f| f.source.value.clone()).collect(),
        },
        rows,
        bound,
    })
}

/// `CODE.readout(k)` -> `cycle(CODE.readouts, k)`; `E0858` for another namespace that is not
/// a plugin, or a codebook without readouts.
fn rewrite_readouts(lw: &mut Lowering<'_>, out: &mut ast::File, cb: Option<&Codebook>) {
    let plugins: HashSet<String> = lw
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Extern(e) => Some(e.name.name.clone()),
            _ => None,
        })
        .collect();
    let mut errors: Vec<(Span, String)> = Vec::new();
    for d in &mut out.decls {
        each_expr(&mut d.kind, &mut |e| {
            visit(e, &mut |e| {
                let ast::ExprKind::Call(c) = &e.kind else {
                    return;
                };
                let Some(ns) = &c.plugin else {
                    return;
                };
                if c.name.name != "readout" || plugins.contains(&ns.name) {
                    return;
                }
                match cb.filter(|cb| cb.name == ns.name) {
                    Some(cb) if !cb.readouts.is_empty() => {
                        let span = c.span;
                        let mut args = c.args.clone();
                        let base = ast::Expr {
                            span: ns.span,
                            kind: ast::ExprKind::Field {
                                base: Box::new(ast::Expr {
                                    span: ns.span,
                                    kind: ast::ExprKind::Name(ns.name.clone()),
                                }),
                                name: ast::Ident {
                                    span: c.name.span,
                                    name: "readouts".into(),
                                },
                            },
                        };
                        args.args.insert(
                            0,
                            ast::Arg {
                                span: ns.span,
                                trivia: Default::default(),
                                name: None,
                                value: ast::Value {
                                    span: ns.span,
                                    kind: ast::ValueKind::Expr(base),
                                },
                                from: Vec::new(),
                            },
                        );
                        e.kind = ast::ExprKind::Call(ast::Call {
                            span,
                            plugin: None,
                            name: ast::Ident {
                                span: c.name.span,
                                name: "cycle".into(),
                            },
                            args,
                        });
                    }
                    Some(cb) => errors.push((
                        c.span,
                        format!(
                            "`{}.readout(...)` reads the readouts of codebook `{}`, which has none: add `readouts: TABLE` to the codebook",
                            ns.name, cb.name
                        ),
                    )),
                    None => errors.push((
                        c.span,
                        format!(
                            "`{}.readout(...)` needs a codebook named `{}` (`codebook {}(...)`); the protocol declares {}",
                            ns.name,
                            ns.name,
                            ns.name,
                            cb.map_or("none".to_string(), |c| format!("`{}`", c.name))
                        ),
                    )),
                }
            })
        });
    }
    for (span, message) in errors {
        lw.error(codes::READOUTS, span, message);
    }
}

/// The codebook as a table bound by every encoded target.
fn synthesize_table(lw: &mut Lowering<'_>, out: &mut ast::File, cb: &Codebook) {
    let span = Span::new(cb.span.start, cb.span.start);
    let weight = cb.code.words.first().map_or(0, Vec::len);
    let ident = |name: &str| ast::Ident {
        span,
        name: name.to_string(),
    };
    let cell = |kind| ast::Cell { span, kind };
    let mut rows = Vec::new();
    for (t, at) in
        cb.targets.iter().zip(lw.targets.iter().filter(|t| {
            t.not_encoded.is_none() && cb.targets.iter().any(|x| x.name == target_text(t))
        }))
    {
        let list = cb
            .global_slots(t.channel, t.word)
            .iter()
            .map(|&s| cell(CellKind::Str(cb.readouts[s as usize].sequence.clone())))
            .collect();
        rows.push(ast::Row {
            span,
            trivia: Default::default(),
            name: target_row_name(at),
            cells: vec![cell(CellKind::List(list))],
            from: Vec::new(),
        });
    }
    let table = ast::Table {
        accept: None,
        orthogonal: None,
        orthogonal_seq: false,
        name: ident(&cb.name),
        columns: vec![ast::Column {
            span,
            name: ident("readouts"),
            ty: ast::ColumnType {
                span,
                base: BaseType::Seq,
                count: Some(ast::Number {
                    span,
                    text: weight.to_string(),
                    float: false,
                }),
                open: false,
            },
        }],
        shared: false,
        rows,
        dangling: Vec::new(),
        from: cb
            .from
            .iter()
            .map(|f| ast::From {
                span,
                source: ast::StrLit {
                    span,
                    value: f.clone(),
                },
            })
            .collect(),
    };
    let at = out
        .decls
        .iter()
        .position(|d| matches!(d.kind, DeclKind::Codebook(_)))
        .unwrap_or(out.decls.len());
    out.decls.insert(
        at,
        ast::Decl {
            span: cb.span,
            trivia: Default::default(),
            blank_before: false,
            kind: DeclKind::Table(table),
        },
    );
    let names: HashSet<String> = cb.targets.iter().map(|t| t.name.clone()).collect();
    for d in &mut out.decls {
        if let DeclKind::Targets(ts) = &mut d.kind {
            for t in &mut ts.targets {
                if t.not_encoded.is_none() && names.contains(&target_text(t)) {
                    t.bindings.push(ast::Binding {
                        span,
                        table: ident(&cb.name),
                        row: target_row_name(t),
                    });
                }
            }
        }
    }
}

/// `E0854`: the readouts of used slots sharing or pairing over `max_shared` nt.
fn orthogonality(lw: &mut Lowering<'_>, cb: &Codebook) {
    let used: Vec<u32> = {
        let mut s: Vec<u32> = cb
            .targets
            .iter()
            .flat_map(|t| cb.global_slots(t.channel, t.word))
            .collect();
        s.sort_unstable();
        s.dedup();
        s
    };
    let seqs: Vec<(&str, &[u8])> = used
        .iter()
        .filter_map(|&s| cb.readouts.get(s as usize))
        .filter(|r| r.sequence != "TODO" && !r.sequence.is_empty())
        .map(|r| (r.name.as_str(), r.sequence.as_bytes()))
        .collect();
    let bytes: Vec<&[u8]> = seqs.iter().map(|(_, b)| *b).collect();
    let mut n = 0;
    for o in upl_code::orthogonal::overlaps(&bytes, cb.max_shared) {
        n += 1;
        if n > 5 {
            break;
        }
        let (a, b) = (seqs[o.a].0, seqs[o.b].0);
        let how = if o.complementary {
            "can pair over"
        } else {
            "share a run of"
        };
        let what = if o.a == o.b {
            format!("readout `{a}` can fold on itself over {} nt", o.run)
        } else {
            format!("readouts `{a}` and `{b}` {how} {} nt", o.run)
        };
        lw.error(
            codes::NOT_ORTHOGONAL,
            cb.name_span,
            format!(
                "{what} (at most {} allowed, `max_shared:`): a readout probe could bind the wrong site; use another readout set or state a limit with its source",
                cb.max_shared - 1
            ),
        );
    }
}

// ---------------------------------------------------------------------------------------------
// The standard library as a UPL library file

/// Path of the standard encoding library in `import ... from "std:encoding"`.
pub const STD_PATH: &str = "std:encoding";

fn quote(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

/// The UPL text of `std:encoding`, generated from `stdlib/encoding/components.tsv`
/// (`spec/encoding.md` 3.2).
pub fn std_library() -> String {
    use upl_code::stdlib::{library, ComponentKind as K};
    let lib = library();
    let seq = |c: &upl_code::stdlib::Component| c.sequence.clone().unwrap_or_else(|| "TODO".into());
    let mut out = format!(
        "library std_encoding \"U-Probe encoding standard library, version {} (generated from stdlib/encoding/components.tsv)\"\n",
        upl_code::stdlib::VERSION
    );
    // Readout sets: one table per system.
    let readout_tables = [
        ("merfish_chen2015", "MERFISH_Chen2015_", "Chen 2015, Science, doi:10.1126/science.aaa6090 (MERFISH readouts, std:encoding)"),
        ("merfish_moffitt2016", "", "Moffitt 2016, PNAS, doi:10.1073/pnas.1612826113, SI Table S1 (std:encoding)"),
        ("seqfish_takei2025", "seqFISH_Takei2025_", "Takei 2025, Nature (seqFISH+ readouts, round-major: round 1 colours 1-16, ...; std:encoding)"),
        ("seqfish_eng2019", "seqFISH_", "Eng 2019, Nature, doi:10.1038/s41586-019-1049-y (placeholder in std:encoding)"),
    ];
    for (system, prefix, from) in readout_tables {
        let rows: Vec<_> = lib
            .iter()
            .filter(|c| c.system == system && c.kind == K::ReadoutProbe)
            .collect();
        if rows.is_empty() {
            continue;
        }
        out.push_str(&format!("\ntable {system}(probe: readout) {{\n"));
        for c in rows {
            let name = c.name.strip_prefix(prefix).unwrap_or(&c.name);
            out.push_str(&format!(
                "  {} = [{}] from {}\n",
                quote(name),
                quote(&seq(c)),
                quote(&c.source)
            ));
        }
        out.push_str(&format!("}} from {}\n", quote(from)));
    }
    // HCR amplifiers.
    out.push_str("\ntable hcr(odd: hcr_initiator, spacer_odd: seq, spacer_even: seq, even: hcr_initiator, h1: hcr_hairpin, h2: hcr_hairpin) shared {\n");
    for b in ["B1", "B2", "B3", "B4", "B5"] {
        let get = |part: &str| upl_code::stdlib::get(&format!("{b}.{part}"));
        let cells: Vec<String> = ["odd", "spacer_odd", "spacer_even", "even", "h1", "h2"]
            .iter()
            .map(|p| quote(&get(p).map_or("TODO".to_string(), seq)))
            .collect();
        let source = get("odd").map_or(String::new(), |c| c.source.clone());
        out.push_str(&format!(
            "  {b} = [{}] from {}\n",
            cells.join(", "),
            quote(&source)
        ));
    }
    out.push_str("} from \"Choi 2018, Development, doi:10.1242/dev.165753; Choi 2014, ACS Nano, doi:10.1021/nn405717p (std:encoding)\"\n");
    // SABER: placeholders.
    let saber: Vec<_> = lib.iter().filter(|c| c.system == "saber").collect();
    if !saber.is_empty() {
        out.push_str("\ntable saber(primer: saber_primer, imager: saber_imager, hairpin: saber_hairpin) shared {\n");
        out.push_str(&format!(
            "  TODO = [\"TODO\", \"TODO\", \"TODO\"] from {}\n",
            quote(&saber[0].source)
        ));
        out.push_str("} from \"Kishi 2019, Nat Methods, doi:10.1038/s41592-019-0404-0 (std:encoding; placeholders)\"\n");
    }
    out
}

/// SHA-256 recorded for `std:encoding`: that of the components file it is generated from.
pub fn std_sha256() -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(upl_code::stdlib::COMPONENTS_TSV.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}
