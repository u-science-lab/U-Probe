//! The optimisation passes. Each is a function `fn(Plan) -> Plan` that preserves the emitted
//! rows and their order (argued per pass below and tested by `tests/equivalence.rs`), and each
//! can be switched off on its own. [`optimise`] runs the enabled ones in the order of
//! [`PASSES`].

use crate::ir::*;
use std::collections::{HashMap, HashSet};
use upl_syntax::Diagnostic;

/// A requirement that holds for every candidate, known from static lengths.
pub const ALWAYS_TRUE: &str = "W0101";
/// A requirement that no candidate can pass, known from static lengths.
pub const ALWAYS_FALSE: &str = "W0102";
/// An index-dependent external measurement with `on_error: drop` leaves a gap in `index`.
pub const DROP_AFTER_INDEX: &str = "W0103";

/// Every code of this crate with its one-line title.
pub const CODES: &[(&str, &str)] = &[
    (ALWAYS_TRUE, "requirement that always holds"),
    (ALWAYS_FALSE, "requirement that no candidate can pass"),
    (
        DROP_AFTER_INDEX,
        "`on_error: drop` on an index-dependent measurement",
    ),
];

pub struct Pass {
    pub name: &'static str,
    pub title: &'static str,
    pub run: fn(Plan) -> Plan,
}

/// The passes in the order they run.
pub const PASSES: &[Pass] = &[
    Pass {
        name: "fold",
        title: "constant folding and static-length checks",
        run: fold,
    },
    Pass {
        name: "dead",
        title: "dead measurement elimination",
        run: dead,
    },
    Pass {
        name: "cse",
        title: "merging of identical builds and measurements",
        run: cse,
    },
    Pass {
        name: "finalize",
        title: "finalize minimisation",
        run: finalize,
    },
    Pass {
        name: "filters",
        title: "filter splitting and ordering",
        run: filters,
    },
    Pass {
        name: "batch",
        title: "batching annotation",
        run: batch,
    },
];

/// Runs the named passes (all of them for `None`) in the order of [`PASSES`], whatever the
/// order of `names`. In debug builds the plan is verified after every pass.
pub fn optimise(mut plan: Plan, names: Option<&[&str]>) -> Result<Plan, String> {
    if let Some(names) = names {
        if let Some(unknown) = names.iter().find(|n| !PASSES.iter().any(|p| p.name == **n)) {
            let known: Vec<&str> = PASSES.iter().map(|p| p.name).collect();
            return Err(format!(
                "unknown pass `{unknown}`; the passes are {}",
                known.join(", ")
            ));
        }
    }
    for pass in PASSES {
        if names.is_none_or(|n| n.contains(&pass.name)) {
            plan = (pass.run)(plan);
            if cfg!(debug_assertions) {
                plan.assert_valid(&format!("after pass `{}`", pass.name));
            }
        }
    }
    Ok(plan)
}

/// Marks a pass as applied. A pass that moves nodes invalidates the batches.
fn done(mut plan: Plan, name: &str, keeps_batches: bool) -> Plan {
    if !keeps_batches && !plan.batches.is_empty() {
        plan.batches.clear();
        for n in &mut plan.nodes {
            match &mut n.op {
                Op::Measure(m) => m.batch = None,
                Op::Finalize(f) => f.measures.iter_mut().for_each(|m| m.batch = None),
                _ => {}
            }
        }
    }
    plan.renumber();
    plan.passes.push(name.to_string());
    plan
}

// ---------------------------------------------------------------------------------------------
// (a) Constant folding and static-length checks

/// The reverse complement of a literal (IUPAC codes, case kept); `None` for another letter.
pub fn reverse_complement(s: &str) -> Option<String> {
    s.chars()
        .rev()
        .map(|c| {
            let up = match c.to_ascii_uppercase() {
                'A' => 'T',
                'T' | 'U' => 'A',
                'C' => 'G',
                'G' => 'C',
                'R' => 'Y',
                'Y' => 'R',
                'K' => 'M',
                'M' => 'K',
                'B' => 'V',
                'V' => 'B',
                'D' => 'H',
                'H' => 'D',
                x @ ('S' | 'W' | 'N') => x,
                _ => return None,
            };
            Some(if c.is_ascii_lowercase() {
                up.to_ascii_lowercase()
            } else {
                up
            })
        })
        .collect()
}

/// Builds before measurements, as far as the columns they read allow: every build whose
/// inputs exist, in order, then the next measurement whose inputs exist, and again. Where no
/// build reads a measurement (a conditional on one, `upl.md` section 19) this is all builds,
/// then all measurements.
pub(crate) fn in_dependency_order(builds: Vec<Build>, measures: Vec<Measure>) -> Vec<Op> {
    let mut pending: HashSet<ColumnId> = builds.iter().map(|b| b.out).collect();
    pending.extend(measures.iter().map(|m| m.out));
    let ready = |reads: &[ColumnId], pending: &HashSet<ColumnId>| {
        !reads.iter().any(|c| pending.contains(c))
    };
    let mut builds: Vec<Option<Build>> = builds.into_iter().map(Some).collect();
    let mut measures: Vec<Option<Measure>> = measures.into_iter().map(Some).collect();
    let mut out = Vec::new();
    loop {
        let mut progress = false;
        for slot in &mut builds {
            let is_ready = slot.as_ref().is_some_and(|b| {
                let mut reads = Vec::new();
                b.expr.columns(&mut reads);
                ready(&reads, &pending)
            });
            if is_ready {
                let b = slot.take().expect("a build");
                pending.remove(&b.out);
                out.push(Op::Build(b));
                progress = true;
            }
        }
        let next = measures
            .iter()
            .position(|m| m.as_ref().is_some_and(|m| ready(&m.reads(), &pending)));
        if let Some(i) = next {
            let m = measures[i].take().expect("a measurement");
            pending.remove(&m.out);
            out.push(Op::Measure(m));
            progress = true;
        }
        if !progress {
            break;
        }
    }
    // Nothing is left unless the inputs form a cycle, which the checker rejects; the verifier
    // reports what remains.
    out.extend(builds.into_iter().flatten().map(Op::Build));
    out.extend(measures.into_iter().flatten().map(Op::Measure));
    out
}

fn fold_bool(c: BoolExpr) -> BoolExpr {
    match c {
        BoolExpr::And(items) => {
            let mut out = Vec::new();
            for item in items {
                match fold_bool(item) {
                    BoolExpr::Const(true) => {}
                    BoolExpr::Const(false) => return BoolExpr::Const(false),
                    BoolExpr::And(inner) => out.extend(inner),
                    item => out.push(item),
                }
            }
            match out.len() {
                0 => BoolExpr::Const(true),
                1 => out.pop().expect("one item"),
                _ => BoolExpr::And(out),
            }
        }
        BoolExpr::Or(items) => {
            let mut out = Vec::new();
            for item in items {
                match fold_bool(item) {
                    BoolExpr::Const(false) => {}
                    BoolExpr::Const(true) => return BoolExpr::Const(true),
                    BoolExpr::Or(inner) => out.extend(inner),
                    item => out.push(item),
                }
            }
            match out.len() {
                0 => BoolExpr::Const(false),
                1 => out.pop().expect("one item"),
                _ => BoolExpr::Or(out),
            }
        }
        BoolExpr::Not(a) => match fold_bool(*a) {
            BoolExpr::Const(b) => BoolExpr::Const(!b),
            a => BoolExpr::Not(Box::new(a)),
        },
        BoolExpr::Int { lhs, op, rhs } => match (fold_int(lhs), fold_int(rhs)) {
            (IntExpr::Const(a), IntExpr::Const(b)) => BoolExpr::Const(match op {
                Cmp::Lt => a < b,
                Cmp::Le => a <= b,
                Cmp::Gt => a > b,
                Cmp::Ge => a >= b,
                Cmp::Eq => a == b,
            }),
            (lhs, rhs) => BoolExpr::Int { lhs, op, rhs },
        },
        c => c,
    }
}

fn fold_int(e: IntExpr) -> IntExpr {
    match e {
        IntExpr::Mod { value, modulus } => match fold_int(*value) {
            IntExpr::Const(v) if modulus >= 1 => IntExpr::Const(v.rem_euclid(modulus)),
            value => IntExpr::Mod {
                value: Box::new(value),
                modulus,
            },
        },
        // A conditional whose condition is a constant is the branch it takes.
        IntExpr::If {
            cond,
            then,
            otherwise,
        } => match fold_bool(*cond) {
            BoolExpr::Const(true) => fold_int(*then),
            BoolExpr::Const(false) => fold_int(*otherwise),
            cond => IntExpr::If {
                cond: Box::new(cond),
                then: Box::new(fold_int(*then)),
                otherwise: Box::new(fold_int(*otherwise)),
            },
        },
        IntExpr::Add(a, b) => match (fold_int(*a), fold_int(*b)) {
            (IntExpr::Const(x), IntExpr::Const(y)) if x.checked_add(y).is_some() => {
                IntExpr::Const(x + y)
            }
            (a, b) => IntExpr::Add(Box::new(a), Box::new(b)),
        },
        IntExpr::Neg(a) => match fold_int(*a) {
            IntExpr::Const(x) if x.checked_neg().is_some() => IntExpr::Const(-x),
            a => IntExpr::Neg(Box::new(a)),
        },
        IntExpr::Cycle { list, k } => IntExpr::Cycle {
            list,
            k: Box::new(fold_int(*k)),
        },
        e => e,
    }
}

fn fold_seq(e: SeqExpr) -> SeqExpr {
    match e {
        SeqExpr::Concat(items) => {
            let mut out: Vec<SeqExpr> = Vec::new();
            let push = |item: SeqExpr, out: &mut Vec<SeqExpr>| match (out.last_mut(), item) {
                (_, SeqExpr::Lit(s)) if s.is_empty() => {}
                (Some(SeqExpr::Lit(last)), SeqExpr::Lit(s)) => last.push_str(&s),
                (_, item) => out.push(item),
            };
            for item in items {
                match fold_seq(item) {
                    SeqExpr::Concat(inner) => inner.into_iter().for_each(|i| push(i, &mut out)),
                    item => push(item, &mut out),
                }
            }
            match out.len() {
                0 => SeqExpr::Lit(String::new()),
                1 => out.pop().expect("one item"),
                _ => SeqExpr::Concat(out),
            }
        }
        SeqExpr::Rc(a) => match fold_seq(*a) {
            SeqExpr::Rc(inner) => *inner,
            SeqExpr::Lit(s) => match reverse_complement(&s) {
                Some(rc) => SeqExpr::Lit(rc),
                None => SeqExpr::Rc(Box::new(SeqExpr::Lit(s))),
            },
            a => SeqExpr::Rc(Box::new(a)),
        },
        SeqExpr::Reverse(a) => match fold_seq(*a) {
            SeqExpr::Reverse(inner) => *inner,
            SeqExpr::Lit(s) => SeqExpr::Lit(s.chars().rev().collect()),
            a => SeqExpr::Reverse(Box::new(a)),
        },
        SeqExpr::Slice { base, from, to } => {
            let (base, from, to) = (fold_seq(*base), fold_int(from), fold_int(to));
            if let (SeqExpr::Lit(s), IntExpr::Const(a), IntExpr::Const(b)) = (&base, &from, &to) {
                let n = s.len() as i64;
                let pos = |p: i64| if p > 0 { p } else { n + 1 + p };
                let (a, b) = (pos(*a), pos(*b));
                if s.is_ascii() && 1 <= a && a <= b && b <= n {
                    return SeqExpr::Lit(s[(a - 1) as usize..b as usize].to_string());
                }
            }
            SeqExpr::Slice {
                base: Box::new(base),
                from,
                to,
            }
        }
        SeqExpr::Cycle { list, k } => SeqExpr::Cycle {
            list,
            k: fold_int(k),
        },
        // A conditional whose condition is a constant is the branch it takes.
        SeqExpr::If {
            cond,
            then,
            otherwise,
        } => match fold_bool(cond) {
            BoolExpr::Const(true) => fold_seq(*then),
            BoolExpr::Const(false) => fold_seq(*otherwise),
            cond => SeqExpr::If {
                cond,
                then: Box::new(fold_seq(*then)),
                otherwise: Box::new(fold_seq(*otherwise)),
            },
        },
        e => e,
    }
}

/// What is known statically about a condition for one target.
struct Facts<'a> {
    plan: &'a Plan,
    /// Per column and target: the interval of a value known from static lengths.
    known: &'a HashMap<ColumnId, Vec<(f64, f64)>>,
}

impl Facts<'_> {
    fn interval(&self, o: &Operand, t: usize) -> Option<(f64, f64)> {
        match o {
            Operand::Column(c) => self.known.get(c)?.get(t).copied(),
            Operand::Param(p) => {
                let v = self.plan.targets[t].values.get(*p)?.number()?;
                Some((v, v))
            }
            Operand::Number { value, .. } => Some((*value, *value)),
        }
    }

    fn compare(a: (f64, f64), op: Cmp, b: (f64, f64)) -> Option<bool> {
        let verdict = |yes: bool, no: bool| match (yes, no) {
            (true, _) => Some(true),
            (_, true) => Some(false),
            _ => None,
        };
        match op {
            Cmp::Le => verdict(a.1 <= b.0, a.0 > b.1),
            Cmp::Lt => verdict(a.1 < b.0, a.0 >= b.1),
            Cmp::Ge => verdict(a.0 >= b.1, a.1 < b.0),
            Cmp::Gt => verdict(a.0 > b.1, a.1 <= b.0),
            Cmp::Eq => verdict(
                a.0 == a.1 && b.0 == b.1 && a.0 == b.0,
                a.1 < b.0 || b.1 < a.0,
            ),
        }
    }

    fn holds(&self, c: &Cond, t: usize) -> Option<bool> {
        match c {
            Cond::Const(b) => Some(*b),
            Cond::And(items) => {
                let v: Vec<Option<bool>> = items.iter().map(|i| self.holds(i, t)).collect();
                if v.contains(&Some(false)) {
                    Some(false)
                } else if v.iter().all(|x| *x == Some(true)) {
                    Some(true)
                } else {
                    None
                }
            }
            Cond::Or(items) => {
                let v: Vec<Option<bool>> = items.iter().map(|i| self.holds(i, t)).collect();
                if v.contains(&Some(true)) {
                    Some(true)
                } else if v.iter().all(|x| *x == Some(false)) {
                    Some(false)
                } else {
                    None
                }
            }
            Cond::Not(c) => self.holds(c, t).map(|b| !b),
            Cond::Compare { lhs, op, rhs } => {
                Self::compare(self.interval(lhs, t)?, *op, self.interval(rhs, t)?)
            }
            Cond::In { value, low, high } => {
                let v = self.interval(value, t)?;
                let lo = Self::compare(self.interval(low, t)?, Cmp::Le, v);
                let hi = Self::compare(v, Cmp::Le, self.interval(high, t)?);
                match (lo, hi) {
                    (Some(false), _) | (_, Some(false)) => Some(false),
                    (Some(true), Some(true)) => Some(true),
                    _ => None,
                }
            }
            Cond::Test(_) => None,
        }
    }

    /// The same verdict for every target, or `None`.
    fn always(&self, c: &Cond) -> Option<bool> {
        let mut verdicts = (0..self.plan.targets.len()).map(|t| self.holds(c, t));
        let first = verdicts.next()??;
        verdicts.all(|v| v == Some(first)).then_some(first)
    }
}

/// **(a) Constant folding and static-length checks.** Folds constant integer arithmetic and
/// operations on literals in sequence expressions (`"AC" + "GT"`, `rc("ACG")`, a slice of a
/// literal). A `length(s)` measurement has, per target, the static length of `s` as its value;
/// a requirement that is true (or false) for every target on that ground is removed (or
/// replaced by the constant `false`) and reported as `W0101` (`W0102`).
///
/// Sound because folding replaces an expression by its value, and a removed requirement holds
/// for every candidate of every target: static lengths are exact bounds of the built sequences.
pub fn fold(mut plan: Plan) -> Plan {
    let fold_build = |b: &mut Build| {
        b.expr = fold_seq(std::mem::replace(&mut b.expr, SeqExpr::Lit(String::new())))
    };
    for n in &mut plan.nodes {
        match &mut n.op {
            Op::Build(b) => fold_build(b),
            Op::Finalize(f) => f.builds.iter_mut().for_each(fold_build),
            _ => {}
        }
    }
    // Values known from static lengths.
    let mut known: HashMap<ColumnId, Vec<(f64, f64)>> = HashMap::new();
    for m in plan.measures() {
        if m.function == "length" && m.external.is_none() && m.dedup_key.len() == 1 {
            let lens = &plan.columns[m.dedup_key[0]].len_by_target;
            known.insert(
                m.out,
                lens.iter().map(|l| (l.min as f64, l.max as f64)).collect(),
            );
        }
    }
    let mut notes = Vec::new();
    let mut nodes = std::mem::take(&mut plan.nodes);
    let facts = Facts {
        plan: &plan,
        known: &known,
    };
    nodes.retain_mut(|n| {
        let Op::Filter(f) = &mut n.op else {
            return true;
        };
        // One item per requirement while the filter is the unsplit conjunction.
        let aligned = matches!(&f.cond, Cond::And(items) if items.len() == f.requires.len());
        let items = match std::mem::replace(&mut f.cond, Cond::Const(true)) {
            Cond::And(items) if aligned => items,
            other => vec![other],
        };
        let mut kept = Vec::new();
        let mut requires = Vec::new();
        let mut impossible = false;
        for (i, item) in items.into_iter().enumerate() {
            let require = if aligned { f.requires.get(i) } else { f.requires.first() };
            let span = require.map(|r| r.span).unwrap_or_default();
            let text = plan_text(&facts, &item);
            match facts.always(&item) {
                Some(true) if item != Cond::Const(true) => notes.push(Diagnostic::warning(
                    ALWAYS_TRUE,
                    span,
                    format!("`{text}` holds for every candidate (static lengths); the requirement is not evaluated"),
                )),
                Some(false) if item != Cond::Const(false) => {
                    impossible = true;
                    notes.push(Diagnostic::warning(
                        ALWAYS_FALSE,
                        span,
                        format!("no candidate can pass `{text}` (static lengths); the design will be empty"),
                    ));
                }
                Some(true) => {}
                Some(false) => impossible = true,
                None => {
                    kept.push(item);
                    if aligned {
                        requires.extend(require.cloned());
                    }
                }
            }
        }
        if impossible {
            f.cond = Cond::Const(false);
        } else if kept.is_empty() {
            return false;
        } else {
            if aligned {
                f.requires = requires;
            }
            f.cond = if aligned {
                Cond::And(kept)
            } else {
                kept.pop().expect("one item")
            };
        }
        f.waits_for = f.cond.columns();
        true
    });
    plan.nodes = nodes;
    plan.notes.extend(notes);
    done(plan, "fold", true)
}

fn plan_text(facts: &Facts<'_>, c: &Cond) -> String {
    facts.plan.cond_text(c)
}

// ---------------------------------------------------------------------------------------------
// (b) Dead measurement elimination

/// **(b) Dead measurement elimination.** A measurement is live when a filter, a select step,
/// `summary(columns:)` or a live measurement reads it, or when it is external with
/// `on_error: drop` (it removes rows, so it is a filter in its own right). Every other
/// measurement is removed together with its output columns, and so are unnamed builds that
/// only dead measurements read.
///
/// Sound because measurements are pure: one that nothing reads cannot change which rows
/// survive, their order, or any remaining column.
pub fn dead(mut plan: Plan) -> Plan {
    let mut live: HashSet<ColumnId> = HashSet::new();
    for n in &plan.nodes {
        match &n.op {
            Op::Filter(f) => live.extend(f.cond.columns()),
            Op::Select(s) => live.extend(s.reads()),
            Op::Emit(e) => live.extend(e.summary.columns.iter().map(|c| c.column)),
            _ => {}
        }
    }
    // A named sequence is always built, an unnamed one when something live reads it: what the
    // condition of a conditional in it reads is live too.
    let builds: Vec<&Build> = plan
        .nodes
        .iter()
        .flat_map(|n| match &n.op {
            Op::Build(b) => vec![b],
            Op::Finalize(f) => f.builds.iter().collect(),
            _ => Vec::new(),
        })
        .collect();
    loop {
        let before = live.len();
        for m in plan.measures() {
            if m.drops() || live.contains(&m.out) {
                live.insert(m.out);
                live.extend(m.reads());
            }
        }
        for b in &builds {
            if plan.columns[b.out].origin != Origin::Temp || live.contains(&b.out) {
                let mut reads = Vec::new();
                b.expr.columns(&mut reads);
                live.extend(reads);
            }
        }
        if live.len() == before {
            break;
        }
    }
    let is_dead_output = |plan: &Plan, c: ColumnId| match plan.columns[c].origin {
        Origin::Measure => !live.contains(&c),
        Origin::Detail { of } => !live.contains(&of),
        _ => false,
    };
    let mut nodes = std::mem::take(&mut plan.nodes);
    nodes.retain_mut(|n| match &mut n.op {
        Op::Measure(m) => live.contains(&m.out),
        Op::Finalize(f) => {
            f.measures.retain(|m| live.contains(&m.out));
            true
        }
        Op::Emit(e) => {
            e.columns.retain(|c| !is_dead_output(&plan, c.column));
            true
        }
        _ => true,
    });
    // Unnamed builds nothing reads any more.
    loop {
        let mut read: HashSet<ColumnId> = HashSet::new();
        for n in &nodes {
            match &n.op {
                Op::Finalize(f) => {
                    let mut r = Vec::new();
                    f.builds.iter().for_each(|b| b.expr.columns(&mut r));
                    f.measures.iter().for_each(|m| r.extend(m.reads()));
                    read.extend(r);
                }
                op => read.extend(op.reads()),
            }
        }
        let unread = |c: ColumnId| plan.columns[c].origin == Origin::Temp && !read.contains(&c);
        let before: usize = nodes.iter().map(count_builds).sum();
        nodes.retain_mut(|n| match &mut n.op {
            Op::Build(b) => !unread(b.out),
            Op::Finalize(f) => {
                f.builds.retain(|b| !unread(b.out));
                true
            }
            _ => true,
        });
        if nodes.iter().map(count_builds).sum::<usize>() == before {
            break;
        }
    }
    plan.nodes = nodes;
    plan.batches.clear();
    plan.compact();
    done(plan, "dead", false)
}

fn count_builds(n: &Node) -> usize {
    match &n.op {
        Op::Build(_) => 1,
        Op::Finalize(f) => f.builds.len(),
        _ => 0,
    }
}

// ---------------------------------------------------------------------------------------------
// (d) Common-subexpression merging

fn build_key(b: &Build) -> String {
    serde_json::to_string(&b.expr).expect("an expression serialises")
}

fn measure_key(m: &Measure) -> String {
    // With the LNA of its sequences: the same columns measured with and without a mask are
    // two measurements (`upl.md` 7.2).
    serde_json::to_string(&(&m.function, &m.args, &m.external, &m.on_error, &m.lna))
        .expect("a measurement serialises")
}

/// **(d) Common-subexpression merging.** Two builds with the same expression, or two
/// measurements with the same function, arguments and plugin, are computed once; the later
/// column becomes another name of the earlier one (`Column::aliases`; the output table keeps
/// both names). An unnamed build that equals a named part takes its name.
///
/// Sound because builds and measurements are pure functions of their arguments (`upl.md`
/// 15.3 for plugins): equal arguments give equal columns, row by row.
pub fn cse(mut plan: Plan) -> Plan {
    let mut map: Vec<ColumnId> = (0..plan.columns.len()).collect();
    let mut merged: Vec<(ColumnId, ColumnId)> = Vec::new();
    let mut builds: HashMap<String, ColumnId> = HashMap::new();
    let mut measures: HashMap<String, (ColumnId, Vec<ColumnId>)> = HashMap::new();
    let mut nodes = Vec::new();
    for mut node in std::mem::take(&mut plan.nodes) {
        node.op.map_columns(&|c| map[c]);
        match &mut node.op {
            Op::Build(b) => {
                let key = build_key(b);
                if let Some(&rep) = builds.get(&key) {
                    map[b.out] = rep;
                    merged.push((b.out, rep));
                    continue;
                }
                builds.insert(key, b.out);
            }
            Op::Measure(m) => {
                let key = measure_key(m);
                if let Some((rep, details)) = measures.get(&key) {
                    map[m.out] = *rep;
                    for (d, r) in m.details.iter().zip(details) {
                        map[*d] = *r;
                    }
                    merged.push((m.out, *rep));
                    continue;
                }
                measures.insert(key, (m.out, m.details.clone()));
            }
            Op::Finalize(f) => {
                // Recomputations and index-dependent operations: merged among themselves.
                let mut fin_builds: HashMap<String, ColumnId> = HashMap::new();
                let mut fin_measures: HashMap<String, (ColumnId, Vec<ColumnId>)> = HashMap::new();
                f.builds.retain_mut(|b| {
                    b.out = map[b.out];
                    b.expr.map_columns(&|c| map[c]);
                    let key = build_key(b);
                    match fin_builds.get(&key) {
                        Some(&rep) => {
                            if rep != b.out {
                                map[b.out] = rep;
                                merged.push((b.out, rep));
                            }
                            false
                        }
                        None => {
                            fin_builds.insert(key, b.out);
                            true
                        }
                    }
                });
                f.measures.retain_mut(|m| {
                    let remap = |c: ColumnId| map[c];
                    m.out = remap(m.out);
                    m.args.iter_mut().for_each(|(_, v)| v.map_columns(&remap));
                    m.details.iter_mut().for_each(|c| *c = remap(*c));
                    m.dedup_key.iter_mut().for_each(|c| *c = remap(*c));
                    m.dedup_key.dedup();
                    let key = measure_key(m);
                    match fin_measures.get(&key) {
                        Some((rep, details)) => {
                            if *rep != m.out {
                                map[m.out] = *rep;
                                for (d, r) in m.details.iter().zip(details) {
                                    map[*d] = *r;
                                }
                                merged.push((m.out, *rep));
                            }
                            false
                        }
                        None => {
                            fin_measures.insert(key, (m.out, m.details.clone()));
                            true
                        }
                    }
                });
            }
            _ => {}
        }
        nodes.push(node);
    }
    for n in &mut nodes {
        n.op.map_columns(&|c| map[c]);
        if let Op::Measure(m) = &mut n.op {
            m.dedup_key.dedup();
        }
    }
    for (dup, rep) in merged {
        let (name, origin, aliases) = {
            let d = &plan.columns[dup];
            (d.name.clone(), d.origin.clone(), d.aliases.clone())
        };
        let r = &mut plan.columns[rep];
        if r.origin == Origin::Temp && origin != Origin::Temp {
            r.name = name;
            r.origin = origin;
        } else if origin != Origin::Temp {
            r.aliases.push(name);
        }
        r.aliases.extend(aliases);
    }
    plan.nodes = nodes;
    plan.batches.clear();
    plan.compact();
    done(plan, "cse", false)
}

// ---------------------------------------------------------------------------------------------
// (f) Finalize minimisation

/// **(f) Finalize minimisation.** After numbering, only the index-dependent builds and the
/// measurements that read them are evaluated; everything index-free keeps the value computed
/// before selection.
///
/// Sound because the removed operations are pure and read nothing `Finalize` changes: the
/// second evaluation would give the same values.
pub fn finalize(mut plan: Plan) -> Plan {
    let columns = &plan.columns;
    for n in &mut plan.nodes {
        if let Op::Finalize(f) = &mut n.op {
            f.builds.retain(|b| columns[b.out].index_dependent);
            f.measures.retain(|m| columns[m.out].index_dependent);
        }
    }
    done(plan, "finalize", false)
}

// ---------------------------------------------------------------------------------------------
// (c) Filter splitting and ordering

fn split(cond: Cond, requires: Vec<Require>, out: &mut Vec<Filter>) {
    match cond {
        Cond::And(items) => {
            let aligned = items.len() == requires.len();
            for (i, item) in items.into_iter().enumerate() {
                let r = if aligned {
                    vec![requires[i].clone()]
                } else {
                    requires.clone()
                };
                split(item, r, out);
            }
        }
        cond => out.push(Filter {
            waits_for: cond.columns(),
            cond,
            requires,
        }),
    }
}

/// **(c) Filter splitting and ordering.** The conjunction of all requirements is split into
/// its conjuncts. Measurements that some filter reads come first, ordered by cost class
/// (`cheap`, `fold`, `align`, `heavy-external`; a measurement derived from others has the
/// class of its most expensive input), then by declaration order; each filter stands
/// immediately after the last measurement it reads. Measurements no filter reads follow the
/// last filter, so they are computed for survivors only. A build stands in front of the first
/// group of measurements that needs it; builds only later stages read follow the last filter.
/// With `summary(embed_raw: true)` the conjunction is split but nothing is moved: the raw
/// candidate table needs every measurement of every candidate.
///
/// Sound because (1) a filter is a pure, row-wise predicate and the requirements are one
/// conjunction, so the surviving set is the set of rows satisfying every conjunct, whatever
/// the order of evaluation, and removing rows never reorders the rest; (2) builds and
/// measurements are pure and row-wise (`upl.md` 15.3 for plugins), so the value of a row does
/// not depend on which other rows are still present or on the order of evaluation; (3) a
/// measurement with `on_error: drop` is treated as a measurement and a filter in one node: it
/// stays one node, and filters move only around it. What can differ is only which candidates
/// an external function is *asked* about: with `on_error: fail` an optimised run may succeed
/// where a literal run would have stopped on a candidate that another filter removes.
pub fn filters(mut plan: Plan) -> Plan {
    let end = plan
        .nodes
        .iter()
        .position(|n| n.stage != Stage::Candidates)
        .unwrap_or(plan.nodes.len());
    let tail = plan.nodes.split_off(end);
    let region = plan.nodes.split_off(1.min(plan.nodes.len()));
    let embed_raw = tail
        .iter()
        .any(|n| matches!(&n.op, Op::Emit(e) if e.summary.embed_raw));

    let mut builds: Vec<Build> = Vec::new();
    let mut measures: Vec<Measure> = Vec::new();
    let mut filters: Vec<Filter> = Vec::new();
    for n in region {
        match n.op {
            Op::Build(b) => builds.push(b),
            Op::Measure(m) => measures.push(m),
            Op::Filter(f) => split(f.cond, f.requires, &mut filters),
            other => plan.push(other),
        }
    }
    if embed_raw {
        in_dependency_order(builds, measures)
            .into_iter()
            .for_each(|op| plan.push(op));
        filters.into_iter().for_each(|f| plan.push(Op::Filter(f)));
        plan.nodes.extend(tail);
        return done(plan, "filters", false);
    }

    // Effective cost class and whether a filter depends on the measurement.
    let index: HashMap<ColumnId, usize> = measures
        .iter()
        .enumerate()
        .map(|(i, m)| (m.out, i))
        .collect();
    // The measurements a measurement needs: those it reads, and those read by the conditions
    // of the builds it reads (a conditional on a measurement, `upl.md` section 19). The second
    // list holds the ones reached through a build.
    let build_reads: HashMap<ColumnId, Vec<ColumnId>> = builds
        .iter()
        .map(|b| {
            let mut reads = Vec::new();
            b.expr.columns(&mut reads);
            (b.out, reads)
        })
        .collect();
    let inputs_of = |m: &Measure| -> (Vec<usize>, Vec<usize>) {
        let (mut all, mut via_build) = (Vec::new(), Vec::new());
        let mut seen: HashSet<ColumnId> = HashSet::new();
        let mut stack: Vec<(ColumnId, bool)> = m.reads().into_iter().map(|c| (c, false)).collect();
        while let Some((c, built)) = stack.pop() {
            if let Some(i) = index.get(&c) {
                if !all.contains(i) {
                    all.push(*i);
                }
                if built && !via_build.contains(i) {
                    via_build.push(*i);
                }
            } else if let Some(reads) = build_reads.get(&c) {
                if seen.insert(c) {
                    stack.extend(reads.iter().map(|r| (*r, true)));
                }
            }
        }
        (all, via_build)
    };
    let (inputs, via_build): (Vec<Vec<usize>>, Vec<Vec<usize>>) =
        measures.iter().map(inputs_of).unzip();
    let mut class: Vec<CostClass> = Vec::new();
    for (i, m) in measures.iter().enumerate() {
        let of_inputs = inputs[i].iter().filter(|j| **j < i).map(|j| class[*j]);
        class.push(of_inputs.fold(m.cost, CostClass::max));
    }
    let mut feeds: Vec<bool> = measures.iter().map(Measure::drops).collect();
    for f in &filters {
        for c in &f.waits_for {
            if let Some(i) = index.get(c) {
                feeds[*i] = true;
            }
        }
    }
    for i in (0..measures.len()).rev() {
        if feeds[i] {
            for j in &inputs[i] {
                feeds[*j] = true;
            }
        }
    }
    let mut order: Vec<usize> = (0..measures.len()).collect();
    order.sort_by_key(|&i| (!feeds[i], class[i], i));
    let rank: HashMap<ColumnId, usize> = order
        .iter()
        .enumerate()
        .map(|(r, &i)| (measures[i].out, r))
        .collect();
    // The filters that become ready after the measurement of each rank (`0` = before all).
    let mut ready: Vec<Vec<Filter>> = (0..=measures.len()).map(|_| Vec::new()).collect();
    for f in filters {
        let at = f
            .waits_for
            .iter()
            .filter_map(|c| rank.get(c))
            .map(|r| r + 1)
            .max()
            .unwrap_or(0);
        ready[at].push(f);
    }

    let build_of: HashMap<ColumnId, usize> =
        builds.iter().enumerate().map(|(i, b)| (b.out, i)).collect();
    let mut placed = vec![false; builds.len()];
    let mut slots: Vec<Option<Build>> = builds.into_iter().map(Some).collect();
    let mut measures: Vec<Option<Measure>> = measures.into_iter().map(Some).collect();
    let mut ready = ready.into_iter();
    for f in ready.next().into_iter().flatten() {
        plan.push(Op::Filter(f));
    }
    let mut wave: Vec<Measure> = Vec::new();
    let mut flush = |plan: &mut Plan, wave: &mut Vec<Measure>, slots: &mut Vec<Option<Build>>| {
        // The builds the wave needs, transitively, in their original order.
        let mut need: Vec<usize> = Vec::new();
        let mut stack: Vec<ColumnId> = wave.iter().flat_map(Measure::reads).collect();
        while let Some(c) = stack.pop() {
            if let Some(&i) = build_of.get(&c) {
                if !placed[i] {
                    placed[i] = true;
                    need.push(i);
                    if let Some(b) = &slots[i] {
                        b.expr.columns(&mut stack);
                    }
                }
            }
        }
        need.sort_unstable();
        for i in need {
            if let Some(b) = slots[i].take() {
                plan.push(Op::Build(b));
            }
        }
        for m in wave.drain(..) {
            plan.push(Op::Measure(m));
        }
    };
    let mut in_wave: Vec<usize> = Vec::new();
    for (i, after) in order.into_iter().zip(ready) {
        let m = measures[i].take().expect("each measurement once");
        // A build that reads a measurement of this wave stands between the two.
        if via_build[i].iter().any(|j| in_wave.contains(j)) {
            flush(&mut plan, &mut wave, &mut slots);
            in_wave.clear();
        }
        in_wave.push(i);
        let closes = m.drops() || !after.is_empty();
        wave.push(m);
        if closes {
            in_wave.clear();
            flush(&mut plan, &mut wave, &mut slots);
            for f in after {
                plan.push(Op::Filter(f));
            }
        }
    }
    flush(&mut plan, &mut wave, &mut slots);
    for b in slots.into_iter().flatten() {
        plan.push(Op::Build(b));
    }
    plan.nodes.extend(tail);
    done(plan, "filters", false)
}

// ---------------------------------------------------------------------------------------------
// (e) Batching annotation

/// **(e) Batching annotation.** Measurements of one back end (the thermodynamics code, one
/// aligner index, one k-mer index, one plugin function with the same constant arguments) with
/// no row-removing node between them form a [`Batch`]: the executor may issue one call for all
/// of them, over the distinct values of `Batch::sequences`, where the first member stands. A
/// measurement joins a batch only when everything it reads exists at that point. Only
/// annotations change; no node moves.
pub fn batch(mut plan: Plan) -> Plan {
    plan = done(plan, "batch", false);
    plan.passes.pop();
    struct Open {
        id: BatchId,
        /// The columns defined when the batch was opened.
        available: HashSet<ColumnId>,
    }
    let mut batches: Vec<Batch> = Vec::new();
    let mut defined: HashSet<ColumnId> = HashSet::new();
    let mut open: HashMap<String, Open> = HashMap::new();
    let mut assign = |m: &mut Measure,
                      stage: Stage,
                      open: &mut HashMap<String, Open>,
                      defined: &HashSet<ColumnId>| {
        let constants: Vec<&(String, Value)> = m
            .args
            .iter()
            .filter(|(_, v)| {
                let mut c = Vec::new();
                v.columns(&mut c);
                c.is_empty()
            })
            .collect();
        let key = match &m.external {
            Some(_) => format!(
                "{} {}",
                m.backend,
                serde_json::to_string(&constants).unwrap_or_default()
            ),
            None => m.backend.clone(),
        };
        let reads = m.reads();
        let joins = m.backend != "derived"
            && open
                .get(&key)
                .is_some_and(|o| reads.iter().all(|c| o.available.contains(c)));
        if !joins {
            let id = batches.len();
            batches.push(Batch {
                id,
                backend: m.backend.clone(),
                stage,
                measures: Vec::new(),
                sequences: Vec::new(),
            });
            open.insert(
                key.clone(),
                Open {
                    id,
                    available: defined.clone(),
                },
            );
        }
        let b = &mut batches[open[&key].id];
        b.measures.push(m.out);
        for c in &m.dedup_key {
            if !b.sequences.contains(c) {
                b.sequences.push(*c);
            }
        }
        m.batch = Some(b.id);
        if m.drops() {
            open.clear();
        }
    };
    for n in &mut plan.nodes {
        let defines = n.op.defines();
        match &mut n.op {
            Op::Measure(m) => assign(m, Stage::Candidates, &mut open, &defined),
            Op::Finalize(f) => {
                open.clear();
                defined.insert(f.index);
                defined.extend(f.builds.iter().map(|b| b.out));
                for m in &mut f.measures {
                    assign(m, Stage::Finalize, &mut open, &defined);
                    defined.insert(m.out);
                }
            }
            op if op.removes_rows() => open.clear(),
            _ => {}
        }
        defined.extend(defines);
    }
    plan.batches = batches;
    plan.passes.push("batch".into());
    plan
}
