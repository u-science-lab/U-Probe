//! Modifications (`upl.md` 7.1, check 16): where each kind may stand, the regions of an oligo
//! that `of:` and `boundary` name, the sites of every position rule against static lengths
//! and static sequences, and the warning for a thermodynamic measurement of a sequence that
//! carries a modified nucleotide or a spacer (`W0026`).
//!
//! The checks run on the resolved protocol: they need the expression of the oligo, the
//! parts it is concatenated from and the table rows the targets bind. [`layout`] gives the
//! planner the same regions the checks used.

use crate::builtins;
use crate::codes;
use crate::hir::{self, Call, DeclRef, Expr, ExprKind, Len, Pos, Protocol, Record, Value};
use crate::lna::{self, Decline, Lna, Scoring};
use std::collections::{BTreeMap, BTreeSet};
use upl_syntax::{Diagnostic, Span};

/// The most operands an oligo is taken apart into; beyond it the rest is one operand.
const MAX_LEAVES: usize = 65_536;

/// One operand of the concatenation an oligo is: an expression that is not itself a
/// concatenation, a repetition or the name of a part.
#[derive(Debug, Clone)]
pub struct Leaf<'p> {
    pub expr: &'p Expr,
    /// The named sequences the operand lies in, outermost first: `(index into
    /// Protocol::sequences, occurrence)`. Two operands with the same pair belong to the
    /// same occurrence of that part.
    pub within: Vec<(usize, usize)>,
}

/// The operands of oligo `oligo` (an index into `Protocol::sequences`), 5' to 3'.
pub fn leaves(p: &Protocol, oligo: usize) -> Vec<Leaf<'_>> {
    fn walk<'p>(
        p: &'p Protocol,
        e: &'p Expr,
        stack: &mut Vec<(usize, usize)>,
        next: &mut usize,
        out: &mut Vec<Leaf<'p>>,
    ) {
        if out.len() >= MAX_LEAVES || stack.len() > 64 {
            out.push(Leaf {
                expr: e,
                within: stack.clone(),
            });
            return;
        }
        match &e.kind {
            ExprKind::Add(a, b) if e.ty == hir::Type::Seq => {
                walk(p, a, stack, next, out);
                walk(p, b, stack, next, out);
            }
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } => {
                stack.push((*i, *next));
                *next += 1;
                walk(p, &p.sequences[*i].expr, stack, next, out);
                stack.pop();
            }
            ExprKind::Call(c) if c.name == "repeat" => {
                let s = c.arg("s").and_then(|a| a.value.expr());
                let n = c
                    .arg("n")
                    .and_then(|a| a.value.expr())
                    .and_then(Expr::constant)
                    .filter(|n| *n >= 1.0);
                match (s, n) {
                    (Some(s), Some(n)) => {
                        for _ in 0..n as usize {
                            walk(p, s, stack, next, out);
                        }
                    }
                    _ => out.push(Leaf {
                        expr: e,
                        within: stack.clone(),
                    }),
                }
            }
            _ => out.push(Leaf {
                expr: e,
                within: stack.clone(),
            }),
        }
    }
    let mut out = Vec::new();
    walk(
        p,
        &p.sequences[oligo].expr,
        &mut Vec::new(),
        &mut 0,
        &mut out,
    );
    out
}

/// The occurrences of sequence `decl` among the operands: inclusive ranges of leaf indexes.
pub fn regions(leaves: &[Leaf<'_>], decl: usize) -> Vec<(usize, usize)> {
    let mut by_occurrence: BTreeMap<usize, (usize, usize)> = BTreeMap::new();
    for (i, leaf) in leaves.iter().enumerate() {
        for (d, occurrence) in &leaf.within {
            if *d == decl {
                by_occurrence
                    .entry(*occurrence)
                    .and_modify(|r| r.1 = i)
                    .or_insert((i, i));
            }
        }
    }
    let mut out: Vec<(usize, usize)> = by_occurrence.into_values().collect();
    out.sort_unstable();
    out
}

/// The occurrences of `a` that an occurrence of `b` follows directly.
fn adjacent(leaves: &[Leaf<'_>], a: usize, b: usize) -> Vec<(usize, usize)> {
    let starts: BTreeSet<usize> = regions(leaves, b).into_iter().map(|r| r.0).collect();
    regions(leaves, a)
        .into_iter()
        .filter(|r| starts.contains(&(r.1 + 1)))
        .collect()
}

/// The sequence a `SeqName` argument names.
fn named(v: &Value) -> Option<(usize, &str)> {
    match &v.expr()?.kind {
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            name,
        } => Some((*i, name)),
        _ => None,
    }
}

/// What the planner needs to place the internal items of a `modify` on each row: the
/// operands of the oligo and, per item of `internal:` in the order written, the operand
/// ranges of its `of:` part, or of the left side of its `boundary`. `None` when no item
/// names a part: positions then count along the oligo and need nothing else.
pub struct Layout<'p> {
    pub leaves: Vec<&'p Expr>,
    pub regions: Vec<Vec<(usize, usize)>>,
}

pub fn layout<'p>(p: &'p Protocol, m: &Record) -> Option<Layout<'p>> {
    let oligo = p
        .sequences
        .iter()
        .position(|s| s.oligo && s.name == m.name)?;
    let internal = m.call.arg("internal")?;
    let mut found = None;
    let mut out = Vec::new();
    for item in internal.value.list() {
        let call = item.call();
        let of = call.and_then(|c| c.arg("of")).and_then(|a| named(&a.value));
        let boundary = call
            .and_then(|c| c.arg("after"))
            .and_then(|a| a.value.call())
            .filter(|c| c.name == "boundary")
            .and_then(|c| Some((named(&c.arg("a")?.value)?, named(&c.arg("b")?.value)?)));
        if of.is_none() && boundary.is_none() {
            out.push(Vec::new());
            continue;
        }
        let leaves = found.get_or_insert_with(|| leaves(p, oligo));
        out.push(match (of, boundary) {
            (_, Some(((a, _), (b, _)))) => adjacent(leaves, a, b),
            (Some((d, _)), None) => regions(leaves, d),
            (None, None) => Vec::new(),
        });
    }
    found.map(|leaves| Layout {
        leaves: leaves.into_iter().map(|l| l.expr).collect(),
        regions: out,
    })
}

// ---------------------------------------------------------------------------------------------
// Static sequences

fn complement(c: char) -> char {
    match c {
        'A' => 'T',
        'T' => 'A',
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
        other => other,
    }
}

fn cell_of(p: &Protocol, target: usize, table: usize, column: usize) -> Option<&hir::Cell> {
    let (_, row) = p.targets[target].bindings.iter().find(|b| b.0 == table)?;
    p.tables[table].rows[*row].cells.get(column)
}

fn pos_value(p: &Protocol, target: usize, pos: &Pos) -> Option<i64> {
    match pos {
        Pos::Lit(v) => Some(*v),
        Pos::Cell { table, column, .. } => match cell_of(p, target, *table, *column)? {
            hir::Cell::Int(v) => Some(*v),
            _ => None,
        },
    }
}

/// The sequence of `e` for `target` when it does not depend on the window or on `index`.
fn static_seq(p: &Protocol, e: &Expr, target: usize, depth: usize) -> Option<String> {
    if e.index_dependent || e.ty != hir::Type::Seq || depth > 64 {
        return None;
    }
    let again = |e: &Expr| static_seq(p, e, target, depth + 1);
    match &e.kind {
        ExprKind::Seq(s) => Some(s.clone()),
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            ..
        } => again(&p.sequences[*i].expr),
        ExprKind::Cell { table, column, .. } => match cell_of(p, target, *table, *column)? {
            hir::Cell::Seq(s) => Some(s.clone()),
            _ => None,
        },
        ExprKind::Element(base, i) => {
            let ExprKind::Cell { table, column, .. } = &base.kind else {
                return None;
            };
            match cell_of(p, target, *table, *column)? {
                hir::Cell::List(items) => match items.get(usize::try_from(*i - 1).ok()?)? {
                    hir::Cell::Seq(s) => Some(s.clone()),
                    _ => None,
                },
                _ => None,
            }
        }
        ExprKind::Add(a, b) => Some(again(a)? + &again(b)?),
        ExprKind::Call(c) if c.name == "rc" || c.name == "reverse" => {
            let s = again(c.args.first()?.value.expr()?)?;
            Some(if c.name == "rc" {
                s.chars().rev().map(complement).collect()
            } else {
                s.chars().rev().collect()
            })
        }
        ExprKind::Call(c) if c.name == "repeat" => {
            let s = again(c.arg("s")?.value.expr()?)?;
            let n = c.arg("n")?.value.expr()?.constant().filter(|n| *n >= 1.0)?;
            Some(s.repeat(n as usize))
        }
        ExprKind::Call(c) if c.name == "cycle" => {
            let list = c.arg("list")?.value.expr()?;
            let k = c.arg("k")?.value.expr()?.constant()? as i64;
            let ExprKind::Cell { table, column, .. } = &list.kind else {
                return None;
            };
            match cell_of(p, target, *table, *column)? {
                hir::Cell::List(items) if !items.is_empty() => {
                    match &items[(k - 1).rem_euclid(items.len() as i64) as usize] {
                        hir::Cell::Seq(s) => Some(s.clone()),
                        _ => None,
                    }
                }
                _ => None,
            }
        }
        ExprKind::Slice(base, a, b) => {
            let s = again(base)?;
            let n = s.len() as i64;
            let at = |pos: &Pos| {
                let v = pos_value(p, target, pos)?;
                let v = if v < 0 { n + v + 1 } else { v };
                (1..=n).contains(&v).then_some(v as usize)
            };
            let (a, b) = (at(a)?, at(b)?);
            (a <= b).then(|| s[a - 1..b].to_string())
        }
        ExprKind::If(c, a, b) => match c.constant()? {
            true => again(a),
            false => again(b),
        },
        _ => None,
    }
}

/// Whether the expression reads a table, directly or through a part: its static value then
/// differs between targets.
fn reads_table(p: &Protocol, e: &Expr, depth: usize) -> bool {
    if depth > 64 {
        return true;
    }
    let again = |e: &Expr| reads_table(p, e, depth + 1);
    match &e.kind {
        ExprKind::Cell { .. } => true,
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            ..
        } => again(&p.sequences[*i].expr),
        ExprKind::Add(a, b) => again(a) || again(b),
        ExprKind::Neg(a) | ExprKind::Element(a, _) => again(a),
        ExprKind::Slice(a, from, to) => {
            again(a) || matches!(from, Pos::Cell { .. }) || matches!(to, Pos::Cell { .. })
        }
        ExprKind::If(_, a, b) => again(a) || again(b),
        ExprKind::Call(c) => c.args.iter().any(|a| a.value.expr().is_some_and(&again)),
        _ => false,
    }
}

// ---------------------------------------------------------------------------------------------
// Check 16

/// An interval of positions or lengths, both ends included.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Range {
    min: u64,
    max: u64,
}

impl Range {
    fn exact(self) -> Option<u64> {
        (self.min == self.max).then_some(self.min)
    }
    fn plus(self, l: Len) -> Range {
        Range {
            min: self.min.saturating_add(l.min),
            max: self.max.saturating_add(l.max),
        }
    }
}

/// The rule of a position argument.
enum Rule<'p> {
    /// Literal positions with the span of each.
    Sites(Vec<(u64, Span)>),
    Every {
        n: u64,
        start: u64,
        start_span: Span,
    },
    Each(&'p str),
    /// Operand ranges of the left side wherever the right side follows it.
    Boundary(Vec<(usize, usize)>),
}

/// An item of `internal:` ready for the sites.
struct Item<'p> {
    value: &'p Value,
    call: &'p Call,
    on_base: bool,
    /// The span of the position argument.
    position: Span,
    rule: Rule<'p>,
    /// `of:`: the name and the operand ranges of the part.
    of: Option<(&'p str, Vec<(usize, usize)>)>,
}

/// One item in one region for one target.
struct Placement {
    item: usize,
    /// Operand range of the region; `None` for the whole oligo.
    region: Option<(usize, usize)>,
    /// Positions counted inside the region, when the rule gives them without the sequence.
    relative: Option<BTreeSet<u64>>,
    /// Positions along the oligo, when the place of the region is static too.
    absolute: Option<BTreeSet<u64>>,
    /// The positions along the oligo the sites can lie in.
    span: Range,
    /// The letters of an `each` rule.
    letters: Option<String>,
    /// The operands the sites lie in; for a `boundary` the two operands it lies between.
    operands: (usize, usize),
    /// A `boundary`: the operand it follows.
    boundary: Option<usize>,
}

struct Checker<'p> {
    p: &'p Protocol,
    out: Vec<Diagnostic>,
    seen: BTreeSet<(&'static str, usize, usize)>,
}

impl<'p> Checker<'p> {
    fn error(&mut self, code: &'static str, span: Span, message: String) -> bool {
        if !self.seen.insert((code, span.start, span.end)) {
            return false;
        }
        self.out.push(Diagnostic::error(code, span, message));
        true
    }

    fn label(&mut self, span: Span, message: &str) {
        if let Some(d) = self.out.last_mut() {
            d.labels.push(upl_syntax::Label {
                span,
                message: message.to_string(),
            });
        }
    }

    /// Which position argument each kind has in each place (`E0559`). Where a kind may stand
    /// is in the types of the three arguments (`E0310`).
    fn places(&mut self, m: &'p Record) -> bool {
        let before = self.out.len();
        for param in ["five_prime", "three_prime"] {
            let Some(c) = m.call.arg(param).and_then(|a| a.value.call()) else {
                continue;
            };
            // Which kind may stand at which end is in the types of the two arguments.
            if let Some(a) = ["at", "after", "of"].iter().find_map(|n| c.arg(n)) {
                self.error(
                    codes::MODIFICATION_PLACE,
                    a.value.span,
                    format!(
                        "`{}` at an end has no `{}:`; a position belongs to an item of `internal:`",
                        c.name, a.name
                    ),
                );
            }
        }
        for item in m
            .call
            .arg("internal")
            .map(|a| a.value.list())
            .unwrap_or_default()
        {
            let Some(c) = item.call() else { continue };
            let base = builtins::MOD_BASE_KINDS.contains(&c.name);
            let bond = builtins::MOD_BOND_KINDS.contains(&c.name);
            if !base && !bond {
                continue;
            }
            let Some(position) = c.arg(if base { "at" } else { "after" }) else {
                self.error(
                    codes::MODIFICATION_PLACE,
                    c.span,
                    format!(
                        "`{}` in `internal:` needs `at:`, the base it stands on; at an end it is written as `five_prime:` or `three_prime:`",
                        c.name
                    ),
                );
                continue;
            };
            match position.value.call().map(|r| r.name) {
                Some("boundary") if base => {
                    self.error(
                        codes::MODIFICATION_PLACE,
                        position.value.span,
                        format!(
                            "`boundary` names the bond between two parts, but `{}` stands on a base; `at:` takes a position, a list, `every(n)` or `each(\"T\")`",
                            c.name
                        ),
                    );
                }
                Some("each") if bond => {
                    self.error(
                        codes::MODIFICATION_PLACE,
                        position.value.span,
                        format!(
                            "`each` names bases, but `{}` lies between two bases; `after:` takes a position, a list, `every(n)` or `boundary(A, B)`",
                            c.name
                        ),
                    );
                }
                Some("boundary") => {
                    if let Some(of) = c.arg("of") {
                        self.error(
                            codes::MODIFICATION_PLACE,
                            of.value.span,
                            "`boundary(A, B)` names its two parts itself; it has no `of:`".into(),
                        );
                    }
                }
                _ => {}
            }
        }
        self.out.len() == before
    }

    /// The items of `internal:` with their rules and regions (`E0554`, `E0555`, `E0556`).
    fn items(&mut self, m: &'p Record, leaves: &[Leaf<'p>]) -> Option<Vec<Item<'p>>> {
        let before = self.out.len();
        let oligo = m.name.as_str();
        let mut items = Vec::new();
        for value in m
            .call
            .arg("internal")
            .map(|a| a.value.list())
            .unwrap_or_default()
        {
            let call = value.call()?;
            let on_base = builtins::MOD_BASE_KINDS.contains(&call.name);
            let position = call.arg(if on_base { "at" } else { "after" })?;
            let int = |v: &Value| {
                v.expr()
                    .and_then(Expr::constant)
                    .filter(|n| *n >= 1.0)
                    .map(|n| (n as u64, v.span))
            };
            let rule = match (&position.value.kind, position.value.call()) {
                (_, Some(r)) if r.name == "every" => {
                    let start = r.arg("start")?;
                    Rule::Every {
                        n: int(&r.arg("n")?.value)?.0,
                        start: int(&start.value)?.0,
                        start_span: if start.defaulted {
                            position.value.span
                        } else {
                            start.value.span
                        },
                    }
                }
                (_, Some(r)) if r.name == "each" => match &r.arg("bases")?.value.expr()?.kind {
                    ExprKind::Str(s) => Rule::Each(s),
                    _ => return None,
                },
                (_, Some(r)) if r.name == "boundary" => {
                    let (a, b) = (named(&r.arg("a")?.value)?, named(&r.arg("b")?.value)?);
                    for (d, name) in [a, b] {
                        if regions(leaves, d).is_empty() {
                            self.not_a_region(codes::MODIFICATION_BOUNDARY, r.span, name, oligo);
                        }
                    }
                    let found = adjacent(leaves, a.0, b.0);
                    if found.is_empty()
                        && !regions(leaves, a.0).is_empty()
                        && !regions(leaves, b.0).is_empty()
                    {
                        self.error(
                            codes::MODIFICATION_BOUNDARY,
                            r.span,
                            format!(
                                "`{}` does not follow `{}` directly in `{oligo}`: there is no bond between the two; `boundary(A, B)` takes two parts in the order the oligo concatenates them",
                                b.1, a.1
                            ),
                        );
                    }
                    Rule::Boundary(found)
                }
                (hir::ValueKind::List(list), _) => {
                    if list.is_empty() {
                        self.error(
                            codes::MODIFICATION_NO_SITE,
                            position.value.span,
                            format!("`{}: []` names no site", position.name),
                        );
                    }
                    Rule::Sites(list.iter().map(int).collect::<Option<Vec<_>>>()?)
                }
                _ => Rule::Sites(vec![int(&position.value)?]),
            };
            let of = match call.arg("of") {
                Some(a) => {
                    let (d, name) = named(&a.value)?;
                    let found = regions(leaves, d);
                    if found.is_empty() {
                        self.not_a_region(codes::MODIFICATION_REGION, a.value.span, name, oligo);
                    }
                    Some((name, found))
                }
                None => None,
            };
            items.push(Item {
                value,
                call,
                on_base,
                position: position.value.span,
                rule,
                of,
            });
        }
        (self.out.len() == before).then_some(items)
    }

    fn not_a_region(&mut self, code: &'static str, span: Span, name: &str, oligo: &str) {
        let declared = self
            .p
            .sequences
            .iter()
            .find(|s| s.name == name)
            .map(|s| s.span);
        if self.error(
            code,
            span,
            format!(
                "`{name}` is not a region of `{oligo}`: its place is known only for a part that `{oligo}` concatenates with `+`, directly or inside another such part (not inside `rc`, a slice or a branch of a conditional)"
            ),
        ) {
            if let Some(declared) = declared {
                self.label(declared, "declared here");
            }
        }
    }

    /// The sites of every item for one target: positions against lengths (`E0409`), rules
    /// without a site (`E0556`), two modifications on one site (`E0408`, `E0557`).
    fn sites(&mut self, m: &'p Record, leaves: &[Leaf<'p>], items: &[Item<'p>], target: usize) {
        let p = self.p;
        let oligo = m.name.as_str();
        let per_target = p.targets.len() > 1 && leaves.iter().any(|l| reads_table(p, l.expr, 0));
        let for_target = if per_target {
            format!(" for target `{}`", p.targets[target].name)
        } else {
            String::new()
        };
        let seqs: Vec<Option<String>> = leaves
            .iter()
            .map(|l| static_seq(p, l.expr, target, 0))
            .collect();
        let mut lens = Vec::new();
        for (leaf, seq) in leaves.iter().zip(&seqs) {
            match (seq, leaf.expr.len) {
                (Some(s), _) => lens.push(Len::exact(s.len() as u64)),
                (None, Some(len)) => lens.push(len),
                (None, None) => return,
            }
        }
        // The start of every operand, and the end of the last.
        let mut offsets = vec![Range { min: 0, max: 0 }];
        for len in &lens {
            let last = *offsets.last().expect("one offset");
            offsets.push(last.plus(*len));
        }
        let mut placed: Vec<Placement> = Vec::new();
        for (i, item) in items.iter().enumerate() {
            let whole = [(0, leaves.len().saturating_sub(1))];
            let (ranges, part): (&[(usize, usize)], Option<&str>) = match (&item.rule, &item.of) {
                (Rule::Boundary(found), _) => (found, None),
                (_, Some((name, found))) => (found, Some(name)),
                _ => (&whole, None),
            };
            for &(lo, hi) in ranges {
                let start = offsets[lo];
                let length = Range {
                    min: lens[lo..=hi].iter().map(|l| l.min).sum(),
                    max: lens[lo..=hi].iter().map(|l| l.max).sum(),
                };
                let what = match part {
                    Some(name) => format!("`{name}`"),
                    None => format!("`{oligo}`"),
                };
                // A base may be the last of the region, a bond lies before it.
                let limit = |n: u64| if item.on_base { n } else { n.saturating_sub(1) };
                let within = |n: u64| n <= limit(length.min);
                let outside = |n: u64, span: Span| -> (Span, String) {
                    let message = if item.on_base {
                        format!(
                            "`at: {n}` must be at most the minimum length of {what}, {} nt{for_target}",
                            length.min
                        )
                    } else {
                        format!(
                            "`after: {n}` must be below the minimum length of {what}, {} nt{for_target}",
                            length.min
                        )
                    };
                    (span, message)
                };
                let mut letters = None;
                let mut relative = None;
                let mut absolute = None;
                let mut span = Range {
                    min: start.min + 1,
                    max: start.max + limit(length.max),
                };
                match &item.rule {
                    Rule::Sites(list) => {
                        let mut seen: BTreeMap<u64, Span> = BTreeMap::new();
                        for &(n, at) in list {
                            if !within(n) {
                                let (span, message) = outside(n, at);
                                self.error(codes::MODIFICATION_POSITION, span, message);
                            }
                            if let Some(first) = seen.insert(n, at) {
                                if self.error(
                                    codes::MODIFICATION_SITE,
                                    at,
                                    format!("`{n}` is listed twice; one modification per site"),
                                ) {
                                    self.label(first, "the first one");
                                }
                            }
                        }
                        relative = Some(seen.into_keys().collect::<BTreeSet<u64>>());
                    }
                    Rule::Every {
                        n,
                        start,
                        start_span,
                    } => {
                        if !within(*start) {
                            let (span, message) = outside(*start, *start_span);
                            self.error(
                                codes::MODIFICATION_POSITION,
                                span,
                                format!("the first site of `every`: {message}"),
                            );
                        }
                        relative = Some(
                            (*start..=limit(length.max))
                                .step_by(*n as usize)
                                .collect::<BTreeSet<u64>>(),
                        );
                    }
                    Rule::Each(bases) => {
                        letters = Some(bases.to_string());
                        let known: Option<String> = seqs[lo..=hi]
                            .iter()
                            .cloned()
                            .collect::<Option<Vec<_>>>()
                            .map(|s| s.concat());
                        if let Some(s) = known {
                            let found: BTreeSet<u64> = s
                                .chars()
                                .enumerate()
                                .filter(|(_, c)| bases.contains(c.to_ascii_uppercase()))
                                .map(|(k, _)| k as u64 + 1)
                                .collect();
                            if found.is_empty() {
                                self.error(
                                    codes::MODIFICATION_NO_SITE,
                                    item.position,
                                    format!(
                                        "`each(\"{bases}\")` names no base: {what} is `{s}`{for_target}, which has none of them"
                                    ),
                                );
                            }
                            relative = Some(found);
                        }
                    }
                    Rule::Boundary(_) => {
                        // The bond after the last base of the left part.
                        let end = offsets[hi + 1];
                        let total = *offsets.last().expect("one offset");
                        if end.max == 0 || end.min >= total.max {
                            self.error(
                                codes::MODIFICATION_POSITION,
                                item.position,
                                format!(
                                    "there is no bond at this boundary{for_target}: a part next to it is empty and the boundary is an end of `{oligo}`"
                                ),
                            );
                        }
                        span = end;
                        if let Some(at) = end.exact() {
                            absolute = Some(BTreeSet::from([at]));
                        }
                    }
                }
                if let (Some(rel), Some(at), false) = (
                    &relative,
                    start.exact(),
                    matches!(item.rule, Rule::Boundary(_)),
                ) {
                    absolute = Some(rel.iter().map(|r| at + r).collect());
                }
                placed.push(Placement {
                    item: i,
                    region: (!matches!(item.rule, Rule::Boundary(_)) && item.of.is_some())
                        .then_some((lo, hi)),
                    relative,
                    absolute,
                    span,
                    letters,
                    operands: match item.rule {
                        Rule::Boundary(_) => (hi, hi + 1),
                        _ => (lo, hi),
                    },
                    boundary: matches!(item.rule, Rule::Boundary(_)).then_some(hi),
                });
            }
        }
        // One modification per site, among the items on bases and among those on bonds.
        for (k, y) in placed.iter().enumerate() {
            for x in &placed[..k] {
                let (a, b) = (&items[x.item], &items[y.item]);
                if x.item == y.item || a.on_base != b.on_base {
                    continue;
                }
                let common = match (&x.absolute, &y.absolute) {
                    (Some(s), Some(t)) => Some(s.intersection(t).next().copied()),
                    _ => None,
                };
                match common {
                    Some(Some(n)) => {
                        let message = if a.on_base {
                            format!(
                                "there is already a modification on base {n} of `{oligo}`{for_target}; one per site"
                            )
                        } else if for_target.is_empty() && a.of.is_none() && b.of.is_none() {
                            format!("there is already a modification after base {n}; one per site")
                        } else {
                            format!(
                                "there is already a modification after base {n} of `{oligo}`{for_target}; one per site"
                            )
                        };
                        if self.error(codes::MODIFICATION_SITE, b.value.span, message) {
                            self.label(a.value.span, "the first one");
                        }
                        continue;
                    }
                    Some(None) => continue,
                    None => {}
                }
                // Sites in operands that do not overlap are different sites.
                if x.operands.1 < y.operands.0 || y.operands.1 < x.operands.0 {
                    continue;
                }
                if x.boundary.is_some() && x.boundary == y.boundary {
                    if self.error(
                        codes::MODIFICATION_SITE,
                        b.value.span,
                        format!(
                            "there is already a modification at this boundary of `{oligo}`; one per site"
                        ),
                    ) {
                        self.label(a.value.span, "the first one");
                    }
                    continue;
                }
                if x.span.max < y.span.min || y.span.max < x.span.min {
                    continue;
                }
                if let (Some(s), Some(t)) = (&x.letters, &y.letters) {
                    if !s.chars().any(|c| t.contains(c)) {
                        continue;
                    }
                }
                if let (Some(_), true, Some(s), Some(t)) =
                    (x.region, x.region == y.region, &x.relative, &y.relative)
                {
                    let name = a.of.as_ref().map_or("", |o| o.0);
                    let place = if a.on_base { "on" } else { "after" };
                    if let Some(n) = s.intersection(t).next() {
                        if self.error(
                            codes::MODIFICATION_SITE,
                            b.value.span,
                            format!(
                                "there is already a modification {place} base {n} of `{name}`{for_target}; one per site"
                            ),
                        ) {
                            self.label(a.value.span, "the first one");
                        }
                    }
                    continue;
                }
                if self.error(
                    codes::MODIFICATION_UNDECIDED,
                    b.value.span,
                    format!(
                        "`{}` and `{}` can fall on the same {} of `{oligo}`{for_target}, and the checker cannot show that they do not: the sites of one of them depend on a sequence or a length known only per candidate. Give them different parts (`of:`), or `each` rules on different letters",
                        a.call.name,
                        b.call.name,
                        if a.on_base { "base" } else { "bond" }
                    ),
                ) {
                    self.label(a.value.span, "the other one");
                }
            }
        }
    }

    fn modification(&mut self, m: &'p Record) {
        let p = self.p;
        let Some(oligo) = p.sequences.iter().position(|s| s.oligo && s.name == m.name) else {
            return;
        };
        if !self.places(m) {
            return;
        }
        let leaves = leaves(p, oligo);
        let Some(items) = self.items(m, &leaves) else {
            return;
        };
        if items.is_empty() {
            return;
        }
        let per_target = leaves.iter().any(|l| reads_table(p, l.expr, 0));
        let targets = if per_target { p.targets.len() } else { 1 };
        for target in 0..targets.min(p.targets.len()) {
            self.sites(m, &leaves, &items, target);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// W0026

/// The sequences that carry a kind a thermodynamic measurement cannot treat as unmodified
/// DNA: `index into Protocol::sequences -> (oligo, kind as written)`.
fn carriers(p: &Protocol, keep: &dyn Fn(&Call) -> bool) -> BTreeMap<usize, (String, String)> {
    let mut out = BTreeMap::new();
    for m in &p.modifications {
        let Some(oligo) = p.sequences.iter().position(|s| s.oligo && s.name == m.name) else {
            continue;
        };
        let items = m
            .call
            .arg("internal")
            .map(|a| a.value.list())
            .unwrap_or_default();
        let mut found: Option<Vec<Leaf<'_>>> = None;
        for item in items {
            let Some(c) = item.call() else { continue };
            if !builtins::MOD_CHANGES_STABILITY.contains(&c.name) || !keep(c) {
                continue;
            }
            let written = match c.args.first() {
                Some(a) if a.positional => format!("{}({})", c.name, a.value.text()),
                _ => c.name.to_string(),
            };
            let mut carry = |i: usize| {
                out.entry(i).or_insert((m.name.clone(), written.clone()));
            };
            carry(oligo);
            if let Some((d, _)) = c.arg("of").and_then(|a| named(&a.value)) {
                carry(d);
                continue;
            }
            let Some(position) = c.arg("at").or(c.arg("after")) else {
                continue;
            };
            // Positions along the oligo: the parts a site can lie in.
            let bond = builtins::MOD_BOND_KINDS.contains(&c.name);
            let sites: Option<Vec<u64>> = match (&position.value.kind, position.value.call()) {
                (_, Some(r)) if r.name == "boundary" => continue,
                (_, Some(_)) => None,
                (hir::ValueKind::List(list), _) => Some(
                    list.iter()
                        .filter_map(|v| v.expr().and_then(Expr::constant))
                        .map(|n| n as u64)
                        .collect(),
                ),
                _ => position
                    .value
                    .expr()
                    .and_then(Expr::constant)
                    .map(|n| vec![n as u64]),
            };
            let leaves = found.get_or_insert_with(|| leaves(p, oligo));
            let mut start = Range { min: 0, max: 0 };
            for leaf in leaves.iter() {
                let Some(len) = leaf.expr.len else { break };
                let end = start.plus(len);
                let inside = |n: u64| n > start.min && n <= end.max;
                let touched = match &sites {
                    None => true,
                    Some(sites) if bond => sites.iter().any(|n| inside(*n) || inside(n + 1)),
                    Some(sites) => sites.iter().any(|n| inside(*n)),
                };
                if touched {
                    leaf.within.iter().for_each(|(d, _)| carry(*d));
                }
                start = end;
            }
        }
    }
    out
}

/// The first carrier an expression reads: through parts, not into another oligo.
fn reads_carrier<'p>(
    p: &'p Protocol,
    e: &'p Expr,
    carriers: &BTreeMap<usize, (String, String)>,
    depth: usize,
) -> Option<(&'p str, usize)> {
    if depth > 64 {
        return None;
    }
    let again = |e: &'p Expr| reads_carrier(p, e, carriers, depth + 1);
    match &e.kind {
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            name,
        } => {
            if carriers.contains_key(i) {
                Some((name, *i))
            } else if p.sequences[*i].oligo {
                None
            } else {
                again(&p.sequences[*i].expr)
            }
        }
        ExprKind::Add(a, b) => again(a).or_else(|| again(b)),
        ExprKind::Neg(a) | ExprKind::Element(a, _) | ExprKind::Slice(a, ..) => again(a),
        ExprKind::If(_, a, b) => again(a).or_else(|| again(b)),
        ExprKind::Call(c) => c.args.iter().find_map(|a| a.value.expr().and_then(&again)),
        _ => None,
    }
}

fn value_carrier<'p>(
    p: &'p Protocol,
    v: &'p Value,
    carriers: &BTreeMap<usize, (String, String)>,
) -> Option<(&'p str, usize, Span)> {
    match &v.kind {
        hir::ValueKind::Expr(e) if matches!(e.ty, hir::Type::Seq | hir::Type::SeqName) => {
            reads_carrier(p, e, carriers, 0).map(|(name, i)| (name, i, e.span))
        }
        hir::ValueKind::List(items) => items.iter().find_map(|i| value_carrier(p, i, carriers)),
        _ => None,
    }
}

/// What `W0026` says after the common part when the function does not score the LNA it
/// reads (`upl.md` 7.2).
fn not_scored(function: &str, how: Scoring) -> String {
    match how {
        Scoring::Rna => "no nearest-neighbour parameters exist for LNA opposite RNA, so the \
            value is that of the unmodified oligo and carries the flag `lna_hybrid_standin`; \
            against a `dna` or `cdna` target the LNA is scored"
            .into(),
        Scoring::Hairpin => "a hairpin or fold is scored as DNA, because the LNA parameters \
            cover a duplex of two DNA strands only: the value is not that of the modified oligo"
            .into(),
        Scoring::Formula => format!(
            "`{function}` has no term for LNA: the value is not that of the modified oligo \
             (`duplex_dg` and `bound_fraction` with `target: dna` or `cdna` score the LNA)"
        ),
        _ => "the search and its recall bound are scored as DNA, because that bound does not \
            hold for energies scored with LNA parameters (`thermo.md` 18.6): the value is not \
            that of the modified oligo"
            .into(),
    }
}

/// `W0040`: why the LNA of a measured sequence is not placed.
fn not_placed(function: &str, d: &Decline) -> String {
    let list = |names: &[String]| {
        names
            .iter()
            .map(|n| format!("`{n}`"))
            .collect::<Vec<_>>()
            .join(" and ")
    };
    match d {
        Decline::Ambiguous { part, oligos } if oligos.len() == 1 => format!(
            "`{function}` measures `{part}` as unmodified DNA: `{part}` occurs more than once \
             in {} and does not carry the same LNA at each place, so its LNA positions are not \
             determined; measure the oligo or a slice of it",
            list(oligos)
        ),
        Decline::Ambiguous { part, oligos } => format!(
            "`{function}` measures `{part}` as unmodified DNA: `{part}` is a piece of {} and \
             does not carry the same LNA in each, so its LNA positions are not determined; \
             measure the oligo that is meant, or a slice of it",
            list(oligos)
        ),
        Decline::Unplaced { part, oligo } => format!(
            "`{function}` measures `{part}` as unmodified DNA: the LNA positions of `{oligo}` \
             count from before `{part}`, over a part of variable length, so they cannot be \
             placed in `{part}` alone; state them with `of: {part}`, or measure `{oligo}`"
        ),
        Decline::Unsupported {
            function: inner,
            oligo,
        } => format!(
            "`{function}` measures its sequence as unmodified DNA: `{inner}(...)` of a \
             sequence with the LNA of `{oligo}` has no defined LNA positions"
        ),
    }
}

fn stability(p: &Protocol, out: &mut Vec<Diagnostic>) {
    let all = carriers(p, &|_| true);
    if all.is_empty() {
        return;
    }
    // A kind other than LNA is never scored; LNA is where the parameters apply and its
    // positions in the measured sequence are determined.
    let other = carriers(p, &|c| !lna::is_lna(c));
    let placed = Lna::new(p);
    let calls = p
        .measures
        .iter()
        .map(|m| (Some(m.name.as_str()), &m.call))
        .chain(p.select.iter().flatten().map(|s| (None, &s.call)));
    for (measure, call) in calls {
        if call.is_external() || !builtins::is_thermodynamic(call.name) {
            continue;
        }
        if hir::COMPLEX_MEASURES.contains(&call.name) {
            complex_stability(p, measure, call, &all, out);
            continue;
        }
        let read = |set: &BTreeMap<usize, (String, String)>| {
            call.args
                .iter()
                .find_map(|a| value_carrier(p, &a.value, set))
        };
        let how = lna::scoring(call);
        let masks = placed.as_ref().map(|l| l.masks(call));
        let warn = |out: &mut Vec<Diagnostic>,
                    (name, i, span): (&str, usize, Span),
                    set: &BTreeMap<usize, (String, String)>,
                    tail: &str| {
            let (oligo, kind) = &set[&i];
            let whose = if name == oligo {
                format!("`{name}` carries `{kind}`")
            } else {
                format!("`{oligo}` carries `{kind}` in `{name}`")
            };
            out.push(Diagnostic::warning(
                codes::MODIFIED_AS_DNA,
                span,
                format!(
                    "`{}` measures `{name}` as unmodified DNA, but {whose}, which changes the stability of a duplex: {tail}",
                    call.name
                ),
            ));
        };
        if let Some(found) = read(&other) {
            let scored = how == Scoring::Lna
                && (call.name == "dimer_limit" || matches!(&masks, Some(Ok(m)) if !m.is_empty()));
            let tail = if scored {
                "the value is not that of the modified oligo, and no correction is applied for it (the LNA of the sequence is scored)"
            } else {
                "the value is not that of the modified oligo, and no correction is applied"
            };
            warn(out, found, &other, tail);
            continue;
        }
        let Some(found) = read(&all) else { continue };
        match (how, masks) {
            // Scored with the LNA parameters.
            (Scoring::Lna, Some(Ok(_)) | None) => {}
            (Scoring::Lna, Some(Err(d))) => out.push(Diagnostic::warning(
                codes::LNA_NOT_PLACED,
                found.2,
                not_placed(call.name, &d),
            )),
            // Read where it carries no LNA.
            (_, Some(Ok(m))) if m.is_empty() => {}
            (how, _) => warn(out, found, &all, &not_scored(call.name, how)),
        }
    }
}

/// `W0026` of a complex measurement: one warning at the measurement, which it names, with
/// every strand of the complex that carries a modification (a complex is declared once and
/// read by several measurements, so a warning at the declaration reads as a duplicate).
fn complex_stability(
    p: &Protocol,
    measure: Option<&str>,
    call: &hir::Call,
    carriers: &BTreeMap<usize, (String, String)>,
    out: &mut Vec<Diagnostic>,
) {
    let word = |arg: &str| call.arg(arg).map(|a| a.value.text());
    let without = word("without");
    let mut whose: Vec<String> = Vec::new();
    let strands = call.arg(hir::COMPLEX_STRANDS).map(|a| a.value.list());
    for strand in strands.unwrap_or_default() {
        let Some((name, i, _)) = value_carrier(p, strand, carriers) else {
            continue;
        };
        if without.as_deref() == Some(name) {
            continue;
        }
        let (oligo, kind) = &carriers[&i];
        let text = if name == oligo {
            format!("`{name}` carries `{kind}`")
        } else {
            format!("`{oligo}` carries `{kind}` in `{name}`")
        };
        if !whose.contains(&text) {
            whose.push(text);
        }
    }
    if whose.is_empty() {
        return;
    }
    let of = word("complex").map_or(String::new(), |c| format!(" of `{c}`"));
    let named = measure.map_or(String::new(), |m| format!(" (measure `{m}`)"));
    out.push(Diagnostic::warning(
        codes::MODIFIED_AS_DNA,
        call.span,
        format!(
            "`{}`{of}{named} scores every strand as unmodified DNA, but {}, which changes the stability of a duplex: the value is not that of the modified complex, and no correction is applied",
            call.name,
            whose.join(" and ")
        ),
    ));
}

/// The diagnostics of check 16 and `W0026` for a protocol that checked without error.
pub(crate) fn check(p: &Protocol) -> Vec<Diagnostic> {
    let mut c = Checker {
        p,
        out: Vec::new(),
        seen: BTreeSet::new(),
    };
    for m in &p.modifications {
        c.modification(m);
    }
    let mut out = c.out;
    if !upl_syntax::diagnostic::has_errors(&out) {
        stability(p, &mut out);
    }
    out
}
