//! The `relax` declaration (`compiler/spec/upl.md` section 16).
//!
//! A level is checked by substitution: the requirement or step it restates replaces, in a
//! copy of the syntax tree, the declaration it relaxes, and the copy is checked like any
//! protocol. The result is one checked protocol per level, each cumulative over the ones
//! before it, plus the proof that every replacement only loosens.

use crate::check::check_dialect;
use crate::codes;
use crate::hir;
use upl_syntax::ast::{self, CmpOp, CondKind, DeclKind, ExprKind, LevelItemKind};
use upl_syntax::diagnostic::has_errors;
use upl_syntax::{Diagnostic, Span};

/// The largest number of levels of one `relax` block.
pub const MAX_LEVELS: usize = 8;

/// The select steps a protocol with `relax` may use: those that can keep the units of an
/// earlier level in place while filling a target.
pub const STEPS: [&str; 5] = [
    "spacing",
    "take_evenly",
    "take_best",
    "order",
    "isoform_coverage",
];

fn strip(c: &ast::Cond) -> &ast::Cond {
    match &c.kind {
        CondKind::Paren(inner) => strip(inner),
        _ => c,
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Bound {
    Lower,
    Upper,
    Interval,
}

impl Bound {
    fn words(self) -> &'static str {
        match self {
            Bound::Lower => "a lower bound (`>` or `>=`)",
            Bound::Upper => "an upper bound (`<` or `<=`)",
            Bound::Interval => "an interval (`in`)",
        }
    }
}

/// The measurement and the kind of bound of a simple requirement.
fn shape(c: &ast::Cond) -> Option<(&str, Bound)> {
    let (lhs, bound) = match &strip(c).kind {
        CondKind::Compare { lhs, op, .. } => (
            lhs,
            match op {
                CmpOp::Gt | CmpOp::Ge => Bound::Lower,
                CmpOp::Lt | CmpOp::Le => Bound::Upper,
                CmpOp::Eq => return None,
            },
        ),
        CondKind::In { value, .. } => (value, Bound::Interval),
        _ => return None,
    };
    match &lhs.kind {
        ExprKind::Name(n) => Some((n, bound)),
        _ => None,
    }
}

enum Verdict {
    Looser,
    Same,
    Tighter,
    Unproven,
}

fn bound_verdict(old: Option<f64>, new: Option<f64>, lower: bool, strict: (bool, bool)) -> Verdict {
    let (Some(old), Some(new)) = (old, new) else {
        return Verdict::Unproven;
    };
    let (old, new) = if lower { (-old, -new) } else { (old, new) };
    // Now a larger bound is looser; at equal bounds `<=` is looser than `<`.
    if new > old || (new == old && strict.0 && !strict.1) {
        Verdict::Looser
    } else if new == old && strict.0 == strict.1 {
        Verdict::Same
    } else {
        Verdict::Tighter
    }
}

fn cond_verdict(old: &hir::Cond, new: &hir::Cond) -> Verdict {
    if old.text() == new.text() {
        return Verdict::Same;
    }
    match (old, new) {
        (hir::Cond::Compare(_, o, a), hir::Cond::Compare(_, n, b)) => {
            let lower = matches!(o, CmpOp::Gt | CmpOp::Ge);
            let strict = |op: &CmpOp| matches!(op, CmpOp::Gt | CmpOp::Lt);
            bound_verdict(a.constant(), b.constant(), lower, (strict(o), strict(n)))
        }
        (hir::Cond::In(_, alo, ahi), hir::Cond::In(_, blo, bhi)) => {
            let lo = bound_verdict(alo.constant(), blo.constant(), true, (false, false));
            let hi = bound_verdict(ahi.constant(), bhi.constant(), false, (false, false));
            match (lo, hi) {
                (Verdict::Unproven, _) | (_, Verdict::Unproven) => Verdict::Unproven,
                (Verdict::Tighter, _) | (_, Verdict::Tighter) => Verdict::Tighter,
                (Verdict::Same, Verdict::Same) => Verdict::Same,
                _ => Verdict::Looser,
            }
        }
        _ => Verdict::Unproven,
    }
}

fn spacing(p: &hir::Protocol) -> Option<&hir::Call> {
    p.select
        .as_ref()?
        .iter()
        .map(|s| &s.call)
        .find(|c| c.name == "spacing")
}

/// The gap of a `spacing` call; an `overlap` of `o` nt is a gap of `-o` nt.
fn gap(c: &hir::Call) -> Option<f64> {
    if let Some(overlap) = c.arg("overlap") {
        return overlap
            .value
            .expr()
            .and_then(hir::Expr::constant)
            .map(|o| -o);
    }
    c.arg("gap")
        .or(c.args.first())
        .and_then(|a| a.value.expr())
        .and_then(hir::Expr::constant)
}

fn inside(d: &Diagnostic, span: Span) -> bool {
    d.span.start >= span.start && d.span.end <= span.end
}

/// The count below which a target is relaxed, per target.
fn threshold(e: &ast::Expr, p: &hir::Protocol, out: &mut Vec<Diagnostic>) -> Option<Vec<i64>> {
    let bad = |out: &mut Vec<Diagnostic>, why: String| {
        out.push(Diagnostic::error(codes::RELAX_THRESHOLD, e.span, why));
        None
    };
    match &e.kind {
        ExprKind::Number(n) if !n.float => match n.text.replace('_', "").parse::<i64>() {
            Ok(v) if v >= 1 => Some(vec![v; p.targets.len()]),
            _ => bad(
                out,
                "the count of `relax when count < N` must be at least 1".into(),
            ),
        },
        ExprKind::Field { base, name } => {
            let ExprKind::Name(table) = &base.kind else {
                return bad(
                    out,
                    "expected a whole number or an `int` table column".into(),
                );
            };
            let Some(t) = p.tables.iter().position(|t| &t.name == table) else {
                return bad(out, format!("`{table}` is not a table"));
            };
            let columns = &p.tables[t].columns;
            let Some(c) = columns.iter().position(|c| c.name == name.name) else {
                return bad(
                    out,
                    format!("table `{table}` has no column `{}`", name.name),
                );
            };
            if columns[c].base != ast::BaseType::Int || columns[c].count.is_some() {
                return bad(
                    out,
                    format!("column `{table}.{}` is not an `int`", name.name),
                );
            }
            let mut values = Vec::new();
            for target in &p.targets {
                let Some((_, row)) = target.bindings.iter().find(|(table, _)| *table == t) else {
                    out.push(
                        Diagnostic::error(
                            codes::RELAX_THRESHOLD,
                            e.span,
                            format!("target `{}` binds no row of `{table}`", target.name),
                        )
                        .with_label(target.span, format!("add `with {table} ROW`")),
                    );
                    return None;
                };
                match p.tables[t].rows[*row].cells[c] {
                    hir::Cell::Int(v) if v >= 1 => values.push(v),
                    _ => {
                        return bad(
                            out,
                            format!(
                                "`{table}.{}` is below 1 in row `{}`",
                                name.name, p.tables[t].rows[*row].name
                            ),
                        )
                    }
                }
            }
            Some(values)
        }
        _ => bad(
            out,
            "the count of `relax when count < N` is a whole number or an `int` table column".into(),
        ),
    }
}

/// Checks the `relax` declaration of `file`, whose protocol without it is `base`.
pub(crate) fn check(
    file: &ast::File,
    base: Option<&hir::Protocol>,
    python: bool,
    out: &mut Vec<Diagnostic>,
) -> Option<hir::Relax> {
    let (at, decl) = file
        .decls
        .iter()
        .enumerate()
        .find_map(|(i, d)| match &d.kind {
            DeclKind::Relax(r) => Some((i, (d, r))),
            _ => None,
        })?;
    let (decl, relax) = decl;
    let head = Span::new(decl.span.start, decl.span.start + "relax".len());
    let before = out.len();
    if relax.levels.is_empty() {
        out.push(Diagnostic::error(
            codes::RELAX_EMPTY,
            head,
            "`relax` has no `level { ... }`",
        ));
    }
    if relax.levels.len() > MAX_LEVELS {
        out.push(Diagnostic::error(
            codes::RELAX_EMPTY,
            relax.levels[MAX_LEVELS].span,
            format!("`relax` has more than {MAX_LEVELS} levels"),
        ));
    }
    let base = base?;
    let thresholds = threshold(&relax.threshold, base, out);
    for step in base.select.iter().flatten() {
        if !STEPS.contains(&step.call.name) {
            out.push(
                Diagnostic::error(
                    codes::RELAX_SELECT,
                    head,
                    format!(
                        "`relax` cannot be combined with the select step `{}` in this version \
                         (supported: {})",
                        step.call.name,
                        STEPS.map(|s| format!("`{s}`")).join(", ")
                    ),
                )
                .with_label(
                    step.call.span,
                    "this step cannot keep the units of an earlier level",
                ),
            );
        }
    }
    let mut current = file.clone();
    current.decls.remove(at);
    let mut previous = base.clone();
    let mut levels = Vec::new();
    for (number, level) in relax.levels.iter().enumerate() {
        if level.items.is_empty() {
            out.push(Diagnostic::error(
                codes::RELAX_EMPTY,
                level.span,
                "the level changes nothing: give a `require` or a select step to relax",
            ));
            continue;
        }
        // (index of the requirement, item) and the spacing item of this level.
        let mut replaced: Vec<(usize, &ast::LevelItem)> = Vec::new();
        let mut respaced: Option<&ast::LevelItem> = None;
        for item in &level.items {
            match &item.kind {
                LevelItemKind::Require(cond) => {
                    let Some((name, bound)) = shape(cond) else {
                        out.push(Diagnostic::error(
                            codes::RELAX_NOT_SIMPLE,
                            item.span,
                            "a requirement in a level is `MEASUREMENT <op> VALUE` with `<`, `<=`, \
                             `>` or `>=`, or `MEASUREMENT in LOW .. HIGH`",
                        ));
                        continue;
                    };
                    let mut ordinal = 0;
                    let mut found = Vec::new();
                    let mut others = Vec::new();
                    for d in &current.decls {
                        if let DeclKind::Require(r) = &d.kind {
                            match shape(&r.cond) {
                                Some((n, b)) if n == name && b == bound => {
                                    found.push((ordinal, d.span));
                                }
                                Some((n, _)) if n == name => others.push(d.span),
                                _ => {}
                            }
                            ordinal += 1;
                        }
                    }
                    if found.len() != 1 {
                        let mut d = Diagnostic::error(
                            codes::RELAX_NO_BASE,
                            item.span,
                            if found.is_empty() {
                                format!(
                                    "nothing to relax: the protocol has no `require` that is {} \
                                     on `{name}` alone",
                                    bound.words()
                                )
                            } else {
                                format!(
                                    "ambiguous: {} requirements are {} on `{name}`",
                                    found.len(),
                                    bound.words()
                                )
                            },
                        );
                        for (_, span) in &found {
                            d = d.with_label(*span, "a requirement it could replace");
                        }
                        for span in others {
                            d = d.with_label(span, "a requirement on it of another form");
                        }
                        out.push(d);
                        continue;
                    }
                    if replaced.iter().any(|(i, _)| *i == found[0].0) {
                        out.push(Diagnostic::error(
                            codes::RELAX_NO_BASE,
                            item.span,
                            format!("this level already relaxes the requirement on `{name}`"),
                        ));
                        continue;
                    }
                    replaced.push((found[0].0, item));
                }
                LevelItemKind::Step(call) => {
                    if call.plugin.is_some() || call.name.name != "spacing" {
                        out.push(Diagnostic::error(
                            codes::RELAX_STEP,
                            call.span,
                            "only the select step `spacing` can be relaxed",
                        ));
                    } else if spacing(&previous).is_none() || respaced.is_some() {
                        out.push(Diagnostic::error(
                            codes::RELAX_NO_BASE,
                            item.span,
                            if respaced.is_some() {
                                "this level already relaxes `spacing`"
                            } else {
                                "nothing to relax: `select` has no `spacing` step"
                            },
                        ));
                    } else if base
                        .select
                        .iter()
                        .flatten()
                        .filter(|s| s.call.name == "spacing")
                        .count()
                        > 1
                    {
                        out.push(Diagnostic::error(
                            codes::RELAX_NO_BASE,
                            item.span,
                            "ambiguous: `select` has more than one `spacing` step",
                        ));
                    } else {
                        respaced = Some(item);
                    }
                }
            }
        }
        if has_errors(&out[before..]) {
            continue;
        }
        // Substitute and check the protocol of this level.
        let mut ordinal = 0;
        for d in &mut current.decls {
            match &mut d.kind {
                DeclKind::Require(r) => {
                    if let Some((_, item)) = replaced.iter().find(|(i, _)| *i == ordinal) {
                        if let LevelItemKind::Require(cond) = &item.kind {
                            r.cond = cond.clone();
                            r.from = item.from.clone();
                            d.span = item.span;
                        }
                    }
                    ordinal += 1;
                }
                DeclKind::Select(s) => {
                    if let Some(item) = respaced {
                        for step in &mut s.steps {
                            if step.call.plugin.is_none() && step.call.name.name == "spacing" {
                                if let LevelItemKind::Step(call) = &item.kind {
                                    step.call = call.clone();
                                    step.from = item.from.clone();
                                    step.span = item.span;
                                }
                            }
                        }
                    }
                }
                _ => {}
            }
        }
        let checked = check_dialect(&current, python);
        out.extend(
            checked
                .diagnostics
                .into_iter()
                .filter(|d| inside(d, decl.span)),
        );
        let Some(next) = checked.protocol else {
            if !has_errors(&out[before..]) {
                out.push(Diagnostic::error(
                    codes::RELAX_NOT_SIMPLE,
                    level.span,
                    "the protocol with this level applied does not check",
                ));
            }
            continue;
        };
        let mut changes = Vec::new();
        let mut looser = false;
        let mut verdicts: Vec<(Verdict, &ast::LevelItem, String, String)> = Vec::new();
        for (i, item) in &replaced {
            if previous.requires[*i].design.is_some() {
                out.push(Diagnostic::error(
                    codes::DESIGN_IN_SELECTION,
                    level.span,
                    format!(
                        "`require {}` is a check of design-level oligos: `relax` re-designs \
                         the candidates of a target and cannot loosen it",
                        previous.requires[*i].cond.text()
                    ),
                ));
            }
            let (old, new) = (&previous.requires[*i].cond, &next.requires[*i].cond);
            verdicts.push((
                cond_verdict(old, new),
                item,
                format!("require {}", old.text()),
                format!("require {}", new.text()),
            ));
        }
        if let (Some(item), Some(old), Some(new)) = (respaced, spacing(&previous), spacing(&next)) {
            let prefer = |c: &hir::Call| c.arg("prefer").map(|a| a.value.text());
            let v = if prefer(old) != prefer(new) {
                out.push(Diagnostic::error(
                    codes::RELAX_STEP,
                    item.span,
                    "a relaxed `spacing` keeps `prefer` as in `select`; only the gap changes",
                ));
                Verdict::Same
            } else if old.text() == new.text() {
                Verdict::Same
            } else {
                bound_verdict(gap(new), gap(old), false, (false, false))
            };
            verdicts.push((v, item, old.text(), new.text()));
        }
        for (v, item, was, now) in verdicts {
            match v {
                Verdict::Looser => looser = true,
                Verdict::Same => {}
                Verdict::Tighter => out.push(Diagnostic::error(
                    codes::RELAX_TIGHTENS,
                    item.span,
                    format!("a level may only loosen: this is stricter than `{was}`"),
                )),
                Verdict::Unproven => out.push(Diagnostic::error(
                    codes::RELAX_UNPROVEN,
                    item.span,
                    format!(
                        "cannot prove that this is looser than `{was}`: both bounds must be \
                         literals"
                    ),
                )),
            }
            changes.push(hir::Change { now, was });
        }
        if !looser && !has_errors(&out[before..]) {
            out.push(Diagnostic::warning(
                codes::RELAX_NO_EFFECT,
                level.span,
                format!("level {} changes nothing", number + 1),
            ));
        }
        previous = next.clone();
        levels.push(hir::Level {
            span: level.span,
            changes,
            protocol: next,
        });
    }
    if has_errors(&out[before..]) {
        return None;
    }
    Some(hir::Relax {
        span: decl.span,
        threshold: thresholds?,
        threshold_text: expr_text(&relax.threshold),
        levels,
    })
}

fn expr_text(e: &ast::Expr) -> String {
    match &e.kind {
        ExprKind::Number(n) => n.text.clone(),
        ExprKind::Field { base, name } => format!("{}.{}", expr_text(base), name.name),
        ExprKind::Name(n) => n.clone(),
        _ => String::new(),
    }
}

/// The table whose column is the threshold of `relax`, if it is one: the table is read.
pub(crate) fn threshold_table(file: &ast::File) -> Option<&str> {
    file.decls.iter().find_map(|d| match &d.kind {
        DeclKind::Relax(r) => match &r.threshold.kind {
            ExprKind::Field { base, .. } => match &base.kind {
                ExprKind::Name(n) => Some(n.as_str()),
                _ => None,
            },
            _ => None,
        },
        _ => None,
    })
}
