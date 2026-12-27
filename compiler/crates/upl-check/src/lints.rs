//! Checks on the resolved protocol that need the whole picture (`upl.md` 13, checks 48-50):
//! table rows that several targets bind (`W0013`) or that no target binds (`W0014`), and
//! requirements that the range of a measurement decides (`E0219`, `W0015`).

use crate::codes;
use crate::hir::{self, Cond, DeclRef, Expr, ExprKind, Protocol, ValueKind};
use std::collections::{BTreeMap, BTreeSet};
use upl_syntax::ast::{self, BaseType, CmpOp, DeclKind};
use upl_syntax::{Diagnostic, Span};

/// The diagnostics of this module for a protocol that checked without error. `earlier` are
/// the diagnostics reported so far (a table that nothing reads has `W0003` and no `W0014`).
pub(crate) fn lints(file: &ast::File, p: &Protocol, earlier: &[Diagnostic]) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    rows(file, p, earlier, &mut out);
    for r in &p.requires {
        cond(p, &r.cond, &mut out);
    }
    // A counted condition (`upl.md` section 22) is checked like a requirement: one that
    // no candidate meets, or every candidate, is most likely a percentage without `%`.
    for m in &p.measures {
        if let Some(a) = m.call.arith() {
            counted(p, a, &mut out);
        }
    }
    emitted(p, &mut out);
    out
}

// ---------------------------------------------------------------------------------------------
// Emitted oligos

/// The sequence literals of `e`, through the parts it reads: `(span, text)`.
fn literals(p: &Protocol, e: &Expr, seen: &mut BTreeSet<usize>, out: &mut Vec<(Span, String)>) {
    match &e.kind {
        ExprKind::Seq(s) => out.push((e.span, s.clone())),
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            ..
        } => {
            if seen.insert(*i) {
                literals(p, &p.sequences[*i].expr, seen, out);
            }
        }
        ExprKind::Call(c) => {
            for x in c.args.iter().filter_map(|a| a.value.expr()) {
                literals(p, x, seen, out);
            }
        }
        ExprKind::Element(a, _) | ExprKind::Slice(a, ..) => literals(p, a, seen, out),
        ExprKind::Add(a, b) | ExprKind::If(_, a, b) => {
            literals(p, a, seen, out);
            literals(p, b, seen, out);
        }
        _ => {}
    }
}

/// `W0022`: an ambiguity code that a synthesised oligo statically carries: an emitted oligo,
/// or a design-level one (`upl.md` 21), which is ordered from the second table.
fn emitted(p: &Protocol, out: &mut Vec<Diagnostic>) {
    // A literal with a letter outside `ACGT`. A literal of `N` only is the placeholder and
    // spacer convention (`"NNNN"`, `repeat("N", 5)`) and is not reported.
    let mut seen = BTreeSet::new();
    let design = (0..p.sequences.len()).filter(|&i| p.sequences[i].per.is_some());
    for (i, what) in
        (p.emit.iter().map(|&i| (i, "emitted"))).chain(design.map(|i| (i, "design-level")))
    {
        // A design-level oligo that an emitted oligo reads is reported there.
        if what == "design-level" && !seen.insert(i) {
            continue;
        }
        let mut found = Vec::new();
        literals(p, &p.sequences[i].expr, &mut seen, &mut found);
        for (span, text) in found {
            let other: BTreeSet<char> = text.chars().filter(|c| !"ACGT".contains(*c)).collect();
            if other.is_empty() || text.chars().all(|c| c == 'N') {
                continue;
            }
            let letters: Vec<String> = other.iter().map(|c| format!("`{c}`")).collect();
            out.push(Diagnostic::warning(
                codes::AMBIGUOUS_BASE,
                span,
                format!(
                    "the {what} oligo `{}` carries {} from this literal: an ambiguity code is \
                     synthesised as a mix of bases, and the thermodynamic measurements are \
                     undefined for a sequence with one; write the base, or a literal of `N` \
                     only for a placeholder that is replaced before ordering",
                    p.sequences[i].name,
                    letters.join(", ")
                ),
            ));
        }
    }
    unmodified_copies(p, out);
}

/// `W0033`: an emitted or design-level oligo without a `modify` that concatenates an oligo
/// with one. A `modify` belongs to the oligo it names (`upl.md` 7.1): the copy is written
/// to the table unmodified.
fn unmodified_copies(p: &Protocol, out: &mut Vec<Diagnostic>) {
    /// The oligos with a `modify` that `e` concatenates, directly or through parts: `(span
    /// of the name, index)`. Not through `rc`, a slice or a conditional: those are not the
    /// modified oligo.
    fn modified(p: &Protocol, e: &Expr, depth: usize, out: &mut Vec<(Span, usize)>) {
        match &e.kind {
            ExprKind::Add(a, b) => {
                modified(p, a, depth, out);
                modified(p, b, depth, out);
            }
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } => {
                let s = &p.sequences[*i];
                if s.oligo && p.modifications.iter().any(|m| m.name == s.name) {
                    out.push((e.span, *i));
                } else if depth < 64 {
                    let mut inner = Vec::new();
                    modified(p, &s.expr, depth + 1, &mut inner);
                    out.extend(inner.into_iter().map(|(_, i)| (e.span, i)));
                }
            }
            _ => {}
        }
    }
    for (i, s) in p.sequences.iter().enumerate() {
        let written = p.emit.contains(&i) || s.per.is_some();
        if !written || !s.oligo || p.modifications.iter().any(|m| m.name == s.name) {
            continue;
        }
        let mut found = Vec::new();
        modified(p, &s.expr, 0, &mut found);
        let mut reported = BTreeSet::new();
        for (span, of) in found {
            if !reported.insert(of) {
                continue;
            }
            let (name, of) = (&s.name, &p.sequences[of].name);
            out.push(Diagnostic::warning(
                codes::MODIFY_NOT_CARRIED,
                span,
                format!(
                    "`{name}` concatenates the oligo `{of}`, which has a `modify`, and has \
                     none itself: a `modify` belongs to the oligo it names, so `{name}` is \
                     written without the modifications of `{of}`; declare them in a `modify \
                     {name}(...)` if `{name}` carries them too"
                ),
            ));
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Table rows

/// The `seq` columns `(table, column)` that the emitted oligos read, directly or through
/// parts.
fn emitted_columns(p: &Protocol) -> BTreeSet<(usize, usize)> {
    let mut cells = BTreeSet::new();
    let mut seen = BTreeSet::new();
    for &i in &p.emit {
        walk(p, &p.sequences[i].expr, &mut cells, &mut seen);
    }
    cells
        .into_iter()
        .filter(|&(t, c)| p.tables[t].columns[c].base == BaseType::Seq)
        .collect()
}

fn walk(p: &Protocol, e: &Expr, cells: &mut BTreeSet<(usize, usize)>, seen: &mut BTreeSet<usize>) {
    match &e.kind {
        ExprKind::Cell { table, column, .. } => {
            cells.insert((*table, *column));
        }
        ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            ..
        } => {
            if seen.insert(*i) {
                walk(p, &p.sequences[*i].expr, cells, seen);
            }
        }
        ExprKind::Call(c) => {
            for a in &c.args {
                walk_value(p, &a.value, cells, seen);
            }
        }
        ExprKind::Neg(a) | ExprKind::Element(a, _) | ExprKind::Slice(a, ..) => {
            walk(p, a, cells, seen);
        }
        ExprKind::Add(a, b) => {
            walk(p, a, cells, seen);
            walk(p, b, cells, seen);
        }
        ExprKind::If(_, a, b) => {
            walk(p, a, cells, seen);
            walk(p, b, cells, seen);
        }
        _ => {}
    }
}

fn walk_value(
    p: &Protocol,
    v: &hir::Value,
    cells: &mut BTreeSet<(usize, usize)>,
    seen: &mut BTreeSet<usize>,
) {
    match &v.kind {
        ValueKind::Expr(e) => walk(p, e, cells, seen),
        ValueKind::Range(a, b) => {
            walk(p, a, cells, seen);
            walk(p, b, cells, seen);
        }
        ValueKind::List(items) => {
            for i in items {
                walk_value(p, i, cells, seen);
            }
        }
        ValueKind::Map(items) => {
            for (_, i) in items {
                walk_value(p, i, cells, seen);
            }
        }
        _ => {}
    }
}

fn list(names: &[&str]) -> String {
    let ticked: Vec<String> = names.iter().map(|n| format!("`{n}`")).collect();
    match ticked.as_slice() {
        [] => String::new(),
        [one] => one.clone(),
        [head @ .., last] => format!("{} and {last}", head.join(", ")),
    }
}

fn rows(file: &ast::File, p: &Protocol, earlier: &[Diagnostic], out: &mut Vec<Diagnostic>) {
    let a_tables: Vec<&ast::Table> = file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Table(t) => Some(t),
            _ => None,
        })
        .collect();
    let a_targets: Vec<&ast::Target> = file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Targets(t) => Some(t.targets.iter()),
            _ => None,
        })
        .flatten()
        .collect();
    // The checker keeps tables and targets in source order; anything else (a file assembled
    // from imports in another way) is left alone.
    if a_tables.len() != p.tables.len() || a_targets.len() != p.targets.len() {
        return;
    }
    let emitted = emitted_columns(p);
    // (table, row) -> the targets that bind it, in source order.
    let mut users: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (ti, t) in p.targets.iter().enumerate() {
        for &b in &t.bindings {
            users.entry(b).or_default().push(ti);
        }
    }
    let binding = |target: usize, table: usize| -> Option<Span> {
        let name = &p.tables[table].name;
        a_targets[target]
            .bindings
            .iter()
            .find(|b| &b.table.name == name)
            .map(|b| b.span)
    };
    for (&(table, row), targets) in &users {
        let (t, a) = (&p.tables[table], a_tables[table]);
        if targets.len() < 2 || a.shared {
            continue;
        }
        let columns: Vec<&str> = t
            .columns
            .iter()
            .enumerate()
            .filter(|(c, _)| emitted.contains(&(table, *c)))
            .map(|(_, c)| c.name.as_str())
            .collect();
        if columns.is_empty() {
            continue;
        }
        let names: Vec<&str> = targets
            .iter()
            .map(|&i| p.targets[i].name.as_str())
            .collect();
        let (Some(first), Some(second)) = (binding(targets[0], table), binding(targets[1], table))
        else {
            continue;
        };
        let plural = if columns.len() == 1 { "" } else { "s" };
        out.push(
            Diagnostic::warning(
                codes::SHARED_ROW,
                second,
                format!(
                    "targets {} bind the same row `{}` of table `{}`: their emitted oligos \
                     carry the same sequence from column{plural} {}; give each target its own \
                     row, or declare the table `shared` (`table {}(...) shared {{ ... }}`) if \
                     this is intended",
                    list(&names),
                    t.rows[row].name,
                    t.name,
                    list(&columns),
                    t.name,
                ),
            )
            .with_label(first, "first bound here"),
        );
    }
    for (table, (t, a)) in p.tables.iter().zip(&a_tables).enumerate() {
        let read = format!("`{}`", t.name);
        let bound = users.keys().any(|&(ti, _)| ti == table);
        let unread = earlier
            .iter()
            .any(|d| d.code == codes::UNUSED_TABLE && d.message.contains(&read));
        // The rows of an imported library are not this file's to remove: a library offers
        // more rows than one protocol binds. Imported declarations lie after the file.
        let imported = t.span.start > file.span.end;
        // An oligo built per row of the table, or per element of one of its columns, uses
        // every row (`upl.md` 21).
        let per_row = p.sequences.iter().any(|s| {
            matches!(s.per, Some(crate::hir::Per::Row(t) | crate::hir::Per::Element(t, _)) if t == table)
        });
        if !bound || unread || imported || per_row || a.rows.len() != t.rows.len() {
            continue;
        }
        for (row, (r, ar)) in t.rows.iter().zip(&a.rows).enumerate() {
            if users.contains_key(&(table, row)) {
                continue;
            }
            out.push(Diagnostic::warning(
                codes::UNUSED_ROW,
                ar.name.span(),
                format!(
                    "no target binds row `{}` of table `{}` (`with {} {}` on a target); \
                     remove the row or bind it",
                    r.name, t.name, t.name, r.name
                ),
            ));
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Ranges of measurements

/// The values a measurement can take, quantities in base units.
#[derive(Debug, Clone, Copy)]
struct Range {
    min: f64,
    max: f64,
    /// A fraction: bounds above 1 are most likely percentages written without `%`.
    fraction: bool,
    /// The bounds are those of the definition: a requirement that the whole range satisfies
    /// is reported (`W0015`). Otherwise they are generous limits of what is plausible, and
    /// only a requirement outside them is reported (`E0219`).
    exact: bool,
    what: &'static str,
}

fn range_of(p: &Protocol, call: &hir::Call, depth: usize) -> Option<Range> {
    let range = |min, max, exact, what| Range {
        min,
        max,
        fraction: false,
        exact,
        what,
    };
    Some(match call.name {
        "gc" | "base_fraction" => Range {
            fraction: true,
            ..range(0.0, 1.0, true, "a fraction between 0 and 1")
        },
        // Requirements on a length are decided from the static lengths by the plan
        // (`W0101`, `W0102`); only a bound below 1 nt is decided by the range alone.
        "length" => range(1.0, f64::INFINITY, false, "a length of at least 1 nt"),
        "mapped_genes" if counts_own_gene(p, call) => range(
            1.0,
            f64::INFINITY,
            true,
            "a count of 1 or more (the target's own gene is counted)",
        ),
        "max_homopolymer" | "max_tandem_repeat" | "max_window_count" | "mapped_genes"
        | "kmer_count" | "subject_mismatches" => {
            range(0.0, f64::INFINITY, true, "a count, 0 or more")
        }
        // A junction lies after a base of the target (`upl.md` 9.2).
        "nearest_junction" => range(
            1.0,
            f64::INFINITY,
            true,
            "the position of a junction, 1 nt or more",
        ),
        "mapped_sites" => range(0.0, 100.0, true, "a count between 0 and 100"),
        "junction_distance" | "junction_overhang" => {
            range(0.0, f64::INFINITY, true, "a distance of 0 nt or more")
        }
        "fold" => range(0.0, f64::INFINITY, true, "an energy of 0 kcal/mol or more"),
        "hairpin_dg" | "dimer_dg" | "cross_dg" | "offtarget_dg" | "subject_dg" => range(
            f64::NEG_INFINITY,
            0.0,
            true,
            "a free energy of 0 kcal/mol or less",
        ),
        "offtarget_load" => range(0.0, f64::INFINITY, true, "a load of 0 or more"),
        "bound_fraction" | "cross_bound" | "complex_fraction" | "complex_occupancy"
        | "specificity" | "subject_bound" => Range {
            fraction: true,
            ..range(0.0, 1.0, true, "a fraction between 0 and 1")
        },
        "tm" => range(
            -100.0,
            200.0,
            false,
            "a melting temperature (between -100 C and 200 C)",
        ),
        hir::ARITH => match call.arith()? {
            hir::Arith::Count(conds) => range(
                0.0,
                conds.len() as f64,
                true,
                "a count of the conditions that hold, at most as many as are listed",
            ),
            _ => return None,
        },
        "spread" if depth < 8 => {
            let first = call.args.iter().find_map(|a| match &a.value.kind {
                ValueKind::List(items) => items.first().and_then(hir::Value::expr),
                ValueKind::Expr(e) => Some(e),
                _ => None,
            });
            let of = first
                .and_then(|e| measure_call(p, e))
                .and_then(|c| range_of(p, c, depth + 1));
            match of {
                Some(r) if r.exact && r.max.is_finite() => Range {
                    max: r.max - r.min,
                    min: 0.0,
                    what: if r.fraction {
                        "a difference of fractions, between 0 and 1"
                    } else {
                        "a difference, 0 or more"
                    },
                    ..r
                },
                _ => range(0.0, f64::INFINITY, true, "a difference, 0 or more"),
            }
        }
        _ => return None,
    })
}

/// Whether a `mapped_genes` count is certain to include the target's own gene, so that it is
/// never 0: the searched sequence is the site or one of its parts, a stretch of one
/// transcript of the own gene (every target a `transcript`, or a `gene` tiled over one
/// transcript; not the merged exon model of `transcripts: all`, whose windows need not lie on
/// any one transcript, nor a `sequence` or `region` target), and the search finds every copy
/// of it on the sense strand (`end_to_end`, `strand: sense` or `both`, no `binding`).
fn counts_own_gene(p: &Protocol, call: &hir::Call) -> bool {
    let s = call.arg("s").and_then(|a| a.value.expr());
    let whole = s.is_some_and(|s| matches!(s.kind, ExprKind::Site | ExprKind::SitePart(..)));
    let source = p.site.call.args.first().and_then(|a| a.value.call());
    let one_transcript = source.and_then(|c| c.arg("transcripts")).is_some_and(|a| {
        matches!(a.value.word(), Some("canonical" | "mane"))
            || matches!(a.value.kind, ValueKind::List(_))
    });
    let targets = !p.targets.is_empty()
        && p.targets.iter().all(|t| match t.kind {
            hir::TargetKind::Transcript => true,
            hir::TargetKind::Gene => one_transcript,
            _ => false,
        });
    whole
        && targets
        && matches!(p.site.source, "mrna" | "cds" | "utr")
        && call.word("method") == Some("end_to_end")
        && matches!(call.word("strand"), Some("sense" | "both"))
        // With `binding`, `max_gap` may be smaller than the distance of the target's own parts.
        && call.arg("binding").is_none()
}

fn measure_call<'p>(p: &'p Protocol, e: &'p Expr) -> Option<&'p hir::Call> {
    match &e.kind {
        ExprKind::Ref {
            decl: DeclRef::Measure(i),
            ..
        } => Some(&p.measures[*i].call).filter(|c| !c.is_external()),
        ExprKind::Call(c) if !c.is_external() => Some(c),
        _ => None,
    }
}

enum Verdict {
    Never,
    Always,
}

fn compare(r: Range, op: CmpOp, c: f64) -> Option<Verdict> {
    let (never, always) = match op {
        CmpOp::Lt => (c <= r.min, c > r.max),
        CmpOp::Le => (c < r.min, c >= r.max),
        CmpOp::Gt => (c >= r.max, c < r.min),
        CmpOp::Ge => (c > r.max, c <= r.min),
        CmpOp::Eq => (c < r.min || c > r.max, false),
    };
    if never {
        Some(Verdict::Never)
    } else if always && r.exact {
        Some(Verdict::Always)
    } else {
        None
    }
}

fn flip(op: CmpOp) -> CmpOp {
    match op {
        CmpOp::Lt => CmpOp::Gt,
        CmpOp::Le => CmpOp::Ge,
        CmpOp::Gt => CmpOp::Lt,
        CmpOp::Ge => CmpOp::Le,
        CmpOp::Eq => CmpOp::Eq,
    }
}

/// `40` -> `40 %` and `0.4`, for a bare number that reads as a percentage.
fn percent_hint(r: Range, bounds: &[&Expr]) -> String {
    let slips: Vec<String> = bounds
        .iter()
        .filter(|b| !matches!(b.kind, ExprKind::Quantity { .. }))
        .filter_map(|b| Some((b.text(), b.constant()?)))
        .filter(|(_, v)| *v > 1.0 && *v <= 100.0)
        .map(|(text, v)| format!("`{text} %` or `{}`", v / 100.0))
        .collect();
    if !r.fraction || slips.is_empty() {
        return String::new();
    }
    format!(
        "; a percentage is written with its unit or as a fraction: {} instead of {}",
        slips.join(", "),
        bounds
            .iter()
            .filter(|b| b.constant().is_some_and(|v| v > 1.0 && v <= 100.0))
            .map(|b| format!("`{}`", b.text()))
            .collect::<Vec<_>>()
            .join(", ")
    )
}

/// The text of the measurement side of a comparison.
fn subject(a: &Expr, b: &Expr) -> String {
    if a.constant().is_some() {
        b.text()
    } else {
        a.text()
    }
}

fn counted(p: &Protocol, a: &hir::Arith, out: &mut Vec<Diagnostic>) {
    match a {
        hir::Arith::Operand(_) => {}
        hir::Arith::Neg(inner) => counted(p, inner, out),
        hir::Arith::Binary(_, l, r) => {
            counted(p, l, out);
            counted(p, r, out);
        }
        hir::Arith::Count(conds) => conds.iter().for_each(|c| cond(p, c, out)),
        hir::Arith::Abs(inner) => counted(p, inner, out),
        hir::Arith::Extreme(_, items) => items.iter().for_each(|i| counted(p, i, out)),
        hir::Arith::Reduce { body, .. } => counted(p, body, out),
    }
}

fn cond(p: &Protocol, c: &Cond, out: &mut Vec<Diagnostic>) {
    match c {
        Cond::And(a, b) => {
            cond(p, a, out);
            cond(p, b, out);
        }
        Cond::Compare(a, op, b) => {
            let (m, op, bound) = match (measure_call(p, a), measure_call(p, b)) {
                (Some(m), None) => (m, *op, b),
                (None, Some(m)) => (m, flip(*op), a),
                _ => return,
            };
            let (Some(r), Some(v)) = (range_of(p, m, 0), bound.constant()) else {
                return;
            };
            let at = a.span.to(b.span);
            match compare(r, op, v) {
                Some(Verdict::Never) => out.push(Diagnostic::error(
                    codes::IMPOSSIBLE_REQUIREMENT,
                    at,
                    format!(
                        "no candidate can pass `{}`: `{}` is {}{}",
                        c.text(),
                        subject(a, b),
                        r.what,
                        percent_hint(r, &[bound])
                    ),
                )),
                Some(Verdict::Always) => out.push(Diagnostic::warning(
                    codes::VACUOUS_REQUIREMENT,
                    at,
                    format!(
                        "`{}` holds for every candidate: `{}` is {}{}",
                        c.text(),
                        subject(a, b),
                        r.what,
                        percent_hint(r, &[bound])
                    ),
                )),
                None => {}
            }
        }
        Cond::In(v, lo, hi) => {
            let Some(m) = measure_call(p, v) else { return };
            let (Some(r), Some(low), Some(high)) =
                (range_of(p, m, 0), lo.constant(), hi.constant())
            else {
                return;
            };
            let at = v.span.to(hi.span);
            let hint = percent_hint(r, &[lo, hi]);
            if high < r.min || low > r.max {
                out.push(Diagnostic::error(
                    codes::IMPOSSIBLE_REQUIREMENT,
                    at,
                    format!(
                        "no candidate can pass `{}`: `{}` is {}{hint}",
                        c.text(),
                        v.text(),
                        r.what
                    ),
                ));
            } else if !r.exact {
            } else if low <= r.min && high >= r.max {
                out.push(Diagnostic::warning(
                    codes::VACUOUS_REQUIREMENT,
                    at,
                    format!(
                        "`{}` holds for every candidate: `{}` is {}{hint}",
                        c.text(),
                        v.text(),
                        r.what
                    ),
                ));
            } else if low < r.min || high > r.max {
                let (side, bound) = if high > r.max {
                    ("upper", hi)
                } else {
                    ("lower", lo)
                };
                out.push(Diagnostic::warning(
                    codes::VACUOUS_REQUIREMENT,
                    bound.span,
                    format!(
                        "the {side} bound of `{}` holds for every candidate: `{}` is {}{hint}",
                        c.text(),
                        v.text(),
                        r.what
                    ),
                ));
            }
        }
        // Under `or` and `not` a part that never holds is not an error by itself.
        Cond::Or(..) | Cond::Not(_) | Cond::Test(_) => {}
    }
}
