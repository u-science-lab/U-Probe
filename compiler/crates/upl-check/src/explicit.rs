//! `fmt --explicit`: writes the defaulted arguments into the syntax tree.

use crate::check::Checked;
use std::collections::HashMap;
use upl_syntax::ast::{self, DeclKind, ExprKind, ValueKind};
use upl_syntax::Span;

/// A defaulted argument: to be appended to the argument list at `args`.
pub(crate) struct Insert {
    pub args: Span,
    pub name: &'static str,
    pub text: String,
}

fn parse_summary(args: &str) -> Option<ast::Decl> {
    let parsed = upl_syntax::parse(&format!("protocol p summary({args})"));
    parsed
        .file
        .decls
        .into_iter()
        .find(|d| matches!(d.kind, DeclKind::Summary(_)))
}

/// The argument `name: text` as a syntax tree (spans refer to a scratch text).
pub(crate) fn parse_arg(name: &str, text: &str) -> ast::Arg {
    let arg = parse_summary(&format!("{name}: {text}")).and_then(|d| match d.kind {
        DeclKind::Summary(s) => s.args.args.into_iter().next(),
        _ => None,
    });
    // Defaults are constants of the signature table; a test checks that each one parses.
    arg.unwrap_or_else(|| ast::Arg {
        span: Span::default(),
        trivia: ast::Trivia::default(),
        name: None,
        value: ast::Value {
            span: Span::default(),
            kind: ValueKind::List(Vec::new()),
        },
        from: Vec::new(),
    })
}

fn walk_args(args: &mut ast::Args, f: &mut impl FnMut(&mut ast::Args)) {
    for a in &mut args.args {
        walk_value(&mut a.value, f);
    }
    f(args);
}

fn walk_value(v: &mut ast::Value, f: &mut impl FnMut(&mut ast::Args)) {
    match &mut v.kind {
        ValueKind::Expr(e) => walk_expr(e, f),
        ValueKind::Range { start, end } => {
            walk_expr(start, f);
            walk_expr(end, f);
        }
        ValueKind::List(items) => items.iter_mut().for_each(|i| walk_value(i, f)),
        ValueKind::Map(entries) => entries.iter_mut().for_each(|e| walk_value(&mut e.value, f)),
        ValueKind::PartSpec { .. } | ValueKind::SortKey { .. } => {}
    }
}

fn walk_expr(e: &mut ast::Expr, f: &mut impl FnMut(&mut ast::Args)) {
    match &mut e.kind {
        ExprKind::Call(c) => walk_args(&mut c.args, f),
        ExprKind::Paren(x) | ExprKind::Neg(x) => walk_expr(x, f),
        ExprKind::Add { lhs, rhs } | ExprKind::Binary { lhs, rhs, .. } => {
            walk_expr(lhs, f);
            walk_expr(rhs, f);
        }
        ExprKind::Count(conds) => conds.iter_mut().for_each(|c| walk_cond(c, f)),
        ExprKind::Field { base, .. } => walk_expr(base, f),
        ExprKind::Index { base, index } => {
            walk_expr(base, f);
            walk_expr(index, f);
        }
        ExprKind::Slice { base, start, end } => {
            walk_expr(base, f);
            walk_expr(start, f);
            walk_expr(end, f);
        }
        ExprKind::If {
            cond,
            then,
            otherwise,
        } => {
            walk_cond(cond, f);
            walk_expr(then, f);
            walk_expr(otherwise, f);
        }
        ExprKind::Join {
            low, high, body, ..
        } => {
            walk_expr(low, f);
            walk_expr(high, f);
            walk_expr(body, f);
        }
        _ => {}
    }
}

fn walk_cond(c: &mut ast::Cond, f: &mut impl FnMut(&mut ast::Args)) {
    match &mut c.kind {
        ast::CondKind::Or { lhs, rhs } | ast::CondKind::And { lhs, rhs } => {
            walk_cond(lhs, f);
            walk_cond(rhs, f);
        }
        ast::CondKind::Not(x) | ast::CondKind::Paren(x) => walk_cond(x, f),
        ast::CondKind::Expr(e) => walk_expr(e, f),
        ast::CondKind::Compare { lhs, rhs, .. } => {
            walk_expr(lhs, f);
            walk_expr(rhs, f);
        }
        ast::CondKind::In { value, low, high } => {
            walk_expr(value, f);
            walk_expr(low, f);
            walk_expr(high, f);
        }
    }
}

/// A copy of `file` in which every argument that `checked` filled in from the defaults table
/// is written out, and a `summary` declaration is added when there is none.
pub fn explicit(file: &ast::File, checked: &Checked) -> ast::File {
    let mut by_args: HashMap<(usize, usize), Vec<&Insert>> = HashMap::new();
    for insert in &checked.inserts {
        by_args
            .entry((insert.args.start, insert.args.end))
            .or_default()
            .push(insert);
    }
    let mut add = |args: &mut ast::Args| {
        for insert in by_args
            .remove(&(args.span.start, args.span.end))
            .unwrap_or_default()
        {
            args.args.push(parse_arg(insert.name, &insert.text));
        }
    };
    let mut out = file.clone();
    for decl in &mut out.decls {
        match &mut decl.kind {
            DeclKind::Conditions(r) | DeclKind::Sample(r) | DeclKind::Modify(r) => {
                walk_args(&mut r.args, &mut add)
            }
            DeclKind::Site(s) => walk_args(&mut s.call.args, &mut add),
            DeclKind::Part(d) | DeclKind::Oligo(d) => walk_expr(&mut d.expr, &mut add),
            DeclKind::Template(t) => walk_expr(&mut t.body, &mut add),
            DeclKind::Measure(m) => match &mut m.body.kind {
                ExprKind::Call(c) => walk_args(&mut c.args, &mut add),
                _ => walk_expr(&mut m.body, &mut add),
            },
            DeclKind::Select(s) => s
                .steps
                .iter_mut()
                .for_each(|s| walk_args(&mut s.call.args, &mut add)),
            DeclKind::Summary(s) => walk_args(&mut s.args, &mut add),
            _ => {}
        }
    }
    // The minimum intron length of the junction measurements (`upl.md` 9.2): a default of
    // the `reference` declaration, written out when a junction measurement reads it.
    let default_min_intron = checked.protocol.as_ref().is_some_and(|p| {
        p.reference.as_ref().is_some_and(|r| r.min_intron.is_none())
            && p.measures.iter().any(|m| {
                !m.call.is_external() && crate::builtins::JUNCTION_MEASURES.contains(&m.call.name)
            })
    });
    if default_min_intron {
        for decl in &mut out.decls {
            if let DeclKind::Reference(r) = &mut decl.kind {
                let arg = parse_arg(
                    "min_intron",
                    &format!("{} nt", crate::builtins::DEFAULT_MIN_INTRON),
                );
                r.args
                    .get_or_insert_with(|| ast::Args {
                        span: Span::default(),
                        args: Vec::new(),
                    })
                    .args
                    .push(arg);
            }
        }
    }
    if let Some(p) = checked.protocol.as_ref().filter(|p| !p.summary_written) {
        let args: Vec<String> = p
            .summary
            .args
            .iter()
            .map(|a| format!("{}: {}", a.name, a.value.text()))
            .collect();
        if let Some(mut decl) = parse_summary(&args.join(", ")) {
            decl.blank_before = true;
            out.decls.push(decl);
        }
    }
    out
}
