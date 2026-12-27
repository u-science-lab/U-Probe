//! Measure expressions (`upl.md` section 22): `measure score = weight / (1 + flags)`.
//!
//! A derived measurement is arithmetic over the names of numeric measurements and over
//! number and quantity literals, with `count(...)` for the number of conditions that hold.
//! The checked form is a call of [`hir::ARITH`] with one argument, so that everything that
//! walks the calls of measurements (dependencies, `explain`, lowering) sees it as one more
//! measurement that reads other measurements, as `spread` is.

use crate::builtins::{Dim, Kind, MeasureOf};
use crate::check::Slot;
use crate::check::{article, Checker};
use crate::codes;
use crate::hir::{self, Arith, ArithOp, DeclRef, Expr, ExprKind, Extreme, Type, Value, ValueKind};
use upl_syntax::ast;
use upl_syntax::Span;

/// The type of `l op r`, or why the two do not combine.
///
/// `+` and `-` need one dimension on both sides. `*` scales: at most one side is a
/// quantity. `/` divides a quantity by a number (the quantity stays) or by a quantity of
/// its own dimension (a plain ratio); a ratio of two temperatures is refused, because the
/// Celsius scale has no zero to divide by. Two numbers always divide to a `float`.
pub fn combine(op: ArithOp, l: &Type, r: &Type) -> Result<Type, String> {
    use Type::{Float, Int, Quantity};
    let number = |t: &Type| matches!(t, Int | Float);
    match (op, l, r) {
        (ArithOp::Add | ArithOp::Sub | ArithOp::Mul, Int, Int) => Ok(Int),
        (ArithOp::Add | ArithOp::Sub | ArithOp::Mul | ArithOp::Div, a, b)
            if number(a) && number(b) =>
        {
            Ok(Float)
        }
        (ArithOp::Add | ArithOp::Sub, Quantity(a), Quantity(b)) if a == b => Ok(Quantity(*a)),
        (ArithOp::Add | ArithOp::Sub, Quantity(a), Quantity(b)) => Err(format!(
            "a {} and a {} have different units",
            a.name(),
            b.name()
        )),
        (ArithOp::Add | ArithOp::Sub, Quantity(d), n)
        | (ArithOp::Add | ArithOp::Sub, n, Quantity(d))
            if number(n) =>
        {
            let units: Vec<&str> = d.units().iter().map(|u| u.as_str()).collect();
            Err(format!(
                "a {} and a plain number have different units; write the number with its \
                 unit (`{}`)",
                d.name(),
                units.join("`, `")
            ))
        }
        (ArithOp::Mul, Quantity(d), n) | (ArithOp::Mul, n, Quantity(d)) if number(n) => {
            Ok(Quantity(*d))
        }
        (ArithOp::Mul, Quantity(a), Quantity(b)) => Err(format!(
            "the product of a {} and a {} has a unit UPL does not have; one side of `*` \
             is a plain number",
            a.name(),
            b.name()
        )),
        (ArithOp::Div, Quantity(d), n) if number(n) => Ok(Quantity(*d)),
        (ArithOp::Div, Quantity(Dim::Temperature), Quantity(Dim::Temperature)) => Err(
            "a ratio of two temperatures has no meaning on the Celsius scale; subtract \
             them instead"
                .into(),
        ),
        (ArithOp::Div, Quantity(a), Quantity(b)) if a == b => Ok(Float),
        (ArithOp::Div, Quantity(a), Quantity(b)) => Err(format!(
            "a {} divided by a {} has a unit UPL does not have",
            a.name(),
            b.name()
        )),
        (ArithOp::Div, n, Quantity(d)) if number(n) => Err(format!(
            "a plain number divided by a {} has a unit UPL does not have",
            d.name()
        )),
        _ => Err("the operands are not numbers".into()),
    }
}

/// Whether the call is one of the functions of a measure expression (`min`, `max`, `abs`;
/// `upl.md` 22.6), which are no measurement functions.
pub(crate) fn is_function(c: &ast::Call) -> bool {
    c.plugin.is_none() && upl_syntax::parser::ARITH_FUNCTIONS.contains(&c.name.name.as_str())
}

/// The type of the smaller or larger of two values, or of a reduction and its `otherwise`:
/// both are numbers, or quantities of one dimension.
fn unify(l: &Type, r: &Type) -> Result<Type, String> {
    use Type::{Float, Int, Quantity};
    match (l, r) {
        (Int, Int) => Ok(Int),
        (Int | Float, Int | Float) => Ok(Float),
        (Quantity(a), Quantity(b)) if a == b => Ok(Quantity(*a)),
        (Quantity(a), Quantity(b)) => Err(format!(
            "a {} and a {} have different units",
            a.name(),
            b.name()
        )),
        (Quantity(d), Int | Float) | (Int | Float, Quantity(d)) => {
            let units: Vec<&str> = d.units().iter().map(|u| u.as_str()).collect();
            Err(format!(
                "a {} and a plain number have different units; write the number with its \
                 unit (`{}`)",
                d.name(),
                units.join("`, `")
            ))
        }
        _ => Err("the values are not numbers".into()),
    }
}

/// The positions of measurements that are whole numbers of nt by construction.
const WHOLE_LENGTHS: &[&str] = &[
    "length",
    "start",
    "end",
    "junction_distance",
    "junction_overhang",
    "nearest_junction",
];

impl Checker<'_> {
    /// Check 77: whether the values of measurement `i` are whole numbers by construction,
    /// so that equal values name a group (`per:` of a select step, `upl.md` section 10).
    /// An `int` and a `bool` are; a length is when a built-in function of positions gives
    /// it, or arithmetic that cannot leave the whole numbers.
    pub(crate) fn discrete(&self, i: usize, depth: usize) -> bool {
        let Some(Slot::Done(m)) = self.measures.get(i) else {
            return false;
        };
        match &m.ty {
            Type::Int | Type::Bool => true,
            Type::Quantity(Dim::Length) if depth < 16 => {
                if m.call.is_external() {
                    return false;
                }
                if WHOLE_LENGTHS.contains(&m.call.name) {
                    return true;
                }
                match m.call.arith() {
                    Some(a) => self.discrete_arith(a, depth + 1),
                    // `spread` of whole lengths.
                    None if m.call.name == "spread" => m.reads.iter().all(|r| match r {
                        DeclRef::Measure(j) => self.discrete(*j, depth + 1),
                        _ => false,
                    }),
                    None => false,
                }
            }
            _ => false,
        }
    }

    fn discrete_arith(&self, a: &Arith, depth: usize) -> bool {
        let whole = |v: Option<f64>| v.is_some_and(|v| v.fract() == 0.0);
        match a {
            Arith::Operand(e) => match &e.kind {
                ExprKind::Ref {
                    decl: DeclRef::Measure(j),
                    ..
                } => self.discrete(*j, depth),
                ExprKind::Cell { table, column, .. } => {
                    fn ints(c: &hir::Cell) -> bool {
                        match c {
                            hir::Cell::Int(_) => true,
                            hir::Cell::Float(v, _) => v.fract() == 0.0,
                            hir::Cell::List(items) => items.iter().all(ints),
                            _ => false,
                        }
                    }
                    self.tables[*table]
                        .rows
                        .iter()
                        .all(|r| r.cells.get(*column).is_some_and(ints))
                }
                _ => whole(e.constant()),
            },
            Arith::Neg(x) | Arith::Abs(x) => self.discrete_arith(x, depth),
            Arith::Binary(ArithOp::Div, ..) => false,
            Arith::Binary(_, l, r) => {
                self.discrete_arith(l, depth) && self.discrete_arith(r, depth)
            }
            Arith::Count(_) => true,
            Arith::Extreme(_, items) => items.iter().all(|x| self.discrete_arith(x, depth)),
            Arith::Reduce {
                body, otherwise, ..
            } => {
                self.discrete_arith(body, depth)
                    && otherwise.as_ref().is_none_or(|e| whole(e.constant()))
            }
        }
    }

    /// Checks the expression of `measure NAME = EXPR` that is not a call of a measurement
    /// function. Returns the call that stands for it and the type of the column.
    pub(crate) fn measure_arith(&mut self, body: &ast::Expr) -> (hir::Call, Type) {
        let before = self.diags.iter().filter(|d| d.is_error()).count();
        let (arith, ty) = self.arith(body);
        // Only for an expression that is otherwise in order: one mistake, one report.
        let clean = before == self.diags.iter().filter(|d| d.is_error()).count();
        if ty != Type::Error && clean {
            let mut reads = false;
            arith.each_expr(&mut |e| reads |= matches!(e.kind, ExprKind::Ref { .. }));
            if !reads {
                self.error(
                    codes::ARITH_CONSTANT,
                    body.span,
                    format!(
                        "`{}` reads no measurement: it is the same number for every candidate. \
                         A `measure` expression combines measurements, e.g. `a / (1 + b)`",
                        arith.text()
                    ),
                );
            }
        }
        let call = hir::Call {
            span: body.span,
            name: hir::ARITH,
            kind: Kind::Measurement,
            args: vec![hir::Arg {
                name: "value",
                positional: true,
                value: Value {
                    span: body.span,
                    ty: ty.clone(),
                    kind: ValueKind::Arith(arith),
                },
                defaulted: false,
                from: Vec::new(),
            }],
            external: None,
        };
        (call, ty)
    }

    fn arith_error(&mut self, span: Span) -> (Arith, Type) {
        (Arith::Operand(Expr::error(span)), Type::Error)
    }

    fn arith_operand(&mut self, span: Span, found: &str, hint: &str) -> (Arith, Type) {
        self.error(
            codes::ARITH_OPERAND,
            span,
            format!(
                "an operand of a `measure` expression is the name of a numeric measurement, \
                 a number, a quantity or a number column of a table, found {found}{hint}"
            ),
        );
        self.arith_error(span)
    }

    fn arith(&mut self, e: &ast::Expr) -> (Arith, Type) {
        let span = e.span;
        match &e.kind {
            ast::ExprKind::Paren(inner) => self.arith(inner),
            ast::ExprKind::Name(n) => {
                let x = self.measure_ref(n, span, MeasureOf::Any);
                let ty = x.ty.scalar().clone();
                if ty == Type::Bool {
                    return self.arith_operand(
                        span,
                        &format!("the bool measurement `{n}`"),
                        &format!(
                            "; a condition is not a number: count the ones that hold with \
                             `count({n}, ...)`"
                        ),
                    );
                }
                if !(ty.is_numeric() || ty == Type::Error) {
                    return self.arith_operand(span, &format!("`{n}`, {}", article(&ty)), "");
                }
                (Arith::Operand(x), ty)
            }
            ast::ExprKind::Number(_) | ast::ExprKind::Quantity(_) => {
                let x = self.expr(e, false);
                let ty = x.ty.clone();
                (Arith::Operand(x), ty)
            }
            ast::ExprKind::Neg(inner) => {
                let (a, ty) = self.arith(inner);
                (Arith::Neg(Box::new(a)), ty)
            }
            ast::ExprKind::Add { lhs, rhs } => self.arith_binary(ArithOp::Add, lhs, rhs, span),
            ast::ExprKind::Binary { op, lhs, rhs } => {
                let op = match op {
                    ast::BinOp::Sub => ArithOp::Sub,
                    ast::BinOp::Mul => ArithOp::Mul,
                    ast::BinOp::Div => ArithOp::Div,
                };
                self.arith_binary(op, lhs, rhs, span)
            }
            ast::ExprKind::Count(conds) => {
                let saved = self.ctx;
                self.ctx.cond = true;
                let conds = conds.iter().map(|c| self.cond(c)).collect();
                self.ctx = saved;
                (Arith::Count(conds), Type::Int)
            }
            ast::ExprKind::Call(c) if is_function(c) => self.arith_function(c, span),
            ast::ExprKind::Call(c) => {
                let name = match &c.plugin {
                    Some(p) => format!("{}.{}", p.name, c.name.name),
                    None => c.name.name.clone(),
                };
                self.arith_operand(
                    span,
                    &format!("the call `{name}(...)`"),
                    &format!(
                        "; a function is called in a `measure` of its own: \
                         `measure NAME = {name}(...)`, then `NAME` here"
                    ),
                )
            }
            ast::ExprKind::Field { base, name } => {
                // A number column of a table: the cell of the row the target binds
                // (check 76). A list column is read element by element inside a reduction.
                let saved = self.ctx;
                self.ctx.arith = true;
                let x = self.field(base, name, span);
                self.ctx = saved;
                let cell = match x.kind {
                    ExprKind::Cell { table, column, .. } => Some((table, column)),
                    _ => None,
                };
                let x_ty: Type = x.ty.clone();
                match (cell, &x_ty) {
                    (_, Type::Error) => self.arith_error(span),
                    (Some(_), ty) if ty.is_numeric() => {
                        let ty = ty.clone();
                        (Arith::Operand(x), ty)
                    }
                    (Some((table, column)), Type::List(elem, _)) if elem.is_numeric() => {
                        let elem: Type = (**elem).clone();
                        match self.reduction.as_mut() {
                            Some(lists) => {
                                lists.push((table, column, span));
                                (Arith::Operand(x), elem)
                            }
                            None => {
                                self.error(
                                    codes::ARITH_LIST,
                                    span,
                                    format!(
                                        "`{0}` is a list: a target has several values, a \
                                         candidate needs one. Reduce the expression over the \
                                         list with `min(...)` or `max(...)` of one argument, \
                                         e.g. `min(abs(position - {0}))`",
                                        x.text()
                                    ),
                                );
                                self.arith_error(span)
                            }
                        }
                    }
                    (Some(_), ty) => {
                        let found = format!("`{}`, {}", x.text(), article(ty));
                        self.arith_operand(span, &found, "")
                    }
                    (None, _) => self.arith_operand(
                        span,
                        &format!("`{}`, a part of the site", x.text()),
                        "; measure it first (`measure NAME = length(...)`) and name the \
                         measurement",
                    ),
                }
            }
            ast::ExprKind::If { .. } => self.arith_operand(
                span,
                "a conditional",
                "; `count(...)` turns conditions into a number, `lookup` a sequence",
            ),
            ast::ExprKind::Str(_) => self.arith_operand(span, "a string", ""),
            ast::ExprKind::Site => self.arith_operand(span, "`site`", ""),
            ast::ExprKind::Index { .. } | ast::ExprKind::Slice { .. } => {
                self.arith_operand(span, "a list element or a slice", "")
            }
            ast::ExprKind::Join { .. } => self.arith_operand(span, "`join(...)`", ""),
        }
    }

    /// `abs(x)`, `min(a, b, ...)`, `max(a, b, ...)` and the reductions `min(E)`, `max(E)`
    /// of an expression over the elements of a list column (`upl.md` 22.6, checks 78, 79).
    fn arith_function(&mut self, c: &ast::Call, span: Span) -> (Arith, Type) {
        let name = c.name.name.as_str();
        let mut operands: Vec<&ast::Expr> = Vec::new();
        let mut otherwise: Option<&ast::Arg> = None;
        let mut usable = true;
        for a in &c.args.args {
            match (&a.name, &a.value.kind) {
                (None, ast::ValueKind::Expr(e)) => operands.push(e),
                (Some(n), _) if n.name == "otherwise" && name != "abs" && otherwise.is_none() => {
                    otherwise = Some(a)
                }
                (Some(n), _) => {
                    usable = false;
                    self.error(
                        codes::ARITH_FUNCTION,
                        n.span,
                        if name == "abs" {
                            format!("`abs` takes one value and no `{}:`", n.name)
                        } else if n.name == "otherwise" {
                            format!("`otherwise:` is given twice in `{name}(...)`")
                        } else {
                            format!(
                                "`{name}` has no argument `{}:`; it takes values, and \
                                 `otherwise:` when it reduces a list",
                                n.name
                            )
                        },
                    );
                }
                (None, _) => {
                    usable = false;
                    self.error(
                        codes::ARITH_FUNCTION,
                        a.value.span,
                        format!(
                            "an argument of `{name}` is a value: a measurement, a number, a \
                             table column or an expression of them"
                        ),
                    );
                }
            }
        }
        let wrong_count = match (name, operands.len()) {
            ("abs", 1) => None,
            ("abs", n) => Some(format!("`abs` takes one value, found {n}")),
            (_, 0) => Some(format!(
                "`{name}` needs a value: `{name}(a, b)` for the {} of two or more, \
                 `{name}(E)` for the {0} of `E` over the elements of a list column",
                if name == "min" { "smallest" } else { "largest" }
            )),
            _ => None,
        };
        if let Some(message) = wrong_count {
            self.error(codes::ARITH_FUNCTION, c.span, message);
            usable = false;
        }
        if !usable {
            // The operands are still checked, for their own mistakes.
            for e in operands {
                let saved = self.reduction.take();
                self.reduction = Some(Vec::new());
                self.arith(e);
                self.reduction = saved;
            }
            return self.arith_error(span);
        }
        if name == "abs" {
            let (a, ty) = self.arith(operands[0]);
            return (Arith::Abs(Box::new(a)), ty);
        }
        let op = if name == "min" {
            Extreme::Min
        } else {
            Extreme::Max
        };
        if operands.len() >= 2 {
            if let Some(o) = otherwise {
                self.error(
                    codes::ARITH_FUNCTION,
                    o.span,
                    format!(
                        "`otherwise:` is the value of `{name}(E)` for an empty list; \
                         `{name}` of {} values is always defined by them",
                        operands.len()
                    ),
                );
                return self.arith_error(span);
            }
            let mut items = Vec::new();
            let mut ty: Option<Type> = None;
            for e in operands {
                let (a, t) = self.arith(e);
                ty = Some(match ty {
                    None => t,
                    Some(Type::Error) => Type::Error,
                    Some(_) if t == Type::Error => Type::Error,
                    Some(acc) => match unify(&acc, &t) {
                        Ok(u) => u,
                        Err(why) => {
                            self.error(
                                codes::ARITH_UNITS,
                                e.span,
                                format!(
                                    "`{name}` of `{}` and what stands before it: {why}",
                                    a.text()
                                ),
                            );
                            Type::Error
                        }
                    },
                });
                items.push(a);
            }
            return (Arith::Extreme(op, items), ty.unwrap_or(Type::Error));
        }
        // One operand: a reduction over the elements of the list columns it reads.
        if self.reduction.is_some() {
            self.error(
                codes::ARITH_LIST,
                c.span,
                format!(
                    "`{name}(E)` inside `min(E)` or `max(E)`: one reduction reads the list, \
                     and what it gives is one value. Inside it `{name}` takes two or more \
                     values (`{name}(a, b)`)"
                ),
            );
            let saved = self.reduction.take();
            self.reduction = Some(Vec::new());
            self.arith(operands[0]);
            self.reduction = saved;
            return self.arith_error(span);
        }
        self.reduction = Some(Vec::new());
        let (body, ty) = self.arith(operands[0]);
        let lists = self.reduction.take().unwrap_or_default();
        if lists.is_empty() {
            if ty != Type::Error {
                self.error(
                    codes::ARITH_LIST,
                    c.span,
                    format!(
                        "`{name}` of one value reduces a list, but `{}` reads no list column \
                         of a table (`TABLE.column` declared `T[n]` or `T[]`). The {} of \
                         several values is `{name}(a, b)`",
                        body.text(),
                        if name == "min" { "smaller" } else { "larger" }
                    ),
                );
            }
            return self.arith_error(span);
        }
        self.same_lists(&lists);
        let mut ty = ty;
        let otherwise = otherwise.and_then(|o| {
            let ast::ValueKind::Expr(e) = &o.value.kind else {
                self.error(
                    codes::ARITH_FUNCTION,
                    o.value.span,
                    "`otherwise:` is a number or a quantity",
                );
                return None;
            };
            let x = self.expr(e, false);
            if x.ty == Type::Error {
                return None;
            }
            if x.constant().is_none() || !x.ty.is_numeric() {
                self.error(
                    codes::ARITH_FUNCTION,
                    e.span,
                    format!(
                        "`otherwise:` is a constant, the value for a target whose list is \
                         empty; found `{}`",
                        x.text()
                    ),
                );
                return None;
            }
            if ty != Type::Error {
                match unify(&ty, &x.ty) {
                    Ok(u) => ty = u,
                    Err(why) => {
                        self.error(
                            codes::ARITH_UNITS,
                            e.span,
                            format!(
                                "`otherwise: {}` of `{name}({})`: {why}",
                                x.text(),
                                body.text()
                            ),
                        );
                        ty = Type::Error;
                    }
                }
            }
            Some(x)
        });
        if otherwise.is_none() && ty != Type::Error {
            self.empty_lists(name, &body, &lists);
        }
        (
            Arith::Reduce {
                op,
                body: Box::new(body),
                otherwise,
            },
            ty,
        )
    }

    /// Check 79: the list columns one reduction reads are columns of one table, and every
    /// row gives them one length, so that element `i` of one stands next to element `i`
    /// of the other.
    fn same_lists(&mut self, lists: &[(usize, usize, Span)]) {
        let (table, column, first) = lists[0];
        let length = |t: &hir::Table, row: &hir::Row, c: usize| match row.cells.get(c) {
            Some(hir::Cell::List(items)) => Some(items.len()),
            _ => {
                let _ = t;
                None
            }
        };
        for &(t, c, span) in &lists[1..] {
            if (t, c) == (table, column) {
                continue;
            }
            let name = |t: usize, c: usize| {
                format!("{}.{}", self.tables[t].name, self.tables[t].columns[c].name)
            };
            let (a, b) = (name(table, column), name(t, c));
            if t != table {
                self.error(
                    codes::ARITH_LISTS_DIFFER,
                    span,
                    format!(
                        "`{a}` and `{b}` are lists of two tables: a reduction reads the \
                         elements of one row side by side, so its list columns are columns \
                         of one table"
                    ),
                );
                self.label(first, "the first list");
                return;
            }
            let tb = &self.tables[t];
            let differs = tb.rows.iter().find_map(|row| {
                let (x, y) = (length(tb, row, column)?, length(tb, row, c)?);
                (x != y).then(|| (row.name.clone(), x, y))
            });
            if let Some((row, x, y)) = differs {
                self.error(
                    codes::ARITH_LISTS_DIFFER,
                    span,
                    format!(
                        "row `{row}` has {x} element(s) in `{a}` and {y} in `{b}`: a \
                         reduction reads element 1 of both, then element 2, ..., so the two \
                         lists of a row have one length"
                    ),
                );
                self.label(first, "the first list");
                return;
            }
        }
    }

    /// `W0045`: a reduction without `otherwise:` is undefined for a target whose list is
    /// empty, and an undefined value fails every comparison.
    fn empty_lists(&mut self, name: &str, body: &Arith, lists: &[(usize, usize, Span)]) {
        let (table, column, span) = lists[0];
        let tb = &self.tables[table];
        let empty: Vec<&str> = tb
            .rows
            .iter()
            .filter(
                |r| matches!(r.cells.get(column), Some(hir::Cell::List(items)) if items.is_empty()),
            )
            .map(|r| r.name.as_str())
            .collect();
        if empty.is_empty() {
            return;
        }
        let message = format!(
            "row `{}` of `{}` has no element in `{}`: `{name}({})` is undefined for the \
             targets that bind it, and an undefined value fails every comparison, so a \
             `require` on it removes all their candidates. Say what the value is without \
             an element: `{name}({}, otherwise: ...)`",
            empty.join("`, `"),
            tb.name,
            tb.columns[column].name,
            body.text(),
            body.text()
        );
        self.diags.push(upl_syntax::Diagnostic::warning(
            codes::REDUCTION_EMPTY,
            span,
            message,
        ));
    }

    fn arith_binary(
        &mut self,
        op: ArithOp,
        lhs: &ast::Expr,
        rhs: &ast::Expr,
        span: Span,
    ) -> (Arith, Type) {
        let (l, lt) = self.arith(lhs);
        let (r, rt) = self.arith(rhs);
        let ty = if lt == Type::Error || rt == Type::Error {
            Type::Error
        } else {
            match combine(op, &lt, &rt) {
                Ok(ty) => ty,
                Err(why) => {
                    self.error(
                        codes::ARITH_UNITS,
                        span,
                        format!("`{}` {} `{}`: {why}", l.text(), op.as_str(), r.text()),
                    );
                    self.label(lhs.span, article(&lt));
                    self.label(rhs.span, article(&rt));
                    Type::Error
                }
            }
        };
        if op == ArithOp::Div && r.constant() == Some(0.0) {
            self.error(
                codes::ARITH_DIVISION_BY_ZERO,
                rhs.span,
                format!(
                    "`{}` is zero: the quotient is undefined for every candidate",
                    r.text()
                ),
            );
            return self.arith_error(span);
        }
        (Arith::Binary(op, Box::new(l), Box::new(r)), ty)
    }
}
