//! Measure expressions (`upl.md` section 22): `measure score = weight / (1 + flags)`.
//!
//! A derived measurement is arithmetic over the names of numeric measurements and over
//! number and quantity literals, with `count(...)` for the number of conditions that hold.
//! The checked form is a call of [`hir::ARITH`] with one argument, so that everything that
//! walks the calls of measurements (dependencies, `explain`, lowering) sees it as one more
//! measurement that reads other measurements, as `spread` is.

use crate::builtins::{Dim, Kind, MeasureOf};
use crate::check::{article, Checker};
use crate::codes;
use crate::hir::{self, Arith, ArithOp, DeclRef, Expr, ExprKind, Type, Value, ValueKind};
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

impl Checker<'_> {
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
                 a number or a quantity, found {found}{hint}"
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
            ast::ExprKind::Field { base, .. } => {
                // The table is read, although the expression is refused: no `W0003`
                // ("no expression reads table") next to the error that names the read.
                if let ast::ExprKind::Name(t) = &base.kind {
                    if let Some((table @ DeclRef::Table(_), _)) = self.names.get(t.as_str()) {
                        self.used.insert(*table);
                    }
                }
                self.arith_operand(
                    span,
                    "a table column or a site part",
                    "; a `measure` expression is the same formula for every target",
                )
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
