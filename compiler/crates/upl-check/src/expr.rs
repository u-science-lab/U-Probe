//! Calls against the signature table, argument values, expressions and conditions.

use crate::builtins::{self, Bound, Dim, Kind, MapKey, MeasureOf, Param, Req, Res, Sig, Ty};
use crate::check::{article, froms, Cells, Checker};
use crate::codes;
use crate::explicit::{parse_arg, Insert};
use crate::hir::{self, DeclRef, Expr, ExprKind, Len, Type, Value, ValueKind};
use crate::util::check_pattern;
use std::collections::HashMap;
use upl_syntax::ast::{self, Unit};
use upl_syntax::{Diagnostic, Span};

fn error_value(span: Span) -> Value {
    Value {
        span,
        ty: Type::Error,
        kind: ValueKind::Expr(Expr::error(span)),
    }
}

pub(crate) fn plain(span: Span, ty: Type, kind: ExprKind) -> Expr {
    Expr {
        span,
        ty,
        len: None,
        index_dependent: false,
        sense: false,
        kind,
    }
}

/// How a value is written, for "expected X, found Y".
fn form(v: &ast::Value) -> &'static str {
    match &v.kind {
        ast::ValueKind::Range { .. } => "a range",
        ast::ValueKind::PartSpec { .. } => "a part specification",
        ast::ValueKind::SortKey { .. } => "a sort key",
        ast::ValueKind::List(_) => "a list",
        ast::ValueKind::Map(_) => "a map",
        ast::ValueKind::Expr(e) => match &e.kind {
            ast::ExprKind::Name(_) => "a name",
            ast::ExprKind::Site => "`site`",
            ast::ExprKind::Call(_) => "a call",
            ast::ExprKind::Str(_) => "a string",
            ast::ExprKind::Number(_) => "a number",
            ast::ExprKind::Quantity(_) => "a quantity",
            _ => "an expression",
        },
    }
}

fn unit_suffix(ty: &Type) -> &'static str {
    match ty {
        Type::Quantity(Dim::Length) => " nt",
        Type::Quantity(Dim::Temperature) => " C",
        Type::Quantity(Dim::Concentration) => " M",
        Type::Quantity(Dim::Energy) => " kcal/mol",
        _ => "",
    }
}

/// The most copies `join` and `repeat` may make of one expression, nesting multiplied
/// (`upl.md` section 19).
pub const MAX_COPIES: u64 = 1024;

/// The values a slice position takes: one per table row (`Some(row)`), or one constant.
type RowValues = Vec<(Option<usize>, i64)>;

/// A checked slice position.
enum SlicePos {
    At(hir::Pos, RowValues),
    /// A parameter of the template being declared.
    Unknown,
}

const SLICE_RULE: &str = "a slice position is an int literal or an int table column, 1-based (`1` is the first base, `-1` the last); there is no position 0";

impl Checker<'_> {
    // -----------------------------------------------------------------------------------------
    // Calls

    /// Matches the arguments of a call against its signature; fills in the defaults.
    pub fn call(
        &mut self,
        name_span: Span,
        args: &ast::Args,
        span: Span,
        sig: &'static Sig,
    ) -> hir::Call {
        let positional: Vec<usize> = (0..sig.params.len())
            .filter(|i| sig.params[*i].positional)
            .collect();
        let mut slots: Vec<Vec<&ast::Arg>> = vec![Vec::new(); sig.params.len()];
        let mut next = 0;
        for arg in &args.args {
            match &arg.name {
                None => match positional.get(next) {
                    Some(&pi) => {
                        slots[pi].push(arg);
                        if !sig.params[pi].variadic {
                            next += 1;
                        }
                    }
                    None => {
                        let named: Vec<&str> = sig
                            .params
                            .iter()
                            .filter(|p| !p.positional)
                            .map(|p| p.name)
                            .collect();
                        let hint = if named.is_empty() {
                            String::new()
                        } else {
                            format!(
                                "; its other arguments are named: `{}:`",
                                named.join(":`, `")
                            )
                        };
                        self.error(
                            codes::TOO_MANY_POSITIONAL,
                            arg.span,
                            format!(
                                "`{}` takes {} positional argument{}{hint}",
                                sig.name,
                                positional.len(),
                                if positional.len() == 1 { "" } else { "s" }
                            ),
                        );
                    }
                },
                Some(id) => match sig.params.iter().position(|p| p.name == id.name) {
                    None => {
                        let names: Vec<&str> = sig.params.iter().map(|p| p.name).collect();
                        let what = format!("argument of `{}`", sig.name);
                        self.unknown(
                            codes::UNKNOWN_ARGUMENT,
                            id.span,
                            &what,
                            &id.name,
                            &names,
                            false,
                        );
                    }
                    Some(pi) => {
                        if let Some(first) = slots[pi].first() {
                            let first = first.span;
                            self.error(
                                codes::DUPLICATE_ARGUMENT,
                                id.span,
                                format!("`{}` is given twice", id.name),
                            );
                            self.label(first, "first given here");
                        } else {
                            slots[pi].push(arg);
                        }
                    }
                },
            }
        }
        let outer = self.cells;
        self.cells = match sig.kind {
            Kind::Step | Kind::SeqFn => Cells::Allowed,
            Kind::Windows | Kind::Source => Cells::Windows,
            Kind::Measurement | Kind::Record => Cells::Constant,
            Kind::Helper => outer,
        };
        let outer_seq_args = std::mem::replace(&mut self.seq_args, sig.kind == Kind::SeqFn);
        let mut out = Vec::new();
        for (p, given) in sig.params.iter().zip(slots) {
            if given.is_empty() {
                if p.req == Req::Required {
                    let message = if p.positional {
                        format!(
                            "`{}` needs {} as its {}argument (`{}`)",
                            sig.name,
                            p.ty.describe(),
                            if positional.first().map(|i| sig.params[*i].name) == Some(p.name) {
                                "first "
                            } else {
                                "next positional "
                            },
                            p.name
                        )
                    } else {
                        format!(
                            "`{}` needs the argument `{}:` ({}); it has no default",
                            sig.name,
                            p.name,
                            p.ty.describe()
                        )
                    };
                    self.error(codes::MISSING_ARGUMENT, name_span, message);
                } else if let Some(text) = self
                    .default_text(p.req)
                    .or_else(|| self.context_default(sig, p, args))
                {
                    let arg = parse_arg(p.name, &text);
                    if self.in_default == 0 {
                        self.inserts.push(Insert {
                            args: args.span,
                            name: p.name,
                            text,
                        });
                    }
                    self.in_default += 1;
                    let value = self.value(&arg.value, &p.ty, p.name);
                    self.in_default -= 1;
                    out.push(hir::Arg {
                        name: p.name,
                        positional: false,
                        value,
                        defaulted: true,
                        from: Vec::new(),
                    });
                }
                continue;
            }
            for arg in given {
                let before = self.diags.len();
                let value = self.value(&arg.value, &p.ty, p.name);
                if let (Some(b), true) = (p.bound, self.diags.len() == before) {
                    self.bound(&value, b, p);
                }
                out.push(hir::Arg {
                    name: p.name,
                    positional: arg.name.is_none(),
                    value,
                    defaulted: false,
                    from: froms(&arg.from),
                });
            }
        }
        self.cells = outer;
        self.seq_args = outer_seq_args;
        hir::Call {
            span,
            name: sig.name,
            kind: sig.kind,
            args: out,
            external: None,
        }
    }

    /// Reports a number read from a table column where the position does not allow one.
    fn number_cell(&mut self, x: &Expr, what: &str) {
        if !x.reads_number_cell() {
            return;
        }
        match self.cells {
            Cells::Allowed => {}
            Cells::Windows => self.error(
                codes::COLUMN_IN_WINDOWS,
                x.span,
                format!(
                    "`{what}` of `windows` cannot be read from a table column in this version: windows are the same for every target; `{}` is a per-target value",
                    x.text()
                ),
            ),
            Cells::Constant => self.error(
                codes::COLUMN_NOT_ALLOWED,
                x.span,
                format!(
                    "`{what}` is one constant for the whole protocol; a table column (`{}`) is allowed as a slice position, as an argument of a select step and on the right of a comparison in `require`",
                    x.text()
                ),
            ),
        }
    }

    /// The values of a number column over all rows, quantities in base units.
    fn column_values(&self, table: usize, column: usize) -> Vec<(String, f64)> {
        let t = &self.tables[table];
        let exp = match t.columns[column].base {
            ast::BaseType::Quantity(unit) => builtins::unit_exp10(unit),
            _ => 0,
        };
        t.rows
            .iter()
            .filter_map(|r| match r.cells.get(column) {
                Some(hir::Cell::Int(v)) => {
                    Some((r.name.clone(), builtins::decimal(&v.to_string(), exp)?))
                }
                Some(hir::Cell::Float(_, text)) => {
                    Some((r.name.clone(), builtins::decimal(text, exp)?))
                }
                _ => None,
            })
            .collect()
    }

    fn bound(&mut self, value: &Value, b: Bound, p: &Param) {
        match &value.kind {
            ValueKind::Expr(e) => {
                let outside = |v: f64| v < b.lo || (b.open_lo && v == b.lo) || v > b.hi;
                // A per-target parameter: every row of the column has to be inside the bounds.
                let row = match &e.kind {
                    ExprKind::Cell { table, column, .. } => self
                        .column_values(*table, *column)
                        .into_iter()
                        .find(|(_, v)| outside(*v)),
                    _ => None,
                };
                let Some(v) = e.constant().or(row.as_ref().map(|(_, v)| *v)) else {
                    return;
                };
                if !outside(v) {
                    return;
                }
                let unit = unit_suffix(&e.ty);
                let rule = match (b.open_lo, b.hi.is_finite()) {
                    (false, false) => format!("at least {}{unit}", b.lo),
                    (true, false) => format!("above {}{unit}", b.lo),
                    (false, true) => format!("between {}{unit} and {}{unit}", b.lo, b.hi),
                    (true, true) => format!("above {}{unit} and at most {}{unit}", b.lo, b.hi),
                };
                let found = match row {
                    Some((row, v)) => format!("{v}{unit} in row `{row}` of `{}`", e.text()),
                    None => format!("`{}`", e.text()),
                };
                self.error(
                    codes::OUT_OF_BOUNDS,
                    e.span,
                    format!("`{}` must be {rule}, found {found}", p.name),
                );
            }
            ValueKind::Range(lo, hi) => {
                for e in [lo, hi] {
                    let v = Value {
                        span: e.span,
                        ty: e.ty.clone(),
                        kind: ValueKind::Expr(e.clone()),
                    };
                    self.bound(&v, b, p);
                }
            }
            ValueKind::List(items) => items.iter().for_each(|v| self.bound(v, b, p)),
            ValueKind::Map(entries) => entries.iter().for_each(|(_, v)| self.bound(v, b, p)),
            _ => {}
        }
    }

    // -----------------------------------------------------------------------------------------
    // Values

    fn mismatch(&mut self, v: &ast::Value, ty: &Ty, what: &str) -> Value {
        // `on:` of a `subject_*` measurement: a bare sequence does not say what it is.
        let subject =
            matches!(ty, Ty::Either(Ty::Call(names), _) if *names == builtins::SUBJECT_CALLS);
        let hint = if subject {
            "; a subject says what it is: a given sequence is `rna(\"...\")` (an RNA as written, \
             5'->3'), `dna(\"...\")` (one DNA strand as written) or `dsdna(\"...\")` (both \
             strands); another target is `target(NAME)`"
        } else {
            ""
        };
        self.error(
            codes::TYPE_MISMATCH,
            v.span,
            format!("`{what}` takes {}, found {}{hint}", ty.describe(), form(v)),
        );
        error_value(v.span)
    }

    /// Reports a built-in call that the argument `what` of type `ty` does not take. An
    /// argument constructor is right somewhere else, and the message says where.
    fn wrong_call(&mut self, sig: &Sig, span: Span, ty: &Ty, what: &str) {
        let places = builtins::constructor_places(sig.name);
        let reason = if sig.kind == Kind::Helper && !places.is_empty() {
            format!(
                "`{}(...)` is not one of them: it is a value of `{}`",
                sig.name,
                places.join("`, `")
            )
        } else {
            format!("`{}` is {}", sig.name, sig.kind.describe())
        };
        self.error(
            codes::WRONG_CALL_KIND,
            span,
            format!("`{what}` takes {}; {reason}", ty.describe()),
        );
    }

    fn of_expr(e: Expr) -> Value {
        Value {
            span: e.span,
            ty: e.ty.clone(),
            kind: ValueKind::Expr(e),
        }
    }

    /// Checks one argument value against the type of its parameter.
    pub fn value(&mut self, v: &ast::Value, ty: &Ty, what: &str) -> Value {
        let expr = match &v.kind {
            ast::ValueKind::Expr(e) => Some(e),
            _ => None,
        };
        let name = expr.and_then(|e| match &e.kind {
            ast::ExprKind::Name(n) => Some(n.as_str()),
            _ => None,
        });
        match (ty, &v.kind) {
            (Ty::Seq, _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                let x = self.expr(e, true);
                if !matches!(x.ty, Type::Seq | Type::Error) {
                    self.error(
                        codes::TYPE_MISMATCH,
                        e.span,
                        format!("`{what}` takes a sequence, found {}", article(&x.ty)),
                    );
                    return error_value(v.span);
                }
                Self::of_expr(x)
            }
            (Ty::Int | Ty::Float | Ty::Qty(_), _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                let want = match ty {
                    Ty::Int => Type::Int,
                    Ty::Float => Type::Float,
                    Ty::Qty(d) => Type::Quantity(*d),
                    _ => Type::Error,
                };
                let x = self.expr(e, false);
                self.coerce(&x, &want, what);
                self.number_cell(&x, what);
                if !self.seq_args {
                    self.conditional_place(&x, &format!("`{what}`"));
                }
                Self::of_expr(x)
            }
            (Ty::Str | Ty::Bases | Ty::Pattern, _) => {
                let Some(ast::ExprKind::Str(s)) = expr.map(|e| &e.kind) else {
                    return self.mismatch(v, ty, what);
                };
                match ty {
                    Ty::Bases => {
                        let distinct = s.chars().all(|c| s.matches(c).count() == 1);
                        if s.is_empty() || !s.chars().all(|c| "ACGT".contains(c)) || !distinct {
                            self.error(
                                codes::BAD_BASES,
                                v.span,
                                format!("`{what}` is a string of distinct bases from `ACGT`, found \"{s}\""),
                            );
                        }
                    }
                    Ty::Pattern => {
                        if let Err(e) = check_pattern(s) {
                            let code = if e.reversed {
                                codes::PATTERN_REPEAT
                            } else {
                                codes::BAD_PATTERN
                            };
                            let start = (v.span.start + 1 + e.start).min(v.span.end);
                            let end = (v.span.start + 1 + e.end).min(v.span.end).max(start);
                            self.error(
                                code,
                                Span::new(start, end),
                                format!("invalid base pattern: {}", e.message),
                            );
                        }
                    }
                    _ => {}
                }
                Self::of_expr(plain(v.span, Type::Str, ExprKind::Str(s.clone())))
            }
            (Ty::Enum(words), _) => {
                let Some(n) = name else {
                    return self.mismatch(v, ty, what);
                };
                if !words.contains(&n) {
                    let what = format!("value of `{what}`");
                    self.unknown(codes::UNKNOWN_WORD, v.span, &what, n, words, false);
                    return error_value(v.span);
                }
                Self::of_expr(plain(v.span, Type::Enum, ExprKind::Word(n.to_string())))
            }
            (Ty::List(t), ast::ValueKind::List(items)) => {
                let items: Vec<Value> = items.iter().map(|i| self.value(i, t, what)).collect();
                let elem = items.first().map_or(Type::Error, |i| i.ty.clone());
                Value {
                    span: v.span,
                    ty: Type::List(Box::new(elem), None),
                    kind: ValueKind::List(items),
                }
            }
            (Ty::Range(t), ast::ValueKind::Range { start, end }) => {
                let want = match t {
                    Ty::Int => Type::Int,
                    Ty::Float => Type::Float,
                    Ty::Qty(d) => Type::Quantity(*d),
                    _ => Type::Error,
                };
                let lo = self.expr(start, false);
                self.coerce(&lo, &want, what);
                self.number_cell(&lo, what);
                let hi = self.expr(end, false);
                self.coerce(&hi, &want, what);
                self.number_cell(&hi, what);
                // U-Probe reads `[5, -5]` as "from the 5th base to the 5th from the end".
                let from_each_end = self.python
                    && matches!((lo.constant(), hi.constant()), (Some(a), Some(b)) if a > 0.0 && b < 0.0);
                if !from_each_end {
                    self.reversed(&lo, &hi, v.span);
                }
                Value {
                    span: v.span,
                    ty: Type::Range(Box::new(want)),
                    kind: ValueKind::Range(lo, hi),
                }
            }
            (Ty::OrRange(t), ast::ValueKind::Range { .. }) => self.value(v, &Ty::Range(t), what),
            (Ty::OrRange(t), _) => self.value(v, t, what),
            (Ty::Map(key, t), ast::ValueKind::Map(entries)) => {
                let mut seen: HashMap<&str, Span> = HashMap::new();
                let mut out = Vec::new();
                for entry in entries {
                    let k = entry.key.text();
                    let k_span = entry.key.span();
                    if let Some(first) = seen.insert(k, k_span) {
                        self.error(
                            codes::DUPLICATE_KEY,
                            k_span,
                            format!("key `{k}` is given twice"),
                        );
                        self.label(first, "first given here");
                    }
                    match key {
                        MapKey::Target => {
                            if !self.targets.iter().any(|t| t.name == k) {
                                let names: Vec<String> =
                                    self.targets.iter().map(|t| t.name.clone()).collect();
                                let names: Vec<&str> = names.iter().map(String::as_str).collect();
                                let quoted = matches!(entry.key, ast::Name::Str(_));
                                self.unknown(
                                    codes::UNKNOWN_TARGET,
                                    k_span,
                                    "target",
                                    k,
                                    &names,
                                    quoted,
                                );
                            }
                        }
                        MapKey::Measure => {
                            self.measure_ref(k, k_span, MeasureOf::Numeric);
                        }
                        MapKey::Oligo => match self.names.get(k).copied() {
                            Some((DeclRef::Sequence(i), _)) if self.is_oligo(i) => {}
                            Some((d, declared)) => {
                                let found = self.describe(d);
                                self.error(
                                    codes::CONDITIONS_STRANDS,
                                    k_span,
                                    format!(
                                        "a key of `{what}` is the name of an oligo (a strand \
                                         that has a concentration), but `{k}` is {found}"
                                    ),
                                );
                                self.label(declared, "declared here");
                            }
                            None => {
                                let names = self.decl_names(
                                    |d| matches!(d, DeclRef::Sequence(i) if self.is_oligo(i)),
                                );
                                if k == crate::complex::TARGET {
                                    self.error(
                                        codes::CONDITIONS_STRANDS,
                                        k_span,
                                        format!(
                                            "a key of `{what}` is the name of an oligo; the \
                                             target has no concentration in this model"
                                        ),
                                    );
                                } else {
                                    self.unknown(
                                        codes::CONDITIONS_STRANDS,
                                        k_span,
                                        "oligo",
                                        k,
                                        &names,
                                        false,
                                    );
                                }
                            }
                        },
                        MapKey::Seq => {
                            if k.is_empty() || !k.bytes().all(|b| b"ACGT".contains(&b)) {
                                self.error(
                                    codes::LOOKUP_KEYS,
                                    k_span,
                                    format!(
                                        "a key of `{what}` is a sequence of the bases `ACGT` \
                                         in quotes, found `{k}`"
                                    ),
                                );
                            }
                        }
                    }
                    out.push((k.to_string(), self.value(&entry.value, t, what)));
                }
                let elem = out.first().map_or(Type::Error, |(_, v)| v.ty.clone());
                Value {
                    span: v.span,
                    ty: Type::Map(Box::new(elem)),
                    kind: ValueKind::Map(out),
                }
            }
            (Ty::AnyList, _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                let x = self.expr(e, false);
                if !matches!(x.ty, Type::List(..) | Type::Error) {
                    self.error(
                        codes::TYPE_MISMATCH,
                        e.span,
                        format!(
                            "`{what}` takes a list (a table list column), found {}",
                            article(&x.ty)
                        ),
                    );
                    return error_value(v.span);
                }
                Self::of_expr(x)
            }
            (Ty::Pool, _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                // A column named directly is read as the list `distinct` draws from.
                self.design.pool = matches!(e.kind, ast::ExprKind::Field { .. });
                let x = self.expr(e, false);
                self.design.pool = false;
                match &x.ty {
                    Type::Error => {}
                    Type::List(elem, _) if **elem == Type::Seq => {}
                    other => {
                        let why = match (&x.kind, other) {
                            (ExprKind::Cell { text, .. }, Type::Seq) => format!(
                                "`{text}` is one sequence per target (the row its target \
                                 binds): there is nothing to draw from"
                            ),
                            _ => format!("found {}", article(other)),
                        };
                        self.error(
                            codes::DISTINCT_ARGUMENT,
                            e.span,
                            format!(
                                "`distinct` draws from a list of sequences: a `seq[n]` column \
                                 (the list of the row the target binds) or a `seq` column of a \
                                 table no target binds (its rows in order); {why}"
                            ),
                        );
                        return error_value(v.span);
                    }
                }
                Self::of_expr(x)
            }
            (Ty::Conditions | Ty::Sample, _) => {
                let Some(n) = name else {
                    return self.mismatch(v, ty, what);
                };
                let Some(decl) = self.lookup(n, v.span) else {
                    return error_value(v.span);
                };
                let (ok, t) = match (ty, decl) {
                    (Ty::Conditions, DeclRef::Conditions(_)) => (true, Type::Conditions),
                    (Ty::Sample, DeclRef::Sample(_)) => (true, Type::Sample),
                    _ => (false, Type::Error),
                };
                if !ok {
                    self.wrong_kind(n, decl, v.span, &ty.describe());
                    return error_value(v.span);
                }
                self.read(decl, false, n, v.span);
                Self::of_expr(plain(
                    v.span,
                    t,
                    ExprKind::Ref {
                        decl,
                        name: n.to_string(),
                    },
                ))
            }
            (Ty::Measure(of), _) => {
                let Some(n) = name else {
                    return self.mismatch(v, ty, what);
                };
                Self::of_expr(self.measure_ref(n, v.span, *of))
            }
            (Ty::SeqName, _) => {
                let Some(n) = name else {
                    return self.mismatch(v, ty, what);
                };
                match self.lookup(n, v.span) {
                    Some(DeclRef::Sequence(i)) => {
                        let mut x = self.seq_ref(i, n, v.span);
                        if x.ty == Type::Seq {
                            x.ty = Type::SeqName;
                        }
                        Self::of_expr(x)
                    }
                    Some(decl) => {
                        self.wrong_kind(n, decl, v.span, "the name of an oligo or part");
                        error_value(v.span)
                    }
                    None => error_value(v.span),
                }
            }
            (Ty::SortKey, ast::ValueKind::SortKey { name, direction }) => {
                let x = self.measure_ref(&name.name, name.span, MeasureOf::Numeric);
                let ExprKind::Ref {
                    decl: DeclRef::Measure(measure),
                    ..
                } = x.kind
                else {
                    return error_value(v.span);
                };
                Value {
                    span: v.span,
                    ty: Type::SortKey,
                    kind: ValueKind::SortKey {
                        measure,
                        name: name.name.clone(),
                        descending: *direction == ast::Direction::Descending,
                    },
                }
            }
            (Ty::PartSpec, ast::ValueKind::PartSpec { name, min, max }) => {
                let mut length = |q: &ast::Quantity| {
                    if q.unit != Unit::Nt {
                        self.error(
                            codes::WRONG_DIMENSION,
                            q.span,
                            format!(
                                "the length of part `{}` is in `nt`, found `{}`",
                                name.name,
                                q.unit.as_str()
                            ),
                        );
                        return None;
                    }
                    self.int(&q.number).map(|v| v as u64)
                };
                let lo = length(min);
                let hi = match max {
                    Some(q) => length(q),
                    None => lo,
                };
                let (Some(lo), Some(hi)) = (lo, hi) else {
                    return error_value(v.span);
                };
                if lo > hi {
                    self.error(
                        codes::REVERSED_RANGE,
                        v.span,
                        format!(
                            "the length range of part `{}` is reversed: {lo} nt is above {hi} nt",
                            name.name
                        ),
                    );
                    return error_value(v.span);
                }
                Value {
                    span: v.span,
                    ty: Type::PartSpec,
                    kind: ValueKind::PartSpec {
                        name: name.name.clone(),
                        len: Len { min: lo, max: hi },
                    },
                }
            }
            (Ty::Call(names), _) => {
                let Some(ast::ExprKind::Call(c)) = expr.map(|e| &e.kind) else {
                    return self.mismatch(v, ty, what);
                };
                if c.plugin.is_some() {
                    self.extern_misplaced(c);
                    return error_value(v.span);
                }
                match builtins::lookup(&c.name.name) {
                    Some(sig) if names.contains(&sig.name) => {
                        let call = self.call(c.name.span, &c.args, c.span, sig);
                        Self::of_expr(plain(
                            v.span,
                            Type::Call(sig.name),
                            ExprKind::Call(Box::new(call)),
                        ))
                    }
                    Some(sig) if sig.kind == Kind::Measurement => {
                        self.measurement_call(sig, c.name.span);
                        error_value(v.span)
                    }
                    Some(sig) => {
                        self.wrong_call(sig, c.name.span, ty, what);
                        error_value(v.span)
                    }
                    None => {
                        self.unknown(
                            codes::UNKNOWN_FUNCTION,
                            c.name.span,
                            "function",
                            &c.name.name,
                            names,
                            false,
                        );
                        error_value(v.span)
                    }
                }
            }
            (Ty::Target, _) => {
                let (n, quoted) = match expr.map(|e| &e.kind) {
                    Some(ast::ExprKind::Name(n)) => (n.as_str(), false),
                    Some(ast::ExprKind::Str(s)) => (s.as_str(), true),
                    _ => return self.mismatch(v, ty, what),
                };
                if !self.targets.iter().any(|t| t.name == n) {
                    let names: Vec<String> = self.targets.iter().map(|t| t.name.clone()).collect();
                    let names: Vec<&str> = names.iter().map(String::as_str).collect();
                    self.unknown(codes::UNKNOWN_TARGET, v.span, "target", n, &names, quoted);
                    return error_value(v.span);
                }
                Self::of_expr(plain(v.span, Type::Str, ExprKind::Str(n.to_string())))
            }
            (Ty::Name, _) => match expr.map(|e| &e.kind) {
                Some(ast::ExprKind::Name(n)) | Some(ast::ExprKind::Str(n)) => {
                    Self::of_expr(plain(v.span, Type::Str, ExprKind::Str(n.clone())))
                }
                _ => self.mismatch(v, ty, what),
            },
            (Ty::ConstSeq, _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                // A list column (`seq[n]`) is read whole: every element is a subject.
                let x = self.expr(e, matches!(e.kind, ast::ExprKind::Str(_)));
                let constant = match (&x.kind, &x.ty) {
                    (ExprKind::Seq(_), _) | (ExprKind::Error, _) | (_, Type::Error) => true,
                    (ExprKind::Cell { .. }, Type::Seq) => true,
                    (ExprKind::Cell { .. }, Type::List(elem, _)) => **elem == Type::Seq,
                    _ => false,
                };
                if !constant {
                    // One element of a list column is a constant of the target too; what is
                    // missing is a way to name it, so the reason differs.
                    let element = matches!(
                        &x.kind,
                        ExprKind::Element(list, _) if matches!(list.kind, ExprKind::Cell { .. })
                    );
                    // A design-level oligo is a constant too, but a subject is read from
                    // cells and literals only (`upl.md` 21.7).
                    let design = match &x.kind {
                        ExprKind::Ref {
                            decl: DeclRef::Sequence(i),
                            ..
                        } => self.a_seqs.get(*i).is_some_and(|s| s.1.per.is_some()),
                        _ => false,
                    };
                    let reason = if design {
                        "a design-level oligo cannot be a subject in this version; write its \
                         sequence as a literal here, or keep it in a `seq` column of a table \
                         and build the oligo from that column"
                    } else if element {
                        "one element of a list column cannot be named as a subject in this \
                         version: a `seq[n]` column is read whole (`TABLE.column`, every element \
                         a subject); give the sequence a `seq` column of its own"
                    } else {
                        "a subject never depends on the candidate"
                    };
                    self.error(
                        codes::SUBJECT_NOT_CONSTANT,
                        e.span,
                        format!(
                            "the sequence of a subject is one constant per target: a sequence \
                             literal or a `seq` column of a table (`TABLE.column`), found `{}`; \
                             {reason}",
                            x.text()
                        ),
                    );
                    return error_value(v.span);
                }
                Self::of_expr(x)
            }
            (Ty::ModName, _) => {
                let Some(e) = expr else {
                    return self.mismatch(v, ty, what);
                };
                let x = match &e.kind {
                    ast::ExprKind::Str(s) => plain(v.span, Type::Str, ExprKind::Str(s.clone())),
                    ast::ExprKind::Field { .. } => {
                        let outer = std::mem::replace(&mut self.mod_name, true);
                        let x = self.expr(e, false);
                        self.mod_name = outer;
                        x
                    }
                    _ => return self.mismatch(v, ty, what),
                };
                match (&x.kind, &x.ty) {
                    (ExprKind::Error, _) | (_, Type::Error) => return error_value(v.span),
                    (ExprKind::Str(_) | ExprKind::Cell { .. }, Type::Str) => {}
                    _ => return self.mismatch(v, ty, what),
                }
                let names: Vec<(Option<String>, String)> = match &x.kind {
                    ExprKind::Str(s) => vec![(None, s.clone())],
                    ExprKind::Cell { table, column, .. } => self.tables[*table]
                        .rows
                        .iter()
                        .filter_map(|r| match r.cells.get(*column) {
                            Some(hir::Cell::Text(s)) => Some((Some(r.name.clone()), s.clone())),
                            _ => None,
                        })
                        .collect(),
                    _ => Vec::new(),
                };
                for (row, s) in names {
                    let problem = if s.is_empty() {
                        Some("is empty")
                    } else if s.trim() != s {
                        Some("begins or ends with a space")
                    } else if s.chars().any(char::is_control) {
                        Some("holds a tab or another control character")
                    } else {
                        None
                    };
                    if let Some(problem) = problem {
                        let which = match row {
                            Some(row) => format!(" (row `{row}` of `{}`)", x.text()),
                            None => String::new(),
                        };
                        self.error(
                            codes::MODIFICATION_NAME,
                            e.span,
                            format!(
                                "the name of a modification {problem}{which}; it is written into the table as it stands"
                            ),
                        );
                        break;
                    }
                }
                Self::of_expr(x)
            }
            (Ty::Either(a, b), kind) => {
                fn fits(t: &Ty, kind: &ast::ValueKind, named: bool) -> bool {
                    match (t, kind) {
                        (Ty::Enum(_) | Ty::Measure(_), _) => named,
                        (Ty::List(_), ast::ValueKind::List(_)) => true,
                        (Ty::SortKey, ast::ValueKind::SortKey { .. }) => true,
                        (Ty::Call(_), ast::ValueKind::Expr(e)) => {
                            matches!(e.kind, ast::ExprKind::Call(_))
                        }
                        // A position of a modification: one int, a list or a rule.
                        (Ty::Int, ast::ValueKind::Expr(e)) => {
                            !matches!(e.kind, ast::ExprKind::Call(_))
                        }
                        (Ty::Either(a, b), _) => fits(a, kind, named) || fits(b, kind, named),
                        _ => false,
                    }
                }
                // A bare word where words and calls are both accepted: an unknown word is
                // answered with everything the argument takes, the calls included.
                if let (Ty::Enum(words), Ty::Call(calls), Some(n)) = (a, b, name) {
                    if !words.contains(&n) {
                        let calls: Vec<String> =
                            calls.iter().map(|c| format!("{c}(...)")).collect();
                        let mut all: Vec<&str> = words.to_vec();
                        all.extend(calls.iter().map(String::as_str));
                        let what = format!("value of `{what}`");
                        self.unknown(codes::UNKNOWN_WORD, v.span, &what, n, &all, false);
                        return error_value(v.span);
                    }
                }
                // A call that neither alternative takes: answered with both alternatives.
                if let Some(ast::ExprKind::Call(c)) = expr.map(|e| &e.kind) {
                    let listed = |t: &Ty| matches!(t, Ty::Call(names) if names.contains(&c.name.name.as_str()));
                    let other = builtins::lookup(&c.name.name)
                        .filter(|sig| sig.kind != Kind::Measurement && c.plugin.is_none());
                    if let (Some(sig), false) = (other, listed(a) || listed(b)) {
                        if matches!(a, Ty::Call(_)) || matches!(b, Ty::Call(_)) {
                            self.wrong_call(sig, c.name.span, ty, what);
                            return error_value(v.span);
                        }
                    }
                }
                if fits(a, kind, name.is_some()) {
                    self.value(v, a, what)
                } else if fits(b, kind, name.is_some()) {
                    self.value(v, b, what)
                } else {
                    self.mismatch(v, ty, what)
                }
            }
            _ => self.mismatch(v, ty, what),
        }
    }

    fn reversed(&mut self, lo: &Expr, hi: &Expr, span: Span) {
        if let (Some(a), Some(b)) = (lo.constant(), hi.constant()) {
            if a > b && lo.ty == hi.ty {
                self.error(
                    codes::REVERSED_RANGE,
                    span,
                    format!(
                        "the range is reversed: `{}` is above `{}`",
                        lo.text(),
                        hi.text()
                    ),
                );
            }
        }
    }

    /// Reports a scalar of the wrong type or unit for `want`.
    pub(crate) fn coerce(&mut self, e: &Expr, want: &Type, what: &str) {
        let literal = e.literal();
        let percent = matches!(
            literal.map(|l| &l.kind),
            Some(ExprKind::Quantity {
                unit: Unit::Percent,
                ..
            })
        );
        match (want, &e.ty) {
            (_, Type::Error) | (Type::Float, Type::Int | Type::Float) | (Type::Int, Type::Int) => {}
            (Type::Quantity(d), Type::Quantity(x)) if d == x => {}
            (Type::Quantity(d), Type::Quantity(x)) => self.error(
                codes::WRONG_DIMENSION,
                e.span,
                format!(
                    "`{what}` is a {}, but `{}` is a {}",
                    d.name(),
                    e.text(),
                    x.name()
                ),
            ),
            (Type::Quantity(d), Type::Int | Type::Float) => self.missing_unit(e, *d, what),
            (Type::Int | Type::Float, Type::Quantity(_)) => {
                let mut d = Diagnostic::error(
                    codes::UNEXPECTED_UNIT,
                    e.span,
                    format!(
                        "`{what}` is a plain {want}, not a quantity: remove the unit of `{}`",
                        e.text()
                    ),
                );
                if let Some(ExprKind::Quantity { number, .. }) = literal.map(|l| &l.kind) {
                    d = d.with_fix(literal.map_or(e.span, |l| l.span), number.clone());
                }
                self.diags.push(d);
            }
            (Type::Int, Type::Float) if percent => self.error(
                codes::TYPE_MISMATCH,
                e.span,
                format!("`{what}` is an int (a count); `{}` is a fraction", e.text()),
            ),
            _ => self.error(
                codes::TYPE_MISMATCH,
                e.span,
                format!("`{what}` takes {}, found {}", article(want), article(&e.ty)),
            ),
        }
    }

    /// A bare number where a quantity of dimension `d` is expected.
    fn missing_unit(&mut self, e: &Expr, d: Dim, what: &str) {
        let Some(literal) = e.literal() else {
            self.error(
                codes::TYPE_MISMATCH,
                e.span,
                format!("`{what}` is a {}, found {}", d.name(), article(&e.ty)),
            );
            return;
        };
        if matches!(literal.kind, ExprKind::Quantity { .. }) {
            self.error(
                codes::WRONG_DIMENSION,
                e.span,
                format!(
                    "`{what}` is a {}; `%` is a fraction, not a unit of {}",
                    d.name(),
                    d.name()
                ),
            );
            return;
        }
        let units: Vec<&str> = d.units().iter().map(|u| u.as_str()).collect();
        let mut diag = Diagnostic::error(
            codes::MISSING_UNIT,
            e.span,
            format!(
                "`{what}` is a {}: `{}` needs a unit (`{}`)",
                d.name(),
                e.text(),
                units.join("`, `")
            ),
        );
        if let [unit] = units[..] {
            diag = diag.with_fix(Span::at(literal.span.end), format!(" {unit}"));
        }
        self.diags.push(diag);
    }

    // -----------------------------------------------------------------------------------------
    // Names

    /// Resolves a name of the protocol namespace and marks it as used.
    fn lookup(&mut self, name: &str, span: Span) -> Option<DeclRef> {
        match self.names.get(name) {
            Some((decl, _)) => {
                self.used.insert(*decl);
                Some(*decl)
            }
            None if self.template_named(name).is_some() => {
                self.error(
                    codes::TEMPLATE_NOT_CALLED,
                    span,
                    format!(
                        "`{name}` is a template; it has a value only when it is called: `{name}(...)`"
                    ),
                );
                None
            }
            None => {
                let mut names = self.decl_names(|_| true);
                names.push("index");
                self.unknown(codes::UNKNOWN_NAME, span, "name", name, &names, false);
                None
            }
        }
    }

    fn wrong_kind(&mut self, name: &str, decl: DeclRef, span: Span, expected: &str) {
        let what = self.describe(decl);
        self.error(
            codes::WRONG_NAME_KIND,
            span,
            format!("`{name}` is {what}; {expected} is expected here"),
        );
        if let Some((_, declared)) = self.names.get(name).copied() {
            self.label(declared, "declared here");
        }
    }

    /// Records a read for the dependency lists and applies the selection rule (check 21).
    fn read(&mut self, decl: DeclRef, index_dependent: bool, name: &str, span: Span) {
        if let Some(d) = self.deps.last_mut() {
            if !d.reads.contains(&decl) {
                d.reads.push(decl);
            }
            d.index |= index_dependent;
        }
        // U-Probe reads such a value under provisional numbering (`check_dialect`).
        if index_dependent && self.ctx.pre_selection && !self.python {
            self.error(
                codes::INDEX_DEPENDENT,
                span,
                format!(
                    "`{name}` depends on `index`, which exists only after selection; `require` and select steps cannot read it"
                ),
            );
            if let Some((_, declared)) = self.names.get(name).copied() {
                self.label(declared, "declared here");
            }
        }
    }

    fn seq_ref(&mut self, i: usize, name: &str, span: Span) -> Expr {
        let Some(s) = self.ensure_seq(i, span) else {
            return Expr::error(span);
        };
        let (len, index_dependent, sense) = (s.len, s.index_dependent, s.expr.sense);
        let ty = if s.expr.ty == Type::Seq {
            Type::Seq
        } else {
            Type::Error
        };
        self.read(DeclRef::Sequence(i), index_dependent, name, span);
        Expr {
            span,
            ty,
            len,
            index_dependent,
            sense,
            kind: ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                name: name.to_string(),
            },
        }
    }

    /// A name that must be a measurement of the given kind.
    pub(crate) fn measure_ref(&mut self, name: &str, span: Span, of: MeasureOf) -> Expr {
        let i = match self.lookup(name, span) {
            Some(DeclRef::Measure(i)) => i,
            Some(decl) => {
                let hint = if self.ctx.cond {
                    "a measurement (`measure NAME = ...`)"
                } else {
                    "the name of a measurement"
                };
                self.wrong_kind(name, decl, span, hint);
                return Expr::error(span);
            }
            None => return Expr::error(span),
        };
        let Some(m) = self.ensure_measure(i, span) else {
            return Expr::error(span);
        };
        let (ty, index_dependent, function, declared) =
            (m.ty.clone(), m.index_dependent, m.call.name, m.span);
        self.read(DeclRef::Measure(i), index_dependent, name, span);
        let wrong = match of {
            MeasureOf::Any => None,
            MeasureOf::Numeric if ty.is_numeric() || ty == Type::Error => None,
            MeasureOf::Numeric => Some(format!(
                "a numeric measurement is needed, but `{name}` is a {ty}"
            )),
            MeasureOf::Function(f) if f == function || function.is_empty() => None,
            MeasureOf::Function(f) => Some(format!(
                "a `{f}` measurement is needed, but `{name}` is declared with `{function}`"
            )),
            MeasureOf::Functions(fs) if fs.contains(&function) || function.is_empty() => None,
            MeasureOf::Functions(fs) => Some(format!(
                "a `{}` measurement is needed, but `{name}` is declared with `{function}`",
                fs.join("` or `")
            )),
        };
        if let Some(message) = wrong {
            self.error(codes::STEP_MEASUREMENT, span, message);
            self.label(declared, "declared here");
            return Expr::error(span);
        }
        plain(
            span,
            Type::Measurement(Box::new(ty)),
            ExprKind::Ref {
                decl: DeclRef::Measure(i),
                name: name.to_string(),
            },
        )
    }

    fn measurement_call(&mut self, sig: &Sig, span: Span) {
        self.error(
            codes::MEASUREMENT_OUTSIDE_MEASURE,
            span,
            format!(
                "`{0}` is a measurement function and is called only in `measure`: declare `measure NAME = {0}(...)` and use `NAME` here",
                sig.name
            ),
        );
    }

    // -----------------------------------------------------------------------------------------
    // Expressions

    /// Checks an expression. `seq` says a sequence is expected, so a string is a sequence literal.
    pub fn expr(&mut self, e: &ast::Expr, seq: bool) -> Expr {
        let span = e.span;
        // In a template body a name is a parameter or a loop variable of the body.
        match &e.kind {
            ast::ExprKind::Name(n) => {
                if let Some(x) = self.template_name(n, span) {
                    return x;
                }
            }
            ast::ExprKind::Site if !self.frames.is_empty() => {
                return self.not_a_parameter("`site`", span);
            }
            _ => {}
        }
        match &e.kind {
            ast::ExprKind::Name(n) if n == "index" => {
                if !self.ctx.allow_index {
                    self.error(
                        codes::INDEX_MISUSE,
                        span,
                        "`index` is the number of the unit after selection; it may be used only in a `part` or `oligo`",
                    );
                    return Expr::error(span);
                }
                if let Some(d) = self.deps.last_mut() {
                    d.index = true;
                }
                Expr {
                    index_dependent: true,
                    ..plain(span, Type::Int, ExprKind::Index)
                }
            }
            ast::ExprKind::Name(n) if self.loop_vars.iter().any(|(v, _)| v == n) => {
                match self
                    .loop_vars
                    .iter()
                    .rev()
                    .find(|(v, _)| v == n)
                    .and_then(|(_, value)| *value)
                {
                    Some(value) => plain(span, Type::Int, ExprKind::Int(value, value.to_string())),
                    // The bounds are parameters of the template being declared.
                    None => plain(span, Type::Int, ExprKind::Word(n.clone())),
                }
            }
            ast::ExprKind::Name(n) => {
                if self.ctx.cond {
                    return self.measure_ref(n, span, MeasureOf::Any);
                }
                match self.lookup(n, span) {
                    None => Expr::error(span),
                    Some(DeclRef::Sequence(i)) => self.seq_ref(i, n, span),
                    Some(DeclRef::Measure(_)) => self.measure_ref(n, span, MeasureOf::Any),
                    Some(decl) => {
                        let ty = match decl {
                            DeclRef::Table(_) => Type::Table,
                            DeclRef::Conditions(_) => Type::Conditions,
                            _ => Type::Sample,
                        };
                        plain(
                            span,
                            ty,
                            ExprKind::Ref {
                                decl,
                                name: n.clone(),
                            },
                        )
                    }
                }
            }
            ast::ExprKind::Site => match &self.site {
                Some(site) => Expr {
                    len: Some(site.len),
                    sense: true,
                    ..plain(span, Type::Seq, ExprKind::Site)
                },
                None => Expr::error(span),
            },
            ast::ExprKind::Call(c) => self.call_expr(c, span),
            ast::ExprKind::Str(s) if seq => match self.seq_literal(s, span) {
                Some(len) => Expr {
                    len: Some(len),
                    ..plain(span, Type::Seq, ExprKind::Seq(s.clone()))
                },
                None => Expr::error(span),
            },
            ast::ExprKind::Str(s) => plain(span, Type::Str, ExprKind::Str(s.clone())),
            ast::ExprKind::Number(n) if n.float => match n.text.replace('_', "").parse::<f64>() {
                Ok(v) => plain(span, Type::Float, ExprKind::Float(v, n.text.clone())),
                Err(_) => Expr::error(span),
            },
            ast::ExprKind::Number(n) => match self.int(n) {
                Some(v) => plain(span, Type::Int, ExprKind::Int(v, n.text.clone())),
                None => Expr::error(span),
            },
            ast::ExprKind::Quantity(q) => {
                let Some(v) = builtins::to_base(&q.number.text, q.unit) else {
                    return Expr::error(span);
                };
                let ty = Dim::of(q.unit).map_or(Type::Float, Type::Quantity);
                plain(
                    span,
                    ty,
                    ExprKind::Quantity {
                        value: v,
                        number: q.number.text.clone(),
                        unit: q.unit,
                    },
                )
            }
            ast::ExprKind::Paren(inner) => Expr {
                span,
                ..self.expr(inner, seq)
            },
            ast::ExprKind::Neg(inner) => {
                let x = self.expr(inner, false);
                if !(x.ty.is_numeric() || x.ty == Type::Error) {
                    self.error(
                        codes::OPERAND_TYPE,
                        inner.span,
                        format!(
                            "`-` negates a number or a quantity, found {}",
                            article(&x.ty)
                        ),
                    );
                    return Expr::error(span);
                }
                Expr {
                    index_dependent: x.index_dependent,
                    ..plain(span, x.ty.clone(), ExprKind::Neg(Box::new(x)))
                }
            }
            ast::ExprKind::Add { lhs, rhs } => {
                let l = self.expr(lhs, seq);
                let r = self.expr(rhs, seq || l.ty == Type::Seq);
                let (ty, len) = match (&l.ty, &r.ty) {
                    (Type::Error, _) | (_, Type::Error) => (Type::Error, None),
                    (Type::Seq, Type::Seq) => (Type::Seq, l.len.zip(r.len).map(|(a, b)| a.plus(b))),
                    (Type::Int, Type::Int) => (Type::Int, None),
                    _ => {
                        let at = if matches!(l.ty, Type::Seq | Type::Int) {
                            r.span
                        } else {
                            l.span
                        };
                        self.error(
                            codes::OPERAND_TYPE,
                            at,
                            format!(
                                "`+` joins two sequences or adds two ints, found {} + {}",
                                article(&l.ty),
                                article(&r.ty)
                            ),
                        );
                        (Type::Error, None)
                    }
                };
                Expr {
                    span,
                    ty,
                    len,
                    index_dependent: l.index_dependent || r.index_dependent,
                    sense: false,
                    kind: ExprKind::Add(Box::new(l), Box::new(r)),
                }
            }
            ast::ExprKind::Binary { op, lhs, rhs } => {
                // Checked for their own errors; the operation itself has no meaning here.
                self.expr(lhs, false);
                self.expr(rhs, false);
                self.error(
                    codes::ARITH_PLACE,
                    span,
                    format!(
                        "`{}` is arithmetic on measurements and is written only in a \
                         `measure` expression: `measure NAME = a {0} b`",
                        op.as_str()
                    ),
                );
                Expr::error(span)
            }
            ast::ExprKind::Count(_) => {
                self.error(
                    codes::ARITH_PLACE,
                    span,
                    "`count(...)` is an operand of a `measure` expression",
                );
                Expr::error(span)
            }
            ast::ExprKind::Field { base, name } => self.field(base, name, span),
            ast::ExprKind::Index { base, index } => {
                let b = self.expr(base, false);
                let i = self.expr(index, false);
                let Type::List(elem, count) = &b.ty else {
                    if b.ty != Type::Error {
                        let hint = if b.ty == Type::Seq {
                            "; to take bases of a sequence write a slice, `s[a .. b]`"
                        } else {
                            ""
                        };
                        self.error(
                            codes::TYPE_MISMATCH,
                            span,
                            format!(
                                "`[i]` takes an element of a list, but this is {}{hint}",
                                article(&b.ty)
                            ),
                        );
                    }
                    return Expr::error(span);
                };
                let mut position = 0;
                if i.index_dependent {
                    let fixed = format!("cycle({}, {})", b.text(), i.text());
                    self.diags.push(
                        Diagnostic::error(
                            codes::INDEX_NEEDS_CYCLE,
                            span,
                            format!(
                                "a list element chosen by `index` must use `cycle`, which wraps round the list: `{fixed}`"
                            ),
                        )
                        .with_fix(span, fixed),
                    );
                } else if !matches!(i.ty, Type::Int | Type::Error) {
                    self.error(
                        codes::TYPE_MISMATCH,
                        index.span,
                        format!("a list index is an int, found {}", article(&i.ty)),
                    );
                } else if i.ty == Type::Int {
                    match (i.constant(), count) {
                        (Some(v), Some(n)) if v < 1.0 || v > *n as f64 => self.error(
                            codes::LIST_INDEX,
                            index.span,
                            format!(
                                "element {v} is outside the list: `{}` has elements 1 .. {n}",
                                b.text()
                            ),
                        ),
                        (Some(v), _) => position = v as i64,
                        (None, _) => self.error(
                            codes::LIST_INDEX,
                            index.span,
                            "a list index must be a constant int",
                        ),
                    }
                }
                Expr {
                    span,
                    ty: (**elem).clone(),
                    len: b.len,
                    index_dependent: b.index_dependent,
                    sense: false,
                    kind: ExprKind::Element(Box::new(b), position),
                }
            }
            ast::ExprKind::Slice { base, start, end } => self.slice(base, start, end, span),
            ast::ExprKind::If {
                cond,
                then,
                otherwise,
            } => self.if_expr(cond, then, otherwise, span, seq),
            ast::ExprKind::Join {
                var,
                low,
                high,
                body,
            } => self.join(var, low, high, body, span),
        }
    }

    // -----------------------------------------------------------------------------------------
    // Conditionals and compile-time repetition (`upl.md` section 19)

    /// A value chosen per candidate by a conditional or `mod` where one constant, a table
    /// column or a measurement is needed.
    fn conditional_place(&mut self, x: &Expr, what: &str) {
        if x.ty != Type::Error && x.per_candidate() {
            self.error(
                codes::CONDITIONAL_PLACE,
                x.span,
                format!(
                    "{what} cannot be chosen per candidate: `{}` is not a constant; a conditional or `mod` over `index`, a table column or a measurement is written inside a `part` or `oligo`",
                    x.text()
                ),
            );
        }
    }

    fn if_expr(
        &mut self,
        cond: &ast::Cond,
        then: &ast::Expr,
        otherwise: &ast::Expr,
        span: Span,
        seq: bool,
    ) -> Expr {
        let c = self.if_cond(cond);
        let a = self.expr(then, seq);
        let b = self.expr(otherwise, seq || a.ty == Type::Seq);
        let ty = match (&a.ty, &b.ty) {
            (Type::Error, _) | (_, Type::Error) => Type::Error,
            (Type::Seq, Type::Seq) => Type::Seq,
            (Type::Int, Type::Int) => Type::Int,
            (x, y) => {
                let at = if matches!(x, Type::Seq | Type::Int) {
                    otherwise.span
                } else {
                    then.span
                };
                self.error(
                    codes::IF_BRANCHES,
                    at,
                    format!(
                        "the branches of a conditional are two sequences or two ints, found {} and {}",
                        article(x),
                        article(y)
                    ),
                );
                self.label(then.span, "the `then` branch");
                Type::Error
            }
        };
        // A constant condition decides the length; otherwise it is the range of the two.
        let len = match (ty == Type::Seq, c.constant()) {
            (false, _) => None,
            (true, Some(true)) => a.len,
            (true, Some(false)) => b.len,
            (true, None) => a.len.zip(b.len).map(|(x, y)| x.union(y)),
        };
        let reads_index = |c: &hir::Cond| {
            let mut found = false;
            c.each_expr(&mut |e| found |= e.index_dependent);
            found
        };
        Expr {
            span,
            ty,
            len,
            index_dependent: reads_index(&c) || a.index_dependent || b.index_dependent,
            sense: a.sense && b.sense,
            kind: ExprKind::If(Box::new(c), Box::new(a), Box::new(b)),
        }
    }

    /// The condition of `if`: `and`, `or`, `not` over comparisons of two ints (`index`, int
    /// table columns, loop variables, `mod`, constants) and comparisons with a measurement
    /// on the left, as in `require`.
    fn if_cond(&mut self, c: &ast::Cond) -> hir::Cond {
        match &c.kind {
            ast::CondKind::Or { lhs, rhs } => {
                hir::Cond::Or(Box::new(self.if_cond(lhs)), Box::new(self.if_cond(rhs)))
            }
            ast::CondKind::And { lhs, rhs } => {
                hir::Cond::And(Box::new(self.if_cond(lhs)), Box::new(self.if_cond(rhs)))
            }
            ast::CondKind::Not(inner) => hir::Cond::Not(Box::new(self.if_cond(inner))),
            ast::CondKind::Paren(inner) => self.if_cond(inner),
            ast::CondKind::Expr(e) => {
                let x = self.expr(e, false);
                match &x.ty {
                    Type::Error => {}
                    Type::Measurement(t) if matches!(**t, Type::Bool | Type::Error) => {
                        self.if_measurement(&x)
                    }
                    // A `bool` parameter of the template being declared.
                    Type::Bool if self.defining() => {}
                    ty => self.error(
                        codes::IF_CONDITION,
                        e.span,
                        format!(
                            "the condition of `if` is a comparison or a bool measurement, but `{}` is {}",
                            x.text(),
                            article(ty.scalar())
                        ),
                    ),
                }
                hir::Cond::Test(x)
            }
            ast::CondKind::Compare { lhs, op, rhs } => {
                let l = self.expr(lhs, false);
                let r = self.expr(rhs, false);
                self.if_comparable(&l, &[&r]);
                hir::Cond::Compare(l, *op, r)
            }
            ast::CondKind::In { value, low, high } => {
                let v = self.expr(value, false);
                let lo = self.expr(low, false);
                let hi = self.expr(high, false);
                self.if_comparable(&v, &[&lo, &hi]);
                self.reversed(&lo, &hi, low.span.to(high.span));
                hir::Cond::In(v, lo, hi)
            }
        }
    }

    /// A measurement read by the condition of `if` exists before selection.
    fn if_measurement(&mut self, x: &Expr) {
        let ExprKind::Ref {
            decl: DeclRef::Measure(i),
            name,
        } = &x.kind
        else {
            return;
        };
        let Some(m) = self.ensure_measure(*i, x.span) else {
            return;
        };
        if m.index_dependent {
            let declared = m.span;
            self.error(
                codes::IF_INDEX_MEASUREMENT,
                x.span,
                format!(
                    "the condition of `if` cannot read `{name}`: it is measured on a sequence that depends on `index`, so it exists only after the sequences are built"
                ),
            );
            self.label(declared, "declared here");
        }
    }

    /// The sides of a comparison in the condition of `if`.
    fn if_comparable(&mut self, l: &Expr, rest: &[&Expr]) {
        if l.ty == Type::Error || rest.iter().any(|r| r.ty == Type::Error) {
            return;
        }
        // In a template declaration a parameter may stand for a measurement: the types are
        // compared here, the kind of comparison at each call.
        if self.defining() {
            for r in rest {
                self.comparable(l, r);
            }
            return;
        }
        if matches!(l.ty, Type::Measurement(_)) {
            self.if_measurement(l);
            for r in rest {
                if matches!(r.ty, Type::Measurement(_)) {
                    self.if_measurement(r);
                } else if r.constant().is_none() && !matches!(r.kind, ExprKind::Cell { .. }) {
                    self.error(
                        codes::IF_CONDITION,
                        r.span,
                        format!(
                            "`{}` is compared with a constant, a table column or another measurement, not with `{}`",
                            l.text(),
                            r.text()
                        ),
                    );
                    continue;
                }
                self.comparable(l, r);
            }
            return;
        }
        for side in std::iter::once(&l).chain(rest) {
            if let Type::Measurement(_) = side.ty {
                self.error(
                    codes::IF_CONDITION,
                    side.span,
                    format!(
                        "a measurement stands on the left of a comparison: write `{} ...` first",
                        side.text()
                    ),
                );
                return;
            }
        }
        for side in std::iter::once(&l).chain(rest) {
            if side.ty != Type::Int {
                self.error(
                    codes::IF_CONDITION,
                    side.span,
                    format!(
                        "the condition of `if` compares two ints, or a measurement with a constant; `{}` is {}",
                        side.text(),
                        article(&side.ty)
                    ),
                );
                return;
            }
        }
    }

    /// The value of a compile-time int: literals, loop variables, `+`, `-`, `mod` and
    /// conditionals over them.
    fn compile_time(&mut self, e: &Expr, what: &str) -> Option<i64> {
        match (&e.ty, e.constant()) {
            (Type::Error, _) => None,
            (Type::Int, Some(v)) => Some(v as i64),
            // Computed from the parameters of the template being declared.
            (Type::Int, None) if self.defining() => None,
            _ => {
                self.error(
                    codes::NOT_COMPILE_TIME,
                    e.span,
                    format!(
                        "{what} is a constant int (a literal, a loop variable, or `+` of them), but `{}` is known only per target or per candidate",
                        e.text()
                    ),
                );
                None
            }
        }
    }

    /// Whether `count` more copies of an expression stay within [`MAX_COPIES`].
    fn copies(&mut self, count: u64, span: Span, what: &str) -> bool {
        let total = self.copies.saturating_mul(count);
        if total <= MAX_COPIES {
            return true;
        }
        let nested = if self.copies > 1 {
            format!(
                " ({} x {count} with the enclosing repetitions)",
                self.copies
            )
        } else {
            String::new()
        };
        self.error(
            codes::EXPANSION_LIMIT,
            span,
            format!("{what} makes {total} copies{nested}; the limit is {MAX_COPIES}"),
        );
        false
    }

    /// `join(for var in low .. high: body)`: the body once per value, concatenated. The
    /// result is the same expression as the hand-written `body(low) + ... + body(high)`.
    fn join(
        &mut self,
        var: &ast::Ident,
        low: &ast::Expr,
        high: &ast::Expr,
        body: &ast::Expr,
        span: Span,
    ) -> Expr {
        let lo = self.expr(low, false);
        let hi = self.expr(high, false);
        let bounds = (
            self.compile_time(&lo, "a bound of `for`"),
            self.compile_time(&hi, "a bound of `for`"),
        );
        let mut ok = true;
        if var.name == "index" || self.loop_vars.iter().any(|(v, _)| *v == var.name) {
            let what = if var.name == "index" {
                "the unit number `index`"
            } else {
                "the variable of an enclosing `for`"
            };
            self.error(
                codes::LOOP_VARIABLE,
                var.span,
                format!(
                    "the loop variable `{}` hides {what}; choose another name",
                    var.name
                ),
            );
            ok = false;
        } else if !self.frames.is_empty() {
            // A template body sees its parameters, not the names of a protocol.
            if let Some(declared) = self.template_parameter(&var.name) {
                self.error(
                    codes::LOOP_VARIABLE,
                    var.span,
                    format!(
                        "the loop variable `{}` hides a parameter of the template; choose another name",
                        var.name
                    ),
                );
                self.label(declared, "declared here");
                ok = false;
            }
        } else if let Some((decl, declared)) = self.names.get(var.name.as_str()).copied() {
            let what = self.describe(decl);
            self.error(
                codes::LOOP_VARIABLE,
                var.span,
                format!(
                    "the loop variable `{}` hides {what} of the protocol; choose another name",
                    var.name
                ),
            );
            self.label(declared, "declared here");
            ok = false;
        }
        let (Some(a), Some(b)) = bounds else {
            if self.defining() && ok && lo.ty == Type::Int && hi.ty == Type::Int {
                // The range is known at each call; here the body is checked for an unknown
                // value of the variable.
                self.loop_vars.push((var.name.clone(), None));
                let x = self.expr(body, true);
                self.loop_vars.pop();
                if !matches!(x.ty, Type::Seq | Type::Error) {
                    self.error(
                        codes::TYPE_MISMATCH,
                        body.span,
                        format!("the body of `join` is a sequence, found {}", article(&x.ty)),
                    );
                    return Expr::error(span);
                }
                return Expr {
                    span,
                    len: None,
                    ..x
                };
            }
            return Expr::error(span);
        };
        if a > b {
            self.error(
                codes::REVERSED_RANGE,
                low.span.to(high.span),
                format!(
                    "the range is reversed: `{a}` is above `{b}`; `for` needs at least one value"
                ),
            );
            return Expr::error(span);
        }
        let count = (b - a) as u64 + 1;
        if !self.copies(
            count,
            low.span.to(high.span),
            &format!("`for {} in {a} .. {b}`", var.name),
        ) || !ok
        {
            return Expr::error(span);
        }
        let outer = self.copies;
        self.copies = outer * count;
        self.peak = self.peak.max(self.copies);
        let before = self.diags.len();
        let mut out: Option<Expr> = None;
        let mut failed = false;
        for k in a..=b {
            self.loop_vars.push((var.name.clone(), Some(k)));
            // Defaults of the calls in the body are written out once, not once per copy.
            if k > a {
                self.in_default += 1;
            }
            let x = self.expr(body, true);
            if k > a {
                self.in_default -= 1;
            }
            self.loop_vars.pop();
            if !matches!(x.ty, Type::Seq | Type::Error) {
                self.error(
                    codes::TYPE_MISMATCH,
                    body.span,
                    format!("the body of `join` is a sequence, found {}", article(&x.ty)),
                );
                failed = true;
            }
            // The first value with a problem ends the expansion: one report, not one per value.
            failed |= x.ty == Type::Error || self.diags[before..].iter().any(|d| d.is_error());
            if failed {
                break;
            }
            out = Some(match out {
                None => Expr { span, ..x },
                Some(acc) => Expr {
                    span,
                    ty: Type::Seq,
                    len: acc.len.zip(x.len).map(|(l, r)| l.plus(r)),
                    index_dependent: acc.index_dependent || x.index_dependent,
                    sense: false,
                    kind: ExprKind::Add(Box::new(acc), Box::new(x)),
                },
            });
        }
        self.copies = outer;
        // One report per problem of the body, not one per copy.
        let mut seen: Vec<Diagnostic> = Vec::new();
        for d in self.diags.split_off(before) {
            if !seen.contains(&d) {
                seen.push(d);
            }
        }
        self.diags.extend(seen);
        match out {
            Some(e) if !failed => e,
            _ => Expr::error(span),
        }
    }

    fn call_expr(&mut self, c: &ast::Call, span: Span) -> Expr {
        if c.plugin.is_some() {
            self.extern_misplaced(c);
            return Expr::error(span);
        }
        let known = builtins::lookup(&c.name.name).filter(|sig| {
            !builtins::MOD_ONLY.contains(&sig.name) || self.template_named(sig.name).is_none()
        });
        let sig = match known {
            Some(sig) if sig.kind == Kind::SeqFn => sig,
            Some(sig) if sig.kind == Kind::Measurement => {
                self.measurement_call(sig, c.name.span);
                return Expr::error(span);
            }
            Some(sig) => {
                self.error(
                    codes::WRONG_CALL_KIND,
                    c.name.span,
                    format!(
                        "`{}` is {} and cannot be used in an expression",
                        sig.name,
                        sig.kind.describe()
                    ),
                );
                return Expr::error(span);
            }
            None => {
                if let Some(i) = self.template_named(&c.name.name) {
                    return self.template_call(c, span, i);
                }
                let mut names = builtins::names(&[Kind::SeqFn, Kind::Measurement]);
                names.extend(self.template_candidates());
                self.unknown(
                    codes::UNKNOWN_FUNCTION,
                    c.name.span,
                    "function",
                    &c.name.name,
                    &names,
                    false,
                );
                return Expr::error(span);
            }
        };
        if sig.name == "repeat" {
            return self.repeat(c, span, sig);
        }
        let call = self.call(c.name.span, &c.args, c.span, sig);
        let first = call.args.first().and_then(|a| a.value.expr());
        let index_dependent = call
            .args
            .iter()
            .any(|a| a.value.expr().is_some_and(|e| e.index_dependent));
        if sig.name == "mod" {
            let ok = match call.arg("n").and_then(|a| a.value.expr()).cloned() {
                Some(n) if n.ty == Type::Int => {
                    self.compile_time(&n, "the modulus of `mod`").is_some() || self.defining()
                }
                _ => false,
            };
            let int = call.arg("value").is_some_and(|a| a.value.ty == Type::Int);
            return Expr {
                index_dependent,
                ..plain(
                    span,
                    if ok && int { Type::Int } else { Type::Error },
                    ExprKind::Call(Box::new(call)),
                )
            };
        }
        if sig.name == "distinct" {
            self.distinct_call(&call);
        }
        let (ty, len) = match (sig.result, first) {
            (Res::Seq, Some(s)) if s.ty == Type::Seq => (Type::Seq, s.len),
            (Res::Element, Some(list)) => match &list.ty {
                Type::List(elem, _) => ((**elem).clone(), list.len),
                _ => (Type::Error, None),
            },
            _ => (Type::Error, None),
        };
        Expr {
            span,
            ty,
            len,
            index_dependent,
            sense: false,
            kind: ExprKind::Call(Box::new(call)),
        }
    }

    /// `repeat(s, n)`: `s` concatenated `n` times, `n` a compile-time int.
    fn repeat(&mut self, c: &ast::Call, span: Span, sig: &'static Sig) -> Expr {
        // The count first: it multiplies the copies of everything inside `s`.
        let count = c
            .args
            .args
            .iter()
            .enumerate()
            .find(|(i, a)| match &a.name {
                Some(n) => n.name == "n",
                None => *i == 1,
            })
            .and_then(|(_, a)| match &a.value.kind {
                ast::ValueKind::Expr(e) => Some(e),
                _ => None,
            });
        let before = self.diags.len();
        // The count is a parameter of the template being declared: known at each call.
        let mut unknown = false;
        let n = count.and_then(|e| {
            let x = self.expr(e, false);
            match x.ty {
                Type::Int => {
                    unknown = self.defining() && x.constant().is_none();
                    self.compile_time(&x, "the count of `repeat`")
                }
                _ => None,
            }
        });
        // `call` reports the count's type and bound; keep only what it does not.
        let own: Vec<Diagnostic> = self
            .diags
            .split_off(before)
            .into_iter()
            .filter(|d| d.code == codes::NOT_COMPILE_TIME)
            .collect();
        let known = n.filter(|n| *n >= 1).map(|n| n as u64);
        let within = match (known, count) {
            (Some(n), Some(e)) => self.copies(n, e.span, &format!("`repeat(..., {n})`")),
            _ => true,
        };
        let outer = self.copies;
        if let (Some(n), true) = (known, within) {
            self.copies *= n;
            self.peak = self.peak.max(self.copies);
        }
        let call = self.call(c.name.span, &c.args, c.span, sig);
        self.copies = outer;
        self.diags.extend(own);
        let s = call.args.first().and_then(|a| a.value.expr());
        let index_dependent = s.is_some_and(|s| s.index_dependent);
        let (ty, len) = match (s, known, within) {
            (Some(s), Some(n), true) if s.ty == Type::Seq => (
                Type::Seq,
                s.len.map(|l| Len {
                    min: l.min.saturating_mul(n),
                    max: l.max.saturating_mul(n),
                }),
            ),
            (Some(s), None, _) if unknown && s.ty == Type::Seq => (Type::Seq, None),
            _ => (Type::Error, None),
        };
        Expr {
            span,
            ty,
            len,
            index_dependent,
            sense: false,
            kind: ExprKind::Call(Box::new(call)),
        }
    }

    pub(crate) fn field(&mut self, base: &ast::Expr, name: &ast::Ident, span: Span) -> Expr {
        if !self.frames.is_empty() {
            // `site.part` and `table.column` are values of the protocol that calls.
            return match &base.kind {
                ast::ExprKind::Site => self.not_a_parameter(&format!("`site.{}`", name.name), span),
                ast::ExprKind::Name(t) if self.template_parameter(t).is_none() => {
                    self.not_a_parameter(&format!("`{t}.{}`", name.name), span)
                }
                _ => {
                    let b = self.expr(base, false);
                    if b.ty != Type::Error {
                        self.error(
                            codes::NO_SUCH_FIELD,
                            name.span,
                            format!(
                                "{} has no `.{}`; only `site.<part>` and `<table>.<column>` exist",
                                article(&b.ty),
                                name.name
                            ),
                        );
                    }
                    Expr::error(span)
                }
            };
        }
        if matches!(base.kind, ast::ExprKind::Site) {
            let Some(site) = &self.site else {
                return Expr::error(span);
            };
            return match site.parts.iter().position(|p| p.name == name.name) {
                Some(i) => Expr {
                    len: Some(site.parts[i].len),
                    sense: true,
                    ..plain(span, Type::Seq, ExprKind::SitePart(i, name.name.clone()))
                },
                None => {
                    let parts: Vec<String> = site.parts.iter().map(|p| p.name.clone()).collect();
                    let site_span = site.span;
                    let parts: Vec<&str> = parts.iter().map(String::as_str).collect();
                    self.unknown(
                        codes::UNKNOWN_SITE_PART,
                        name.span,
                        "site part",
                        &name.name,
                        &parts,
                        false,
                    );
                    if parts.is_empty() {
                        self.label(site_span, "the site declares no `parts:`");
                    }
                    Expr::error(span)
                }
            };
        }
        let table = match &base.kind {
            ast::ExprKind::Name(t) => match self.names.get(t.as_str()) {
                Some((DeclRef::Table(ti), _)) => Some((*ti, t)),
                _ => None,
            },
            _ => None,
        };
        let Some((ti, t)) = table else {
            let b = self.expr(base, false);
            if b.ty != Type::Error {
                let hint = if matches!(b.ty, Type::Measurement(_)) {
                    " (detail columns of a measurement are output only)"
                } else {
                    ""
                };
                self.error(
                    codes::NO_SUCH_FIELD,
                    name.span,
                    format!(
                        "{} has no `.{}`; only `site.<part>` and `<table>.<column>` exist{hint}",
                        article(&b.ty),
                        name.name
                    ),
                );
            }
            return Expr::error(span);
        };
        self.used.insert(DeclRef::Table(ti));
        self.read(DeclRef::Table(ti), false, t, base.span);
        let Some(ci) = self.tables[ti]
            .columns
            .iter()
            .position(|c| c.name == name.name)
        else {
            let columns: Vec<String> = self.tables[ti]
                .columns
                .iter()
                .map(|c| c.name.clone())
                .collect();
            let columns: Vec<&str> = columns.iter().map(String::as_str).collect();
            let what = format!("column of table `{t}`");
            self.unknown(
                codes::UNKNOWN_COLUMN,
                name.span,
                &what,
                &name.name,
                &columns,
                false,
            );
            let table_span = self.tables[ti].span;
            self.label(table_span, "the table is declared here");
            return Expr::error(span);
        };
        // The list `distinct` draws from in a table no target binds: the whole column, the
        // rows in order (`upl.md` 21.9). No row is read through a target (check 15).
        let seq_column = matches!(
            self.tables[ti].columns[ci].base,
            ast::BaseType::Seq | ast::BaseType::Component(_)
        );
        if self.design.pool && seq_column && self.bound_by_none(ti) {
            let column = &self.tables[ti].columns[ci];
            let total = self.tables[ti].rows.len() * column.count.unwrap_or(1);
            return Expr {
                len: column.len,
                ..plain(
                    span,
                    Type::List(Box::new(Type::Seq), Some(total)),
                    ExprKind::Cell {
                        table: ti,
                        column: ci,
                        text: format!("{t}.{}", name.name),
                    },
                )
            };
        }
        self.table_read(ti, span);
        // In the expression of an oligo built `per element of T.c`, `T.c` is the element.
        let element = match self.stack.last() {
            Some(DeclRef::Sequence(i)) => match self.a_seqs[*i].1.per.as_ref().map(|p| &p.level) {
                Some(ast::PerLevel::Element { table, column }) => {
                    table.name == *t && column.name == name.name
                }
                _ => false,
            },
            _ => false,
        };
        let column = &self.tables[ti].columns[ci];
        let base_ty = match column.base {
            ast::BaseType::Seq | ast::BaseType::Component(_) => Type::Seq,
            ast::BaseType::Int => Type::Int,
            ast::BaseType::Float => Type::Float,
            ast::BaseType::Quantity(unit) => Dim::of(unit).map_or(Type::Float, Type::Quantity),
            ast::BaseType::Text => Type::Str,
        };
        if column.base == ast::BaseType::Text && !self.mod_name {
            self.error(
                codes::TEXT_COLUMN,
                span,
                format!(
                    "`{t}.{}` is a `text` column: it is read only as the name of a modification, e.g. `fluorophore({t}.{})` in `modify`",
                    name.name, name.name
                ),
            );
            return Expr::error(span);
        }
        if column.count == Some(hir::ANY_LENGTH) && !self.ctx.arith {
            self.error(
                codes::OPEN_LIST,
                span,
                format!(
                    "`{t}.{0}` is a list of any length (`{1}[]`): its elements are read by \
                     `min(...)` or `max(...)` in a `measure` expression, e.g. \
                     `measure nearest = min(abs(position - {t}.{0}))`, and nowhere else. A \
                     list that is indexed or cycled states its length, `{1}[4]`",
                    name.name,
                    column.base.as_str()
                ),
            );
            return Expr::error(span);
        }
        let ty = match column.count {
            Some(hir::ANY_LENGTH) => Type::List(Box::new(base_ty), None),
            Some(n) if !element => Type::List(Box::new(base_ty), Some(n)),
            _ => base_ty,
        };
        Expr {
            len: column.len,
            ..plain(
                span,
                ty,
                ExprKind::Cell {
                    table: ti,
                    column: ci,
                    text: format!("{t}.{}", name.name),
                },
            )
        }
    }

    /// A slice position: a non-zero int literal, or an int column of a table (one value per
    /// row). Returns the position and its possible values with the row each comes from.
    fn slice_pos(&mut self, e: &ast::Expr) -> Option<SlicePos> {
        if let ast::ExprKind::Field { base, name } = &e.kind {
            let x = self.field(base, name, e.span);
            return self.cell_pos(&x, e.span);
        }
        // Inside `join` a position may be computed from the loop variable; in a template
        // body it may be a parameter, which stands for a constant or an int table column.
        let literal = match &e.kind {
            ast::ExprKind::Number(_) => true,
            ast::ExprKind::Neg(inner) => matches!(inner.kind, ast::ExprKind::Number(_)),
            _ => false,
        };
        if !literal && (!self.loop_vars.is_empty() || !self.frames.is_empty()) {
            let x = self.expr(e, false);
            return match (&x.ty, x.constant()) {
                (Type::Error, _) => None,
                (Type::Int, Some(v)) if v != 0.0 => Some(SlicePos::At(
                    hir::Pos::Lit(v as i64),
                    vec![(None, v as i64)],
                )),
                (Type::Int, None) if matches!(x.kind, ExprKind::Cell { .. }) => {
                    self.cell_pos(&x, e.span)
                }
                (Type::Int, None) if self.defining() => Some(SlicePos::Unknown),
                _ => {
                    self.error(codes::BAD_SLICE, e.span, SLICE_RULE);
                    None
                }
            };
        }
        let (negative, number) = match &e.kind {
            ast::ExprKind::Number(n) if !n.float => (false, Some(n)),
            ast::ExprKind::Neg(inner) => match &inner.kind {
                ast::ExprKind::Number(n) if !n.float => (true, Some(n)),
                _ => (true, None),
            },
            _ => (false, None),
        };
        let v = number.and_then(|n| self.int(n)).filter(|v| *v != 0);
        if v.is_none() {
            self.error(codes::BAD_SLICE, e.span, SLICE_RULE);
        }
        let v = v.map(|v| if negative { -v } else { v })?;
        Some(SlicePos::At(hir::Pos::Lit(v), vec![(None, v)]))
    }

    /// A slice position read from an int column of a table: one value per row.
    fn cell_pos(&mut self, x: &Expr, span: Span) -> Option<SlicePos> {
        let ExprKind::Cell {
            table,
            column,
            text,
        } = &x.kind
        else {
            if x.ty != Type::Error {
                self.error(codes::BAD_SLICE, span, SLICE_RULE);
            }
            return None;
        };
        if x.ty != Type::Int {
            self.error(
                codes::BAD_SLICE,
                span,
                format!("{SLICE_RULE}; `{text}` is {}", article(&x.ty)),
            );
            return None;
        }
        let t = &self.tables[*table];
        let values: Vec<(Option<usize>, i64)> = t
            .rows
            .iter()
            .enumerate()
            .filter_map(|(ri, r)| match r.cells.get(*column) {
                Some(hir::Cell::Int(v)) => Some((Some(ri), *v)),
                _ => None,
            })
            .collect();
        // A row with a wrong cell was reported with the table.
        if values.len() != t.rows.len() || values.is_empty() {
            return None;
        }
        if let Some((Some(ri), _)) = values.iter().find(|(_, v)| *v == 0) {
            let row = t.rows[*ri].name.clone();
            self.error(
                codes::BAD_SLICE,
                span,
                format!(
                    "`{text}` is 0 in row `{row}`; positions are 1-based and there is no position 0"
                ),
            );
            return None;
        }
        let pos = hir::Pos::Cell {
            table: *table,
            column: *column,
            text: text.clone(),
            min: values.iter().map(|(_, v)| *v).min().unwrap_or(0),
            max: values.iter().map(|(_, v)| *v).max().unwrap_or(0),
        };
        Some(SlicePos::At(pos, values))
    }

    fn slice(&mut self, base: &ast::Expr, start: &ast::Expr, end: &ast::Expr, span: Span) -> Expr {
        let b = self.expr(base, true);
        let (a, z) = (self.slice_pos(start), self.slice_pos(end));
        if b.ty != Type::Seq {
            if b.ty != Type::Error {
                let hint = if matches!(b.ty, Type::List(..)) {
                    "; an element of a list is `list[i]`"
                } else {
                    ""
                };
                self.error(
                    codes::TYPE_MISMATCH,
                    base.span,
                    format!(
                        "only a sequence can be sliced, but this is {}{hint}",
                        article(&b.ty)
                    ),
                );
            }
            return Expr::error(span);
        }
        let (Some(a), Some(z)) = (a, z) else {
            return Expr::error(span);
        };
        let (SlicePos::At(a, a_values), SlicePos::At(z, z_values)) = (a, z) else {
            // A position is a parameter of the template being declared: checked at each call.
            return Expr {
                span,
                ty: Type::Seq,
                len: None,
                index_dependent: b.index_dependent,
                sense: b.sense,
                kind: ExprKind::Slice(Box::new(b), hir::Pos::Lit(1), hir::Pos::Lit(-1)),
            };
        };
        let mut len = None;
        if let Some(l) = b.len {
            let clamp = |n: u64| i64::try_from(n).unwrap_or(i64::MAX / 4).min(i64::MAX / 4);
            let (min, max) = (clamp(l.min), clamp(l.max));
            let mut inside = true;
            for (values, e) in [(&a_values, start), (&z_values, end)] {
                if let Some((_, v)) = values.iter().find(|(_, v)| v.abs() > min) {
                    inside = false;
                    self.error(
                        codes::SLICE_BOUNDS,
                        e.span,
                        format!(
                            "position {v} is outside `{}`, whose {}length is {min} nt",
                            b.text(),
                            if min == max { "" } else { "minimum " }
                        ),
                    );
                }
            }
            if !inside {
                return Expr::error(span);
            }
            // Two columns of one table are read from the same row; otherwise every
            // combination can occur.
            let same_table = matches!(
                (&a, &z),
                (hir::Pos::Cell { table: t1, .. }, hir::Pos::Cell { table: t2, .. }) if t1 == t2
            );
            let mut range: Option<Len> = None;
            for (ra, va) in &a_values {
                for (rz, vz) in &z_values {
                    if same_table && ra != rz {
                        continue;
                    }
                    // Number of bases for the shortest and the longest base sequence.
                    let count = |n: i64| {
                        let from = if *va < 0 { n + va + 1 } else { *va };
                        let to = if *vz < 0 { n + vz + 1 } else { *vz };
                        to - from + 1
                    };
                    let (c1, c2) = (count(min), count(max));
                    if c1 < 1 || c2 < 1 {
                        self.error(
                            codes::BAD_SLICE,
                            start.span.to(end.span),
                            format!(
                                "the slice is empty or reversed: position {va} is after position {vz} in a sequence of {} nt",
                                if c1 < 1 { min } else { max }
                            ),
                        );
                        return Expr::error(span);
                    }
                    let one = Len {
                        min: c1.min(c2) as u64,
                        max: c1.max(c2) as u64,
                    };
                    range = Some(range.map_or(one, |r| r.union(one)));
                }
            }
            len = range;
        }
        Expr {
            span,
            ty: Type::Seq,
            len,
            index_dependent: b.index_dependent,
            sense: b.sense,
            kind: ExprKind::Slice(Box::new(b), a, z),
        }
    }

    // -----------------------------------------------------------------------------------------
    // Conditions

    pub fn cond(&mut self, c: &ast::Cond) -> hir::Cond {
        match &c.kind {
            ast::CondKind::Or { lhs, rhs } => {
                hir::Cond::Or(Box::new(self.cond(lhs)), Box::new(self.cond(rhs)))
            }
            ast::CondKind::And { lhs, rhs } => {
                hir::Cond::And(Box::new(self.cond(lhs)), Box::new(self.cond(rhs)))
            }
            ast::CondKind::Not(inner) => hir::Cond::Not(Box::new(self.cond(inner))),
            ast::CondKind::Paren(inner) => self.cond(inner),
            ast::CondKind::Expr(e) => {
                let x = self.expr(e, false);
                if !matches!(x.ty.scalar(), Type::Bool | Type::Error) {
                    self.error(
                        codes::NOT_BOOL,
                        e.span,
                        format!(
                            "a requirement is a bool, but `{0}` is {1}: compare it, e.g. `{0} <= ...`",
                            x.text(),
                            article(x.ty.scalar())
                        ),
                    );
                }
                hir::Cond::Test(x)
            }
            ast::CondKind::Compare { lhs, op, rhs } => {
                let l = self.expr(lhs, false);
                self.measured_side(&l);
                let r = self.expr(rhs, false);
                self.comparable(&l, &r);
                self.conditional_place(&r, "the bound of a requirement");
                hir::Cond::Compare(l, *op, r)
            }
            ast::CondKind::In { value, low, high } => {
                let v = self.expr(value, false);
                self.measured_side(&v);
                let lo = self.expr(low, false);
                let hi = self.expr(high, false);
                self.comparable(&v, &lo);
                self.comparable(&v, &hi);
                self.reversed(&lo, &hi, low.span.to(high.span));
                self.conditional_place(&lo, "the bound of a requirement");
                self.conditional_place(&hi, "the bound of a requirement");
                hir::Cond::In(v, lo, hi)
            }
        }
    }

    /// The left side of a comparison is a measurement; a table column goes on the right.
    fn measured_side(&mut self, l: &Expr) {
        if l.reads_number_cell() {
            self.error(
                codes::COLUMN_NOT_ALLOWED,
                l.span,
                format!(
                    "the left side of a comparison is a measurement; write the table column `{}` on the right",
                    l.text()
                ),
            );
        }
    }

    /// Check 7: both sides of a comparison have the same type.
    fn comparable(&mut self, l: &Expr, r: &Expr) {
        let name = |e: &Expr| match &e.kind {
            ExprKind::Ref { name, .. } => name.clone(),
            _ => "value".to_string(),
        };
        match (l.ty.scalar(), r.ty.scalar()) {
            (Type::Error, _) | (_, Type::Error) => {}
            (Type::Int | Type::Float, Type::Int | Type::Float) => {}
            (Type::Quantity(a), Type::Quantity(b)) if a == b => {}
            (Type::Quantity(a), Type::Quantity(b)) => self.error(
                codes::WRONG_DIMENSION,
                r.span,
                format!(
                    "cannot compare a {} with a {}: `{}` and `{}`",
                    a.name(),
                    b.name(),
                    l.text(),
                    r.text()
                ),
            ),
            (Type::Quantity(d), Type::Int | Type::Float) if r.literal().is_some() => {
                self.missing_unit(r, *d, &name(l))
            }
            (Type::Int | Type::Float, Type::Quantity(d)) if l.literal().is_some() => {
                self.missing_unit(l, *d, &name(r))
            }
            (Type::Int | Type::Float, Type::Quantity(_)) if r.literal().is_some() => {
                self.coerce(r, l.ty.scalar(), &name(l))
            }
            (a, b) => self.error(
                codes::COMPARISON_TYPES,
                r.span,
                format!(
                    "cannot compare {} with {}: `{}` and `{}`",
                    article(a),
                    article(b),
                    l.text(),
                    r.text()
                ),
            ),
        }
    }
}
