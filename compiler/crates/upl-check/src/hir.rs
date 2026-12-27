//! The checked protocol (HIR): every name resolved, every value typed, every default filled in.
//!
//! A [`Protocol`] exists only for a file without errors. Declarations refer to each other by
//! index ([`DeclRef`]) and by name; `order` lists the dependency order. Values print back as
//! canonical UPL text with defaults written out ([`Value::text`], [`Expr::text`]).

use crate::builtins::{self, Cost, Dim, Kind};
use std::fmt;
use upl_syntax::ast::{BaseType, CmpOp, Unit};
use upl_syntax::Span;

/// A static length interval in nt, both ends included.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Len {
    pub min: u64,
    pub max: u64,
}

impl Len {
    pub fn exact(n: u64) -> Len {
        Len { min: n, max: n }
    }
    pub fn plus(self, other: Len) -> Len {
        Len {
            min: self.min.saturating_add(other.min),
            max: self.max.saturating_add(other.max),
        }
    }
    pub fn union(self, other: Len) -> Len {
        Len {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Type {
    Seq,
    Int,
    Float,
    Quantity(Dim),
    Bool,
    Str,
    /// Element type and, for table columns, the element count.
    List(Box<Type>, Option<usize>),
    Range(Box<Type>),
    Map(Box<Type>),
    /// A table name (only the base of `table.column`).
    Table,
    Conditions,
    Sample,
    /// The name of a measurement with this scalar type.
    Measurement(Box<Type>),
    /// A bare word of a fixed list.
    Enum,
    /// The name of an oligo or part where a name, not its sequence, is meant.
    SeqName,
    PartSpec,
    SortKey,
    /// A helper or source call, e.g. `copies(...)`.
    Call(&'static str),
    /// Already reported; compatible with everything.
    Error,
}

impl Type {
    pub fn is_numeric(&self) -> bool {
        matches!(self, Type::Int | Type::Float | Type::Quantity(_))
    }
    /// The scalar type read from a measurement name.
    pub fn scalar(&self) -> &Type {
        match self {
            Type::Measurement(t) => t,
            t => t,
        }
    }
}

impl fmt::Display for Type {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Type::Seq => f.write_str("seq"),
            Type::Int => f.write_str("int"),
            Type::Float => f.write_str("float"),
            Type::Quantity(d) => f.write_str(d.name()),
            Type::Bool => f.write_str("bool"),
            Type::Str => f.write_str("string"),
            Type::List(t, Some(n)) => write!(f, "list of {t}[{n}]"),
            Type::List(t, None) => write!(f, "list of {t}"),
            Type::Range(t) => write!(f, "range of {t}"),
            Type::Map(t) => write!(f, "map of {t}"),
            Type::Table => f.write_str("table"),
            Type::Conditions => f.write_str("conditions"),
            Type::Sample => f.write_str("sample"),
            Type::Measurement(t) => write!(f, "measurement of {t}"),
            Type::Enum => f.write_str("enumeration"),
            Type::SeqName => f.write_str("sequence name"),
            Type::PartSpec => f.write_str("part specification"),
            Type::SortKey => f.write_str("sort key"),
            Type::Call(name) => write!(f, "{name}(...)"),
            Type::Error => f.write_str("error"),
        }
    }
}

/// A declaration in the protocol namespace, by index into the list of its kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DeclRef {
    Table(usize),
    Conditions(usize),
    Sample(usize),
    /// A `part` or an `oligo` (`Protocol::sequences`).
    Sequence(usize),
    Measure(usize),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Expr {
    pub span: Span,
    pub ty: Type,
    /// Static length when the type is `seq`.
    pub len: Option<Len>,
    /// Depends on `index`, directly or through a name.
    pub index_dependent: bool,
    /// A piece of `site` in sense orientation.
    pub sense: bool,
    pub kind: ExprKind,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ExprKind {
    /// A sequence literal.
    Seq(String),
    Str(String),
    /// Value and text as written.
    Int(i64, String),
    Float(f64, String),
    /// `value` in the base unit of the dimension (nt, C, M, kcal/mol; a fraction for `%`).
    Quantity {
        value: f64,
        number: String,
        unit: Unit,
    },
    /// An enumeration word.
    Word(String),
    Ref {
        decl: DeclRef,
        name: String,
    },
    Index,
    Site,
    /// `site.<part>`: index into `Site::parts`.
    SitePart(usize, String),
    /// `table.column` of the row bound by the current target.
    Cell {
        table: usize,
        column: usize,
        text: String,
    },
    Call(Box<Call>),
    Neg(Box<Expr>),
    /// Concatenation (`seq`) or addition (`int`).
    Add(Box<Expr>, Box<Expr>),
    /// `list[i]`, 1-based.
    Element(Box<Expr>, i64),
    /// `s[a .. b]` as written (1-based, negative from the 3' end).
    Slice(Box<Expr>, Pos, Pos),
    /// `if cond then a else b` (`upl.md` section 19). In the condition a comparison is
    /// either between two ints or has a measurement on its left, as in `require`.
    If(Box<Cond>, Box<Expr>, Box<Expr>),
    Error,
}

/// A slice position: an int literal, or an int table column read from the target's row.
#[derive(Debug, Clone, PartialEq)]
pub enum Pos {
    Lit(i64),
    /// `table.column`; `min` and `max` are the smallest and largest value over all rows.
    Cell {
        table: usize,
        column: usize,
        text: String,
        min: i64,
        max: i64,
    },
}

impl fmt::Display for Pos {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Pos::Lit(v) => write!(f, "{v}"),
            Pos::Cell { text, .. } => f.write_str(text),
        }
    }
}

impl Expr {
    /// Whether the expression reads a number (not a sequence) from a table column.
    pub fn reads_number_cell(&self) -> bool {
        match &self.kind {
            ExprKind::Cell { .. } => self.ty.is_numeric(),
            ExprKind::Neg(e) => e.reads_number_cell(),
            ExprKind::Add(a, b) if self.ty == Type::Int => {
                a.reads_number_cell() || b.reads_number_cell()
            }
            _ => false,
        }
    }

    pub fn error(span: Span) -> Expr {
        Expr {
            span,
            ty: Type::Error,
            len: None,
            index_dependent: false,
            sense: false,
            kind: ExprKind::Error,
        }
    }

    /// The value of a constant numeric expression, quantities in base units.
    pub fn constant(&self) -> Option<f64> {
        match &self.kind {
            ExprKind::Int(v, _) => Some(*v as f64),
            ExprKind::Float(v, _) => Some(*v),
            ExprKind::Quantity { value, .. } => Some(*value),
            ExprKind::Neg(e) => e.constant().map(|v| -v),
            ExprKind::Add(a, b) if self.ty == Type::Int => Some(a.constant()? + b.constant()?),
            ExprKind::If(c, a, b) if self.ty == Type::Int => match c.constant()? {
                true => a.constant(),
                false => b.constant(),
            },
            ExprKind::Call(c) if c.name == "mod" && self.ty == Type::Int => {
                let arg = |name: &str| c.arg(name)?.value.expr()?.constant();
                let (v, n) = (arg("value")? as i64, arg("n")? as i64);
                (n >= 1).then(|| v.rem_euclid(n) as f64)
            }
            _ => None,
        }
    }

    /// Whether the value is chosen per candidate by a conditional or `mod` (`upl.md` 19):
    /// such a value exists only inside a sequence expression.
    pub fn per_candidate(&self) -> bool {
        if self.constant().is_some() {
            return false;
        }
        match &self.kind {
            ExprKind::If(..) => true,
            ExprKind::Call(c) => c.name == "mod",
            ExprKind::Neg(e) => e.per_candidate(),
            ExprKind::Add(a, b) => a.per_candidate() || b.per_candidate(),
            _ => false,
        }
    }

    /// The number literal at the core of a (possibly negated) literal.
    pub fn literal(&self) -> Option<&Expr> {
        match &self.kind {
            ExprKind::Int(..) | ExprKind::Float(..) | ExprKind::Quantity { .. } => Some(self),
            ExprKind::Neg(e) => e.literal(),
            _ => None,
        }
    }

    pub fn text(&self) -> String {
        match &self.kind {
            ExprKind::Seq(s) | ExprKind::Str(s) => quote(s),
            ExprKind::Int(_, t) | ExprKind::Float(_, t) => t.clone(),
            ExprKind::Quantity { number, unit, .. } => format!("{number} {}", unit.as_str()),
            ExprKind::Word(w) => w.clone(),
            ExprKind::Ref { name, .. } => name.clone(),
            ExprKind::Index => "index".into(),
            ExprKind::Site => "site".into(),
            ExprKind::SitePart(_, name) => format!("site.{name}"),
            ExprKind::Cell { text, .. } => text.clone(),
            ExprKind::Call(c) => c.text(),
            ExprKind::Neg(e) if matches!(e.kind, ExprKind::Add(..) | ExprKind::If(..)) => {
                format!("-({})", e.text())
            }
            ExprKind::Neg(e) => format!("-{}", e.text()),
            ExprKind::Add(a, b) => {
                let operand = |e: &Expr| match e.kind {
                    ExprKind::If(..) => format!("({})", e.text()),
                    _ => e.text(),
                };
                format!("{} + {}", operand(a), operand(b))
            }
            ExprKind::If(c, a, b) => {
                format!("if {} then {} else {}", c.text(), a.text(), b.text())
            }
            ExprKind::Element(base, i) => format!("{}[{i}]", postfix_base(base)),
            ExprKind::Slice(base, a, b) => format!("{}[{a} .. {b}]", postfix_base(base)),
            ExprKind::Error => "?".into(),
        }
    }
}

fn postfix_base(e: &Expr) -> String {
    match e.kind {
        ExprKind::Add(..) | ExprKind::Neg(_) | ExprKind::If(..) => format!("({})", e.text()),
        _ => e.text(),
    }
}

pub fn quote(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

/// A name printed bare when it is an identifier, quoted otherwise.
pub fn name_text(s: &str) -> String {
    let ident = s
        .chars()
        .enumerate()
        .all(|(i, c)| c == '_' || c.is_ascii_alphabetic() || (i > 0 && c.is_ascii_digit()));
    if ident && !s.is_empty() && !crate::check::KEYWORDS.contains(&s) {
        s.to_string()
    } else {
        quote(s)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Value {
    pub span: Span,
    pub ty: Type,
    pub kind: ValueKind,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ValueKind {
    Expr(Expr),
    Range(Expr, Expr),
    /// A site part with its declared length interval.
    PartSpec {
        name: String,
        len: Len,
    },
    SortKey {
        measure: usize,
        name: String,
        descending: bool,
    },
    List(Vec<Value>),
    /// Keys are target or measurement names, or the sequences of `lookup`.
    Map(Vec<(String, Value)>),
    /// The expression of a derived measurement (`upl.md` section 22).
    Arith(Arith),
}

/// The function name of the call that stands for a `measure` expression: one positional
/// argument `value`, a [`ValueKind::Arith`]. No source text can call it.
pub const ARITH: &str = "arith";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArithOp {
    Add,
    Sub,
    Mul,
    Div,
}

impl ArithOp {
    pub fn as_str(self) -> &'static str {
        match self {
            ArithOp::Add => "+",
            ArithOp::Sub => "-",
            ArithOp::Mul => "*",
            ArithOp::Div => "/",
        }
    }
    fn level(self) -> u8 {
        match self {
            ArithOp::Add | ArithOp::Sub => 1,
            ArithOp::Mul | ArithOp::Div => 2,
        }
    }
}

/// `min` or `max` of a measure expression (`upl.md` 22.6).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Extreme {
    Min,
    Max,
}

impl Extreme {
    pub fn as_str(self) -> &'static str {
        match self {
            Extreme::Min => "min",
            Extreme::Max => "max",
        }
    }
}

/// Arithmetic over measurements and constants (`upl.md` section 22). Parentheses are not
/// kept: [`Arith::text`] writes the ones the tree needs.
#[derive(Debug, Clone, PartialEq)]
pub enum Arith {
    /// The name of a numeric measurement, a number or quantity literal, or a number column
    /// of a table: the cell of the row the target binds, and inside a [`Arith::Reduce`]
    /// one element of a list column.
    Operand(Expr),
    Neg(Box<Arith>),
    Binary(ArithOp, Box<Arith>, Box<Arith>),
    /// `count(c1, c2, ...)`: how many of the conditions hold.
    Count(Vec<Cond>),
    /// `abs(x)`.
    Abs(Box<Arith>),
    /// `min(a, b, ...)`, `max(a, b, ...)`: the smallest or largest of two or more values.
    Extreme(Extreme, Vec<Arith>),
    /// `min(E)`, `max(E)`: `E` for every element of the list columns it reads, reduced to
    /// the smallest or largest; `otherwise` when the list of the target is empty.
    Reduce {
        op: Extreme,
        body: Box<Arith>,
        otherwise: Option<Expr>,
    },
}

impl Arith {
    /// Calls `f` on every operand and on every expression of the counted conditions.
    pub fn each_expr<'a>(&'a self, f: &mut dyn FnMut(&'a Expr)) {
        match self {
            Arith::Operand(e) => f(e),
            Arith::Neg(a) => a.each_expr(f),
            Arith::Binary(_, a, b) => {
                a.each_expr(f);
                b.each_expr(f);
            }
            Arith::Count(conds) => conds.iter().for_each(|c| c.each_expr(f)),
            Arith::Abs(a) => a.each_expr(f),
            Arith::Extreme(_, items) => items.iter().for_each(|a| a.each_expr(f)),
            Arith::Reduce {
                body, otherwise, ..
            } => {
                body.each_expr(f);
                if let Some(e) = otherwise {
                    f(e);
                }
            }
        }
    }

    /// Calls `f` on every node of the tree, the node itself first.
    pub fn each<'a>(&'a self, f: &mut dyn FnMut(&'a Arith)) {
        f(self);
        match self {
            Arith::Operand(_) | Arith::Count(_) => {}
            Arith::Neg(a) | Arith::Abs(a) => a.each(f),
            Arith::Binary(_, a, b) => {
                a.each(f);
                b.each(f);
            }
            Arith::Extreme(_, items) => items.iter().for_each(|a| a.each(f)),
            Arith::Reduce { body, .. } => body.each(f),
        }
    }

    /// The value of an expression without a measurement, quantities in base units.
    pub fn constant(&self) -> Option<f64> {
        match self {
            Arith::Operand(e) => e.constant(),
            Arith::Neg(a) => a.constant().map(|v| -v),
            Arith::Binary(op, a, b) => {
                let (a, b) = (a.constant()?, b.constant()?);
                Some(match op {
                    ArithOp::Add => a + b,
                    ArithOp::Sub => a - b,
                    ArithOp::Mul => a * b,
                    ArithOp::Div => a / b,
                })
            }
            Arith::Count(_) | Arith::Reduce { .. } => None,
            Arith::Abs(a) => a.constant().map(f64::abs),
            Arith::Extreme(op, items) => {
                let mut values = items.iter().map(Arith::constant);
                let first = values.next()??;
                values.try_fold(first, |acc, v| {
                    let v = v?;
                    Some(match op {
                        Extreme::Min => acc.min(v),
                        Extreme::Max => acc.max(v),
                    })
                })
            }
        }
    }

    fn level(&self) -> u8 {
        match self {
            Arith::Binary(op, ..) => op.level(),
            // A negative literal is an operand like any other.
            Arith::Operand(e) if matches!(e.kind, ExprKind::Neg(_)) => 3,
            Arith::Neg(_) => 3,
            Arith::Operand(_)
            | Arith::Count(_)
            | Arith::Abs(_)
            | Arith::Extreme(..)
            | Arith::Reduce { .. } => 4,
        }
    }

    /// Canonical text: one space around binary operators, parentheses only where the
    /// tree needs them.
    pub fn text(&self) -> String {
        let wrap = |a: &Arith, min: u8| {
            if a.level() < min {
                format!("({})", a.text())
            } else {
                a.text()
            }
        };
        match self {
            Arith::Operand(e) => e.text(),
            Arith::Neg(a) => format!("-{}", wrap(a, 4)),
            // Left-associative: the right operand of `-` and `/` needs its parentheses
            // at equal precedence, and they are kept for `+` and `*` too, so that the
            // text names the tree that is evaluated.
            Arith::Binary(op, a, b) => format!(
                "{} {} {}",
                wrap(a, op.level()),
                op.as_str(),
                wrap(b, op.level() + 1)
            ),
            Arith::Count(conds) => {
                let conds: Vec<String> = conds.iter().map(Cond::text).collect();
                format!("count({})", conds.join(", "))
            }
            Arith::Abs(a) => format!("abs({})", a.text()),
            Arith::Extreme(op, items) => {
                let items: Vec<String> = items.iter().map(Arith::text).collect();
                format!("{}({})", op.as_str(), items.join(", "))
            }
            Arith::Reduce {
                op,
                body,
                otherwise,
            } => match otherwise {
                Some(e) => format!("{}({}, otherwise: {})", op.as_str(), body.text(), e.text()),
                None => format!("{}({})", op.as_str(), body.text()),
            },
        }
    }
}

impl Value {
    pub fn expr(&self) -> Option<&Expr> {
        match &self.kind {
            ValueKind::Expr(e) => Some(e),
            _ => None,
        }
    }
    /// The word of an enumeration value.
    pub fn word(&self) -> Option<&str> {
        match &self.expr()?.kind {
            ExprKind::Word(w) => Some(w),
            _ => None,
        }
    }
    pub fn call(&self) -> Option<&Call> {
        match &self.expr()?.kind {
            ExprKind::Call(c) => Some(c),
            _ => None,
        }
    }
    pub fn list(&self) -> &[Value] {
        match &self.kind {
            ValueKind::List(items) => items,
            _ => &[],
        }
    }

    pub fn text(&self) -> String {
        match &self.kind {
            ValueKind::Expr(e) => e.text(),
            ValueKind::Range(a, b) => format!("{} .. {}", a.text(), b.text()),
            ValueKind::PartSpec { name, len } if len.min == len.max => {
                format!("{name} {} nt", len.min)
            }
            ValueKind::PartSpec { name, len } => format!("{name} {} nt .. {} nt", len.min, len.max),
            ValueKind::SortKey {
                name, descending, ..
            } => format!(
                "{name} {}",
                if *descending {
                    "descending"
                } else {
                    "ascending"
                }
            ),
            ValueKind::List(items) => {
                let items: Vec<String> = items.iter().map(Value::text).collect();
                format!("[{}]", items.join(", "))
            }
            ValueKind::Map(entries) => {
                let entries: Vec<String> = entries
                    .iter()
                    .map(|(k, v)| format!("{}: {}", name_text(k), v.text()))
                    .collect();
                format!("{{{}}}", entries.join(", "))
            }
            ValueKind::Arith(a) => a.text(),
        }
    }
    /// The expression of a derived measurement.
    pub fn arith(&self) -> Option<&Arith> {
        match &self.kind {
            ValueKind::Arith(a) => Some(a),
            _ => None,
        }
    }
}

/// One argument of a call, written or defaulted.
#[derive(Debug, Clone, PartialEq)]
pub struct Arg {
    /// The parameter of the signature table.
    pub name: &'static str,
    /// Printed without its name (a positional parameter).
    pub positional: bool,
    pub value: Value,
    /// Filled in from `upl.md` section 12, not written in the source.
    pub defaulted: bool,
    pub from: Vec<String>,
}

/// A call matched against its signature; arguments in the order of the signature table.
#[derive(Debug, Clone, PartialEq)]
pub struct Call {
    pub span: Span,
    /// The function; `plugin.function` for an external call.
    pub name: &'static str,
    pub kind: Kind,
    pub args: Vec<Arg>,
    /// `Some` for a call of a plugin function (`upl.md` section 15).
    pub external: Option<Box<External>>,
}

/// What to do when a plugin fails on one candidate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OnError {
    /// Remove the candidate and report it (the default).
    Drop,
    /// Stop the run.
    Fail,
}

/// The type of a parameter or result of an external function, as declared.
#[derive(Debug, Clone, PartialEq)]
pub enum ExternType {
    Seq,
    Int,
    Float,
    Bool,
    /// A quantity delivered in this unit.
    Unit(Unit),
    Conditions,
    Measure,
    Words(Vec<String>),
}

#[derive(Debug, Clone, PartialEq)]
pub struct ExternParam {
    pub name: String,
    pub ty: ExternType,
}

/// The plugin side of an external call: everything the executor needs besides the arguments.
#[derive(Debug, Clone, PartialEq)]
pub struct External {
    pub plugin: String,
    /// The function name inside the plugin (`fn` on the wire).
    pub function: String,
    /// The declared signature on one line, as the plugin reports it in its handshake.
    pub signature: String,
    pub cost: Cost,
    /// Flag `reference`: the request carries the bound reference.
    pub needs_reference: bool,
    /// Flag `per_target` (steps): one call per target instead of one for the pool.
    pub per_target: bool,
    /// Measurements only: the call argument `on_error`.
    pub on_error: OnError,
    /// Parameters in signature order (without `on_error`).
    pub params: Vec<ExternParam>,
    /// The declared result of a measurement.
    pub result: Option<ExternType>,
}

impl Call {
    pub fn is_external(&self) -> bool {
        self.external.is_some()
    }
    /// The plugin of an external call.
    pub fn plugin(&self) -> Option<&str> {
        self.external.as_ref().map(|x| x.plugin.as_str())
    }
    /// The cost class of a measurement or step, built-in or external.
    pub fn cost(&self) -> Cost {
        match &self.external {
            Some(x) => x.cost,
            None => builtins::cost(self.name),
        }
    }
    /// Whether the call reads the bound reference.
    pub fn needs_reference(&self) -> bool {
        match &self.external {
            Some(x) => x.needs_reference,
            // A `subject_*` measurement reads the reference only for a subject taken from
            // its annotation.
            None => {
                builtins::NEEDS_REFERENCE.contains(&self.name)
                    || (builtins::SUBJECT.contains(&self.name)
                        && self
                            .subjects()
                            .iter()
                            .any(|c| builtins::SUBJECT_NEEDS_REFERENCE.contains(&c.name)))
            }
        }
    }

    pub fn arg(&self, name: &str) -> Option<&Arg> {
        self.args.iter().find(|a| a.name == name)
    }
    pub fn args_named<'a>(&'a self, name: &'a str) -> impl Iterator<Item = &'a Arg> {
        self.args.iter().filter(move |a| a.name == name)
    }
    pub fn word(&self, name: &str) -> Option<&str> {
        self.arg(name)?.value.word()
    }
    /// The expression of a derived measurement (`measure x = a / (1 + b)`).
    pub fn arith(&self) -> Option<&Arith> {
        if self.name != ARITH {
            return None;
        }
        self.args.first()?.value.arith()
    }
    pub fn text(&self) -> String {
        if let Some(a) = self.arith() {
            return a.text();
        }
        let complex = COMPLEX_MEASURES.contains(&self.name);
        let args: Vec<String> = self
            .args
            .iter()
            .filter(|a| {
                !(complex && [COMPLEX_STRANDS, COMPLEX_HELICES, COMPLEX_MODEL].contains(&a.name))
            })
            .map(|a| {
                if a.positional {
                    a.value.text()
                } else {
                    format!("{}: {}", a.name, a.value.text())
                }
            })
            .collect();
        format!("{}({})", self.name, args.join(", "))
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Cond {
    Or(Box<Cond>, Box<Cond>),
    And(Box<Cond>, Box<Cond>),
    Not(Box<Cond>),
    Compare(Expr, CmpOp, Expr),
    /// `value in low .. high`.
    In(Expr, Expr, Expr),
    /// A bool measurement.
    Test(Expr),
}

impl Cond {
    /// The value of a condition whose comparisons are all between constant ints
    /// (`upl.md` section 19); `None` when it reads a measurement, `index` or a table.
    pub fn constant(&self) -> Option<bool> {
        let int = |e: &Expr| (e.ty == Type::Int).then(|| e.constant()).flatten();
        match self {
            Cond::Or(a, b) => match (a.constant(), b.constant()) {
                (Some(true), _) | (_, Some(true)) => Some(true),
                (Some(false), Some(false)) => Some(false),
                _ => None,
            },
            Cond::And(a, b) => match (a.constant(), b.constant()) {
                (Some(false), _) | (_, Some(false)) => Some(false),
                (Some(true), Some(true)) => Some(true),
                _ => None,
            },
            Cond::Not(c) => c.constant().map(|b| !b),
            Cond::Compare(a, op, b) => {
                let (a, b) = (int(a)?, int(b)?);
                Some(match op {
                    CmpOp::Lt => a < b,
                    CmpOp::Le => a <= b,
                    CmpOp::Gt => a > b,
                    CmpOp::Ge => a >= b,
                    CmpOp::Eq => a == b,
                })
            }
            Cond::In(v, lo, hi) => {
                let (v, lo, hi) = (int(v)?, int(lo)?, int(hi)?);
                Some(lo <= v && v <= hi)
            }
            Cond::Test(_) => None,
        }
    }

    /// Calls `f` on every expression of the condition.
    pub fn each_expr<'a>(&'a self, f: &mut dyn FnMut(&'a Expr)) {
        match self {
            Cond::Or(a, b) | Cond::And(a, b) => {
                a.each_expr(f);
                b.each_expr(f);
            }
            Cond::Not(c) => c.each_expr(f),
            Cond::Compare(a, _, b) => {
                f(a);
                f(b);
            }
            Cond::In(v, lo, hi) => {
                f(v);
                f(lo);
                f(hi);
            }
            Cond::Test(e) => f(e),
        }
    }

    pub fn text(&self) -> String {
        match self {
            Cond::Or(a, b) => format!("{} or {}", a.text(), b.text()),
            Cond::And(a, b) => format!("{} and {}", a.operand(), b.operand()),
            Cond::Not(c) => match **c {
                Cond::Or(..) | Cond::And(..) => format!("not ({})", c.text()),
                _ => format!("not {}", c.text()),
            },
            Cond::Compare(a, op, b) => format!("{} {} {}", a.text(), op.as_str(), b.text()),
            Cond::In(v, lo, hi) => format!("{} in {} .. {}", v.text(), lo.text(), hi.text()),
            Cond::Test(e) => e.text(),
        }
    }
    fn operand(&self) -> String {
        match self {
            Cond::Or(..) => format!("({})", self.text()),
            _ => self.text(),
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Declarations

#[derive(Debug, Clone, PartialEq)]
pub struct Reference {
    /// The `reference` declaration.
    pub span: Span,
    pub name: String,
    pub from: Vec<String>,
    /// The files of an inline reference (`reference NAME(fasta: ..., gtf: ...)`); `None` for a
    /// key of the registry.
    pub files: Option<ReferenceFiles>,
    /// `min_intron: N nt` as written (`upl.md` 9.2): a gap between two exons of a transcript
    /// shorter than this is not a junction. `None`: not written, the default
    /// ([`crate::builtins::DEFAULT_MIN_INTRON`]) applies.
    pub min_intron: Option<u32>,
}

impl Reference {
    /// The arguments in canonical form, `(fasta: "...", min_intron: 20 nt)`; empty without
    /// any.
    pub fn args_text(&self) -> String {
        let mut parts = self.files.as_ref().map_or(Vec::new(), |f| f.arg_texts());
        if let Some(nt) = self.min_intron {
            parts.push(format!("min_intron: {nt} nt"));
        }
        if parts.is_empty() {
            String::new()
        } else {
            format!("({})", parts.join(", "))
        }
    }
}

/// The files of an inline reference, as written (relative paths are relative to the
/// protocol file; binding resolves them).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ReferenceFiles {
    pub fasta: String,
    pub gtf: Option<String>,
    pub index_dir: Option<String>,
}

impl ReferenceFiles {
    /// `fasta: "..."`, `gtf: "..."`, `index_dir: "..."` in canonical form.
    fn arg_texts(&self) -> Vec<String> {
        let mut parts = vec![format!("fasta: {}", quote(&self.fasta))];
        if let Some(gtf) = &self.gtf {
            parts.push(format!("gtf: {}", quote(gtf)));
        }
        if let Some(dir) = &self.index_dir {
            parts.push(format!("index_dir: {}", quote(dir)));
        }
        parts
    }

    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({"fasta": self.fasta, "gtf": self.gtf, "index_dir": self.index_dir})
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TargetKind {
    Gene,
    /// One annotated transcript of a gene (`transcript NAME = "ID" of GENE`).
    Transcript,
    Region,
    Sequence,
}

impl TargetKind {
    pub fn as_str(self) -> &'static str {
        match self {
            TargetKind::Gene => "gene",
            TargetKind::Transcript => "transcript",
            TargetKind::Region => "region",
            TargetKind::Sequence => "sequence",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Target {
    pub span: Span,
    pub kind: TargetKind,
    /// Gene name, region text, or the name of a sequence or transcript target.
    pub name: String,
    /// The literal of a `sequence` target.
    pub sequence: Option<String>,
    /// A `transcript` target: the transcript id as written and the stated gene name.
    pub transcript: Option<(String, String)>,
    /// `(table, row)` indexes of the `with` bindings.
    pub bindings: Vec<(usize, usize)>,
    pub from: Vec<String>,
}

/// The element count that stands for "any number of elements" (`T[]`, `upl.md` 22.6): no
/// written count is 0.
pub const ANY_LENGTH: usize = 0;

#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    pub name: String,
    pub base: BaseType,
    /// Element count of a list column; [`ANY_LENGTH`] for `T[]`.
    pub count: Option<usize>,
    /// Static length over all rows, for `seq` columns.
    pub len: Option<Len>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Cell {
    Seq(String),
    Int(i64),
    /// Value and text as written (sign included): the exact decimal of the cell.
    Float(f64, String),
    /// The string of a `text` column.
    Text(String),
    List(Vec<Cell>),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub name: String,
    pub cells: Vec<Cell>,
    pub from: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Table {
    pub span: Span,
    pub name: String,
    pub columns: Vec<Column>,
    pub rows: Vec<Row>,
    pub from: Vec<String>,
}

/// `conditions NAME(...)`, `sample NAME(...)` or `modify OLIGO(...)`.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub span: Span,
    pub name: String,
    pub call: Call,
    pub from: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct SitePart {
    pub name: String,
    /// As declared.
    pub declared: Len,
    /// Narrowed by the window length and the other parts.
    pub len: Len,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    pub span: Span,
    pub call: Call,
    /// `genome`, `mrna`, `cds`, `utr` or `literal`.
    pub source: &'static str,
    pub len: Len,
    pub parts: Vec<SitePart>,
    pub from: Vec<String>,
}

/// A `part` or an `oligo`.
/// The multiplicity of a design-level oligo (`upl.md` 21); also the group its measurements
/// and requirements are evaluated in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Per {
    /// Once for the whole design.
    Design,
    /// Once per target.
    Target,
    /// Once per row of the table (index into `Protocol::tables`).
    Row(usize),
    /// Once per element of a `seq` or `seq[n]` column: (table, column), the rows in order,
    /// the elements of a row in order (`upl.md` 21.9).
    Element(usize, usize),
}

impl Per {
    /// Whether something built at level `self` may read something built at level `other`:
    /// a design constant from anywhere, a row from the same table or from a target (the row
    /// the target binds), a target from a target.
    pub fn may_read(self, other: Per) -> bool {
        match (self, other) {
            // No element is chosen for a target or a row.
            (_, Per::Element(..)) => self == other,
            (_, Per::Design) | (Per::Target, _) => true,
            (Per::Row(a), Per::Row(b)) => a == b,
            _ => false,
        }
    }

    /// Whether a column of `table` has a value at this level.
    pub fn has_table(self, table: usize) -> bool {
        match self {
            Per::Design => false,
            Per::Target => true,
            Per::Row(t) | Per::Element(t, _) => t == table,
        }
    }

    /// The clause as written: `per design`, `per target`, `per row of TABLE`.
    pub fn text(self, tables: &[Table]) -> String {
        match self {
            Per::Row(t) => format!("per row of {}", tables[t].name),
            Per::Element(t, c) => format!(
                "per element of {}.{}",
                tables[t].name, tables[t].columns[c].name
            ),
            other => format!("per {}", other.word()),
        }
    }

    /// `design`, `target`, `row`, `element`.
    pub fn word(self) -> &'static str {
        match self {
            Per::Design => "design",
            Per::Target => "target",
            Per::Row(_) => "row",
            Per::Element(..) => "element",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Sequence {
    pub span: Span,
    pub name: String,
    pub oligo: bool,
    /// A design-level oligo (`oligo NAME per ...`, `upl.md` 21): built once per design, per
    /// target or per table row, never per candidate; not a column of the probe table.
    pub per: Option<Per>,
    /// A part that only design-level oligos and their measurements read: not a column of
    /// the probe table either.
    pub design_only: bool,
    pub expr: Expr,
    pub len: Option<Len>,
    pub index_dependent: bool,
    pub reads: Vec<DeclRef>,
    pub from: Vec<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Measure {
    pub span: Span,
    pub name: String,
    pub call: Call,
    /// The scalar type of the column.
    pub ty: Type,
    pub index_dependent: bool,
    pub reads: Vec<DeclRef>,
    pub from: Vec<String>,
    /// A measurement of a design-level oligo (index into `Protocol::sequences`): one value
    /// per instance of that oligo, reported in the design-level table (`upl.md` 21.4).
    pub of: Option<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Require {
    pub span: Span,
    pub cond: Cond,
    pub reads: Vec<DeclRef>,
    pub from: Vec<String>,
    /// A requirement on design-level measurements: checked once per instance of the level,
    /// not a filter of candidates (`upl.md` 21.4).
    pub design: Option<Per>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Step {
    pub call: Call,
    pub from: Vec<String>,
}

/// One function of an `extern` block.
#[derive(Debug, Clone, PartialEq)]
pub struct PluginFn {
    pub span: Span,
    /// `measure` or `step`.
    pub kind: &'static str,
    pub name: String,
    /// The signature on one line, in canonical form.
    pub signature: String,
    /// Called by the protocol.
    pub used: bool,
}

/// An `extern NAME { ... }` block: the interface of a plugin the protocol needs.
#[derive(Debug, Clone, PartialEq)]
pub struct Plugin {
    pub span: Span,
    pub name: String,
    pub functions: Vec<PluginFn>,
}

/// The entries of `Protocol::order`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Item {
    Decl(DeclRef),
    Site,
    Modify(usize),
    Require(usize),
    Select,
    Emit,
    Summary,
}

/// The stated first-strand cDNA target of a protocol.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Cdna {
    /// `hybridize SUBJECT { , SUBJECT } at CONDITIONS` of the block, when written: the
    /// subjects in the order written (never empty) and the conditions.
    pub hybridize: Option<(Vec<String>, String)>,
}

/// The checked protocol.
#[derive(Debug, Clone, PartialEq)]
pub struct Protocol {
    pub legacy_salt: bool,
    /// `experiment { target cdna }`: the probes bind the first-strand cDNA of the source
    /// transcript (`upl.md` 18). `None` for every other protocol.
    pub cdna: Option<Cdna>,
    pub name: String,
    pub description: Option<String>,
    /// `None`: the protocol reads no reference (`upl.md` 5; check 31).
    pub reference: Option<Reference>,
    /// The declared plugins, in source order.
    pub plugins: Vec<Plugin>,
    pub targets: Vec<Target>,
    pub tables: Vec<Table>,
    pub conditions: Vec<Record>,
    pub samples: Vec<Record>,
    pub site: Site,
    /// Parts and oligos, in source order.
    pub sequences: Vec<Sequence>,
    pub modifications: Vec<Record>,
    pub measures: Vec<Measure>,
    pub requires: Vec<Require>,
    /// `None` without a `select` block.
    pub select: Option<Vec<Step>>,
    /// Indexes into `sequences` of the emitted oligos, in `emit` order.
    pub emit: Vec<usize>,
    /// Always present; all arguments defaulted when the source has no `summary`.
    pub summary: Call,
    /// False when the source has no `summary` declaration.
    pub summary_written: bool,
    /// Every declaration, each after everything it reads.
    pub order: Vec<Item>,
    /// The `relax` declaration (`upl.md` 16); `None` without one, and in every level.
    pub relax: Option<Relax>,
    /// The `accept reference_hits` clauses (`upl.md` 21.8), in declaration order. Read from
    /// the file as written: a readouts table that a codebook consumes is no entry of
    /// `tables`, and its clause is here.
    pub accepted_reference_hits: Vec<Acceptance>,
    /// The `complex` declarations (`upl.md` section 23), in source order.
    pub complexes: Vec<Complex>,
}

/// One side of a helix of a complex: a part of one strand.
#[derive(Debug, Clone, PartialEq)]
pub struct HelixSide {
    /// Index into `Complex::strands`.
    pub strand: usize,
    /// The operand as written.
    pub expr: Expr,
    /// The pieces of the strand it covers, half-open (the strand written out as the
    /// concatenation it is).
    pub pieces: (usize, usize),
}

/// `pair(a, b)`: two parts of two strands, reverse complements by construction.
#[derive(Debug, Clone, PartialEq)]
pub struct Helix {
    pub a: HelixSide,
    pub b: HelixSide,
    /// The side whose sequence the helix is scored with (0 = `a`, 1 = `b`): the side that
    /// is not the target.
    pub scored: usize,
}

impl Helix {
    pub fn text(&self) -> String {
        format!("pair({}, {})", self.a.expr.text(), self.b.expr.text())
    }
    /// The sequence the executor scores the helix with.
    pub fn scored_expr(&self) -> &Expr {
        if self.scored == 0 {
            &self.a.expr
        } else {
            &self.b.expr
        }
    }
}

/// Helix ends that meet with no base between them on a strand (`upl.md` 23.2).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Junction {
    /// Indexes into `Complex::helices`, ascending.
    pub helices: Vec<usize>,
    /// Every helix end of the junction continues into the next on some strand (a ring: a
    /// three-way junction has three helices and three such strands). Open: a chain, as two
    /// helices stacked across a nick.
    pub closed: bool,
}

impl Junction {
    /// `3-way junction`, or what an open chain of helix ends is.
    pub fn describe(&self) -> String {
        match (self.closed, self.helices.len()) {
            (true, n) => format!("{n}-way junction"),
            (false, 2) => "two helices stacked across a nick".to_string(),
            (false, n) => format!("open chain of {n} helices"),
        }
    }
}

/// One strand of a complex.
#[derive(Debug, Clone, PartialEq)]
pub struct Strand {
    /// `target`, or the name of the oligo.
    pub name: String,
    /// Index into `Protocol::sequences`; `None` for the target.
    pub oligo: Option<usize>,
    /// The sequence: the oligo by name, `site` for the target.
    pub expr: Expr,
    /// `NAME * n` (`upl.md` 23.5): this many molecules of the strand, each on one of `n`
    /// identical sites of the other strand. 1 for a strand written by its name alone.
    pub copies: usize,
}

impl Strand {
    /// The strand as written in `strands:`.
    pub fn text(&self) -> String {
        if self.copies == 1 {
            self.name.clone()
        } else {
            format!("{} * {}", self.name, self.copies)
        }
    }
}

/// `complex NAME(strands: [...], helices: [pair(a, b), ...], junction: E from "...")`
/// (`upl.md` section 23).
#[derive(Debug, Clone, PartialEq)]
pub struct Complex {
    pub span: Span,
    pub name: String,
    /// In the order written; the first is the anchor (the target when listed).
    pub strands: Vec<Strand>,
    pub helices: Vec<Helix>,
    /// Derived from the helices.
    pub junctions: Vec<Junction>,
    /// The declared free energy of one complete junction: kcal/mol and the text as written.
    pub junction: f64,
    pub junction_text: String,
    /// The `from` of the junction energy (never empty).
    pub junction_from: Vec<String>,
    /// `rna`, `dna` or `cdna` when the target is a strand: the parameter set of its helices.
    pub target: Option<&'static str>,
    pub index_dependent: bool,
    pub reads: Vec<DeclRef>,
    pub from: Vec<String>,
    /// With `NAME * n`: where the `n` sites are on the other strand, as piece ranges
    /// (half-open) in the order of the strand. Empty for a complex without copies.
    pub sites: Vec<(usize, usize)>,
}

impl Complex {
    /// The number of identical sites of a `NAME * n` complex; 1 without copies.
    pub fn copies(&self) -> usize {
        self.strands.iter().map(|s| s.copies).max().unwrap_or(1)
    }
    /// One helix between two oligos: the form the independent-sites evaluation is defined
    /// for (`upl.md` 23.5).
    pub fn is_sites(&self) -> bool {
        self.strands.len() == 2
            && self.helices.len() == 1
            && self.strands.iter().all(|s| s.oligo.is_some())
    }
    /// Two sites with no base between them on the strand that carries them.
    pub fn sites_abut(&self) -> bool {
        self.sites.windows(2).any(|w| w[0].1 == w[1].0)
    }
    pub fn has_target(&self) -> bool {
        self.strands.first().is_some_and(|s| s.oligo.is_none())
    }
    /// The declaration in canonical form.
    pub fn text(&self) -> String {
        let strands: Vec<String> = self.strands.iter().map(Strand::text).collect();
        let helices: Vec<String> = self.helices.iter().map(Helix::text).collect();
        let from: String = self
            .junction_from
            .iter()
            .map(|f| format!(" from {}", quote(f)))
            .collect();
        format!(
            "complex {}(strands: [{}], helices: [{}], junction: {}{from})",
            self.name,
            strands.join(", "),
            helices.join(", "),
            self.junction_text
        )
    }
}

/// The functions that measure a complex, and the names of the arguments the checker adds to
/// their calls: the sequences of the strands and of the helices (one per helix, the side
/// that is scored), which no source text writes.
pub const COMPLEX_MEASURES: &[&str] = &["complex_fraction", "complex_dg", "complex_occupancy"];
pub const COMPLEX_STRANDS: &str = "strands";
pub const COMPLEX_HELICES: &str = "helices";
/// The argument the checker adds to a complex measurement that is evaluated as identical
/// independent sites with both strands finite (`upl.md` 23.5): the word `sites`. Absent
/// from every other complex measurement.
pub const COMPLEX_MODEL: &str = "model";
pub const COMPLEX_MODEL_SITES: &str = "sites";

/// `accept reference_hits "reason"` on a table or a design-level oligo (`upl.md` 21.8): the
/// reference check `W0610` searches its sequences all the same and reports their hits as
/// accepted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Acceptance {
    /// `table` or `oligo`.
    pub declaration: &'static str,
    /// The name of the table or oligo.
    pub name: String,
    pub reason: String,
}

/// A checked `relax when count < N { level { ... } ... }`.
#[derive(Debug, Clone, PartialEq)]
pub struct Relax {
    pub span: Span,
    /// The count below which a target is relaxed, per target (in `Protocol::targets` order).
    pub threshold: Vec<i64>,
    /// The threshold as written.
    pub threshold_text: String,
    pub levels: Vec<Level>,
}

/// One level: the protocol with this level and every earlier one applied.
#[derive(Debug, Clone, PartialEq)]
pub struct Level {
    pub span: Span,
    pub changes: Vec<Change>,
    pub protocol: Protocol,
}

/// A requirement or step a level replaces, in canonical text.
#[derive(Debug, Clone, PartialEq)]
pub struct Change {
    pub now: String,
    pub was: String,
}

impl Protocol {
    pub fn decl_name(&self, decl: DeclRef) -> &str {
        match decl {
            DeclRef::Table(i) => &self.tables[i].name,
            DeclRef::Conditions(i) => &self.conditions[i].name,
            DeclRef::Sample(i) => &self.samples[i].name,
            DeclRef::Sequence(i) => &self.sequences[i].name,
            DeclRef::Measure(i) => &self.measures[i].name,
        }
    }
}
