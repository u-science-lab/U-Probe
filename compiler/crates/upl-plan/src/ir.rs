//! The plan IR: a typed dataflow plan over a table of candidates.
//!
//! One row of the table is one candidate (a window on a target with one layout of its parts).
//! A [`Column`] is a value per row; a [`Node`] adds columns ([`Extract`], [`Build`],
//! [`Measure`], [`Finalize`]), removes or reorders rows ([`Filter`], [`Step`], a `Measure`
//! with `on_error: drop`), or writes the result ([`Emit`]). `Plan::nodes` is the execution
//! order. Everything is resolved: no name has to be looked up in the checked protocol.

use serde::{Serialize, Serializer};
pub use upl_check::builtins::Dim;
use upl_syntax::{Diagnostic, Span};

pub type ColumnId = usize;
pub type ParamId = usize;
pub type NodeId = usize;
pub type BatchId = usize;

/// A static length interval in nt, both ends included.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct Len {
    pub min: u64,
    pub max: u64,
}

impl Len {
    pub fn exact(n: u64) -> Len {
        Len { min: n, max: n }
    }
    pub fn is_exact(self) -> bool {
        self.min == self.max
    }
    pub fn plus(self, o: Len) -> Len {
        Len {
            min: self.min + o.min,
            max: self.max + o.max,
        }
    }
    pub fn union(self, o: Len) -> Len {
        Len {
            min: self.min.min(o.min),
            max: self.max.max(o.max),
        }
    }
    pub fn text(self) -> String {
        if self.is_exact() {
            self.min.to_string()
        } else {
            format!("{}..{}", self.min, self.max)
        }
    }
}

/// The type of a column, a parameter or a constant. Quantities are held in the base unit of
/// their dimension: nt, C, M, kcal/mol.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Type {
    Seq,
    Int,
    Float,
    Bool,
    Quantity(Dim),
    /// Detail columns: output only.
    Text,
}

impl Type {
    pub fn name(self) -> &'static str {
        match self {
            Type::Seq => "seq",
            Type::Int => "int",
            Type::Float => "float",
            Type::Bool => "bool",
            Type::Quantity(d) => d.name(),
            Type::Text => "text",
        }
    }
    /// The base unit of a quantity.
    pub fn unit(self) -> Option<&'static str> {
        match self {
            Type::Quantity(Dim::Length) => Some("nt"),
            Type::Quantity(Dim::Temperature) => Some("C"),
            Type::Quantity(Dim::Concentration) => Some("M"),
            Type::Quantity(Dim::Energy) => Some("kcal/mol"),
            _ => None,
        }
    }
    pub fn is_numeric(self) -> bool {
        matches!(self, Type::Int | Type::Float | Type::Quantity(_))
    }
    /// Whether values of the two types may be compared (`int` converts to `float`).
    pub fn comparable(self, other: Type) -> bool {
        self == other
            || (matches!(self, Type::Int | Type::Float) && matches!(other, Type::Int | Type::Float))
    }
}

impl Serialize for Type {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_str(self.name())
    }
}

/// Where a column comes from.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum Origin {
    /// The window, in the target's sense orientation.
    Site,
    /// A named part of the window.
    SitePart {
        part: String,
    },
    /// `start` or `end` of the window along the target, 1-based.
    Position {
        end: bool,
    },
    Part,
    Oligo,
    /// An unnamed sequence argument of a measurement or step (`gc(rc(site))`).
    Temp,
    Measure,
    /// A detail column of the measurement with this column (output only).
    Detail {
        of: ColumnId,
    },
    /// A column added by a select step.
    Step {
        step: String,
    },
    /// The unit number within the target, assigned by `Finalize`.
    Index,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Column {
    pub id: ColumnId,
    pub name: String,
    #[serde(rename = "type")]
    pub ty: Type,
    /// Base unit of a quantity column.
    pub unit: Option<&'static str>,
    pub origin: Origin,
    /// Defined only after `Finalize` assigned `index`.
    pub index_dependent: bool,
    /// Static length of a `seq` column over all targets.
    pub len: Option<Len>,
    /// Static length per target (same order as `Plan::targets`); empty for other types.
    pub len_by_target: Vec<Len>,
    /// Names of declarations merged into this column by common-subexpression merging.
    pub aliases: Vec<String>,
}

/// A per-target parameter: one table column read by the protocol. The value of target `t` is
/// `Plan::targets[t].values[id]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Param {
    pub id: ParamId,
    /// `table.column`.
    pub name: String,
    pub table: String,
    pub column: String,
    #[serde(rename = "type")]
    pub ty: Type,
    /// Element count of a list column; 0 for a list of any length (`T[]`).
    pub count: Option<usize>,
}

/// A number exactly as written in the source: its decimal text (sign included, no `_`) and
/// the unit it was written in (`None` for a bare number). Binary floats cannot carry `7 %`
/// (0.07) back to exactly 7; every constant of the plan therefore keeps its decimal, and
/// conversions to another unit move the decimal point in the text ([`Exact::in_unit`]).
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Exact {
    pub number: String,
    pub unit: Option<&'static str>,
}

/// The power of ten of a unit relative to the base unit of its dimension; `%` relative to a
/// fraction. `None` for an unknown unit.
pub fn unit_exp10(unit: Option<&str>) -> Option<i32> {
    Some(match unit {
        None | Some("nt" | "C" | "M" | "kcal/mol") => 0,
        Some("%") => -2,
        Some("mM") => -3,
        Some("uM") => -6,
        Some("nM") => -9,
        Some("pM") => -12,
        Some(_) => return None,
    })
}

impl Exact {
    pub fn new(number: impl Into<String>, unit: Option<&'static str>) -> Exact {
        Exact {
            number: number.into(),
            unit,
        }
    }
    /// The number in `unit` (`None`: the base unit, or a fraction), correctly rounded from the
    /// decimal text: `7 %` in `%` is exactly 7.0, `0.07` in `%` is exactly 7.0, `2.6 nM` in
    /// `nM` is the `f64` nearest to 2.6.
    pub fn in_unit(&self, unit: Option<&str>) -> Option<f64> {
        let shift = unit_exp10(self.unit)? - unit_exp10(unit)?;
        upl_check::builtins::decimal(&self.number, shift)
    }
    /// The same number with the opposite sign.
    pub fn negated(&self) -> Exact {
        let number = match self.number.strip_prefix('-') {
            Some(rest) => rest.to_string(),
            None => format!("-{}", self.number),
        };
        Exact {
            number,
            unit: self.unit,
        }
    }
}

/// A number in base units given in `unit`: `value` printed with its shortest round-trip
/// decimal and the decimal point moved (`2.6` in `nM` is the `f64` nearest to 2.6e-9).
pub fn from_unit(value: f64, unit: Option<&str>) -> f64 {
    match unit_exp10(unit) {
        Some(0) | None => value,
        Some(exp) if value.is_finite() => {
            upl_check::builtins::decimal(&format!("{value:e}"), exp).unwrap_or(value)
        }
        Some(_) => value,
    }
}

/// A number in `unit` given in base units, by the same decimal route as [`from_unit`].
pub fn to_unit(value: f64, unit: Option<&str>) -> f64 {
    match unit_exp10(unit) {
        Some(0) | None => value,
        Some(exp) if value.is_finite() => {
            upl_check::builtins::decimal(&format!("{value:e}"), -exp).unwrap_or(value)
        }
        Some(_) => value,
    }
}

/// The value of a per-target parameter; numbers of quantity columns in base units.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum ParamValue {
    Seq(String),
    Int(i64),
    /// `value` in base units; `exact` is the cell as written, in the column's unit.
    Number {
        value: f64,
        #[serde(skip_serializing_if = "Option::is_none")]
        exact: Option<Exact>,
    },
    /// The string of a `text` column: the name of a modification.
    Text(String),
    List(Vec<ParamValue>),
}

impl ParamValue {
    pub fn number(&self) -> Option<f64> {
        match self {
            ParamValue::Int(v) => Some(*v as f64),
            ParamValue::Number { value, .. } => Some(*value),
            _ => None,
        }
    }
    pub fn int(&self) -> Option<i64> {
        match self {
            ParamValue::Int(v) => Some(*v),
            _ => None,
        }
    }
    pub fn seq(&self) -> Option<&str> {
        match self {
            ParamValue::Seq(s) => Some(s),
            _ => None,
        }
    }
    pub fn list(&self) -> &[ParamValue] {
        match self {
            ParamValue::List(items) => items,
            _ => &[],
        }
    }
    pub fn text(&self) -> Option<&str> {
        match self {
            ParamValue::Text(s) => Some(s),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Target {
    pub name: String,
    /// `gene`, `transcript`, `region` or `sequence`.
    pub kind: &'static str,
    /// The literal of a `sequence` target.
    pub sequence: Option<String>,
    /// A `transcript` target: the transcript id as written (version optional).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub transcript: Option<String>,
    /// A `transcript` target: the gene it states (`of GENE`), which binding verifies.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene: Option<String>,
    /// `(table, row)` names of the `with` bindings.
    pub rows: Vec<(String, String)>,
    /// One value per `Plan::params` entry.
    pub values: Vec<ParamValue>,
}

impl Target {
    /// The name under which the annotation knows the target's own gene: the stated gene of a
    /// `transcript` target, the name of every other target (a `gene` name; a `sequence` name
    /// that is a gene id counts as that gene). This, never `name`, is what gene-level
    /// measurements compare a hit with.
    pub fn gene_name(&self) -> &str {
        self.gene.as_deref().unwrap_or(&self.name)
    }

    /// Whether the target is looked up in the annotation (`gene`, `transcript`).
    pub fn annotated(&self) -> bool {
        matches!(self.kind, "gene" | "transcript")
    }
}

/// An integer expression of a sequence expression: slice positions and `cycle` counters.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum IntExpr {
    Const(i64),
    /// An `int` per-target parameter.
    Param(ParamId),
    /// The unit number; only inside `Finalize`.
    Index,
    /// The provisional number of a candidate: its 1-based number within its target in
    /// extraction order, known from `Extract` on. Only in plans of U-Probe YAML protocols
    /// (`plan.md`, "Provisional index"): where 0.7.0 filters or sorts on an attribute of a
    /// part that reads `probe_index`, the shadow columns those steps read use it in place
    /// of `index`.
    Candidate,
    Add(Box<IntExpr>, Box<IntExpr>),
    Neg(Box<IntExpr>),
    /// Element `index` (1-based) of an `int` list parameter.
    Element {
        list: ParamId,
        index: usize,
    },
    /// Element `((k - 1) mod n) + 1` of an `int` list parameter.
    Cycle {
        list: ParamId,
        k: Box<IntExpr>,
    },
    /// `mod(value, modulus)`: the remainder in `0 .. modulus - 1` (floored, also for a
    /// negative `value`); `modulus >= 1`.
    Mod {
        value: Box<IntExpr>,
        modulus: i64,
    },
    /// `if cond then a else b` (`upl.md` section 19).
    If {
        cond: Box<BoolExpr>,
        then: Box<IntExpr>,
        otherwise: Box<IntExpr>,
    },
}

/// The condition of a conditional expression (`upl.md` section 19): a boolean over the
/// integers of a candidate (`index`, per-target parameters, constants) and over measurement
/// columns.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum BoolExpr {
    Const(bool),
    And(Vec<BoolExpr>),
    Or(Vec<BoolExpr>),
    Not(Box<BoolExpr>),
    /// A comparison of two integer expressions.
    Int {
        lhs: IntExpr,
        op: Cmp,
        rhs: IntExpr,
    },
    /// A comparison on measurement columns, with the meaning it has in a filter: false on an
    /// undefined value.
    Columns(Cond),
}

impl BoolExpr {
    pub fn reads_index(&self) -> bool {
        match self {
            BoolExpr::And(items) | BoolExpr::Or(items) => items.iter().any(BoolExpr::reads_index),
            BoolExpr::Not(a) => a.reads_index(),
            BoolExpr::Int { lhs, rhs, .. } => lhs.reads_index() || rhs.reads_index(),
            BoolExpr::Const(_) | BoolExpr::Columns(_) => false,
        }
    }
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        match self {
            BoolExpr::And(items) | BoolExpr::Or(items) => items.iter().for_each(|i| i.columns(out)),
            BoolExpr::Not(a) => a.columns(out),
            BoolExpr::Int { lhs, rhs, .. } => {
                lhs.columns(out);
                rhs.columns(out);
            }
            BoolExpr::Columns(c) => out.extend(c.columns()),
            BoolExpr::Const(_) => {}
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            BoolExpr::And(items) | BoolExpr::Or(items) => {
                items.iter_mut().for_each(|i| i.map_columns(f))
            }
            BoolExpr::Not(a) => a.map_columns(f),
            BoolExpr::Int { lhs, rhs, .. } => {
                lhs.map_columns(f);
                rhs.map_columns(f);
            }
            BoolExpr::Columns(c) => c.map_columns(f),
            BoolExpr::Const(_) => {}
        }
    }
    pub fn params(&self, out: &mut Vec<ParamId>) {
        match self {
            BoolExpr::And(items) | BoolExpr::Or(items) => items.iter().for_each(|i| i.params(out)),
            BoolExpr::Not(a) => a.params(out),
            BoolExpr::Int { lhs, rhs, .. } => {
                lhs.params(out);
                rhs.params(out);
            }
            BoolExpr::Columns(c) => {
                for o in c.operands() {
                    if let Operand::Param(p) = o {
                        out.push(*p);
                    }
                }
            }
            BoolExpr::Const(_) => {}
        }
    }
}

/// A sequence expression over columns, per-target parameters and literals.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SeqExpr {
    Lit(String),
    Column(ColumnId),
    /// A `seq` per-target parameter (a table cell of the target's row).
    Param(ParamId),
    /// Element `index` (1-based) of a `seq` list parameter.
    Element {
        list: ParamId,
        index: usize,
    },
    /// Element `((k - 1) mod n) + 1` of a `seq` list parameter.
    Cycle {
        list: ParamId,
        k: IntExpr,
    },
    /// `distinct(list, index)` (`upl.md` 21.9): element `index` of a `seq` list parameter,
    /// never wrapping; past the end of the list the run stops (`E0579`). `design_wide`:
    /// the list is one for the whole design (the same value for every target) and the
    /// element is that of the unit's number counted through the targets in plan order.
    /// Reads `index`: only inside `Finalize`.
    Distinct {
        list: ParamId,
        design_wide: bool,
    },
    Concat(Vec<SeqExpr>),
    /// Reverse complement (IUPAC-aware).
    Rc(Box<SeqExpr>),
    Reverse(Box<SeqExpr>),
    /// Bases `from ..= to`, 1-based, negative from the 3' end.
    Slice {
        base: Box<SeqExpr>,
        from: IntExpr,
        to: IntExpr,
    },
    /// `if cond then a else b` (`upl.md` section 19).
    If {
        cond: BoolExpr,
        then: Box<SeqExpr>,
        otherwise: Box<SeqExpr>,
    },
}

impl IntExpr {
    pub fn reads_index(&self) -> bool {
        match self {
            IntExpr::Index => true,
            IntExpr::Candidate => false,
            IntExpr::Add(a, b) => a.reads_index() || b.reads_index(),
            IntExpr::Neg(a) => a.reads_index(),
            IntExpr::Cycle { k, .. } => k.reads_index(),
            IntExpr::Mod { value, .. } => value.reads_index(),
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => cond.reads_index() || then.reads_index() || otherwise.reads_index(),
            _ => false,
        }
    }
    /// The measurement columns the conditions inside the expression read.
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        match self {
            IntExpr::Add(a, b) => {
                a.columns(out);
                b.columns(out);
            }
            IntExpr::Neg(a) | IntExpr::Cycle { k: a, .. } | IntExpr::Mod { value: a, .. } => {
                a.columns(out)
            }
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.columns(out);
                then.columns(out);
                otherwise.columns(out);
            }
            _ => {}
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            IntExpr::Add(a, b) => {
                a.map_columns(f);
                b.map_columns(f);
            }
            IntExpr::Neg(a) | IntExpr::Cycle { k: a, .. } | IntExpr::Mod { value: a, .. } => {
                a.map_columns(f)
            }
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.map_columns(f);
                then.map_columns(f);
                otherwise.map_columns(f);
            }
            _ => {}
        }
    }
    pub fn params(&self, out: &mut Vec<ParamId>) {
        match self {
            IntExpr::Param(p) | IntExpr::Element { list: p, .. } => out.push(*p),
            IntExpr::Add(a, b) => {
                a.params(out);
                b.params(out);
            }
            IntExpr::Neg(a) | IntExpr::Mod { value: a, .. } => a.params(out),
            IntExpr::Cycle { list, k } => {
                out.push(*list);
                k.params(out);
            }
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.params(out);
                then.params(out);
                otherwise.params(out);
            }
            IntExpr::Const(_) | IntExpr::Index | IntExpr::Candidate => {}
        }
    }
}

impl SeqExpr {
    pub fn reads_index(&self) -> bool {
        match self {
            SeqExpr::Cycle { k, .. } => k.reads_index(),
            SeqExpr::Distinct { .. } => true,
            SeqExpr::Concat(items) => items.iter().any(SeqExpr::reads_index),
            SeqExpr::Rc(a) | SeqExpr::Reverse(a) => a.reads_index(),
            SeqExpr::Slice { base, from, to } => {
                base.reads_index() || from.reads_index() || to.reads_index()
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => cond.reads_index() || then.reads_index() || otherwise.reads_index(),
            _ => false,
        }
    }
    /// The columns the expression reads: sequence columns, and the measurement columns of
    /// the conditions inside it.
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        match self {
            SeqExpr::Column(c) => out.push(*c),
            SeqExpr::Cycle { k, .. } => k.columns(out),
            SeqExpr::Concat(items) => items.iter().for_each(|i| i.columns(out)),
            SeqExpr::Rc(a) | SeqExpr::Reverse(a) => a.columns(out),
            SeqExpr::Slice { base, from, to } => {
                base.columns(out);
                from.columns(out);
                to.columns(out);
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.columns(out);
                then.columns(out);
                otherwise.columns(out);
            }
            _ => {}
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            SeqExpr::Column(c) => *c = f(*c),
            SeqExpr::Cycle { k, .. } => k.map_columns(f),
            SeqExpr::Concat(items) => items.iter_mut().for_each(|i| i.map_columns(f)),
            SeqExpr::Rc(a) | SeqExpr::Reverse(a) => a.map_columns(f),
            SeqExpr::Slice { base, from, to } => {
                base.map_columns(f);
                from.map_columns(f);
                to.map_columns(f);
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.map_columns(f);
                then.map_columns(f);
                otherwise.map_columns(f);
            }
            _ => {}
        }
    }
    pub fn params(&self, out: &mut Vec<ParamId>) {
        match self {
            SeqExpr::Param(p)
            | SeqExpr::Element { list: p, .. }
            | SeqExpr::Distinct { list: p, .. } => out.push(*p),
            SeqExpr::Cycle { list, k } => {
                out.push(*list);
                k.params(out);
            }
            SeqExpr::Concat(items) => items.iter().for_each(|i| i.params(out)),
            SeqExpr::Rc(a) | SeqExpr::Reverse(a) => a.params(out),
            SeqExpr::Slice { base, from, to } => {
                base.params(out);
                from.params(out);
                to.params(out);
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                cond.params(out);
                then.params(out);
                otherwise.params(out);
            }
            SeqExpr::Lit(_) | SeqExpr::Column(_) => {}
        }
    }
}

/// A key of a map argument.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Key {
    Target(String),
    Column(ColumnId),
    /// A sequence of `lookup` (`upl.md` 22.3).
    Seq(String),
    /// An oligo by name: `strands:` of `conditions` (`upl.md` 23.5).
    Strand(String),
}

/// One LNA rule of a piece (`upl.md` 7.2): `at` is a position rule as `modify` holds it (a
/// list of bases, `every(n, start)` or `each(bases)`), counted from the first base of the
/// piece; with `region` inside these operands of the piece (inclusive), else along it.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LnaItem {
    pub at: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub region: Option<(usize, usize)>,
}

/// Where the LNA nucleotides of a measured sequence are (`upl.md` 7.2): the recipe the run
/// evaluates per row. A plan has one only for a measurement that reads a piece of an oligo
/// with `nucleotide("LNA")`.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LnaMask {
    /// No LNA, as long as the sequence.
    Plain(SeqExpr),
    /// A modified oligo or a part of one: its sequence, the operands it is concatenated
    /// from (empty when no rule names a region) and its rules.
    Piece {
        oligo: String,
        seq: SeqExpr,
        operands: Vec<SeqExpr>,
        items: Vec<LnaItem>,
    },
    Concat(Vec<LnaMask>),
    /// The complementary strand: its own nucleotides are DNA, those opposite are the LNAs.
    Rc(Box<LnaMask>),
    Slice {
        base: Box<LnaMask>,
        from: IntExpr,
        to: IntExpr,
    },
    If {
        cond: BoolExpr,
        then: Box<LnaMask>,
        otherwise: Box<LnaMask>,
    },
}

impl LnaMask {
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        match self {
            LnaMask::Plain(s) => s.columns(out),
            LnaMask::Piece { seq, operands, .. } => {
                seq.columns(out);
                operands.iter().for_each(|o| o.columns(out));
            }
            LnaMask::Concat(items) => items.iter().for_each(|i| i.columns(out)),
            LnaMask::Rc(a) => a.columns(out),
            LnaMask::Slice { base, from, to } => {
                base.columns(out);
                from.columns(out);
                to.columns(out);
            }
            LnaMask::If {
                cond,
                then,
                otherwise,
            } => {
                cond.columns(out);
                then.columns(out);
                otherwise.columns(out);
            }
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            LnaMask::Plain(s) => s.map_columns(f),
            LnaMask::Piece { seq, operands, .. } => {
                seq.map_columns(f);
                operands.iter_mut().for_each(|o| o.map_columns(f));
            }
            LnaMask::Concat(items) => items.iter_mut().for_each(|i| i.map_columns(f)),
            LnaMask::Rc(a) => a.map_columns(f),
            LnaMask::Slice { base, from, to } => {
                base.map_columns(f);
                from.map_columns(f);
                to.map_columns(f);
            }
            LnaMask::If {
                cond,
                then,
                otherwise,
            } => {
                cond.map_columns(f);
                then.map_columns(f);
                otherwise.map_columns(f);
            }
        }
    }
    /// The oligos the positions are taken from, in the order read.
    pub fn oligos<'a>(&'a self, out: &mut Vec<&'a str>) {
        match self {
            LnaMask::Plain(_) => {}
            LnaMask::Piece { oligo, .. } => {
                if !out.contains(&oligo.as_str()) {
                    out.push(oligo)
                }
            }
            LnaMask::Concat(items) => items.iter().for_each(|i| i.oligos(out)),
            LnaMask::Rc(a) | LnaMask::Slice { base: a, .. } => a.oligos(out),
            LnaMask::If {
                then, otherwise, ..
            } => {
                then.oligos(out);
                otherwise.oligos(out);
            }
        }
    }
}

/// A resolved argument of a measurement, a select step, a source or a record.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Value {
    /// The value of this column for each candidate.
    Column(ColumnId),
    /// The value of the candidate's target in the per-target parameter table.
    Param(ParamId),
    Int(i64),
    /// `exact`: the literal as written (`7 %`, `0.07`), absent for a computed value.
    Float {
        value: f64,
        #[serde(skip_serializing_if = "Option::is_none")]
        exact: Option<Exact>,
    },
    /// `value` in the base unit of the dimension; `exact`: the literal as written (`2.6 nM`).
    Quantity {
        value: f64,
        dim: Dim,
        #[serde(skip_serializing_if = "Option::is_none")]
        exact: Option<Exact>,
    },
    Bool(bool),
    /// An enumeration word.
    Word(String),
    Str(String),
    Range(Box<Value>, Box<Value>),
    List(Vec<Value>),
    Map(Vec<(Key, Value)>),
    /// `conditions`, `sample`, `modify`, or a helper call such as `copies(...)`: the function,
    /// the declared name of a record, and every field (defaults included).
    Record {
        function: String,
        name: Option<String>,
        fields: Vec<(String, Value)>,
    },
    SortKey {
        column: ColumnId,
        descending: bool,
    },
    /// The expression of a derived measurement (`upl.md` section 22).
    Arith(Arith),
}

impl Value {
    /// The number of a numeric constant, in base units.
    pub fn number(&self) -> Option<f64> {
        match self {
            Value::Int(v) => Some(*v as f64),
            Value::Float { value, .. } | Value::Quantity { value, .. } => Some(*value),
            _ => None,
        }
    }
    /// The number of a numeric constant in `unit` (`None`: base unit or fraction), taken from
    /// the decimal as written when the plan has it, else converted from the base value.
    pub fn number_in(&self, unit: Option<&str>) -> Option<f64> {
        match self {
            Value::Int(v) => Some(to_unit(*v as f64, unit)),
            Value::Float { value, exact } | Value::Quantity { value, exact, .. } => exact
                .as_ref()
                .and_then(|e| e.in_unit(unit))
                .or(Some(to_unit(*value, unit))),
            _ => None,
        }
    }
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        match self {
            Value::Column(c) | Value::SortKey { column: c, .. } => out.push(*c),
            Value::Range(a, b) => {
                a.columns(out);
                b.columns(out);
            }
            Value::List(items) => items.iter().for_each(|i| i.columns(out)),
            Value::Map(entries) => {
                for (k, v) in entries {
                    if let Key::Column(c) = k {
                        out.push(*c);
                    }
                    v.columns(out);
                }
            }
            Value::Record { fields, .. } => fields.iter().for_each(|(_, v)| v.columns(out)),
            Value::Arith(a) => a.columns(out),
            _ => {}
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            Value::Column(c) | Value::SortKey { column: c, .. } => *c = f(*c),
            Value::Range(a, b) => {
                a.map_columns(f);
                b.map_columns(f);
            }
            Value::List(items) => items.iter_mut().for_each(|i| i.map_columns(f)),
            Value::Map(entries) => {
                for (k, v) in entries {
                    if let Key::Column(c) = k {
                        *c = f(*c);
                    }
                    v.map_columns(f);
                }
            }
            Value::Record { fields, .. } => fields.iter_mut().for_each(|(_, v)| v.map_columns(f)),
            Value::Arith(a) => a.map_columns(f),
            _ => {}
        }
    }
    pub fn params(&self, out: &mut Vec<ParamId>) {
        match self {
            Value::Param(p) => out.push(*p),
            Value::Range(a, b) => {
                a.params(out);
                b.params(out);
            }
            Value::List(items) => items.iter().for_each(|i| i.params(out)),
            Value::Map(entries) => entries.iter().for_each(|(_, v)| v.params(out)),
            Value::Record { fields, .. } => fields.iter().for_each(|(_, v)| v.params(out)),
            Value::Arith(a) => a.params(out),
            _ => {}
        }
    }
}

/// How expensive one evaluation is; filter ordering sorts measurements by it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum CostClass {
    /// Arithmetic on the sequence or on other columns.
    Cheap,
    /// A folding call; also an external measurement without the flag `heavy`.
    Fold,
    /// A search in a reference index.
    Align,
    /// An external measurement with the flag `heavy`.
    HeavyExternal,
}

impl CostClass {
    pub fn as_str(self) -> &'static str {
        match self {
            CostClass::Cheap => "cheap",
            CostClass::Fold => "fold",
            CostClass::Align => "align",
            CostClass::HeavyExternal => "heavy-external",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum OnError {
    /// The candidate is removed: the measurement is also a filter.
    Drop,
    /// The run stops.
    Fail,
}

/// A parameter of an external signature, with what the wire protocol needs.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ExternParam {
    pub name: String,
    /// `seq`, `int`, `float`, `bool`, `conditions`, `measure`, `unit` or `words`.
    #[serde(rename = "type")]
    pub ty: &'static str,
    /// The declared unit of a `unit` parameter: the number on the wire is in this unit.
    pub unit: Option<&'static str>,
    /// Factor from the base unit (as held in the plan) to the declared unit.
    pub from_base: f64,
}

/// The plugin side of an external measurement or step.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct External {
    pub plugin: String,
    /// The function name on the wire.
    pub function: String,
    /// The declared signature in canonical form; compared with the plugin's at binding.
    pub signature: String,
    pub params: Vec<ExternParam>,
    /// Declared unit of the result and the factor from that unit to the base unit.
    pub result_unit: Option<&'static str>,
    pub result_to_base: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PartLayout {
    pub name: String,
    pub column: ColumnId,
    /// As declared.
    pub declared: Len,
    /// Narrowed by the window length and the other parts.
    pub len: Len,
}

/// Produces the candidates: every window of every target, every layout of the parts.
/// Rows come out by target (declaration order), then start, then window length, then layout.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Extract {
    /// `genome`, `mrna`, `cds`, `utr` or `literal`.
    pub source: String,
    pub source_args: Vec<(String, Value)>,
    /// Window length in nt.
    pub length: Len,
    /// Distance between window starts in nt.
    pub step: u64,
    pub parts: Vec<PartLayout>,
    pub site: ColumnId,
    pub start: ColumnId,
    pub end: ColumnId,
    pub from: Vec<String>,
}

/// Builds one sequence column. Pure.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Build {
    pub out: ColumnId,
    pub expr: SeqExpr,
    pub from: Vec<String>,
}

/// Computes one measurement column (and its detail columns). Pure: the value of a row depends
/// only on the arguments, so one evaluation per distinct `dedup_key` tuple suffices.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Measure {
    pub out: ColumnId,
    /// Built-in function, or `plugin.function`.
    pub function: String,
    /// Arguments in signature order, defaults included; a `conditions` or `sample` argument is
    /// a `Value::Record` with every field in base units.
    pub args: Vec<(String, Value)>,
    pub cost: CostClass,
    pub needs_reference: bool,
    pub external: Option<External>,
    /// External measurements only. `drop` makes the node an implicit filter.
    pub on_error: Option<OnError>,
    /// Detail columns known statically.
    pub details: Vec<ColumnId>,
    /// External measurements may return further detail values, named only at run time.
    pub dynamic_details: bool,
    /// The sequence arguments: rows with equal values in these columns have equal results.
    /// Empty for a measurement derived from other measurements (`spread`).
    pub dedup_key: Vec<ColumnId>,
    /// The back end (and index) that evaluates it; measurements of one back end can share a call.
    pub backend: String,
    /// Set by the batching pass.
    pub batch: Option<BatchId>,
    pub from: Vec<String>,
    /// The LNA positions of its sequence arguments, by argument name (`upl.md` 7.2): the
    /// measurement is evaluated with them. Empty, and absent from the serialisation, for
    /// every measurement that reads no LNA.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub lna: Vec<(String, LnaMask)>,
    /// The measurement reads LNA and scores it as DNA: the reason (`rna_target`, `hairpin`,
    /// `formula`, `search`, `complex`, `not_placed`). Absent otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lna_as_dna: Option<String>,
}

impl Measure {
    /// The `conditions` record the measurement is evaluated at.
    pub fn conditions(&self) -> Option<&Value> {
        self.args
            .iter()
            .map(|(_, v)| v)
            .find(|v| matches!(v, Value::Record { function, .. } if function == "conditions"))
    }
    pub fn drops(&self) -> bool {
        self.on_error == Some(OnError::Drop)
    }
    /// The expression of a derived measurement (`measure x = a / (1 + b)`, `upl.md`
    /// section 22): the one argument of the function `arith`.
    pub fn arith(&self) -> Option<&Arith> {
        match self.args.as_slice() {
            [(_, Value::Arith(a))] if self.function == "arith" && self.external.is_none() => {
                Some(a)
            }
            _ => None,
        }
    }
    pub fn reads(&self) -> Vec<ColumnId> {
        let mut out = Vec::new();
        self.args.iter().for_each(|(_, v)| v.columns(&mut out));
        self.lna.iter().for_each(|(_, m)| m.columns(&mut out));
        out
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Cmp {
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
}

impl Cmp {
    pub fn as_str(self) -> &'static str {
        match self {
            Cmp::Lt => "<",
            Cmp::Le => "<=",
            Cmp::Gt => ">",
            Cmp::Ge => ">=",
            Cmp::Eq => "==",
        }
    }
    pub fn holds(self, a: f64, b: f64) -> bool {
        match self {
            Cmp::Lt => a < b,
            Cmp::Le => a <= b,
            Cmp::Gt => a > b,
            Cmp::Ge => a >= b,
            Cmp::Eq => a == b,
        }
    }
}

/// One side of a comparison.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Operand {
    Column(ColumnId),
    /// A per-target parameter.
    Param(ParamId),
    /// A constant; quantities in base units. `exact`: the literal as written.
    Number {
        value: f64,
        #[serde(rename = "type")]
        ty: Type,
        #[serde(skip_serializing_if = "Option::is_none")]
        exact: Option<Exact>,
    },
}

/// A boolean expression over columns. A comparison on an undefined value is false.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Cond {
    Const(bool),
    And(Vec<Cond>),
    Or(Vec<Cond>),
    Not(Box<Cond>),
    Compare {
        lhs: Operand,
        op: Cmp,
        rhs: Operand,
    },
    /// `low <= value and value <= high`.
    In {
        value: Operand,
        low: Operand,
        high: Operand,
    },
    /// A `bool` column.
    Test(ColumnId),
}

impl Cond {
    pub fn operands(&self) -> Vec<&Operand> {
        let mut out = Vec::new();
        self.walk(&mut |c| match c {
            Cond::Compare { lhs, rhs, .. } => out.extend([lhs, rhs]),
            Cond::In { value, low, high } => out.extend([value, low, high]),
            _ => {}
        });
        out
    }
    fn walk<'a>(&'a self, f: &mut dyn FnMut(&'a Cond)) {
        f(self);
        match self {
            Cond::And(items) | Cond::Or(items) => items.iter().for_each(|c| c.walk(f)),
            Cond::Not(c) => c.walk(f),
            _ => {}
        }
    }
    pub fn columns(&self) -> Vec<ColumnId> {
        let mut out: Vec<ColumnId> = Vec::new();
        self.walk(&mut |c| {
            if let Cond::Test(col) = c {
                out.push(*col);
            }
        });
        for o in self.operands() {
            if let Operand::Column(c) = o {
                out.push(*c);
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        let op = |o: &mut Operand| {
            if let Operand::Column(c) = o {
                *c = f(*c);
            }
        };
        match self {
            Cond::And(items) | Cond::Or(items) => items.iter_mut().for_each(|c| c.map_columns(f)),
            Cond::Not(c) => c.map_columns(f),
            Cond::Compare { lhs, rhs, .. } => {
                op(lhs);
                op(rhs);
            }
            Cond::In { value, low, high } => {
                op(value);
                op(low);
                op(high);
            }
            Cond::Test(c) => *c = f(*c),
            Cond::Const(_) => {}
        }
    }
}

impl Cond {
    pub fn params(&self, out: &mut Vec<ParamId>) {
        for o in self.operands() {
            if let Operand::Param(p) = o {
                out.push(*p);
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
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
    /// IEEE 754 double arithmetic; the caller turns a result that is not finite into
    /// "undefined".
    pub fn apply(self, a: f64, b: f64) -> f64 {
        match self {
            ArithOp::Add => a + b,
            ArithOp::Sub => a - b,
            ArithOp::Mul => a * b,
            ArithOp::Div => a / b,
        }
    }
}

/// `min` or `max` of a derived measurement (`upl.md` 22.6).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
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
    /// The smaller or the larger of two defined values; undefined when one is.
    pub fn apply(self, a: f64, b: f64) -> f64 {
        if a.is_nan() || b.is_nan() {
            f64::NAN
        } else {
            match self {
                Extreme::Min => a.min(b),
                Extreme::Max => a.max(b),
            }
        }
    }
}

/// Arithmetic over measurement columns and constants: the value of a derived measurement
/// (`upl.md` section 22). Row-wise and pure, like every measurement.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Arith {
    /// A measurement column, a constant (base units) or a parameter: the cell of the row
    /// the candidate's target binds, and for a list parameter (only inside
    /// [`Arith::Reduce`]) the element the reduction is at.
    Operand(Operand),
    Neg(Box<Arith>),
    Binary {
        op: ArithOp,
        lhs: Box<Arith>,
        rhs: Box<Arith>,
    },
    /// How many of the conditions hold; a comparison on an undefined value does not.
    Count(Vec<Cond>),
    /// `abs(x)`.
    Abs(Box<Arith>),
    /// `min(a, b, ...)`, `max(a, b, ...)` of two or more values.
    Extreme {
        op: Extreme,
        args: Vec<Arith>,
    },
    /// `min(E)`, `max(E)`: `body` for every element of the list parameters it reads (all
    /// of one length per target), reduced; `otherwise` for a target whose lists are
    /// empty, undefined without it.
    Reduce {
        op: Extreme,
        body: Box<Arith>,
        #[serde(skip_serializing_if = "Option::is_none")]
        otherwise: Option<Operand>,
    },
}

impl Arith {
    fn walk<'a>(&'a self, operand: &mut dyn FnMut(&'a Operand), cond: &mut dyn FnMut(&'a Cond)) {
        match self {
            Arith::Operand(o) => operand(o),
            Arith::Neg(a) => a.walk(operand, cond),
            Arith::Binary { lhs, rhs, .. } => {
                lhs.walk(operand, cond);
                rhs.walk(operand, cond);
            }
            Arith::Count(conds) => conds.iter().for_each(cond),
            Arith::Abs(a) => a.walk(operand, cond),
            Arith::Extreme { args, .. } => args.iter().for_each(|a| a.walk(operand, cond)),
            Arith::Reduce {
                body, otherwise, ..
            } => {
                body.walk(operand, cond);
                if let Some(o) = otherwise {
                    operand(o);
                }
            }
        }
    }
    /// The list parameters a reduction reads, in the order of the expression.
    pub fn list_params(&self, params: &[Param]) -> Vec<ParamId> {
        let mut found = Vec::new();
        self.walk(
            &mut |o| {
                if let Operand::Param(p) = o {
                    if params.get(*p).is_some_and(|x| x.count.is_some()) && !found.contains(p) {
                        found.push(*p);
                    }
                }
            },
            &mut |_| {},
        );
        found
    }
    pub fn columns(&self, out: &mut Vec<ColumnId>) {
        let mut found = Vec::new();
        self.walk(
            &mut |o| {
                if let Operand::Column(c) = o {
                    found.push(*c);
                }
            },
            &mut |_| {},
        );
        self.walk(&mut |_| {}, &mut |c| found.extend(c.columns()));
        for c in found {
            if !out.contains(&c) {
                out.push(c);
            }
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        match self {
            Arith::Operand(Operand::Column(c)) => *c = f(*c),
            Arith::Operand(_) => {}
            Arith::Neg(a) => a.map_columns(f),
            Arith::Binary { lhs, rhs, .. } => {
                lhs.map_columns(f);
                rhs.map_columns(f);
            }
            Arith::Count(conds) => conds.iter_mut().for_each(|c| c.map_columns(f)),
            Arith::Abs(a) => a.map_columns(f),
            Arith::Extreme { args, .. } => args.iter_mut().for_each(|a| a.map_columns(f)),
            Arith::Reduce { body, .. } => body.map_columns(f),
        }
    }
    pub fn params(&self, out: &mut Vec<ParamId>) {
        let mut found = Vec::new();
        self.walk(
            &mut |o| {
                if let Operand::Param(p) = o {
                    found.push(*p);
                }
            },
            &mut |_| {},
        );
        self.walk(&mut |_| {}, &mut |c| c.params(&mut found));
        out.extend(found);
    }
}

/// A `require` declaration a filter comes from.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Require {
    /// The condition as written, in canonical form.
    pub text: String,
    #[serde(skip)]
    pub span: Span,
    pub from: Vec<String>,
}

/// Keeps the rows for which `cond` holds; the order of the kept rows is unchanged.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Filter {
    pub cond: Cond,
    /// The columns it reads: the filter can run as soon as these are computed.
    pub waits_for: Vec<ColumnId>,
    /// The `require` declarations it comes from. In an unoptimised plan `cond` is the
    /// conjunction of all of them, one item each.
    pub requires: Vec<Require>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Scope {
    /// Called once per target, with that target's rows.
    PerTarget,
    /// Called once with all rows.
    Pool,
}

/// What a select step does to the rows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Effect {
    /// Returns a subset of the rows it receives.
    Remove,
    /// Reorders the rows (`order`).
    Reorder,
    /// Evaluation only (`isoform_coverage`).
    Report,
}

/// One step of `select`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Step {
    /// Built-in step, or `plugin.function`.
    pub function: String,
    pub args: Vec<(String, Value)>,
    pub scope: Scope,
    pub effect: Effect,
    pub cost: CostClass,
    pub needs_reference: bool,
    pub external: Option<External>,
    /// Columns the step adds (`avoid_clusters`).
    pub adds: Vec<ColumnId>,
    pub from: Vec<String>,
    /// `dimer_limit`: the LNA positions of the emitted oligos it reads, by oligo column
    /// (`upl.md` 7.2). Empty, and absent from the serialisation, without LNA.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub lna: Vec<(ColumnId, LnaMask)>,
}

impl Step {
    pub fn reads(&self) -> Vec<ColumnId> {
        let mut out = Vec::new();
        self.args.iter().for_each(|(_, v)| v.columns(&mut out));
        for (c, m) in &self.lna {
            out.push(*c);
            m.columns(&mut out);
        }
        out
    }
}

/// Numbers the surviving rows of each target from 1 in their current order (`index`), then
/// evaluates `builds` and `measures` in that order. In an unoptimised plan these lists hold
/// every build and measurement (a full second build); finalize minimisation leaves only the
/// index-dependent ones.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Finalize {
    pub index: ColumnId,
    pub builds: Vec<Build>,
    pub measures: Vec<Measure>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct EmitOligo {
    pub name: String,
    pub column: ColumnId,
    /// The `modify` record of the oligo.
    pub modification: Option<Value>,
    /// Where the parts are that the record names (`of:`, `boundary`); absent when it names
    /// none, so that positions count along the oligo.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layout: Option<Layout>,
}

/// The oligo of a `modify` taken apart for the positions that count inside a part
/// (`upl.md` 7.1). `emit` evaluates the operands for each row: their lengths give the place
/// of every part in that row's oligo.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Layout {
    /// The operands of the concatenation the oligo is, 5' to 3'.
    pub operands: Vec<SeqExpr>,
    /// Per item of `internal:`, in the order written: the inclusive operand ranges of the
    /// part named by `of:` (one per occurrence), or of the left part of `boundary(A, B)`
    /// wherever `B` follows it; empty for an item that names no part.
    pub regions: Vec<Vec<(usize, usize)>>,
}

impl EmitOligo {
    /// The columns the modification reads besides the oligo.
    fn columns(&self, out: &mut Vec<ColumnId>) {
        if let Some(m) = &self.modification {
            m.columns(out);
        }
        if let Some(l) = &self.layout {
            l.operands.iter().for_each(|e| e.columns(out));
        }
    }
    fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        self.column = f(self.column);
        if let Some(m) = &mut self.modification {
            m.map_columns(f);
        }
        if let Some(l) = &mut self.layout {
            l.operands.iter_mut().for_each(|e| e.map_columns(f));
        }
    }
}

/// A column of `probes.tsv`. Two names may share one column after merging.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct OutColumn {
    pub name: String,
    pub column: ColumnId,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Summary {
    pub columns: Vec<OutColumn>,
    pub stats: Vec<String>,
    /// `rna`, `dna` or `none`.
    pub report: String,
    pub embed_raw: bool,
}

/// Writes the surviving rows in their current order.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Emit {
    /// The synthesised oligos: together one unit.
    pub oligos: Vec<EmitOligo>,
    /// Every column of the output table, in order.
    pub columns: Vec<OutColumn>,
    pub summary: Summary,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    Candidates,
    Select,
    Finalize,
    Emit,
}

impl Stage {
    pub fn as_str(self) -> &'static str {
        match self {
            Stage::Candidates => "candidates",
            Stage::Select => "select",
            Stage::Finalize => "finalize",
            Stage::Emit => "emit",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Op {
    Extract(Extract),
    Build(Build),
    Measure(Measure),
    Filter(Filter),
    Select(Step),
    Finalize(Finalize),
    Emit(Emit),
}

impl Op {
    pub fn name(&self) -> &'static str {
        match self {
            Op::Extract(_) => "extract",
            Op::Build(_) => "build",
            Op::Measure(_) => "measure",
            Op::Filter(_) => "filter",
            Op::Select(_) => "select",
            Op::Finalize(_) => "finalize",
            Op::Emit(_) => "emit",
        }
    }
    pub fn stage(&self) -> Stage {
        match self {
            Op::Select(_) => Stage::Select,
            Op::Finalize(_) => Stage::Finalize,
            Op::Emit(_) => Stage::Emit,
            _ => Stage::Candidates,
        }
    }
    /// The columns the node reads (for `Finalize`: those not defined inside it).
    pub fn reads(&self) -> Vec<ColumnId> {
        let mut out = Vec::new();
        match self {
            Op::Extract(x) => x.source_args.iter().for_each(|(_, v)| v.columns(&mut out)),
            Op::Build(b) => b.expr.columns(&mut out),
            Op::Measure(m) => out = m.reads(),
            Op::Filter(f) => out = f.cond.columns(),
            Op::Select(s) => out = s.reads(),
            Op::Finalize(f) => {
                f.builds.iter().for_each(|b| b.expr.columns(&mut out));
                f.measures.iter().for_each(|m| out.extend(m.reads()));
                let defs = self.defines();
                out.retain(|c| !defs.contains(c));
            }
            Op::Emit(e) => {
                out.extend(e.oligos.iter().map(|o| o.column));
                e.oligos.iter().for_each(|o| o.columns(&mut out));
                out.extend(e.columns.iter().map(|c| c.column));
                out.extend(e.summary.columns.iter().map(|c| c.column));
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
    /// The columns the node defines.
    pub fn defines(&self) -> Vec<ColumnId> {
        match self {
            Op::Extract(x) => {
                let mut out = vec![x.site, x.start, x.end];
                out.extend(x.parts.iter().map(|p| p.column));
                out
            }
            Op::Build(b) => vec![b.out],
            Op::Measure(m) => std::iter::once(m.out)
                .chain(m.details.iter().copied())
                .collect(),
            Op::Select(s) => s.adds.clone(),
            Op::Finalize(f) => {
                let mut out = vec![f.index];
                out.extend(f.builds.iter().map(|b| b.out));
                for m in &f.measures {
                    out.push(m.out);
                    out.extend(m.details.iter().copied());
                }
                out
            }
            Op::Filter(_) | Op::Emit(_) => Vec::new(),
        }
    }
    /// Whether the node can remove rows.
    pub fn removes_rows(&self) -> bool {
        match self {
            Op::Filter(_) => true,
            Op::Measure(m) => m.drops(),
            Op::Select(s) => s.effect == Effect::Remove,
            Op::Finalize(f) => f.measures.iter().any(Measure::drops),
            _ => false,
        }
    }
    pub fn map_columns(&mut self, f: &dyn Fn(ColumnId) -> ColumnId) {
        let measure = |m: &mut Measure| {
            m.out = f(m.out);
            m.args.iter_mut().for_each(|(_, v)| v.map_columns(f));
            m.details.iter_mut().for_each(|c| *c = f(*c));
            m.dedup_key.iter_mut().for_each(|c| *c = f(*c));
            m.lna.iter_mut().for_each(|(_, l)| l.map_columns(f));
        };
        let build = |b: &mut Build| {
            b.out = f(b.out);
            b.expr.map_columns(f);
        };
        match self {
            Op::Extract(x) => {
                x.site = f(x.site);
                x.start = f(x.start);
                x.end = f(x.end);
                x.parts.iter_mut().for_each(|p| p.column = f(p.column));
                x.source_args.iter_mut().for_each(|(_, v)| v.map_columns(f));
            }
            Op::Build(b) => build(b),
            Op::Measure(m) => measure(m),
            Op::Filter(x) => {
                x.cond.map_columns(f);
                x.waits_for.iter_mut().for_each(|c| *c = f(*c));
                x.waits_for.sort_unstable();
                x.waits_for.dedup();
            }
            Op::Select(s) => {
                s.args.iter_mut().for_each(|(_, v)| v.map_columns(f));
                s.adds.iter_mut().for_each(|c| *c = f(*c));
                for (c, l) in s.lna.iter_mut() {
                    *c = f(*c);
                    l.map_columns(f);
                }
            }
            Op::Finalize(x) => {
                x.index = f(x.index);
                x.builds.iter_mut().for_each(build);
                x.measures.iter_mut().for_each(measure);
            }
            Op::Emit(e) => {
                e.oligos.iter_mut().for_each(|o| o.map_columns(f));
                e.columns.iter_mut().for_each(|c| c.column = f(c.column));
                e.summary
                    .columns
                    .iter_mut()
                    .for_each(|c| c.column = f(c.column));
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Node {
    /// Position in `Plan::nodes`.
    pub id: NodeId,
    pub stage: Stage,
    #[serde(flatten)]
    pub op: Op,
}

/// Measurements of one back end with no row-removing node between them: the executor may
/// evaluate them with one call, issued where the first member stands.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Batch {
    pub id: BatchId,
    pub backend: String,
    pub stage: Stage,
    /// Output columns of the member measurements, in plan order.
    pub measures: Vec<ColumnId>,
    /// The distinct sequence columns the call needs.
    pub sequences: Vec<ColumnId>,
}

/// The files of an inline reference, as written in the protocol (relative paths are relative
/// to the protocol file).
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ReferenceFiles {
    pub fasta: String,
    pub gtf: Option<String>,
    pub index_dir: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Plan {
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub legacy_salt: bool,
    pub protocol: String,
    pub description: Option<String>,
    /// `None`: literal targets only, nothing reads a reference.
    pub reference: Option<String>,
    /// The files of an inline reference (`reference NAME(fasta: ..., gtf: ...)`), as written;
    /// `None` for a key of the registry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference_files: Option<ReferenceFiles>,
    /// `min_intron: N nt` of the `reference` declaration, when the protocol states it
    /// (`upl.md` 9.2); `None` (and no key in the serialised plan): the default applies.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_intron: Option<u32>,
    /// The names of the passes applied, in the order they ran; empty for an unoptimised plan.
    pub passes: Vec<String>,
    /// The per-target parameter table: one column per entry of `params`, one row per target.
    pub params: Vec<Param>,
    pub targets: Vec<Target>,
    pub columns: Vec<Column>,
    /// Execution order.
    pub nodes: Vec<Node>,
    pub batches: Vec<Batch>,
    /// What the passes found (`W01xx`); rendered by the command line like other diagnostics.
    #[serde(skip)]
    pub notes: Vec<Diagnostic>,
    /// The `relax` declaration: staged re-evaluation for targets with too few units
    /// (`compiler/spec/plan.md` 10). Absent without one, and in the plan of a level.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub relax: Option<Relax>,
    /// Where the declarations of the plan are in the source, for run-time diagnostics.
    #[serde(skip)]
    pub spans: Spans,
    /// The design-level oligos (`upl.md` 21), one group per level: built, measured and
    /// checked once, before any window is cut. Empty, and absent from the serialised plan,
    /// for a protocol without one.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub design: Vec<DesignGroup>,
    /// The complexes a measurement reads (`upl.md` 23): strands, helices, junctions and the
    /// declared junction energy. Empty, and absent from the serialised plan, for a protocol
    /// that measures none.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub complexes: Vec<Complex>,
}

/// One helix of a complex: two strands (indexes into `Complex::strands`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ComplexHelix {
    pub a: usize,
    pub b: usize,
    /// `pair(x, y)` as declared.
    pub pair: String,
    /// One strand is the target: scored with the parameter set of the target type.
    pub on_target: bool,
}

/// Helix ends that meet on a strand with no base between them.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ComplexJunction {
    /// Indexes into `Complex::helices`.
    pub helices: Vec<usize>,
    /// A ring of helix ends (a three-way junction); open: a chain (two helices stacked
    /// across a nick).
    pub closed: bool,
}

/// A declared multi-strand complex. The measurements `complex_fraction` and `complex_dg`
/// name it; the sequences of its strands and helices are arguments of each measurement
/// (`strands`, `helices`: one column per strand and per helix, in the order here).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Complex {
    pub name: String,
    /// The first strand is the anchor; `target` names the target.
    pub strands: Vec<String>,
    pub helices: Vec<ComplexHelix>,
    pub junctions: Vec<ComplexJunction>,
    /// The declared free energy of one complete junction, kcal/mol, with its text and
    /// source as written.
    pub junction: f64,
    pub junction_text: String,
    pub junction_from: Vec<String>,
    /// `rna`, `dna` or `cdna` when the target is a strand.
    pub target: Option<String>,
    /// With `NAME * n` (`upl.md` 23.5): the copies of each strand, in the order of
    /// `strands`. Empty, and absent from the serialised plan, for a complex without copies.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub copies: Vec<usize>,
}

impl Complex {
    /// The identical sites of a complex with copies; 1 without.
    pub fn sites(&self) -> usize {
        self.copies.iter().copied().max().unwrap_or(1)
    }

    /// One line per fact: for `plan` and `explain`.
    pub fn lines(&self) -> Vec<String> {
        let written: Vec<String> = self
            .strands
            .iter()
            .enumerate()
            .map(|(i, s)| match self.copies.get(i) {
                Some(n) if *n > 1 => format!("{s} * {n}"),
                _ => s.clone(),
            })
            .collect();
        let mut out = vec![format!(
            "strands  {} (anchor {})",
            written.join(", "),
            self.strands.first().map_or("", String::as_str)
        )];
        if self.sites() > 1 {
            out.push(format!(
                "sites    {} identical, independent, on {}",
                self.sites(),
                self.strands.first().map_or("", String::as_str)
            ));
        }
        for (i, h) in self.helices.iter().enumerate() {
            let set = match (&self.target, h.on_target) {
                (Some(t), true) if t == "rna" => "RNA/DNA",
                _ => "DNA/DNA",
            };
            out.push(format!(
                "helix h{i}  {}  [{} - {}, {set}]",
                h.pair, self.strands[h.a], self.strands[h.b]
            ));
        }
        for j in &self.junctions {
            let helices: Vec<String> = j.helices.iter().map(|h| format!("h{h}")).collect();
            let kind = match (j.closed, j.helices.len()) {
                (true, n) => format!("{n}-way junction"),
                (false, 2) => "two helices stacked across a nick".to_string(),
                (false, n) => format!("open chain of {n} helices"),
            };
            out.push(format!(
                "junction {}  [{kind}; {} when all of them are formed]",
                helices.join(" "),
                self.junction_text
            ));
        }
        if self.junctions.is_empty() && self.sites() > 1 {
            out.push("junction none: the sites are independent".into());
        } else if self.junctions.is_empty() {
            out.push("junction none derived: the declared junction energy is not used".into());
        }
        let from: Vec<String> = self
            .junction_from
            .iter()
            .map(|f| format!("from \"{f}\""))
            .collect();
        out.push(format!(
            "junction energy  {} {}",
            self.junction_text,
            from.join(" ")
        ));
        out
    }
}

/// One instance of a design-level group: the design itself, a target, or a table row.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DesignInstance {
    /// The target or the row; empty for the design.
    pub name: String,
    /// The targets the instance belongs to: the target itself; the targets that bind the
    /// row (none for a row no target binds); none for the design.
    pub targets: Vec<String>,
    /// One value per `DesignGroup::params` entry.
    pub values: Vec<ParamValue>,
}

/// A design-level oligo: a column of its group.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DesignOligo {
    pub name: String,
    pub column: ColumnId,
    /// The record of its `modify` declaration.
    pub modification: Option<Value>,
    /// Where the parts are that the record names, as for an emitted oligo.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub layout: Option<Layout>,
    /// The measurements of this oligo, in declaration order.
    pub measures: Vec<OutColumn>,
}

/// The design-level oligos of one level (`design`, `target`, `row` of one table) with their
/// measurements and requirements. A small plan of its own: `columns` and `params` are
/// numbered within the group, and row `i` of its table is `instances[i]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DesignGroup {
    /// `design`, `target`, `row` or `element`.
    pub level: &'static str,
    /// The table of a `row` or `element` group.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub table: Option<String>,
    /// The column of an `element` group: one instance per sequence of it, named by its row
    /// (`ROW` for a `seq` column, `ROW[k]` for the k-th element of a `seq[n]` column).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub column: Option<String>,
    pub instances: Vec<DesignInstance>,
    pub params: Vec<Param>,
    pub columns: Vec<Column>,
    /// Builds and measurements in execution order.
    pub nodes: Vec<Node>,
    /// The design-level requirements: `cond` is the conjunction, one item per `require`.
    /// Unlike the filter of the plan it removes nothing: an instance that fails is an error
    /// of the run (`E0568`).
    pub requires: Option<Filter>,
    pub oligos: Vec<DesignOligo>,
}

impl DesignGroup {
    /// `per design`, `per target`, `per row of TABLE`, `per element of TABLE.COLUMN`.
    pub fn per(&self) -> String {
        match (&self.table, &self.column) {
            (Some(table), Some(column)) => format!("per element of {table}.{column}"),
            (Some(table), None) => format!("per row of {table}"),
            _ => format!("per {}", self.level),
        }
    }

    /// The group as a plan the executor's builds and measurements run on: one "target" per
    /// instance, no windows.
    pub fn as_plan(&self, parent: &Plan) -> Plan {
        Plan {
            legacy_salt: parent.legacy_salt,
            protocol: parent.protocol.clone(),
            description: None,
            reference: None,
            reference_files: None,
            min_intron: None,
            passes: Vec::new(),
            params: self.params.clone(),
            targets: self
                .instances
                .iter()
                .map(|i| Target {
                    name: i.name.clone(),
                    kind: "sequence",
                    sequence: Some(String::new()),
                    transcript: None,
                    gene: None,
                    rows: Vec::new(),
                    values: i.values.clone(),
                })
                .collect(),
            columns: self.columns.clone(),
            nodes: self.nodes.clone(),
            batches: Vec::new(),
            notes: Vec::new(),
            relax: None,
            spans: parent.spans.clone(),
            design: Vec::new(),
            complexes: parent.complexes.clone(),
        }
    }
}

/// The source spans of the declarations a plan comes from. They are no part of the plan's
/// meaning: two plans that differ only here are equal.
#[derive(Debug, Clone, Default)]
pub struct Spans {
    /// The `reference` declaration (empty without one).
    pub reference: Span,
    /// The site, the sequences and the measurements, by column name.
    pub columns: Vec<(String, Span)>,
    /// The steps of `select`, by function name, in the order written.
    pub steps: Vec<(String, Span)>,
    /// `summary(...)`, when written.
    pub summary: Span,
}

impl PartialEq for Spans {
    fn eq(&self, _: &Spans) -> bool {
        true
    }
}

impl Spans {
    /// The declaration of a column (`Span::default()` when it has none in the source).
    pub fn column(&self, name: &str) -> Span {
        self.columns
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, s)| *s)
            .unwrap_or_default()
    }

    /// The select step that calls `function`.
    pub fn step(&self, function: &str) -> Span {
        self.steps
            .iter()
            .find(|(n, _)| n == function)
            .map(|(_, s)| *s)
            .unwrap_or_default()
    }
}

/// `relax when count < N`: after `select`, every target with fewer units than its threshold
/// is evaluated again with the plan of level 1, then those still short with level 2, ...
/// Units kept at an earlier level stay; measurements already computed are reused.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Relax {
    /// The count below which a target is relaxed, per target.
    pub threshold: Vec<i64>,
    /// The threshold as written.
    pub threshold_text: String,
    pub levels: Vec<RelaxLevel>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RelaxLevel {
    /// What the level replaces: `(now, was)` in canonical text.
    pub changes: Vec<(String, String)>,
    /// The plan with this level and every earlier one applied: the same columns and node
    /// order as the plan itself, different constants.
    pub plan: Plan,
}

impl Plan {
    pub fn column(&self, id: ColumnId) -> &Column {
        &self.columns[id]
    }
    pub fn column_named(&self, name: &str) -> Option<&Column> {
        self.columns
            .iter()
            .find(|c| c.name == name || c.aliases.iter().any(|a| a == name))
    }
    /// Sets `id` and `stage` of every node from its position and operation.
    pub fn renumber(&mut self) {
        for (i, n) in self.nodes.iter_mut().enumerate() {
            n.id = i;
            n.stage = n.op.stage();
        }
    }
    pub fn push(&mut self, op: Op) {
        let id = self.nodes.len();
        self.nodes.push(Node {
            id,
            stage: op.stage(),
            op,
        });
    }
    /// Every measurement of the plan in execution order, those inside `Finalize` included.
    pub fn measures(&self) -> Vec<&Measure> {
        let mut out = Vec::new();
        for n in &self.nodes {
            match &n.op {
                Op::Measure(m) => out.push(m),
                Op::Finalize(f) => out.extend(f.measures.iter()),
                _ => {}
            }
        }
        out
    }
    pub fn finalize(&self) -> Option<&Finalize> {
        self.nodes.iter().find_map(|n| match &n.op {
            Op::Finalize(f) => Some(f),
            _ => None,
        })
    }
    pub fn emit(&self) -> Option<&Emit> {
        self.nodes.iter().find_map(|n| match &n.op {
            Op::Emit(e) => Some(e),
            _ => None,
        })
    }
    /// Removes the columns no node defines and renumbers the rest.
    pub fn compact(&mut self) {
        let mut defined = vec![false; self.columns.len()];
        for n in &self.nodes {
            for c in n.op.defines() {
                defined[c] = true;
            }
        }
        let mut map = vec![usize::MAX; self.columns.len()];
        let mut next = 0;
        for (i, d) in defined.iter().enumerate() {
            if *d {
                map[i] = next;
                next += 1;
            }
        }
        let f = |c: ColumnId| map[c];
        for n in &mut self.nodes {
            n.op.map_columns(&f);
        }
        for b in &mut self.batches {
            b.measures.iter_mut().for_each(|c| *c = f(*c));
            b.sequences.iter_mut().for_each(|c| *c = f(*c));
        }
        let old = std::mem::take(&mut self.columns);
        for (i, mut c) in old.into_iter().enumerate() {
            if defined[i] {
                c.id = map[i];
                if let Origin::Detail { of } = &mut c.origin {
                    *of = map[*of];
                }
                self.columns.push(c);
            }
        }
    }
}
