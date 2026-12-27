//! The UPL syntax tree.
//!
//! The tree follows the EBNF of `compiler/spec/upl.md` section 2 production by production.
//! Every node carries the byte [`Span`] of its source text. Literal text is kept as written
//! (numbers keep their digits and `_` separators, names keep their quoting), so that the
//! formatter can print it back and the checker can report on it.
//!
//! Layout trivia: `blank_before` / `blank_after` record empty lines in the source. They only
//! steer the formatter and are not part of the meaning of the tree.

use crate::span::Span;
use serde::Serialize;

/// A `//` comment. `text` is the comment as written, from `//` to the end of the line, without
/// trailing white space.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Comment {
    pub span: Span,
    pub text: String,
    /// An empty line separates this comment from what precedes it.
    pub blank_before: bool,
    /// An empty line separates this comment from what follows it.
    pub blank_after: bool,
}

/// Comments attached to a node (see the crate documentation for the attachment rule).
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct Trivia {
    /// Comments on the lines before the node, in source order.
    pub leading: Vec<Comment>,
    /// The comment after the node on its last line.
    pub trailing: Option<Comment>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Ident {
    pub span: Span,
    pub name: String,
}

/// A string literal; `value` is the text with escapes resolved.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StrLit {
    pub span: Span,
    pub value: String,
}

/// `Name = IDENT | STRING`: a thing named by the outside world.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum Name {
    Ident(Ident),
    Str(StrLit),
}

impl Name {
    pub fn span(&self) -> Span {
        match self {
            Name::Ident(i) => i.span,
            Name::Str(s) => s.span,
        }
    }

    /// The name itself, whichever way it was written.
    pub fn text(&self) -> &str {
        match self {
            Name::Ident(i) => &i.name,
            Name::Str(s) => &s.value,
        }
    }
}

/// One `from "source"` clause.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct From {
    pub span: Span,
    pub source: StrLit,
}

/// `accept reference_hits "reason"` closing an `oligo` or a `table` (`upl.md` 21.8): the
/// reference check `W0610` still searches the sequences of the declaration and reports their
/// hits as accepted. The two words are contextual.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Accept {
    /// From `accept` to the end of the reason.
    pub span: Span,
    pub reason: StrLit,
}

/// An `INT` or `FLOAT` literal, as written.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Number {
    pub span: Span,
    pub text: String,
    pub float: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub enum Unit {
    #[serde(rename = "nt")]
    Nt,
    #[serde(rename = "C")]
    Celsius,
    #[serde(rename = "M")]
    Molar,
    #[serde(rename = "mM")]
    Millimolar,
    #[serde(rename = "uM")]
    Micromolar,
    #[serde(rename = "nM")]
    Nanomolar,
    #[serde(rename = "pM")]
    Picomolar,
    #[serde(rename = "kcal/mol")]
    KcalPerMol,
    #[serde(rename = "%")]
    Percent,
}

impl Unit {
    pub const ALL: [Unit; 9] = [
        Unit::Nt,
        Unit::Celsius,
        Unit::Molar,
        Unit::Millimolar,
        Unit::Micromolar,
        Unit::Nanomolar,
        Unit::Picomolar,
        Unit::KcalPerMol,
        Unit::Percent,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Unit::Nt => "nt",
            Unit::Celsius => "C",
            Unit::Molar => "M",
            Unit::Millimolar => "mM",
            Unit::Micromolar => "uM",
            Unit::Nanomolar => "nM",
            Unit::Picomolar => "pM",
            Unit::KcalPerMol => "kcal/mol",
            Unit::Percent => "%",
        }
    }
}

/// A `QUANTITY` token: a number and a unit.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Quantity {
    pub span: Span,
    pub number: Number,
    pub unit: Unit,
}

// ---------------------------------------------------------------------------------------------
// File and declarations

/// `File = ( "protocol" | "library" ) IDENT [ STRING ] { Decl }` (`library`: `import.md`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct File {
    pub span: Span,
    /// `None` only when the header is missing or malformed (a diagnostic was reported).
    pub protocol: Option<Protocol>,
    /// Declarations in source order.
    pub decls: Vec<Decl>,
    /// Comments after the last declaration.
    pub dangling: Vec<Comment>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Protocol {
    pub span: Span,
    pub trivia: Trivia,
    pub name: Ident,
    pub description: Option<StrLit>,
    /// The header word is `library`: a file of declarations to import (`spec/import.md`).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub library: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Decl {
    /// From the keyword to the last token, `from` clauses included; comments excluded.
    pub span: Span,
    pub trivia: Trivia,
    /// An empty line precedes the declaration (or its leading comments).
    pub blank_before: bool,
    pub kind: DeclKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
// A file holds few declarations; boxing `Require` would buy nothing.
#[allow(clippy::large_enum_variant)]
pub enum DeclKind {
    Import(Import),
    Extern(Extern),
    Reference(Reference),
    Targets(Targets),
    Table(Table),
    Conditions(Record),
    Sample(Record),
    Site(Site),
    Part(SeqDef),
    Oligo(SeqDef),
    Modify(Record),
    Measure(Measure),
    Require(Require),
    Select(Select),
    Emit(Emit),
    Summary(Summary),
    Relax(Relax),
    Experiment(Experiment),
    /// `codebook NAME(...) [from]` (`spec/encoding.md` 4; `codebook` is a contextual word).
    Codebook(Record),
    /// `imaging NAME(...) [from]` (`spec/encoding.md` 5; `imaging` is a contextual word).
    Imaging(Record),
    /// `template NAME(params) = Expr` (`upl.md` section 20; `template` is a contextual word).
    Template(Template),
    /// `complex NAME(strands: [...], helices: [pair(a, b), ...], junction: E from "...")`
    /// (`upl.md` section 23; `complex` is a contextual word).
    Complex(Record),
}

impl DeclKind {
    /// The keyword that starts the declaration.
    pub fn keyword(&self) -> &'static str {
        match self {
            DeclKind::Import(_) => "import",
            DeclKind::Extern(_) => "extern",
            DeclKind::Reference(_) => "reference",
            DeclKind::Targets(_) => "targets",
            DeclKind::Table(_) => "table",
            DeclKind::Conditions(_) => "conditions",
            DeclKind::Sample(_) => "sample",
            DeclKind::Site(_) => "site",
            DeclKind::Part(_) => "part",
            DeclKind::Oligo(_) => "oligo",
            DeclKind::Modify(_) => "modify",
            DeclKind::Measure(_) => "measure",
            DeclKind::Require(_) => "require",
            DeclKind::Select(_) => "select",
            DeclKind::Emit(_) => "emit",
            DeclKind::Summary(_) => "summary",
            DeclKind::Relax(_) => "relax",
            DeclKind::Experiment(_) => "experiment",
            DeclKind::Codebook(_) => "codebook",
            DeclKind::Imaging(_) => "imaging",
            DeclKind::Template(_) => "template",
            DeclKind::Complex(_) => "complex",
        }
    }

    /// Position of the declaration kind in the `Decl` production: the canonical order.
    /// (`import` comes before everything else: the formatter sorts it in front of rank 0.)
    pub fn rank(&self) -> u8 {
        match self {
            DeclKind::Import(_) => 0,
            DeclKind::Extern(_) => 0,
            DeclKind::Reference(_) => 2,
            DeclKind::Targets(_) => 4,
            DeclKind::Table(_) => 6,
            DeclKind::Codebook(_) => 7,
            DeclKind::Conditions(_) => 8,
            DeclKind::Imaging(_) => 9,
            DeclKind::Sample(_) => 10,
            DeclKind::Experiment(_) => 11,
            DeclKind::Site(_) => 12,
            DeclKind::Template(_) => 13,
            DeclKind::Part(_) => 14,
            DeclKind::Oligo(_) => 16,
            DeclKind::Modify(_) => 18,
            DeclKind::Complex(_) => 19,
            DeclKind::Measure(_) => 20,
            DeclKind::Require(_) => 22,
            DeclKind::Select(_) => 24,
            DeclKind::Emit(_) => 28,
            DeclKind::Summary(_) => 30,
            DeclKind::Relax(_) => 26,
        }
    }

    /// The `accept reference_hits` clause of the declaration (`upl.md` 21.8).
    pub fn accept(&self) -> Option<&Accept> {
        match self {
            DeclKind::Table(d) => d.accept.as_ref(),
            DeclKind::Part(d) | DeclKind::Oligo(d) => d.accept.as_ref(),
            _ => None,
        }
    }

    /// The `from` clauses of the declaration (always empty where the grammar has none).
    pub fn from(&self) -> &[From] {
        match self {
            DeclKind::Reference(d) => &d.from,
            DeclKind::Table(d) => &d.from,
            DeclKind::Conditions(d)
            | DeclKind::Sample(d)
            | DeclKind::Modify(d)
            | DeclKind::Codebook(d)
            | DeclKind::Complex(d)
            | DeclKind::Imaging(d) => &d.from,
            DeclKind::Site(d) => &d.from,
            DeclKind::Part(d) | DeclKind::Oligo(d) => &d.from,
            DeclKind::Measure(d) => &d.from,
            DeclKind::Require(d) => &d.from,
            DeclKind::Import(_)
            | DeclKind::Extern(_)
            | DeclKind::Targets(_)
            | DeclKind::Select(_)
            | DeclKind::Emit(_)
            | DeclKind::Summary(_)
            | DeclKind::Relax(_)
            | DeclKind::Template(_)
            | DeclKind::Experiment(_) => &[],
        }
    }
}

/// `"import" IDENT { "," IDENT } "from" STRING`: names declared in a library file
/// (`spec/import.md`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Import {
    /// The imported names, in source order.
    pub names: Vec<Ident>,
    /// The path of the library, as written.
    pub path: StrLit,
}

/// `"template" IDENT "(" Params ")" "=" Expr`: a named expression with typed parameters,
/// expanded where it is called (`upl.md` section 20).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Template {
    pub name: Ident,
    pub params: Vec<Param>,
    pub body: Expr,
    /// Where the declaration is visible and where the calls in its body are resolved:
    /// `(0, 0)` as parsed, the file itself. Import resolution gives a copied template the
    /// scopes of the importing file and of its library (`upl-check/src/import.rs`).
    #[serde(skip)]
    pub scope: TemplateScope,
}

/// The scopes of a [`Template`]: each is the offset of a file in the span address space
/// (0: the main file).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct TemplateScope {
    /// The file whose calls see the template.
    pub visible: usize,
    /// The file that declares it: the templates its body may call.
    pub body: usize,
}

/// `"extern" IDENT "{" { ExternSig } "}"`: the interface of a plugin (`upl.md` section 15).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Extern {
    pub name: Ident,
    pub sigs: Vec<ExternSig>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
}

/// One signature of an `extern` block:
/// `"measure" IDENT "(" Params ")" "->" RetType { Flag }` or `"step" IDENT "(" Params ")" { Flag }`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ExternSig {
    pub span: Span,
    pub trivia: Trivia,
    pub kind: SigKind,
    pub name: Ident,
    pub params: Vec<Param>,
    /// The result type; `Some` exactly for a `measure`.
    pub ret: Option<PType>,
    /// Flags as written, in source order.
    pub flags: Vec<Flag>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum SigKind {
    Measure,
    Step,
}

impl SigKind {
    pub fn as_str(self) -> &'static str {
        match self {
            SigKind::Measure => "measure",
            SigKind::Step => "step",
        }
    }
}

/// `Param = IDENT ":" PType [ "=" Default ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Param {
    pub span: Span,
    pub name: Ident,
    pub ty: PType,
    /// The static default: a word, a number or a quantity (optionally negated).
    pub default: Option<Expr>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PType {
    pub span: Span,
    pub kind: PTypeKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum PTypeKind {
    Seq,
    Int,
    Float,
    Bool,
    /// A quantity of the unit's dimension, delivered in this unit.
    Unit(Unit),
    Conditions,
    /// The values of a measurement (steps only).
    Measure,
    /// A closed set of two or more words.
    Words(Vec<Ident>),
}

impl PType {
    /// The canonical text of the type.
    pub fn text(&self) -> String {
        match &self.kind {
            PTypeKind::Seq => "seq".to_string(),
            PTypeKind::Int => "int".to_string(),
            PTypeKind::Float => "float".to_string(),
            PTypeKind::Bool => "bool".to_string(),
            PTypeKind::Unit(u) => u.as_str().to_string(),
            PTypeKind::Conditions => "conditions".to_string(),
            PTypeKind::Measure => "measure".to_string(),
            PTypeKind::Words(words) => {
                let words: Vec<&str> = words.iter().map(|w| w.name.as_str()).collect();
                words.join(" | ")
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Flag {
    pub span: Span,
    pub kind: FlagKind,
}

/// The flags of an extern signature; the order of the variants is the canonical order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
pub enum FlagKind {
    Heavy,
    Reference,
    PerTarget,
}

impl FlagKind {
    pub fn as_str(self) -> &'static str {
        match self {
            FlagKind::Heavy => "heavy",
            FlagKind::Reference => "reference",
            FlagKind::PerTarget => "per_target",
        }
    }

    pub fn lookup(word: &str) -> Option<FlagKind> {
        [FlagKind::Heavy, FlagKind::Reference, FlagKind::PerTarget]
            .into_iter()
            .find(|f| f.as_str() == word)
    }
}

/// `"reference" Name [ Args ] [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Reference {
    pub name: Name,
    /// The files of an inline reference, `reference NAME(fasta: "...", gtf: "...")`; `None`
    /// for a key of the reference registry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub args: Option<Args>,
    pub from: Vec<From>,
}

/// `"targets" "{" Target { Target } "}"`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Targets {
    pub targets: Vec<Target>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Target {
    pub span: Span,
    pub trivia: Trivia,
    pub kind: TargetKind,
    /// `with TABLE ROW` bindings, in source order.
    pub bindings: Vec<Binding>,
    /// `not encoded`: the target has probes but no code word (`spec/encoding.md` 4).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub not_encoded: Option<Span>,
    pub from: Vec<From>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum TargetKind {
    Gene(Name),
    Region(StrLit),
    Sequence {
        name: Name,
        value: StrLit,
    },
    /// `transcript NAME = "ID" of GENE`: one annotated transcript (`transcript` and `of` are
    /// contextual words).
    Transcript {
        name: Name,
        id: StrLit,
        gene: Name,
    },
}

/// `"with" IDENT Name`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Binding {
    pub span: Span,
    pub table: Ident,
    pub row: Name,
}

/// `"table" IDENT "(" Column { "," Column } ")" [ "shared" ] "{" Row { Row } "}" [ Accept ]
/// [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Table {
    /// Generated readout table, expanded before ordinary table checking.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub orthogonal: Option<Args>,
    /// `as seq` instead of `as readout` on a generated table: one plain `seq` column named
    /// `seq`, no component type (`upl.md` 21.9).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub orthogonal_seq: bool,
    pub name: Ident,
    pub columns: Vec<Column>,
    /// `shared` after the column list: several targets may bind one row (`W0013` is not
    /// reported for this table).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub shared: bool,
    pub rows: Vec<Row>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
    /// `accept reference_hits "reason"` after the rows (`upl.md` 21.8).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accept: Option<Accept>,
    pub from: Vec<From>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Column {
    pub span: Span,
    pub name: Ident,
    pub ty: ColumnType,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ColumnType {
    pub span: Span,
    pub base: BaseType,
    /// The element count of a list column, `seq[4]`.
    pub count: Option<Number>,
    /// `nt[]`: a list column whose rows hold any number of elements, none included
    /// (`upl.md` 22.6). Then `count` is `None`.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub open: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum BaseType {
    Seq,
    Int,
    Float,
    /// A quantity column: plain numbers in this unit (`min_tm: C`).
    Quantity(Unit),
    /// A component column (`spec/encoding.md` 2): a subtype of `seq`.
    Component(Component),
    /// One string per row, read only as the name of a modification (`upl.md` 7.1).
    Text,
}

/// The type of a component column (`spec/encoding.md` 2): a sequence with a role.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Component {
    Readout,
    HcrInitiator,
    HcrHairpin,
    SaberPrimer,
    SaberImager,
    SaberHairpin,
    RcaBackbone,
}

impl Component {
    pub const ALL: [Component; 7] = [
        Component::Readout,
        Component::HcrInitiator,
        Component::HcrHairpin,
        Component::SaberPrimer,
        Component::SaberImager,
        Component::SaberHairpin,
        Component::RcaBackbone,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Component::Readout => "readout",
            Component::HcrInitiator => "hcr_initiator",
            Component::HcrHairpin => "hcr_hairpin",
            Component::SaberPrimer => "saber_primer",
            Component::SaberImager => "saber_imager",
            Component::SaberHairpin => "saber_hairpin",
            Component::RcaBackbone => "rca_backbone",
        }
    }

    /// The amplifier family of the type (`hcr`, `saber`), for the patent notice.
    pub fn family(self) -> Option<&'static str> {
        match self {
            Component::HcrInitiator | Component::HcrHairpin => Some("hcr"),
            Component::SaberPrimer | Component::SaberImager | Component::SaberHairpin => {
                Some("saber")
            }
            Component::Readout | Component::RcaBackbone => None,
        }
    }
}

impl BaseType {
    pub fn as_str(self) -> &'static str {
        match self {
            BaseType::Seq => "seq",
            BaseType::Int => "int",
            BaseType::Float => "float",
            BaseType::Quantity(unit) => unit.as_str(),
            BaseType::Component(c) => c.as_str(),
            BaseType::Text => "text",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Row {
    pub span: Span,
    pub trivia: Trivia,
    pub name: Name,
    pub cells: Vec<Cell>,
    pub from: Vec<From>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Cell {
    pub span: Span,
    pub kind: CellKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum CellKind {
    Str(String),
    Number { negative: bool, number: Number },
    List(Vec<Cell>),
}

/// `conditions`, `sample` and `modify`: a keyword, a name and an argument list.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Record {
    pub name: Ident,
    pub args: Args,
    pub from: Vec<From>,
}

/// `"site" "=" Call [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Site {
    pub call: Call,
    pub from: Vec<From>,
}

/// `part` and `oligo`: `IDENT [ Per ] "=" Expr [ Accept ] [ From ]` (`Per` on an `oligo`
/// only; `Accept` is parsed on both and refused by the checker where it does not apply).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SeqDef {
    pub name: Ident,
    /// `per design`, `per target`, `per row of TABLE`, `per element of TABLE.COLUMN`
    /// between the name and `=`: a design-level oligo (`upl.md` 21). The words are
    /// contextual.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub per: Option<Per>,
    pub expr: Expr,
    /// `accept reference_hits "reason"` after the expression (`upl.md` 21.8).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accept: Option<Accept>,
    pub from: Vec<From>,
}

/// The multiplicity of a design-level oligo (`upl.md` 21).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Per {
    /// From `per` to the end of the clause.
    pub span: Span,
    pub level: PerLevel,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PerLevel {
    /// Once for the whole design.
    Design,
    /// Once per target.
    Target,
    /// Once per row of the named table.
    Row(Ident),
    /// Once per element of a `seq` or `seq[n]` column of the named table (`upl.md` 21.9).
    Element { table: Ident, column: Ident },
}

impl Per {
    /// The clause as written in canonical form.
    pub fn text(&self) -> String {
        match &self.level {
            PerLevel::Design => "per design".into(),
            PerLevel::Target => "per target".into(),
            PerLevel::Row(table) => format!("per row of {}", table.name),
            PerLevel::Element { table, column } => {
                format!("per element of {}.{}", table.name, column.name)
            }
        }
    }
}

/// `"measure" IDENT "=" ( Call | Arith ) [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Measure {
    pub name: Ident,
    /// A call of a measurement function ([`ExprKind::Call`]), or arithmetic over
    /// measurements (`upl.md` section 22): everything else.
    pub body: Expr,
    pub from: Vec<From>,
}

impl Measure {
    /// The call of a measurement function; `None` for an arithmetic expression.
    pub fn call(&self) -> Option<&Call> {
        match &self.body.kind {
            ExprKind::Call(c) => Some(c),
            _ => None,
        }
    }
    pub fn call_mut(&mut self) -> Option<&mut Call> {
        match &mut self.body.kind {
            ExprKind::Call(c) => Some(c),
            _ => None,
        }
    }
}

/// `"require" Cond [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Require {
    pub cond: Cond,
    pub from: Vec<From>,
}

/// `"select" "{" { Call [ From ] } "}"`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Select {
    pub steps: Vec<Step>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Step {
    pub span: Span,
    pub trivia: Trivia,
    pub call: Call,
    pub from: Vec<From>,
}

/// `"relax" "when" "count" "<" Expr "{" Level { Level } "}"` (`relax`, `when`, `count` and
/// `level` are contextual words).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Relax {
    /// The number of units below which a target is relaxed.
    pub threshold: Expr,
    pub levels: Vec<Level>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
}

/// `"level" "{" { "require" Cond [ From ] | Call [ From ] } "}"`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Level {
    pub span: Span,
    pub trivia: Trivia,
    pub items: Vec<LevelItem>,
    pub dangling: Vec<Comment>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LevelItem {
    pub span: Span,
    pub trivia: Trivia,
    pub kind: LevelItemKind,
    pub from: Vec<From>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
#[allow(clippy::large_enum_variant)]
pub enum LevelItemKind {
    /// A requirement that replaces the one on the same measurement.
    Require(Cond),
    /// A select step that replaces the one of the same name.
    Step(Call),
}

/// `"experiment" "{" { ExperimentItem } "}"` (`experiment`, `target`, `hybridize`, `wash` and
/// `at` are contextual words): the conditions of the steps of the experiment, which the
/// thermodynamic measurements read when they name none themselves (`upl.md` 17).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Experiment {
    pub items: Vec<ExperimentItem>,
    /// Comments before the closing brace.
    pub dangling: Vec<Comment>,
}

/// One line of an `experiment` block.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ExperimentItem {
    pub span: Span,
    pub trivia: Trivia,
    pub kind: ExperimentItemKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum ExperimentItemKind {
    /// `target rna` or `target dna`: the strand the probes bind.
    Target(Ident),
    /// `salt_model auto` or `salt_model santalucia`.
    SaltModel(Ident),
    /// `hybridize NAME { , NAME } at CONDITIONS`: each NAME is an oligo or a part; one NAME
    /// may instead be `probes` (every emitted oligo). `subjects` is never empty.
    Hybridize { subjects: Vec<Ident>, at: Ident },
    /// `wash at CONDITIONS`.
    Wash { at: Ident },
    /// `image NAME with IMAGING`: NAME is a codebook or an amplifier table
    /// (`spec/encoding.md` 5.1).
    Image { subject: Ident, with: Ident },
    /// `amplify TABLE`: the amplifier table whose hairpins or imagers the experiment adds.
    Amplify(Ident),
}

/// `"emit" IDENT { "," IDENT }`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Emit {
    pub names: Vec<Ident>,
}

/// `"summary" Args`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Summary {
    pub args: Args,
}

// ---------------------------------------------------------------------------------------------
// Calls, arguments and values

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Call {
    /// From the plugin namespace, if any, to the closing parenthesis.
    pub span: Span,
    /// The plugin namespace of an external call, `nupack` in `nupack.complex_dg(...)`.
    pub plugin: Option<Ident>,
    pub name: Ident,
    pub args: Args,
}

/// A parenthesised argument list; the span includes the parentheses.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Args {
    pub span: Span,
    pub args: Vec<Arg>,
}

/// `Arg = [ IDENT ":" ] Value [ From ]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Arg {
    pub span: Span,
    pub trivia: Trivia,
    /// `None` for a positional argument.
    pub name: Option<Ident>,
    pub value: Value,
    pub from: Vec<From>,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Value {
    pub span: Span,
    pub kind: ValueKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum ValueKind {
    Expr(Expr),
    /// `a .. b`.
    Range {
        start: Expr,
        end: Expr,
    },
    /// A part specification, `name 13 nt` or `name 0 nt .. 5 nt`.
    PartSpec {
        name: Ident,
        min: Quantity,
        max: Option<Quantity>,
    },
    /// `name ascending` / `name descending`.
    SortKey {
        name: Ident,
        direction: Direction,
    },
    List(Vec<Value>),
    Map(Vec<MapEntry>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Direction {
    Ascending,
    Descending,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MapEntry {
    pub span: Span,
    pub key: Name,
    pub value: Value,
}

// ---------------------------------------------------------------------------------------------
// Expressions and conditions

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Expr {
    pub span: Span,
    pub kind: ExprKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum ExprKind {
    /// A bare identifier: a protocol name, `index` or an enumeration word.
    Name(String),
    /// The keyword `site`.
    Site,
    Call(Call),
    Str(String),
    Number(Number),
    Quantity(Quantity),
    /// `( expr )`, kept so that the source can be printed back.
    Paren(Box<Expr>),
    /// `-expr`.
    Neg(Box<Expr>),
    /// `lhs + rhs`, left-associative.
    Add {
        lhs: Box<Expr>,
        rhs: Box<Expr>,
    },
    /// `lhs - rhs`, `lhs * rhs`, `lhs / rhs`, left-associative: arithmetic of a `measure`
    /// expression (`upl.md` section 22).
    Binary {
        op: BinOp,
        lhs: Box<Expr>,
        rhs: Box<Expr>,
    },
    /// `count(cond, cond, ...)`: how many of the conditions hold. Parsed only as an operand
    /// of a `measure` expression.
    Count(Vec<Cond>),
    /// `base.name`.
    Field {
        base: Box<Expr>,
        name: Ident,
    },
    /// `base[index]`.
    Index {
        base: Box<Expr>,
        index: Box<Expr>,
    },
    /// `base[start .. end]`.
    Slice {
        base: Box<Expr>,
        start: Box<Expr>,
        end: Box<Expr>,
    },
    /// `if cond then a else b` (`upl.md` section 19).
    If {
        cond: Box<Cond>,
        then: Box<Expr>,
        otherwise: Box<Expr>,
    },
    /// `join(for var in low .. high: body)`: `body` once per value of `var`, concatenated.
    Join {
        var: Ident,
        low: Box<Expr>,
        high: Box<Expr>,
        body: Box<Expr>,
    },
}

/// The binary operators besides `+`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum BinOp {
    Sub,
    Mul,
    Div,
}

impl BinOp {
    pub fn as_str(self) -> &'static str {
        match self {
            BinOp::Sub => "-",
            BinOp::Mul => "*",
            BinOp::Div => "/",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Cond {
    pub span: Span,
    pub kind: CondKind,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum CondKind {
    /// `lhs or rhs`, left-associative.
    Or {
        lhs: Box<Cond>,
        rhs: Box<Cond>,
    },
    /// `lhs and rhs`, left-associative.
    And {
        lhs: Box<Cond>,
        rhs: Box<Cond>,
    },
    Not(Box<Cond>),
    /// `( cond )`.
    Paren(Box<Cond>),
    /// A bare expression used as a condition.
    Expr(Expr),
    Compare {
        lhs: Expr,
        op: CmpOp,
        rhs: Expr,
    },
    /// `value in low .. high`.
    In {
        value: Expr,
        low: Expr,
        high: Expr,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum CmpOp {
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
}

impl CmpOp {
    pub fn as_str(self) -> &'static str {
        match self {
            CmpOp::Lt => "<",
            CmpOp::Le => "<=",
            CmpOp::Gt => ">",
            CmpOp::Ge => ">=",
            CmpOp::Eq => "==",
        }
    }
}
