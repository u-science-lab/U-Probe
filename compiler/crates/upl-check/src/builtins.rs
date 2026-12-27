//! The one signature table of UPL: every function, source, record, select step and helper call
//! with its parameters, their types, bounds and defaults (`compiler/spec/upl.md` sections 6-12).
//!
//! The checker matches every call against this table and nothing else; tests keep it in
//! lockstep with the defaults table of the specification (section 12) and with the one-page
//! summary.

use serde::Serialize;
use upl_syntax::ast::Unit;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Dim {
    Length,
    Temperature,
    Concentration,
    Energy,
}

impl Dim {
    /// The dimension of a unit; `%` has none (it is a float).
    pub fn of(unit: Unit) -> Option<Dim> {
        match unit {
            Unit::Nt => Some(Dim::Length),
            Unit::Celsius => Some(Dim::Temperature),
            Unit::Molar
            | Unit::Millimolar
            | Unit::Micromolar
            | Unit::Nanomolar
            | Unit::Picomolar => Some(Dim::Concentration),
            Unit::KcalPerMol => Some(Dim::Energy),
            Unit::Percent => None,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Dim::Length => "length",
            Dim::Temperature => "temperature",
            Dim::Concentration => "concentration",
            Dim::Energy => "energy",
        }
    }

    pub fn units(self) -> &'static [Unit] {
        match self {
            Dim::Length => &[Unit::Nt],
            Dim::Temperature => &[Unit::Celsius],
            Dim::Concentration => &[
                Unit::Molar,
                Unit::Millimolar,
                Unit::Micromolar,
                Unit::Nanomolar,
                Unit::Picomolar,
            ],
            Dim::Energy => &[Unit::KcalPerMol],
        }
    }
}

/// Factor from a unit to the base unit of its dimension (nt, C, M, kcal/mol; `%` to a fraction).
pub fn unit_scale(unit: Unit) -> f64 {
    match unit {
        Unit::Millimolar => 1e-3,
        Unit::Micromolar => 1e-6,
        Unit::Nanomolar => 1e-9,
        Unit::Picomolar => 1e-12,
        Unit::Percent => 1e-2,
        _ => 1.0,
    }
}

/// The power of ten of [`unit_scale`]: every unit is a power of ten of its base unit.
pub fn unit_exp10(unit: Unit) -> i32 {
    match unit {
        Unit::Millimolar => -3,
        Unit::Micromolar => -6,
        Unit::Nanomolar => -9,
        Unit::Picomolar => -12,
        Unit::Percent => -2,
        _ => 0,
    }
}

/// The decimal `text` (digits, `_`, one `.`, an optional sign and exponent) times
/// `10^exp10`, correctly rounded: the decimal point is moved in the text and the result is
/// parsed once, so `7 %` is the `f64` nearest to 0.07 and `0.07` moved by 2 is exactly 7.
/// (`7.0 * 0.01` and `0.07 * 100.0` are both one unit in the last place off.)
pub fn decimal(text: &str, exp10: i32) -> Option<f64> {
    let clean: String = text.chars().filter(|c| *c != '_').collect();
    let (mantissa, exponent) = match clean.find(['e', 'E']) {
        Some(i) => (&clean[..i], clean[i + 1..].parse::<i32>().ok()?),
        None => (clean.as_str(), 0),
    };
    if mantissa.is_empty() {
        return None;
    }
    format!("{mantissa}e{}", exponent.checked_add(exp10)?)
        .parse()
        .ok()
}

/// A quantity written as `text` in `unit`, in the base unit of its dimension.
pub fn to_base(text: &str, unit: Unit) -> Option<f64> {
    decimal(text, unit_exp10(unit))
}

/// What a call is, hence where it may be written.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    /// `windows`, the right-hand side of `site =`.
    Windows,
    /// First argument of `windows`.
    Source,
    /// Sequence and list functions usable in any expression.
    SeqFn,
    /// Callable only as the right-hand side of `measure`.
    Measurement,
    /// Callable only inside `select { }`.
    Step,
    /// Callable only as the value of one parameter (`copies`, `fluorophore`, ...).
    Helper,
    /// The argument lists of `conditions`, `sample`, `modify` and `summary`.
    Record,
}

impl Kind {
    pub fn describe(self) -> &'static str {
        match self {
            Kind::Windows => "the window function of `site =`",
            Kind::Source => "a window source (first argument of `windows`)",
            Kind::SeqFn => "a sequence function",
            Kind::Measurement => "a measurement function",
            Kind::Step => "a select step",
            Kind::Helper => "an argument constructor",
            Kind::Record => "a declaration",
        }
    }
}

/// Which measurements a parameter accepts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeasureOf {
    Any,
    /// `int`, `float` or a quantity.
    Numeric,
    /// Declared with this function.
    Function(&'static str),
    /// Declared with one of these functions.
    Functions(&'static [&'static str]),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MapKey {
    Target,
    Measure,
    /// A sequence of `ACGT`, as a string (`lookup`).
    Seq,
    /// The name of a declared `oligo` (`strands:` of `conditions`, `upl.md` 23.5).
    Oligo,
}

/// The type of a parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Ty {
    Seq,
    Int,
    Float,
    Qty(Dim),
    /// Uninterpreted text.
    Str,
    /// A non-empty string of distinct letters from `ACGT`.
    Bases,
    /// A base pattern (`upl.md` section 9).
    Pattern,
    /// One word of the list.
    Enum(&'static [&'static str]),
    List(&'static Ty),
    Range(&'static Ty),
    /// One value or a range of them.
    OrRange(&'static Ty),
    Map(MapKey, &'static Ty),
    /// A list value of any element type (first argument of `cycle`).
    AnyList,
    /// The list `distinct` draws from: a `seq[n]` column, or a `seq` column of a table no
    /// target binds, read as the list of its rows (`upl.md` 21.9).
    Pool,
    Conditions,
    Sample,
    Measure(MeasureOf),
    /// The name of an `oligo` or a `part`.
    SeqName,
    /// `name ascending | descending`.
    SortKey,
    /// `name LENGTH` or `name MIN .. MAX`.
    PartSpec,
    /// A call of one of these functions.
    Call(&'static [&'static str]),
    /// The first alternative whose form fits.
    Either(&'static Ty, &'static Ty),
    /// The name of a declared target, as an identifier or a string (`target(RAC1_skip)`,
    /// `target("HLA-A")`).
    Target,
    /// A name that nothing in the protocol declares, as an identifier or a string (the gene
    /// of `transcript("ID", of: GENE)`).
    Name,
    /// A sequence that is one constant per target: a sequence literal, or a `seq` or
    /// `seq[n]` column of a table (the sequence of a subject, `upl.md` 9.1).
    ConstSeq,
    /// The name of a modification (`upl.md` 7.1): a string, or a `text` column of a table.
    ModName,
}

pub const BOOL: &[&str] = &["true", "false"];

impl Ty {
    pub fn describe(&self) -> String {
        match self {
            Ty::Seq => "a sequence".into(),
            Ty::Int => "an int".into(),
            Ty::Float => "a float".into(),
            Ty::Qty(d) => format!("a {}", d.name()),
            Ty::Str => "a string".into(),
            Ty::Bases => "a string of bases from `ACGT`".into(),
            Ty::Pattern => "a base pattern string".into(),
            Ty::Enum(words) => format!("one of `{}`", words.join("`, `")),
            Ty::List(t) => format!("a list of {}", plural(&t.describe())),
            Ty::Range(t) => format!("a range `a .. b` of {}", plural(&t.describe())),
            Ty::OrRange(t) => format!("{} or a range of them", t.describe()),
            Ty::Map(MapKey::Target, t) => {
                format!("a map from targets to {}", plural(&t.describe()))
            }
            Ty::Map(MapKey::Measure, t) => {
                format!("a map from measurements to {}", plural(&t.describe()))
            }
            Ty::Map(MapKey::Oligo, t) => {
                format!(
                    "a map from oligos to {} (`{{primary: 1 uM, secondary: 4 uM}}`)",
                    plural(&t.describe())
                )
            }
            Ty::Map(MapKey::Seq, t) => {
                format!(
                    "a map from sequences to {} (`{{\"AT\": 1.0, \"GC\": 0.5}}`)",
                    plural(&t.describe())
                )
            }
            Ty::AnyList => "a list".into(),
            Ty::Pool => "a list of sequences (a `seq[n]` column, or a `seq` column of a table \
                         no target binds)"
                .into(),
            Ty::Conditions => "the name of a `conditions` declaration".into(),
            Ty::Sample => "the name of a `sample` declaration".into(),
            Ty::Measure(MeasureOf::Any) => "the name of a measurement".into(),
            Ty::Measure(MeasureOf::Numeric) => "the name of a numeric measurement".into(),
            Ty::Measure(MeasureOf::Function(f)) => format!("the name of a `{f}` measurement"),
            Ty::Measure(MeasureOf::Functions(fs)) => {
                format!("the name of a `{}` measurement", fs.join("` or `"))
            }
            Ty::SeqName => "the name of an oligo or part".into(),
            Ty::SortKey => "a sort key `name ascending` or `name descending`".into(),
            Ty::PartSpec => "a part specification `name LENGTH`".into(),
            Ty::Call(names) => format!("`{}(...)`", names.join("(...)`, `")),
            Ty::Either(a, b) => format!("{} or {}", a.describe(), b.describe()),
            Ty::Target => "the name of a target".into(),
            Ty::Name => "a name".into(),
            Ty::ConstSeq => "a sequence literal or a `seq` column of a table".into(),
            Ty::ModName => "a string or a `text` column of a table".into(),
        }
    }
}

fn plural(s: &str) -> String {
    let s = s
        .strip_prefix("a ")
        .or_else(|| s.strip_prefix("an "))
        .unwrap_or(s);
    if s.starts_with('`') || s.starts_with("one of") || s.starts_with("the ") {
        s.to_string()
    } else {
        format!("{s}s")
    }
}

/// Whether a parameter must be written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Req {
    Required,
    /// Leaving it out switches the feature off (or another rule decides, e.g. `mismatches`).
    Optional,
    /// A constant of the specification, as UPL source text.
    Default(&'static str),
    /// `summary(columns:)`: every numeric measurement, in declaration order.
    DefaultNumericMeasures,
}

/// Inclusive bounds in base units (nt, C, M, fractions); `open_lo` excludes the lower bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bound {
    pub lo: f64,
    pub hi: f64,
    pub open_lo: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Param {
    pub name: &'static str,
    /// May be given without its name, in table order.
    pub positional: bool,
    /// Takes every remaining positional argument (at least one).
    pub variadic: bool,
    pub ty: Ty,
    pub req: Req,
    pub bound: Option<Bound>,
}

const INF: f64 = f64::INFINITY;

const fn named(name: &'static str, ty: Ty) -> Param {
    Param {
        name,
        positional: false,
        variadic: false,
        ty,
        req: Req::Required,
        bound: None,
    }
}

const fn pos(name: &'static str, ty: Ty) -> Param {
    Param {
        positional: true,
        ..named(name, ty)
    }
}

const fn opt(name: &'static str, ty: Ty) -> Param {
    named(name, ty).optional()
}

const fn def(name: &'static str, ty: Ty, text: &'static str) -> Param {
    Param {
        req: Req::Default(text),
        ..named(name, ty)
    }
}

impl Param {
    const fn optional(self) -> Param {
        Param {
            req: Req::Optional,
            ..self
        }
    }
    const fn variadic(self) -> Param {
        Param {
            variadic: true,
            ..self
        }
    }
    const fn within(self, lo: f64, hi: f64) -> Param {
        Param {
            bound: Some(Bound {
                lo,
                hi,
                open_lo: false,
            }),
            ..self
        }
    }
    const fn above(self, lo: f64, hi: f64) -> Param {
        Param {
            bound: Some(Bound {
                lo,
                hi,
                open_lo: true,
            }),
            ..self
        }
    }
}

/// The result of a call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Res {
    None,
    Seq,
    /// The element type of the list argument.
    Element,
    Int,
    Float,
    Bool,
    Qty(Dim),
    /// The type of the first measurement argument (`spread`).
    SameAsFirst,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sig {
    pub name: &'static str,
    pub kind: Kind,
    pub params: &'static [Param],
    pub result: Res,
}

impl Sig {
    pub fn param(&self, name: &str) -> Option<&'static Param> {
        self.params.iter().find(|p| p.name == name)
    }
}

const LEN: Ty = Ty::Qty(Dim::Length);
const CONC: Ty = Ty::Qty(Dim::Concentration);
const TRANSCRIPTS: Ty = Ty::Either(
    &Ty::Enum(&["all", "canonical", "mane"]),
    &Ty::List(&Ty::Str),
);
/// The kinds of modification that are calls (`upl.md` 7.1), by where they may stand: the
/// types of `five_prime`, `three_prime` and `internal` list them, so that a kind in the
/// wrong place is answered with the place it belongs to (`E0310`).
pub const MOD_FIVE_PRIME_KINDS: &[&str] = &["fluorophore", "quencher", "label", "anchor"];
/// `blocker` keeps the 3' end from being extended or ligated: at that end only.
pub const MOD_THREE_PRIME_KINDS: &[&str] =
    &["fluorophore", "quencher", "label", "anchor", "blocker"];
pub const MOD_INTERNAL_KINDS: &[&str] = &[
    "fluorophore",
    "quencher",
    "label",
    "nucleotide",
    "spacer",
    "phosphorothioate",
    "disulfide",
];
/// The kinds that stand on a base (`at:`) and between two bases (`after:`).
pub const MOD_BASE_KINDS: &[&str] = &["fluorophore", "quencher", "label", "nucleotide"];
pub const MOD_BOND_KINDS: &[&str] = &["spacer", "phosphorothioate", "disulfide"];
/// The kinds a thermodynamic measurement cannot treat as unmodified DNA (`W0026`).
pub const MOD_CHANGES_STABILITY: &[&str] = &["nucleotide", "spacer"];
/// The position rules of `at:` and `after:`.
pub const MOD_RULES: &[&str] = &["every", "each", "boundary"];
/// The functions that exist only inside `modify`: a template may have one of these names.
pub const MOD_ONLY: &[&str] = &[
    "quencher",
    "label",
    "anchor",
    "blocker",
    "nucleotide",
    "spacer",
    "every",
    "each",
    "boundary",
];
const END_WORDS: Ty = Ty::Enum(&["phosphate", "hydroxyl"]);
const FIVE_PRIME_MOD: Ty = Ty::Either(&END_WORDS, &Ty::Call(MOD_FIVE_PRIME_KINDS));
const THREE_PRIME_MOD: Ty = Ty::Either(&END_WORDS, &Ty::Call(MOD_THREE_PRIME_KINDS));
/// A position: one site, a list of sites or a rule.
const MOD_POSITION: Ty = Ty::Either(
    &Ty::Int,
    &Ty::Either(&Ty::List(&Ty::Int), &Ty::Call(MOD_RULES)),
);
const MOD_AT: Param = named("at", MOD_POSITION).within(1.0, INF);
const MOD_AFTER: Param = named("after", MOD_POSITION).within(1.0, INF);
const MOD_OF: Param = opt("of", Ty::SeqName);
const MOD_NAME: Param = pos("name", Ty::ModName);
const STRAND: Ty = Ty::Enum(&["sense", "antisense", "both"]);
/// Where the off-target measurements look; absent: `transcriptome` for `target: rna`,
/// `genome` for `target: dna`.
pub const OFFTARGET_SCOPE: Ty = Ty::Enum(&["transcriptome", "genome"]);
const MIN_BOUND: Param = def("min_bound", Ty::Float, "1 %").above(0.0, 1.0);
/// The seeds of the off-target recall (`spec/thermo.md` 12.4): exact copies of `seed_floor`
/// bases of the probe's reverse complement, or copies with at most one substitution.
pub const OFFTARGET_SEED: Ty = Ty::Enum(&["exact", "one_mismatch"]);
const SEED: Param = def("seed", OFFTARGET_SEED, "exact");
/// The shortest seed of the off-target recall (`SEED_FLOOR` of `upl-exec`).
const SEED_FLOOR: Param = def("seed_floor", LEN, "12 nt").within(10.0, 64.0);
/// The shortest `seed_floor` with `seed: one_mismatch` (`E0535`).
pub const ONE_MISMATCH_MIN_FLOOR: f64 = 12.0;
/// How far `mapped_genes(method: local)` and `mapped_sites` search (`native-local.md` 6): every
/// qualifying alignment the seeds reach, or within a budget per sequence.
const LOCAL_SEARCH: Ty = Ty::Enum(&["exhaustive", "budgeted"]);
/// The strand the probes bind (`spec/thermo.md` 11.2).
pub const TARGET_TYPE: Ty = Ty::Enum(&["rna", "dna", "cdna"]);
const S: Param = pos("s", Ty::Seq);
/// The subject constructors (`upl.md` 9.1): what `on:` of a `subject_*` measurement names.
pub const SUBJECT_CALLS: &[&str] = &[
    "target",
    "transcript",
    "sibling_targets",
    "sibling_transcripts",
    "rna",
    "dna",
    "dsdna",
];
const SUBJECT_TY: Ty = Ty::Call(SUBJECT_CALLS);
const ON: Param = named("on", Ty::Either(&SUBJECT_TY, &Ty::List(&SUBJECT_TY)));
const SUBJECT_SEQ: &[Param] = &[pos("s", Ty::ConstSeq)];
/// Which junctions a junction measurement counts (`upl.md` 9.2): those the transcript of
/// the target has and the transcripts named here do not. The transcripts are named as the
/// subjects of section 9.1 name them.
pub const JUNCTION_OTHER_CALLS: &[&str] = &["sibling_targets", "sibling_transcripts", "transcript"];
const JUNCTION_OTHER_TY: Ty = Ty::Call(JUNCTION_OTHER_CALLS);
const ABSENT_FROM: Param = opt(
    "absent_from",
    Ty::Either(&JUNCTION_OTHER_TY, &Ty::List(&JUNCTION_OTHER_TY)),
);
/// The measurements of a position against the exon-exon junctions of the target's
/// transcript (`upl.md` 9.2).
pub const JUNCTION_MEASURES: &[&str] =
    &["junction_distance", "junction_overhang", "nearest_junction"];
/// The minimum intron length of a reference that does not state `min_intron` (`upl.md` 9.2,
/// D95): a gap between two exons of one transcript that is shorter is not a junction.
pub const DEFAULT_MIN_INTRON: u32 = 20;
const POSITIONS: Param = opt("positions", Ty::Range(&Ty::Int));
const COUNT: Param = pos("count", Ty::Int).optional().within(1.0, INF);
const PER_TARGET: Param = opt("per_target", Ty::Map(MapKey::Target, &Ty::Int)).within(1.0, INF);
/// The group of a selection step (`upl.md` section 10, D162): the step runs within the
/// units of a target that have one value of this measurement. What the measurement may be
/// is check 77.
const PER: Param = opt("per", Ty::Measure(MeasureOf::Any));
const TRANSCRIPTS_PARAM: &[Param] = &[def("transcripts", TRANSCRIPTS, "all")];
const PAIR: &[Param] = &[pos("a", Ty::SeqName), pos("b", Ty::SeqName)];
const AFTER: &[Param] = &[MOD_AFTER, MOD_OF];

pub const STATS: &[&str] = &[
    "count", "mean", "std", "min", "max", "median", "q25", "q75", "range",
];

const fn sig(name: &'static str, kind: Kind, result: Res, params: &'static [Param]) -> Sig {
    Sig {
        name,
        kind,
        params,
        result,
    }
}

/// Every built-in of the language.
pub static BUILTINS: &[Sig] = &[
    // Section 6: windows and sources.
    sig(
        "windows",
        Kind::Windows,
        Res::Seq,
        &[
            pos(
                "source",
                Ty::Call(&["genome", "mrna", "cds", "utr", "literal"]),
            ),
            opt("length", Ty::OrRange(&LEN)).within(1.0, INF),
            def("step", LEN, "1 nt").within(1.0, INF),
            opt("parts", Ty::List(&Ty::PartSpec)),
        ],
    ),
    sig(
        "genome",
        Kind::Source,
        Res::None,
        &[
            def("masked", Ty::Enum(&["keep", "drop"]), "keep"),
            opt("mask", Ty::Str),
        ],
    ),
    sig("mrna", Kind::Source, Res::None, TRANSCRIPTS_PARAM),
    sig("cds", Kind::Source, Res::None, TRANSCRIPTS_PARAM),
    sig("utr", Kind::Source, Res::None, TRANSCRIPTS_PARAM),
    sig("literal", Kind::Source, Res::None, &[]),
    // Section 7: sequence expressions and modifications.
    sig("rc", Kind::SeqFn, Res::Seq, &[S]),
    sig("reverse", Kind::SeqFn, Res::Seq, &[S]),
    sig(
        "cycle",
        Kind::SeqFn,
        Res::Element,
        &[pos("list", Ty::AnyList), pos("k", Ty::Int)],
    ),
    // Section 21.9: an element per unit, never the same one twice.
    sig(
        "distinct",
        Kind::SeqFn,
        Res::Element,
        &[pos("list", Ty::Pool), pos("k", Ty::Int)],
    ),
    // Section 19: compile-time repetition and the remainder.
    sig(
        "repeat",
        Kind::SeqFn,
        Res::Seq,
        &[S, pos("n", Ty::Int).within(1.0, INF)],
    ),
    sig(
        "mod",
        Kind::SeqFn,
        Res::Int,
        &[pos("value", Ty::Int), pos("n", Ty::Int).within(1.0, INF)],
    ),
    sig(
        "modify",
        Kind::Record,
        Res::None,
        &[
            opt("five_prime", FIVE_PRIME_MOD),
            opt("three_prime", THREE_PRIME_MOD),
            opt("internal", Ty::List(&Ty::Call(MOD_INTERNAL_KINDS))),
        ],
    ),
    sig(
        "fluorophore",
        Kind::Helper,
        Res::None,
        &[pos("dye", Ty::ModName), MOD_AT.optional(), MOD_OF],
    ),
    sig(
        "quencher",
        Kind::Helper,
        Res::None,
        &[MOD_NAME, MOD_AT.optional(), MOD_OF],
    ),
    sig(
        "label",
        Kind::Helper,
        Res::None,
        &[MOD_NAME, MOD_AT.optional(), MOD_OF],
    ),
    sig("anchor", Kind::Helper, Res::None, &[MOD_NAME]),
    sig("blocker", Kind::Helper, Res::None, &[MOD_NAME]),
    sig(
        "nucleotide",
        Kind::Helper,
        Res::None,
        &[MOD_NAME, MOD_AT, MOD_OF],
    ),
    sig(
        "spacer",
        Kind::Helper,
        Res::None,
        &[MOD_NAME, MOD_AFTER, MOD_OF],
    ),
    sig("disulfide", Kind::Helper, Res::None, AFTER),
    sig("phosphorothioate", Kind::Helper, Res::None, AFTER),
    sig(
        "every",
        Kind::Helper,
        Res::None,
        &[
            pos("n", Ty::Int).within(1.0, INF),
            def("start", Ty::Int, "1").within(1.0, INF),
        ],
    ),
    sig("each", Kind::Helper, Res::None, &[pos("bases", Ty::Bases)]),
    sig("boundary", Kind::Helper, Res::None, PAIR),
    // Section 8: conditions and samples.
    sig(
        "conditions",
        Kind::Record,
        Res::None,
        &[
            opt("temperature", Ty::Qty(Dim::Temperature)).within(0.0, 100.0),
            opt("sodium", CONC).above(0.0, INF),
            def("magnesium", CONC, "0 mM").within(0.0, INF),
            def("dntp", CONC, "0 mM").within(0.0, INF),
            opt("probe", CONC).above(0.0, INF),
            def("formamide", Ty::Float, "0 %").within(0.0, 1.0),
            // Section 23.5: a concentration per strand, read by the complex measurements.
            opt("strands", Ty::Map(MapKey::Oligo, &CONC)).above(0.0, INF),
        ],
    ),
    sig(
        "sample",
        Kind::Record,
        Res::None,
        &[
            named("file", Ty::Str),
            def("level", Ty::Enum(&["genes", "transcripts"]), "genes"),
            named("ids", Ty::List(&Ty::Str)),
            named("value", Ty::Str),
            named("min_value", Ty::Float),
            opt("min_fraction_of_target", Ty::Float).within(0.0, 1.0),
            def("absent", Ty::Enum(&["count", "ignore"]), "count"),
        ],
    ),
    // Section 9: measurements.
    sig("gc", Kind::Measurement, Res::Float, &[S]),
    sig("length", Kind::Measurement, Res::Qty(Dim::Length), &[S]),
    sig(
        "base_fraction",
        Kind::Measurement,
        Res::Float,
        &[S, named("bases", Ty::Bases), POSITIONS],
    ),
    sig(
        "max_homopolymer",
        Kind::Measurement,
        Res::Int,
        &[S, def("bases", Ty::Bases, "\"ACGT\""), POSITIONS],
    ),
    sig(
        "max_tandem_repeat",
        Kind::Measurement,
        Res::Int,
        &[S, named("unit", Ty::OrRange(&LEN)).within(2.0, INF)],
    ),
    sig(
        "max_window_count",
        Kind::Measurement,
        Res::Int,
        &[
            S,
            named("bases", Ty::Bases),
            named("window", LEN).within(1.0, INF),
            POSITIONS,
        ],
    ),
    sig(
        "tm",
        Kind::Measurement,
        Res::Qty(Dim::Temperature),
        &[
            S,
            named("at", Ty::Conditions),
            def(
                "method",
                Ty::Enum(&[
                    "primer3",
                    "multi_padlock_design",
                    "merfish_design",
                    "oligominer",
                ]),
                "primer3",
            ),
        ],
    ),
    sig(
        "fold",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, named("at", Ty::Conditions)],
    ),
    sig(
        "rna_dna_dg37",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S],
    ),
    sig("self_match", Kind::Measurement, Res::Float, &[S]),
    sig(
        "mapped_genes",
        Kind::Measurement,
        Res::Int,
        &[
            S,
            named("method", Ty::Enum(&["end_to_end", "local"])),
            opt("mismatches", Ty::Int).within(0.0, 3.0),
            named("strand", STRAND),
            opt("exempt", Ty::Call(&["copies"])),
            opt("binding", Ty::List(&Ty::Seq)),
            opt("max_gap", LEN).within(0.0, INF),
            opt("expression", Ty::Sample),
            def("search", LOCAL_SEARCH, "exhaustive"),
        ],
    ),
    sig(
        "copies",
        Kind::Helper,
        Res::None,
        &[
            def("kmer", LEN, "30 nt").within(12.0, 32.0),
            def("shared", Ty::Float, "0.5").above(0.0, 1.0),
        ],
    ),
    sig(
        "mapped_sites",
        Kind::Measurement,
        Res::Int,
        &[S, def("search", LOCAL_SEARCH, "exhaustive")],
    ),
    sig(
        "kmer_count",
        Kind::Measurement,
        Res::Int,
        &[
            S,
            def("k", LEN, "35 nt").within(1.0, INF),
            def("strand", Ty::Enum(&["both", "sense", "antisense"]), "both"),
            // `genome` (when absent): the genome-wide index. `locus`: only the k-mers of the
            // candidates are counted, in one pass over the FASTA (0.7.0 `locus_only: true`).
            opt("scope", Ty::Enum(&["genome", "locus"])),
        ],
    ),
    sig(
        "spread",
        Kind::Measurement,
        Res::SameAsFirst,
        &[pos("m", Ty::Measure(MeasureOf::Numeric)).variadic()],
    ),
    sig(
        "matches",
        Kind::Measurement,
        Res::Bool,
        &[S, pos("pattern", Ty::Pattern)],
    ),
    // Section 22.3: the value of the key that equals `s`.
    sig(
        "lookup",
        Kind::Measurement,
        Res::Float,
        &[
            S,
            pos("values", Ty::Map(MapKey::Seq, &Ty::Float)),
            named("otherwise", Ty::Float),
        ],
    ),
    // Section 9, thermodynamic measurements (`spec/thermo.md` 11): `at:` and `target:` may
    // come from the `experiment` block (section 17).
    sig(
        "duplex_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, opt("at", Ty::Conditions), opt("target", TARGET_TYPE)],
    ),
    sig(
        "hairpin_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, opt("at", Ty::Conditions)],
    ),
    sig(
        "bound_fraction",
        Kind::Measurement,
        Res::Float,
        &[
            S,
            opt("at", Ty::Conditions),
            opt("target", TARGET_TYPE),
            opt("wash", Ty::Conditions),
        ],
    ),
    sig(
        "dimer_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, opt("with", Ty::SeqName), opt("at", Ty::Conditions)],
    ),
    // Section 23: a declared multi-strand complex. The first argument is the name of a
    // `complex` declaration and `without:` one of its strands; both are resolved by
    // `complex.rs`.
    sig(
        "complex_fraction",
        Kind::Measurement,
        Res::Float,
        &[
            pos("complex", Ty::Name),
            opt("without", Ty::Name),
            opt("at", Ty::Conditions),
            opt("then", Ty::List(&Ty::Conditions)),
            opt("dilution", Ty::Float).within(1.0, INF),
        ],
    ),
    // Section 23.5: the occupancy of one of the identical sites of a complex.
    sig(
        "complex_occupancy",
        Kind::Measurement,
        Res::Float,
        &[
            pos("complex", Ty::Name),
            opt("at", Ty::Conditions),
            opt("then", Ty::List(&Ty::Conditions)),
            opt("dilution", Ty::Float).within(1.0, INF),
        ],
    ),
    sig(
        "complex_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[
            pos("complex", Ty::Name),
            opt("without", Ty::Name),
            opt("at", Ty::Conditions),
        ],
    ),
    // Section 21.9: an instance of a design level against the other instances.
    sig(
        "cross_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, named("with", Ty::Seq), opt("at", Ty::Conditions)],
    ),
    sig(
        "cross_bound",
        Kind::Measurement,
        Res::Float,
        &[S, named("with", Ty::Seq), opt("at", Ty::Conditions)],
    ),
    // Thermodynamic off-target measurements (`spec/thermo.md` 12): every site of the
    // transcriptome or genome bound at or above `min_bound`, found with the native index.
    sig(
        "offtarget_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[
            S,
            opt("at", Ty::Conditions),
            opt("target", TARGET_TYPE),
            opt("wash", Ty::Conditions),
            opt("scope", OFFTARGET_SCOPE),
            def("exclude", Ty::Enum(&["own_gene", "none"]), "own_gene"),
            MIN_BOUND,
            SEED,
            SEED_FLOOR,
        ],
    ),
    sig(
        "offtarget_load",
        Kind::Measurement,
        Res::Float,
        &[
            S,
            opt("at", Ty::Conditions),
            opt("target", TARGET_TYPE),
            opt("wash", Ty::Conditions),
            opt("scope", OFFTARGET_SCOPE),
            def("exclude", Ty::Enum(&["own_gene", "none"]), "own_gene"),
            opt("expression", Ty::Sample),
            MIN_BOUND,
            SEED,
            SEED_FLOOR,
        ],
    ),
    sig(
        "specificity",
        Kind::Measurement,
        Res::Float,
        &[
            S,
            opt("at", Ty::Conditions),
            opt("target", TARGET_TYPE),
            opt("wash", Ty::Conditions),
            opt("scope", OFFTARGET_SCOPE),
            named("expression", Ty::Sample),
            MIN_BOUND,
            SEED,
            SEED_FLOOR,
        ],
    ),
    // Measurements of a probe against named subjects (`upl.md` 9.1): `s` is the oligo, `on:`
    // the molecules it may pair with.
    sig(
        "subject_mismatches",
        Kind::Measurement,
        Res::Int,
        &[S, ON, opt("target", TARGET_TYPE)],
    ),
    sig(
        "subject_dg",
        Kind::Measurement,
        Res::Qty(Dim::Energy),
        &[S, ON, opt("at", Ty::Conditions), opt("target", TARGET_TYPE)],
    ),
    sig(
        "subject_bound",
        Kind::Measurement,
        Res::Float,
        &[
            S,
            ON,
            opt("at", Ty::Conditions),
            opt("wash", Ty::Conditions),
            opt("target", TARGET_TYPE),
        ],
    ),
    sig(
        "target",
        Kind::Helper,
        Res::None,
        &[pos("name", Ty::Target)],
    ),
    sig(
        "transcript",
        Kind::Helper,
        Res::None,
        &[pos("id", Ty::Str), named("of", Ty::Name)],
    ),
    sig("sibling_targets", Kind::Helper, Res::None, &[]),
    sig("sibling_transcripts", Kind::Helper, Res::None, &[]),
    sig("rna", Kind::Helper, Res::None, SUBJECT_SEQ),
    sig("dna", Kind::Helper, Res::None, SUBJECT_SEQ),
    sig("dsdna", Kind::Helper, Res::None, SUBJECT_SEQ),
    sig("start", Kind::Measurement, Res::Qty(Dim::Length), &[S]),
    sig("end", Kind::Measurement, Res::Qty(Dim::Length), &[S]),
    sig(
        "junction_distance",
        Kind::Measurement,
        Res::Qty(Dim::Length),
        &[S, ABSENT_FROM],
    ),
    sig(
        "junction_overhang",
        Kind::Measurement,
        Res::Qty(Dim::Length),
        &[S, ABSENT_FROM],
    ),
    sig(
        "nearest_junction",
        Kind::Measurement,
        Res::Qty(Dim::Length),
        &[S, ABSENT_FROM],
    ),
    // Section 10: select steps.
    sig(
        "avoid_clusters",
        Kind::Step,
        Res::None,
        &[
            pos(
                "m",
                Ty::Either(
                    &Ty::Measure(MeasureOf::Function("mapped_sites")),
                    &Ty::List(&Ty::Measure(MeasureOf::Function("mapped_sites"))),
                ),
            ),
            named("on_target", Ty::Map(MapKey::Target, &Ty::List(&Ty::Str))),
            def("density", Ty::Float, "0.0001").within(0.0, INF),
            def("upstream", LEN, "1_000_000 nt").within(0.0, INF),
            def("downstream", LEN, "1_000_000 nt").within(0.0, INF),
            def("overlap_target", Ty::Enum(BOOL), "true"),
        ],
    ),
    sig(
        "spacing",
        Kind::Step,
        Res::None,
        &[
            pos("gap", LEN).optional().within(0.0, INF),
            opt("overlap", LEN).within(0.0, INF),
            opt("prefer", Ty::Measure(MeasureOf::Numeric)),
        ],
    ),
    sig(
        "pool_limit",
        Kind::Step,
        Res::None,
        &[
            pos("m", Ty::Measure(MeasureOf::Function("mapped_genes"))).variadic(),
            named("max_per_gene", Ty::Int).within(0.0, INF),
            opt("rank", Ty::List(&Ty::SortKey)),
        ],
    ),
    sig(
        "cross_hybridization",
        Kind::Step,
        Res::None,
        &[
            def("identity", Ty::Float, "80 %").within(0.0, 1.0),
            def("coverage", Ty::Float, "0 %").within(0.0, 1.0),
            def("min_length", LEN, "10 nt").within(4.0, INF),
            def(
                "strategy",
                Ty::Enum(&["by_degree", "by_larger_region"]),
                "by_degree",
            ),
            def("search", Ty::Enum(&["seeded", "exhaustive"]), "seeded"),
            named("oligos", Ty::List(&Ty::SeqName)),
            def(
                "allow",
                Ty::List(&Ty::Call(&["within_unit", "across_pool"])),
                "[]",
            ),
        ],
    ),
    sig(
        "dimer_limit",
        Kind::Step,
        Res::None,
        &[
            opt("oligos", Ty::List(&Ty::SeqName)),
            opt("at", Ty::Conditions),
            opt("wash", Ty::Conditions),
            def("max_bound", Ty::Float, "1 %").above(0.0, 1.0),
            def(
                "strategy",
                Ty::Enum(&["by_degree", "by_larger_region"]),
                "by_degree",
            ),
            def(
                "allow",
                Ty::List(&Ty::Call(&["within_unit", "across_pool"])),
                "[]",
            ),
        ],
    ),
    sig(
        "offtarget_pool",
        Kind::Step,
        Res::None,
        &[
            pos(
                "m",
                Ty::Measure(MeasureOf::Functions(&["offtarget_load", "specificity"])),
            ),
            def("max_probes", Ty::Float, "2.0").within(0.0, INF),
            opt("min_value", Ty::Float).within(0.0, INF),
            opt("rank", Ty::List(&Ty::SortKey)),
        ],
    ),
    sig("within_unit", Kind::Helper, Res::None, PAIR),
    sig("across_pool", Kind::Helper, Res::None, PAIR),
    sig(
        "take_evenly",
        Kind::Step,
        Res::None,
        &[COUNT, PER_TARGET, PER],
    ),
    sig(
        "take_uniform",
        Kind::Step,
        Res::None,
        &[
            COUNT,
            PER_TARGET,
            named("by", Ty::Map(MapKey::Measure, &Ty::Float)).within(0.0, INF),
            def(
                "normalize",
                Ty::Enum(&["minmax", "zscore", "none"]),
                "minmax",
            ),
            def("iterations", Ty::Int, "1000").within(0.0, INF),
            named("seed", Ty::Int).within(0.0, INF),
        ],
    ),
    sig(
        "take_best",
        Kind::Step,
        Res::None,
        &[
            COUNT,
            PER_TARGET,
            named("by", Ty::Either(&Ty::SortKey, &Ty::List(&Ty::SortKey))),
            PER,
        ],
    ),
    sig(
        "order",
        Kind::Step,
        Res::None,
        &[pos("key", Ty::SortKey).variadic()],
    ),
    sig(
        "isoform_coverage",
        Kind::Step,
        Res::None,
        &[def("min_probes", Ty::Int, "1").within(1.0, INF)],
    ),
    // Section 11: summary.
    sig(
        "summary",
        Kind::Record,
        Res::None,
        &[
            Param {
                req: Req::DefaultNumericMeasures,
                ..named("columns", Ty::List(&Ty::Measure(MeasureOf::Any)))
            },
            def(
                "stats",
                Ty::List(&Ty::Enum(STATS)),
                "[count, mean, std, min, max]",
            ),
            def("report", Ty::Enum(&["rna", "dna", "none"]), "none"),
            def("embed_raw", Ty::Enum(BOOL), "false"),
        ],
    ),
];

/// How expensive one evaluation is; the planner orders filters by it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Cost {
    /// Arithmetic on the sequence.
    Cheap,
    /// A folding call; also an external measurement without the flag `heavy`.
    Medium,
    /// A search in the reference; also an external measurement with the flag `heavy`.
    Heavy,
}

impl Cost {
    pub fn as_str(self) -> &'static str {
        match self {
            Cost::Cheap => "cheap",
            Cost::Medium => "medium",
            Cost::Heavy => "heavy",
        }
    }
}

/// Built-in measurements and steps that read the bound reference.
pub const NEEDS_REFERENCE: &[&str] = &[
    "mapped_genes",
    "mapped_sites",
    "kmer_count",
    "avoid_clusters",
    "isoform_coverage",
    "offtarget_dg",
    "offtarget_load",
    "specificity",
    "offtarget_pool",
];

/// The cost class of a built-in measurement or step.
pub fn cost(name: &str) -> Cost {
    match name {
        "fold" | "hairpin_dg" | "bound_fraction" | "dimer_dg" | "cross_dg" | "cross_bound"
        | "complex_fraction" | "complex_occupancy" | "complex_dg" | "subject_mismatches" => {
            Cost::Medium
        }
        "subject_dg"
        | "subject_bound"
        | "mapped_genes"
        | "mapped_sites"
        | "kmer_count"
        | "avoid_clusters"
        | "cross_hybridization"
        | "dimer_limit"
        | "offtarget_dg"
        | "offtarget_load"
        | "specificity"
        | "offtarget_pool" => Cost::Heavy,
        _ => Cost::Cheap,
    }
}

/// The values of the call argument `on_error` of an external measurement.
pub const ON_ERROR: &[&str] = &["fail", "drop"];

/// The signature of an external function in the representation of [`BUILTINS`]. Signatures
/// live for the whole process (calls refer to them as `&'static Sig`), so each distinct
/// `key` (plugin and canonical signature text) is built and kept once.
pub fn intern(key: &str, build: impl FnOnce() -> Sig) -> &'static Sig {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock, PoisonError};
    static TABLE: OnceLock<Mutex<HashMap<String, &'static Sig>>> = OnceLock::new();
    let mut table = TABLE
        .get_or_init(Default::default)
        .lock()
        .unwrap_or_else(PoisonError::into_inner);
    if let Some(sig) = table.get(key) {
        return sig;
    }
    let sig: &'static Sig = Box::leak(Box::new(build()));
    table.insert(key.to_string(), sig);
    sig
}

/// Keeps a string for the whole process (used only while building an interned signature).
pub fn leak(s: &str) -> &'static str {
    Box::leak(s.to_string().into_boxed_str())
}

/// A parameter of an external signature: `seq` parameters may be given by position.
pub fn extern_param(name: &'static str, ty: Ty, default: Option<&'static str>) -> Param {
    Param {
        name,
        positional: matches!(ty, Ty::Seq),
        variadic: false,
        ty,
        req: default.map_or(Req::Required, Req::Default),
        bound: None,
    }
}

pub fn lookup(name: &str) -> Option<&'static Sig> {
    BUILTINS.iter().find(|s| s.name == name)
}

/// The parameters that accept a call of the argument constructor `name`, by name and
/// without repeats, in the order of [`BUILTINS`] (`on` for `target`).
pub fn constructor_places(name: &str) -> Vec<&'static str> {
    fn takes(ty: &Ty, name: &str) -> bool {
        match ty {
            Ty::Call(names) => names.contains(&name),
            Ty::List(t) | Ty::Range(t) | Ty::OrRange(t) | Ty::Map(_, t) => takes(t, name),
            Ty::Either(a, b) => takes(a, name) || takes(b, name),
            _ => false,
        }
    }
    let mut out: Vec<&'static str> = Vec::new();
    for p in BUILTINS.iter().flat_map(|s| s.params.iter()) {
        if takes(&p.ty, name) && !out.contains(&p.name) {
            out.push(p.name);
        }
    }
    out
}

/// The thermodynamic functions: the measurements whose value is a melting temperature, a
/// free energy or an occupancy of the sequence, and the step `dimer_limit` (`upl.md` 7.1).
pub fn is_thermodynamic(function: &str) -> bool {
    THERMO.contains(&function) || matches!(function, "tm" | "fold" | "rna_dna_dg37")
}

/// The names of all built-ins of the given kinds.
pub fn names(kinds: &[Kind]) -> Vec<&'static str> {
    BUILTINS
        .iter()
        .filter(|s| kinds.contains(&s.kind))
        .map(|s| s.name)
        .collect()
}

/// Conditions fields read by each `tm` method (section 9); `fold` reads `temperature`.
pub const TM_READS: &[(&str, &[&str])] = &[
    (
        "primer3",
        &["sodium", "magnesium", "dntp", "probe", "formamide"],
    ),
    (
        "multi_padlock_design",
        &["sodium", "magnesium", "probe", "formamide"],
    ),
    ("merfish_design", &["sodium", "probe"]),
    ("oligominer", &["sodium", "probe", "formamide"]),
];

/// Conditions fields without a default: a measurement that reads one needs it declared.
pub const NO_DEFAULT_FIELDS: &[&str] = &["temperature", "sodium", "probe"];

/// The thermodynamic measurements and steps (`spec/thermo.md` 11): the ones whose `at:`,
/// `target:`, `wash:` (and for `dimer_limit` `oligos:`) the `experiment` block supplies.
pub const THERMO: &[&str] = &[
    "duplex_dg",
    "hairpin_dg",
    "bound_fraction",
    "dimer_dg",
    "cross_dg",
    "cross_bound",
    "complex_fraction",
    "complex_occupancy",
    "complex_dg",
    "dimer_limit",
    "offtarget_dg",
    "offtarget_load",
    "specificity",
    "subject_dg",
    "subject_bound",
];

/// The measurements of one instance of a design level against the other instances
/// (`upl.md` 21.9): design-level only.
pub const CROSS: &[&str] = &["cross_dg", "cross_bound"];

/// The measurements of a probe against named subjects (`upl.md` 9.1).
pub const SUBJECT: &[&str] = &["subject_mismatches", "subject_dg", "subject_bound"];

/// The subject constructors that are read from the bound reference.
pub const SUBJECT_NEEDS_REFERENCE: &[&str] = &["transcript", "sibling_transcripts"];

/// The thermodynamic off-target measurements (`spec/thermo.md` 12).
pub const OFFTARGET: &[&str] = &["offtarget_dg", "offtarget_load", "specificity"];

/// Conditions fields each thermodynamic function reads: all of the model's (Na+, Mg2+,
/// dNTP, formamide, temperature) and, for an occupancy, the probe concentration.
pub fn thermo_reads(function: &str) -> &'static [&'static str] {
    match function {
        "bound_fraction" | "cross_bound" | "complex_fraction" | "complex_occupancy"
        | "dimer_limit" | "offtarget_dg" | "offtarget_load" | "specificity" | "subject_bound" => &[
            "temperature",
            "sodium",
            "magnesium",
            "dntp",
            "formamide",
            "probe",
        ],
        _ => &["temperature", "sodium", "magnesium", "dntp", "formamide"],
    }
}

/// Measurement functions where a lower value is better (warning on `descending`).
pub const LOWER_IS_BETTER: &[&str] = &["fold", "self_match", "kmer_count", "mapped_genes"];

/// Plausible range of a conditions concentration in M; outside it the unit is probably wrong.
pub const PLAUSIBLE: &[(&str, f64, f64)] = &[("sodium", 1e-3, 5.0), ("probe", 1e-12, 1e-4)];
