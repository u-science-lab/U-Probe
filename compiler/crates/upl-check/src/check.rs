//! The checker: declaration passes and the rules of `upl.md` section 13 that span declarations.
//! Calls, values, expressions and conditions are in `expr.rs`.

use crate::builtins::{self, Dim, Kind, Sig};
use crate::codes;
use crate::explicit::Insert;
use crate::hir::{self, DeclRef, Item, Len, Type};
use crate::util::suggest;
use std::collections::{HashMap, HashSet};
use upl_syntax::ast::{self, BaseType, CellKind, DeclKind, Unit};
use upl_syntax::{Diagnostic, Span};

pub const KEYWORDS: &[&str] = &[
    "protocol",
    "extern",
    "reference",
    "targets",
    "gene",
    "region",
    "sequence",
    "with",
    "table",
    "conditions",
    "sample",
    "site",
    "part",
    "oligo",
    "modify",
    "measure",
    "require",
    "select",
    "emit",
    "summary",
    "from",
    "and",
    "or",
    "not",
    "in",
    "ascending",
    "descending",
    "if",
    "then",
    "else",
    "for",
];

pub(crate) enum Slot<T> {
    Todo,
    Busy,
    Done(T),
}

/// Where an expression is being checked.
#[derive(Clone, Copy, Default)]
pub(crate) struct Ctx {
    /// Inside a `part` or `oligo`: `index` is allowed.
    pub allow_index: bool,
    /// Inside a `require`: names are measurements.
    pub cond: bool,
    /// `require` or a select step: nothing index-dependent may be read.
    pub pre_selection: bool,
    /// An operand of a `measure` expression: a list column of any length (`T[]`) may be
    /// named (`upl.md` 22.6).
    pub arith: bool,
}

/// Whether a number argument may be a table column (a per-target parameter).
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub(crate) enum Cells {
    /// Select steps, sequence functions, the right-hand side of a comparison.
    #[default]
    Allowed,
    /// `windows` and its source: not in this version.
    Windows,
    /// Measurements and records: the argument is one constant for the whole protocol.
    Constant,
}

#[derive(Default)]
pub(crate) struct Deps {
    pub reads: Vec<DeclRef>,
    pub index: bool,
}

pub(crate) struct Checker<'a> {
    /// The rules of U-Probe YAML where they are wider than UPL's ([`check_dialect`]).
    pub python: bool,
    pub diags: Vec<Diagnostic>,
    pub names: HashMap<&'a str, (DeclRef, Span)>,
    pub(crate) a_seqs: Vec<(&'a ast::Decl, &'a ast::SeqDef, bool)>,
    pub(crate) a_measures: Vec<(&'a ast::Decl, &'a ast::Measure)>,
    pub targets: Vec<hir::Target>,
    pub tables: Vec<hir::Table>,
    /// Per table: the first target that binds no row of it.
    pub unbound: Vec<Option<usize>>,
    reported_unbound: HashSet<usize>,
    /// Inside `min(E)` or `max(E)` of a measure expression: the list columns `E` has read
    /// so far (table, column, where). `None` outside a reduction (`upl.md` 22.6).
    pub(crate) reduction: Option<Vec<(usize, usize, Span)>>,
    pub conditions: Vec<hir::Record>,
    pub samples: Vec<hir::Record>,
    pub site: Option<hir::Site>,
    pub seqs: Vec<Slot<hir::Sequence>>,
    pub measures: Vec<Slot<hir::Measure>>,
    order: Vec<Item>,
    pub used: HashSet<DeclRef>,
    /// Names of the declarations being checked, innermost last (cycle detection).
    pub(crate) stack: Vec<DeclRef>,
    pub deps: Vec<Deps>,
    pub ctx: Ctx,
    /// Above zero while a default value is being checked.
    pub in_default: u32,
    pub inserts: Vec<Insert>,
    emitted: HashSet<&'a str>,
    /// The names of `emit`, in order.
    pub emit_names: Vec<&'a str>,
    /// The resolved `experiment` block.
    pub(crate) experiment: Option<crate::experiment::Experiment>,
    pub cells: Cells,
    /// The arguments of a sequence function are being checked: an int may be chosen per
    /// candidate (`cycle(list, if ...)`).
    pub seq_args: bool,
    /// Inside the name of a modification: the one place a `text` column is read.
    pub mod_name: bool,
    /// The loop variables in scope (`join(for k in ...)`), innermost last, with the value of
    /// the iteration being expanded.
    /// `None` while a template declaration is checked and the bounds are parameters.
    pub loop_vars: Vec<(String, Option<i64>)>,
    /// How many copies of the expression being checked the enclosing `join` and `repeat`
    /// make.
    pub copies: u64,
    /// The most copies made of any expression inside the one being checked.
    pub peak: u64,
    /// The templates of the file and of the libraries its templates come from
    /// (`template.rs`).
    pub(crate) templates: Vec<crate::template::TemplateDef<'a>>,
    /// (file, name) -> index into `templates`: the templates a call in that file may name.
    pub(crate) template_names: HashMap<(usize, &'a str), usize>,
    /// Where the templates of the file itself are declared: they share the protocol
    /// namespace.
    pub(crate) template_spans: HashMap<&'a str, Span>,
    /// The template bodies being checked, innermost last.
    pub(crate) frames: Vec<crate::template::Frame>,
    /// The templates whose declarations are being checked, innermost last (recursion).
    pub(crate) defining_templates: Vec<usize>,
    /// Template bodies expanded by the outermost call being checked.
    pub(crate) expansions: u64,
    pub plugins: Vec<crate::externs::Plugin>,
    pub used_plugins: HashSet<usize>,
    pub has_reference: bool,
    /// Design-level oligos (`design.rs`).
    pub(crate) design: crate::design::Design,
    /// The `complex` declarations (`complex.rs`).
    pub(crate) complexes: crate::complex::Complexes<'a>,
}

/// The state of the checker that belongs to the expression being checked
/// (`Checker::enter_declaration`).
pub(crate) struct Local {
    loop_vars: Vec<(String, Option<i64>)>,
    frames: Vec<crate::template::Frame>,
    copies: u64,
    peak: u64,
    cells: Cells,
    seq_args: bool,
}

/// `id` without a trailing `.N` version.
fn unversioned(id: &str) -> &str {
    match id.rsplit_once('.') {
        Some((base, v)) if !v.is_empty() && v.bytes().all(|b| b.is_ascii_digit()) => base,
        _ => id,
    }
}

/// Whether two transcript ids as written name one transcript: equal, or equal without the
/// version when one of them has none (two different versions are two ids).
fn same_transcript(a: &str, b: &str) -> bool {
    a == b || (unversioned(a) == unversioned(b) && (unversioned(a) == a || unversioned(b) == b))
}

pub(crate) fn froms(from: &[ast::From]) -> Vec<String> {
    from.iter().map(|f| f.source.value.clone()).collect()
}

fn decl_word(decl: DeclRef, oligo: bool) -> &'static str {
    match decl {
        DeclRef::Table(_) => "a table",
        DeclRef::Conditions(_) => "a `conditions` declaration",
        DeclRef::Sample(_) => "a sample",
        DeclRef::Sequence(_) if oligo => "an oligo",
        DeclRef::Sequence(_) => "a part",
        DeclRef::Measure(_) => "a measurement",
    }
}

impl<'a> Checker<'a> {
    pub fn error(&mut self, code: &'static str, span: Span, message: impl Into<String>) {
        self.diags.push(Diagnostic::error(code, span, message));
    }

    pub fn label(&mut self, span: Span, message: impl Into<String>) {
        if let Some(d) = self.diags.last_mut() {
            d.labels.push(upl_syntax::Label {
                span,
                message: message.into(),
            });
        }
    }

    /// Reports an unknown name with the nearest candidate, as a fix when there is exactly one.
    pub fn unknown(
        &mut self,
        code: &'static str,
        span: Span,
        what: &str,
        name: &str,
        candidates: &[&str],
        quoted: bool,
    ) {
        let message = match what.split_once(" of ") {
            Some((kind, owner)) => format!("unknown {kind} `{name}` of {owner}"),
            None => format!("unknown {what} `{name}`"),
        };
        let mut d = Diagnostic::error(code, span, message);
        if let Some(s) = suggest(name, candidates) {
            d.message.push_str(&format!("; did you mean `{s}`?"));
            let text = if quoted {
                hir::quote(s)
            } else {
                hir::name_text(s)
            };
            d = d.with_fix(span, text);
        } else if !candidates.is_empty() && candidates.len() <= 10 {
            d.message
                .push_str(&format!("; expected one of `{}`", candidates.join("`, `")));
        }
        self.diags.push(d);
    }

    pub fn describe(&self, decl: DeclRef) -> &'static str {
        let oligo = matches!(decl, DeclRef::Sequence(i) if self.a_seqs[i].2);
        decl_word(decl, oligo)
    }

    pub fn is_oligo(&self, i: usize) -> bool {
        self.a_seqs[i].2
    }

    pub fn decl_names(&self, keep: impl Fn(DeclRef) -> bool) -> Vec<&'a str> {
        let mut names: Vec<&str> = self
            .names
            .iter()
            .filter(|(_, (d, _))| keep(*d))
            .map(|(n, _)| *n)
            .collect();
        names.sort_unstable();
        names
    }

    // -----------------------------------------------------------------------------------------
    // Sequence literals and numbers

    /// Checks the alphabet of a sequence literal; `span` is the string token.
    pub fn seq_literal(&mut self, s: &str, span: Span) -> Option<Len> {
        const ALPHABET: &str = "ACGTRYSWKMBDHVN";
        let Some((at, bad)) = s.char_indices().find(|(_, c)| !ALPHABET.contains(*c)) else {
            return Some(Len::exact(s.len() as u64));
        };
        let repaired: String = s
            .chars()
            .map(|c| match c.to_ascii_uppercase() {
                'U' => 'T',
                c => c,
            })
            .collect();
        let why = if bad == 'U' || bad == 'u' {
            "sequences are written as DNA: use `T`".to_string()
        } else if bad.is_ascii_lowercase() {
            "sequences are upper case".to_string()
        } else if s.is_empty() {
            String::new()
        } else {
            format!("the letters are `{ALPHABET}`")
        };
        // The token is the text in quotes; escapes cannot occur before a valid letter.
        let pos = (span.start + 1 + at).min(span.end);
        let mut d = Diagnostic::error(
            codes::SEQUENCE_ALPHABET,
            Span::new(pos, (pos + bad.len_utf8()).min(span.end)),
            format!("`{bad}` is not allowed in a sequence; {why}"),
        );
        if repaired.chars().all(|c| ALPHABET.contains(c)) {
            d = d.with_fix(span, hir::quote(&repaired));
        }
        self.diags.push(d);
        None
    }

    pub fn int(&mut self, n: &ast::Number) -> Option<i64> {
        let parsed = if n.float {
            None
        } else {
            n.text.replace('_', "").parse::<i64>().ok()
        };
        if parsed.is_none() {
            let why = if n.float {
                "a whole number is expected"
            } else {
                "the number is too large"
            };
            self.error(codes::BAD_NUMBER, n.span, format!("`{}`: {why}", n.text));
        }
        parsed
    }

    // -----------------------------------------------------------------------------------------
    // Lazy checking of parts, oligos and measurements

    fn cycle(&mut self, decl: DeclRef, name: &str, at: Span) {
        let start = self.stack.iter().position(|d| *d == decl).unwrap_or(0);
        let mut path: Vec<String> = self.stack[start..]
            .iter()
            .map(|d| self.name_of(*d).to_string())
            .collect();
        path.push(name.to_string());
        self.error(
            codes::CYCLE,
            at,
            format!("`{name}` depends on itself: {}", path.join(" -> ")),
        );
        let span = self.names[name].1;
        self.label(span, format!("`{name}` is declared here"));
    }

    fn name_of(&self, decl: DeclRef) -> &'a str {
        match decl {
            DeclRef::Sequence(i) => &self.a_seqs[i].1.name.name,
            DeclRef::Measure(i) => &self.a_measures[i].1.name.name,
            _ => "",
        }
    }

    /// A declaration is checked on first use, possibly from inside a `join` or a template
    /// call of the declaration that reads it: nothing local to that place is in scope.
    fn enter_declaration(&mut self) -> Local {
        Local {
            loop_vars: std::mem::take(&mut self.loop_vars),
            frames: std::mem::take(&mut self.frames),
            copies: std::mem::replace(&mut self.copies, 1),
            peak: std::mem::replace(&mut self.peak, 1),
            cells: std::mem::take(&mut self.cells),
            seq_args: std::mem::replace(&mut self.seq_args, false),
        }
    }

    fn leave_declaration(&mut self, outer: Local) {
        self.loop_vars = outer.loop_vars;
        self.frames = outer.frames;
        self.copies = outer.copies;
        self.peak = outer.peak;
        self.cells = outer.cells;
        self.seq_args = outer.seq_args;
    }

    /// Checks sequence `i` on first use; `at` is the reference that asks for it.
    pub fn ensure_seq(&mut self, i: usize, at: Span) -> Option<&hir::Sequence> {
        if let Slot::Todo = self.seqs[i] {
            let (decl, def, oligo) = self.a_seqs[i];
            self.seqs[i] = Slot::Busy;
            self.stack.push(DeclRef::Sequence(i));
            let saved = std::mem::replace(
                &mut self.ctx,
                Ctx {
                    allow_index: true,
                    ..Ctx::default()
                },
            );
            self.deps.push(Deps::default());
            let outer = self.enter_declaration();
            let expr = self.expr(&def.expr, true);
            self.leave_declaration(outer);
            let deps = self.deps.pop().unwrap_or_default();
            self.ctx = saved;
            self.stack.pop();
            if !matches!(expr.ty, Type::Seq | Type::Error) {
                self.error(
                    codes::NOT_A_SEQUENCE,
                    def.expr.span,
                    format!(
                        "`{}` must be a sequence, but this expression is {}",
                        def.name.name,
                        article(&expr.ty)
                    ),
                );
            }
            self.seqs[i] = Slot::Done(hir::Sequence {
                span: decl.span,
                name: def.name.name.clone(),
                oligo,
                per: None,
                design_only: false,
                len: expr.len.filter(|_| expr.ty == Type::Seq),
                index_dependent: deps.index,
                reads: deps.reads,
                from: froms(&def.from),
                expr,
            });
            self.order.push(Item::Decl(DeclRef::Sequence(i)));
        }
        match &self.seqs[i] {
            Slot::Done(_) => {}
            _ => {
                let name = self.a_seqs[i].1.name.name.as_str();
                self.cycle(DeclRef::Sequence(i), name, at);
                return None;
            }
        }
        match &self.seqs[i] {
            Slot::Done(s) => Some(s),
            _ => None,
        }
    }

    pub fn ensure_measure(&mut self, i: usize, at: Span) -> Option<&hir::Measure> {
        if let Slot::Todo = self.measures[i] {
            let (decl, m) = self.a_measures[i];
            self.measures[i] = Slot::Busy;
            self.stack.push(DeclRef::Measure(i));
            let saved = std::mem::take(&mut self.ctx);
            // A measurement named inside a reduction is checked as its own expression.
            let reduction = self.reduction.take();
            self.deps.push(Deps::default());
            let outer = self.enter_declaration();
            // `min(...)`, `max(...)` and `abs(...)` are functions of a measure expression
            // (`upl.md` 22.6), not measurement functions.
            let (call, ty) = match m.call() {
                Some(c) if !crate::arith::is_function(c) => self.measure_call(c),
                _ => self.measure_arith(&m.body),
            };
            self.reduction = reduction;
            self.leave_declaration(outer);
            let deps = self.deps.pop().unwrap_or_default();
            self.ctx = saved;
            self.stack.pop();
            self.measures[i] = Slot::Done(hir::Measure {
                span: decl.span,
                name: m.name.name.clone(),
                call,
                ty,
                index_dependent: deps.index,
                reads: deps.reads,
                from: froms(&m.from),
                of: None,
            });
            self.order.push(Item::Decl(DeclRef::Measure(i)));
        }
        match &self.measures[i] {
            Slot::Done(_) => {}
            _ => {
                let name = self.a_measures[i].1.name.name.as_str();
                self.cycle(DeclRef::Measure(i), name, at);
                return None;
            }
        }
        match &self.measures[i] {
            Slot::Done(m) => Some(m),
            _ => None,
        }
    }

    /// `measure NAME = fn(...)`: the call of a measurement function, built-in or external.
    fn measure_call(&mut self, c: &ast::Call) -> (hir::Call, Type) {
        {
            let external = c
                .plugin
                .as_ref()
                .map(|_| self.extern_call(c, ast::SigKind::Measure));
            let (sig, info) = match external {
                Some(found) => found.unzip(),
                None => (self.measurement_sig(c), None),
            };
            match sig {
                Some(sig) => {
                    let stripped = self.strip_target(sig, &c.args);
                    let mut call = self.call(
                        c.name.span,
                        stripped.as_ref().unwrap_or(&c.args),
                        c.span,
                        sig,
                    );
                    let ty = match sig.result {
                        builtins::Res::Int => Type::Int,
                        builtins::Res::Float => Type::Float,
                        builtins::Res::Bool => Type::Bool,
                        builtins::Res::Qty(d) => Type::Quantity(d),
                        _ => call
                            .arg("m")
                            .map_or(Type::Error, |a| a.value.ty.scalar().clone()),
                    };
                    let builtin = info.is_none();
                    match info {
                        Some(info) => self.extern_rules(&mut call, info, c.name.span),
                        None if builtins::THERMO.contains(&sig.name) => {
                            self.thermo_rules(&call, c.name.span)
                        }
                        None => self.measure_rules(&call, c.name.span),
                    }
                    if builtin {
                        self.cdna_source_rule(&call);
                    }
                    if builtin && builtins::SUBJECT.contains(&sig.name) {
                        self.subject_rules(&call, c.name.span);
                    }
                    if builtin && hir::COMPLEX_MEASURES.contains(&sig.name) {
                        self.complex_measure(&mut call, c);
                    }
                    (call, ty)
                }
                None => (
                    hir::Call {
                        span: c.span,
                        name: "",
                        kind: Kind::Measurement,
                        args: Vec::new(),
                        external: None,
                    },
                    Type::Error,
                ),
            }
        }
    }

    /// The built-in measurement function that a `measure` declaration calls.
    fn measurement_sig(&mut self, c: &ast::Call) -> Option<&'static Sig> {
        match builtins::lookup(&c.name.name) {
            Some(sig) if sig.kind == Kind::Measurement => Some(sig),
            Some(sig) => {
                self.error(
                    codes::WRONG_CALL_KIND,
                    c.name.span,
                    format!(
                        "`{}` is {}; `measure` needs a measurement function",
                        sig.name,
                        sig.kind.describe()
                    ),
                );
                None
            }
            None => {
                let names = builtins::names(&[Kind::Measurement]);
                self.unknown(
                    codes::UNKNOWN_FUNCTION,
                    c.name.span,
                    "measurement function",
                    &c.name.name,
                    &names,
                    false,
                );
                None
            }
        }
    }

    /// Rules of one measurement call beyond its signature (checks 14, 19, 20 and warnings).
    fn measure_rules(&mut self, call: &hir::Call, name_span: Span) {
        let s = call.arg("s").and_then(|a| a.value.expr());
        if matches!(call.name, "mapped_genes" | "mapped_sites")
            && call.word("search") == Some("budgeted")
        {
            let span = call.arg("search").map_or(name_span, |a| a.value.span);
            if call.name == "mapped_genes" && call.word("method") == Some("end_to_end") {
                self.error(
                    codes::SEARCH_METHOD,
                    span,
                    "`search: budgeted` applies to `method: local`; the end-to-end search always finds every site within the mismatches",
                );
            } else {
                self.diags.push(Diagnostic::warning(
                    codes::BUDGETED_SEARCH,
                    span,
                    format!(
                        "`search: budgeted` bounds the work per sequence: sites in repeats and alignments without a long exact run may be missed, so `{}` can count fewer sites than there are",
                        call.name
                    ),
                ));
            }
        }
        match call.name {
            "tm" | "fold" => {
                let Some(at) = call.arg("at") else { return };
                let Some(hir::ExprKind::Ref {
                    decl: DeclRef::Conditions(ci),
                    name,
                }) = at.value.expr().map(|e| &e.kind)
                else {
                    return;
                };
                let method = call.word("method").unwrap_or("");
                let reads: &[&str] = if call.name == "fold" {
                    &["temperature"]
                } else {
                    builtins::TM_READS
                        .iter()
                        .find(|(m, _)| *m == method)
                        .map_or(&[], |(_, r)| r)
                };
                let how = if call.name == "tm" {
                    format!("`tm` with method `{method}`")
                } else {
                    "`fold`".to_string()
                };
                for field in reads {
                    let declared = self.conditions[*ci].call.arg(field).is_some();
                    if builtins::NO_DEFAULT_FIELDS.contains(field) && !declared {
                        self.error(
                            codes::CONDITIONS_FIELD,
                            at.value.span,
                            format!(
                                "{how} reads `{field}`, which conditions `{name}` do not declare"
                            ),
                        );
                        let span = self.conditions[*ci].span;
                        self.label(
                            span,
                            format!("`{name}` has no `{field}` and it has no default"),
                        );
                    }
                }
            }
            "mapped_genes" => {
                let method = call.word("method");
                let mismatches = call.arg("mismatches");
                match (method, mismatches) {
                    (Some("end_to_end"), None) => self.error(
                        codes::MISMATCHES_METHOD,
                        call.arg("method").map_or(name_span, |a| a.value.span),
                        "`method: end_to_end` needs `mismatches` (0 to 3)",
                    ),
                    (Some("local"), Some(m)) => self.error(
                        codes::MISMATCHES_METHOD,
                        m.value.span,
                        "`mismatches` applies to `method: end_to_end` only; remove it or change the method",
                    ),
                    _ => {}
                }
                let binding = call.arg("binding");
                if let Some(b) = binding {
                    if method == Some("local") {
                        self.error(
                            codes::BINDING_NEEDS,
                            b.value.span,
                            "`binding` needs `method: end_to_end`",
                        );
                    }
                    if let Some(s) =
                        s.filter(|s| !matches!(s.kind, hir::ExprKind::Site | hir::ExprKind::Error))
                    {
                        self.error(
                            codes::BINDING_NEEDS,
                            s.span,
                            "with `binding` the measured sequence must be `site`",
                        );
                    }
                    self.binding_entries(&b.value);
                } else if let Some(g) = call.arg("max_gap") {
                    self.error(
                        codes::MAX_GAP_NEEDS_BINDING,
                        g.value.span,
                        "`max_gap` limits the distance between `binding` entries; there is no `binding`",
                    );
                }
                if let (Some("local"), Some(s)) = (method, s) {
                    if let Some(len) = s.len.filter(|l| l.max < 22) {
                        self.diags.push(Diagnostic::warning(
                            codes::LOCAL_TOO_SHORT,
                            s.span,
                            format!(
                                "`method: local` never aligns a sequence of at most {} nt (below 22 nt); use `end_to_end`",
                                len.max
                            ),
                        ));
                    }
                }
                let strand = call.arg("strand");
                if let (Some(a), Some(s)) = (strand, s) {
                    let word = a.value.word().unwrap_or("");
                    if s.sense && (word == "both" || word == "antisense") {
                        self.diags.push(
                            Diagnostic::warning(
                                codes::STRAND_ON_SENSE,
                                a.value.span,
                                format!(
                                    "`strand: {word}` on a sense sequence counts sites that a probe for it cannot bind"
                                ),
                            )
                            .with_fix(a.value.span, "sense"),
                        );
                    }
                    // On first-strand cDNA the probe is the sense sequence and binds the
                    // cDNA of every transcript that holds a copy of the window: the same
                    // transcripts as on RNA. An antisense sequence searched in its own
                    // orientation finds the transcripts that hold the reverse complement
                    // of the window, whose cDNA the probe cannot bind.
                    let cdna = self
                        .experiment
                        .as_ref()
                        .and_then(|e| e.target.as_ref())
                        .is_some_and(|(w, _)| w == "cdna");
                    if cdna
                        && word == "sense"
                        && self.site_side(s) == Some(crate::experiment::Side::Antisense)
                    {
                        self.diags.push(
                            Diagnostic::warning(
                                codes::CDNA_SEARCH_STRAND,
                                a.value.span,
                                format!(
                                    "`strand: sense` on `{}`, the reverse complement of the \
                                     window, counts the transcripts that hold that reverse \
                                     complement; with `target cdna` the probes are the sense \
                                     sequence and bind the cDNA of the transcripts that hold \
                                     the window itself: search the sense sequence with \
                                     `strand: sense`, or this one with `strand: antisense`",
                                    s.text()
                                ),
                            )
                            .with_fix(a.value.span, "antisense"),
                        );
                    }
                }
            }
            "spread" => {
                let args: Vec<&hir::Arg> = call.args_named("m").collect();
                if args.len() == 1 {
                    self.error(
                        codes::BAD_SPREAD,
                        name_span,
                        "`spread` needs two or more measurements",
                    );
                }
                if let Some(first) = args.first() {
                    let ty = first.value.ty.clone();
                    for a in &args[1..] {
                        if a.value.ty != ty
                            && a.value.ty != Type::Error
                            && ty != Type::Error
                            && self.python
                        {
                            self.diags.push(Diagnostic::warning(
                                codes::MIXED_SPREAD,
                                a.value.span,
                                format!(
                                    "`{}` is a {} and `{}` a {}: their difference subtracts quantities of different kinds and units",
                                    first.value.text(),
                                    ty.scalar(),
                                    a.value.text(),
                                    a.value.ty.scalar()
                                ),
                            ));
                        } else if a.value.ty != ty && a.value.ty != Type::Error && ty != Type::Error
                        {
                            self.error(
                                codes::BAD_SPREAD,
                                a.value.span,
                                format!(
                                    "`spread` needs measurements of one type: `{}` is a {}, `{}` a {}",
                                    first.value.text(),
                                    ty.scalar(),
                                    a.value.text(),
                                    a.value.ty.scalar()
                                ),
                            );
                        }
                    }
                }
            }
            "lookup" => {
                let keys: Vec<(&str, Span)> = call
                    .arg("values")
                    .map(|a| match &a.value.kind {
                        hir::ValueKind::Map(entries) => {
                            entries.iter().map(|(k, v)| (k.as_str(), v.span)).collect()
                        }
                        _ => Vec::new(),
                    })
                    .unwrap_or_default();
                let at = call.arg("values").map_or(name_span, |a| a.value.span);
                let Some(&(first, _)) = keys.first() else {
                    if call
                        .arg("values")
                        .is_some_and(|a| a.value.ty != Type::Error)
                    {
                        self.error(
                            codes::LOOKUP_KEYS,
                            at,
                            "the table of `lookup` is empty: it needs at least one key",
                        );
                    }
                    return;
                };
                // A key that is no sequence is reported where the table is read.
                if keys
                    .iter()
                    .any(|(k, _)| k.is_empty() || !k.bytes().all(|b| b"ACGT".contains(&b)))
                {
                    return;
                }
                if let Some((other, _)) = keys.iter().find(|(k, _)| k.len() != first.len()) {
                    self.error(
                        codes::LOOKUP_KEYS,
                        at,
                        format!(
                            "the keys of `lookup` have one length, the length of the looked-up \
                             sequence: `{first}` has {} nt, `{other}` {}",
                            first.len(),
                            other.len()
                        ),
                    );
                    return;
                }
                if let Some((s, len)) = s.and_then(|s| Some((s, s.len?))) {
                    let n = first.len() as u64;
                    if len.min != n || len.max != n {
                        let has = if len.min == len.max {
                            format!("{} nt", len.min)
                        } else {
                            format!("{} .. {} nt", len.min, len.max)
                        };
                        self.error(
                            codes::LOOKUP_KEYS,
                            s.span,
                            format!(
                                "`lookup` compares the whole sequence with the keys: `{}` has \
                                 {has}, the keys {n} nt; take the bases with a slice, e.g. \
                                 `{}[1 .. {n}]`",
                                s.text(),
                                s.text()
                            ),
                        );
                    }
                }
            }
            "start" | "end" => {
                if let Some(s) = s {
                    if !matches!(
                        s.kind,
                        hir::ExprKind::Site | hir::ExprKind::SitePart(..) | hir::ExprKind::Error
                    ) {
                        self.error(
                            codes::POSITION_OF,
                            s.span,
                            format!(
                                "`{}` gives a position on the target: its argument must be `site` or a site part",
                                call.name
                            ),
                        );
                    }
                }
            }
            "junction_distance" | "junction_overhang" | "nearest_junction" => {
                self.junction_rules(call, name_span)
            }
            _ => {}
        }
    }

    /// Check 53: a junction measurement (`upl.md` 9.2) takes `site` or a site part, and every
    /// target is tiled over one spliced transcript.
    fn junction_rules(&mut self, call: &hir::Call, name_span: Span) {
        let name = call.name;
        if let Some(s) = call.arg("s").and_then(|a| a.value.expr()) {
            if !matches!(
                s.kind,
                hir::ExprKind::Site | hir::ExprKind::SitePart(..) | hir::ExprKind::Error
            ) {
                self.error(
                    codes::JUNCTION_OF,
                    s.span,
                    format!(
                        "`{name}` compares a position on the target with its exon-exon \
                         junctions: its argument must be `site` or a site part"
                    ),
                );
            }
        }
        let source = self.site.as_ref().map(|s| (s.source, s.call.span));
        if let Some((source, span)) = source.filter(|(s, _)| !matches!(*s, "mrna" | "cds")) {
            let why = match source {
                "utr" => "`utr` tiles each UTR line on its own and never joins exons",
                "genome" => "a region of the genome has no exons",
                _ => "a literal sequence has no exons",
            };
            self.error(
                codes::JUNCTION_NO_EXONS,
                name_span,
                format!(
                    "`{name}` needs the exon structure of a transcript, and the site uses \
                     `{source}`: {why}; use `mrna` or `cds` with `gene` or `transcript` targets"
                ),
            );
            self.label(span, "the source");
            return;
        }
        let flat: Vec<(Span, String)> = self
            .targets
            .iter()
            .filter(|t| matches!(t.kind, hir::TargetKind::Sequence | hir::TargetKind::Region))
            .map(|t| (t.span, format!("a `{}` target", t.kind.as_str())))
            .collect();
        if let Some((_, what)) = flat.first() {
            self.error(
                codes::JUNCTION_NO_EXONS,
                name_span,
                format!(
                    "`{name}` needs the exon structure of a transcript, and the protocol has \
                     {what}, which has no exons: a measurement is taken for every target, so \
                     design such targets in a protocol of their own"
                ),
            );
            for (span, what) in flat {
                self.label(span, format!("{what}: no exon-exon junctions"));
            }
            return;
        }
        // `transcripts: all` (the default) tiles a gene over the merged exon model: no window
        // crosses a junction and no position belongs to one transcript.
        let all = self.site.as_ref().and_then(|s| {
            let source = s.call.arg("source").and_then(|a| a.value.call())?;
            let arg = source.arg("transcripts")?;
            (arg.value.word() == Some("all")).then_some({
                if arg.defaulted {
                    (source.span, "the default `transcripts: all`")
                } else {
                    (arg.value.span, "`transcripts: all`")
                }
            })
        });
        let genes: Vec<(Span, String)> = self
            .targets
            .iter()
            .filter(|t| t.kind == hir::TargetKind::Gene)
            .map(|t| (t.span, t.name.clone()))
            .collect();
        if let (Some((span, what)), Some((first, gene))) = (all, genes.first()) {
            self.error(
                codes::JUNCTION_MERGED_MODEL,
                name_span,
                format!(
                    "`{name}` needs one transcript per target, and {what} tiles the gene \
                     target `{gene}` over the merged exons of all its transcripts (no window \
                     crosses a junction there): choose one transcript per gene \
                     (`transcripts: mane`, `canonical` or a list of ids) or name it as a \
                     `transcript` target"
                ),
            );
            self.label(span, "every transcript of each gene target");
            self.label(*first, "a gene target");
            return;
        }
        // `absent_from`: the transcripts are named as subjects are (section 9.1).
        let Some(arg) = call.arg("absent_from") else {
            return;
        };
        let others: Vec<&hir::Call> = match &arg.value.kind {
            hir::ValueKind::List(items) => items.iter().filter_map(hir::Value::call).collect(),
            _ => arg.value.call().into_iter().collect(),
        };
        if others.is_empty() && !matches!(arg.value.kind, hir::ValueKind::List(_)) {
            return; // not a transcript constructor: already reported (`E0200`)
        }
        let mut bad_ids: Vec<(Span, String)> = Vec::new();
        for c in others.iter().filter(|c| c.name == "transcript") {
            let Some(id) = c.arg("id").and_then(|a| a.value.expr()) else {
                continue;
            };
            if let hir::ExprKind::Str(text) = &id.kind {
                if text.trim().is_empty() || text.trim().contains(char::is_whitespace) {
                    bad_ids.push((id.span, hir::quote(text)));
                }
            }
        }
        let nothing = !self.targets.is_empty()
            && (0..self.targets.len()).all(|t| {
                others
                    .iter()
                    .all(|c| self.subject_empty(c, t) == Some(true))
            });
        let span = arg.value.span;
        for (at, found) in bad_ids {
            self.error(
                codes::SUBJECT_ID,
                at,
                format!(
                    "the id of a transcript is the `transcript_id` of the annotation, a \
                     string without white space, found {found}"
                ),
            );
        }
        if nothing {
            let why = if others.is_empty() {
                "the list is empty"
            } else {
                "no two `transcript` targets of the protocol state the same gene"
            };
            self.error(
                codes::SUBJECT_EMPTY,
                span,
                format!(
                    "`absent_from` of `{name}` names no transcript for any target of the \
                     protocol ({why}): every junction would count, as without the argument"
                ),
            );
        }
    }

    /// Check 14: entries are adjacent site parts in order, each part at most once, two or more.
    fn binding_entries(&mut self, value: &hir::Value) {
        fn parts(e: &hir::Expr, out: &mut Vec<usize>) -> bool {
            match &e.kind {
                hir::ExprKind::SitePart(i, _) => {
                    out.push(*i);
                    true
                }
                hir::ExprKind::Add(a, b) => parts(a, out) && parts(b, out),
                _ => false,
            }
        }
        let entries = value.list();
        if entries.len() < 2 && matches!(value.kind, hir::ValueKind::List(_)) {
            self.error(
                codes::BAD_BINDING,
                value.span,
                "`binding` needs two or more entries",
            );
        }
        let mut seen = HashSet::new();
        for entry in entries {
            let Some(e) = entry.expr() else { continue };
            if e.ty == Type::Error {
                continue;
            }
            let mut found = Vec::new();
            if !parts(e, &mut found) {
                self.error(
                    codes::BAD_BINDING,
                    entry.span,
                    "a `binding` entry is a site part or a `+` of adjacent site parts",
                );
            } else if found.windows(2).any(|w| w[1] != w[0] + 1) {
                self.error(
                    codes::BAD_BINDING,
                    entry.span,
                    "the parts of a `binding` entry must be adjacent and in site order",
                );
            } else if found.iter().any(|p| !seen.insert(*p)) {
                self.error(
                    codes::BAD_BINDING,
                    entry.span,
                    "a site part may appear in `binding` only once",
                );
            }
        }
    }

    /// A table read whose table some target does not bind (check 15). Held until the levels
    /// of the design-level oligos are known (`design.rs`): an oligo built per row of a table
    /// reads it without a target binding it.
    pub fn table_read(&mut self, table: usize, span: Span) {
        if let (Some(oligo), true) = (self.design.current_modify, self.stack.is_empty()) {
            self.design.modify_reads.push((oligo, table, span));
        }
        if self.unbound[table].is_none() {
            return;
        }
        if self.design.flushed {
            self.report_unbound(table, span);
            return;
        }
        let modified = self.design.current_modify.map(DeclRef::Sequence);
        let owner = match (self.stack.last(), self.design.current_require, modified) {
            (Some(decl), _, _) => crate::design::Owner::Decl(*decl),
            (None, Some(r), _) => crate::design::Owner::Require(r),
            (None, None, Some(oligo)) => crate::design::Owner::Decl(oligo),
            _ => crate::design::Owner::Other,
        };
        self.design.pending.push((table, span, owner));
    }

    pub(crate) fn report_unbound(&mut self, table: usize, span: Span) {
        if let Some(target) = self.unbound[table] {
            if self.reported_unbound.insert(table) {
                let name = self.tables[table].name.clone();
                let t = &self.targets[target];
                let (t_span, t_name) = (t.span, t.name.clone());
                self.error(
                    codes::TABLE_NOT_BOUND,
                    span,
                    format!(
                        "table `{name}` is read here, but target `{t_name}` binds no row of it"
                    ),
                );
                self.label(t_span, format!("add `with {name} ROW` to this target"));
            }
        }
    }

    // -----------------------------------------------------------------------------------------
    // Declaration passes

    fn register(&mut self, name: &'a ast::Ident, decl: DeclRef) {
        if name.name == "index" {
            self.error(
                codes::RESERVED_NAME,
                name.span,
                "`index` is predefined (the number of the unit within its target) and cannot be declared",
            );
        } else if let Some(first) = self
            .names
            .get(name.name.as_str())
            .map(|(_, span)| *span)
            .or_else(|| self.template_spans.get(name.name.as_str()).copied())
        {
            self.error(
                codes::DUPLICATE_NAME,
                name.span,
                format!("`{}` is declared twice", name.name),
            );
            self.label(first, "first declared here");
        } else {
            self.names.insert(&name.name, (decl, name.span));
        }
    }

    fn targets(&mut self, targets: &'a ast::Targets) {
        let mut seen: HashMap<&str, Span> = HashMap::new();
        // Transcript ids already targeted, as written.
        let mut ids: Vec<(&str, Span)> = Vec::new();
        for t in &targets.targets {
            let mut transcript = None;
            let (kind, name, span, sequence) = match &t.kind {
                ast::TargetKind::Transcript { name, id, gene } => {
                    let text = id.value.as_str();
                    if text.is_empty() || text.chars().any(char::is_whitespace) {
                        self.error(
                            codes::BAD_TRANSCRIPT_ID,
                            id.span,
                            format!(
                                "`{text}` is not a transcript id; write the `transcript_id` of \
                                 the annotation (\"ENST00000356142\", version optional)"
                            ),
                        );
                    } else if let Some((first, at)) = ids
                        .iter()
                        .copied()
                        .find(|(other, _)| same_transcript(other, text))
                    {
                        self.error(
                            codes::DUPLICATE_TRANSCRIPT,
                            id.span,
                            format!(
                                "transcript `{text}` is already a target (`{first}`); one \
                                 target per transcript"
                            ),
                        );
                        self.label(at, "first targeted here");
                    } else {
                        ids.push((text, id.span));
                    }
                    transcript = Some((id.value.clone(), gene.text().to_string()));
                    (hir::TargetKind::Transcript, name.text(), name.span(), None)
                }
                ast::TargetKind::Gene(n) => (hir::TargetKind::Gene, n.text(), n.span(), None),
                ast::TargetKind::Region(s) => {
                    self.region(s);
                    (hir::TargetKind::Region, s.value.as_str(), s.span, None)
                }
                ast::TargetKind::Sequence { name, value } => {
                    self.seq_literal(&value.value, value.span);
                    if value.value.is_empty() {
                        self.error(
                            codes::SEQUENCE_ALPHABET,
                            value.span,
                            "a target sequence cannot be empty",
                        );
                    }
                    (
                        hir::TargetKind::Sequence,
                        name.text(),
                        name.span(),
                        Some(value.value.clone()),
                    )
                }
            };
            if let Some(first) = seen.get(name).copied() {
                self.error(
                    codes::DUPLICATE_TARGET,
                    span,
                    format!("target `{name}` is listed twice"),
                );
                self.label(first, "first listed here");
            } else {
                seen.insert(name, span);
            }
            let mut bindings = Vec::new();
            let mut bound: HashMap<usize, Span> = HashMap::new();
            for b in &t.bindings {
                let ti = match self.names.get(b.table.name.as_str()) {
                    Some((DeclRef::Table(ti), _)) => *ti,
                    Some((decl, span)) => {
                        let (what, span) = (self.describe(*decl), *span);
                        self.error(
                            codes::WRONG_NAME_KIND,
                            b.table.span,
                            format!("`{}` is {what}, not a table", b.table.name),
                        );
                        self.label(span, "declared here");
                        continue;
                    }
                    None => {
                        let names = self.decl_names(|d| matches!(d, DeclRef::Table(_)));
                        self.unknown(
                            codes::UNKNOWN_TABLE,
                            b.table.span,
                            "table",
                            &b.table.name,
                            &names,
                            false,
                        );
                        continue;
                    }
                };
                if let Some(first) = bound.get(&ti).copied() {
                    self.error(
                        codes::DUPLICATE_BINDING,
                        b.span,
                        format!(
                            "target `{name}` already binds a row of `{}`; one row per table",
                            b.table.name
                        ),
                    );
                    self.label(first, "first binding");
                    continue;
                }
                bound.insert(ti, b.span);
                let row = b.row.text();
                match self.tables[ti].rows.iter().position(|r| r.name == row) {
                    Some(ri) => bindings.push((ti, ri)),
                    None => {
                        let rows: Vec<String> = self.tables[ti]
                            .rows
                            .iter()
                            .map(|r| r.name.clone())
                            .collect();
                        let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
                        let what = format!("row of table `{}`", b.table.name);
                        let quoted = matches!(b.row, ast::Name::Str(_));
                        self.unknown(codes::UNKNOWN_ROW, b.row.span(), &what, row, &rows, quoted);
                        let span = self.tables[ti].span;
                        self.label(span, "the table is declared here");
                    }
                }
            }
            for (ti, slot) in self.unbound.iter_mut().enumerate() {
                if slot.is_none() && !bound.contains_key(&ti) {
                    *slot = Some(self.targets.len());
                }
            }
            self.targets.push(hir::Target {
                span: t.span,
                kind,
                name: name.to_string(),
                sequence,
                transcript,
                bindings,
                from: froms(&t.from),
            });
        }
    }

    /// `transcripts:` selects among the transcripts of `gene` targets: a choice (`mane`,
    /// `canonical`, a list) written in a protocol without one would select nothing (`E0537`).
    fn transcripts_without_gene(&mut self, source: &hir::Call) {
        // The default written out (`transcripts: all`, as `explain` prints it) chooses nothing.
        let Some(arg) = source
            .arg("transcripts")
            .filter(|a| !a.defaulted && a.value.word() != Some("all"))
        else {
            return;
        };
        if self.targets.iter().any(|t| t.kind == hir::TargetKind::Gene) {
            return;
        }
        let Some(first) = self
            .targets
            .iter()
            .find(|t| t.kind == hir::TargetKind::Transcript)
            .map(|t| (t.span, t.name.clone()))
        else {
            return;
        };
        self.error(
            codes::TRANSCRIPTS_NO_GENE,
            arg.value.span,
            "`transcripts:` chooses the transcripts of `gene` targets, and the protocol has \
             none: a `transcript` target is tiled over its own transcript; remove the argument",
        );
        self.label(first.0, format!("`{}` names its transcript", first.1));
    }

    /// `"chrom:start-end"`, 1-based, start <= end.
    fn region(&mut self, s: &ast::StrLit) {
        let parsed = s.value.rsplit_once(':').and_then(|(chrom, range)| {
            let (a, b) = range.split_once('-')?;
            let digits = |t: &str| !t.is_empty() && t.bytes().all(|c| c.is_ascii_digit());
            if chrom.is_empty() || !digits(a) || !digits(b) {
                return None;
            }
            Some((a.parse::<u64>().ok()?, b.parse::<u64>().ok()?))
        });
        match parsed {
            Some((a, b)) if a >= 1 && a <= b => {}
            Some((a, b)) => self.error(
                codes::BAD_REGION,
                s.span,
                format!(
                    "region `{}`: start {a} and end {b} must satisfy 1 <= start <= end",
                    s.value
                ),
            ),
            None => self.error(
                codes::BAD_REGION,
                s.span,
                format!(
                    "`{}` is not a region; write \"chrom:start-end\" (1-based, both ends included)",
                    s.value
                ),
            ),
        }
    }

    fn table(&mut self, decl: &'a ast::Decl, t: &'a ast::Table) {
        let mut columns: Vec<hir::Column> = Vec::new();
        let mut seen: HashMap<&str, Span> = HashMap::new();
        for c in &t.columns {
            if let Some(first) = seen.insert(&c.name.name, c.name.span) {
                self.error(
                    codes::DUPLICATE_COLUMN,
                    c.name.span,
                    format!("column `{}` is declared twice", c.name.name),
                );
                self.label(first, "first declared here");
            }
            let count = c.ty.count.as_ref().and_then(|n| {
                let v = self.int(n)?;
                if v < 1 {
                    self.error(
                        codes::BAD_NUMBER,
                        n.span,
                        "a list column holds at least one element",
                    );
                }
                usize::try_from(v).ok().filter(|v| *v >= 1)
            });
            // `T[]`: a list of any length, none included; recorded as the count 0, which
            // no written count can be. Its elements are read by a reduction of a measure
            // expression and nowhere else (`upl.md` 22.6), so they are numbers.
            let count = if c.ty.open {
                if !matches!(
                    c.ty.base,
                    BaseType::Int | BaseType::Float | BaseType::Quantity(_)
                ) {
                    self.error(
                        codes::OPEN_LIST,
                        c.ty.span,
                        format!(
                            "`{}: {}[]` is a list of any length, which is read only by \
                             `min(...)` and `max(...)` of a `measure` expression: it holds \
                             numbers (`int[]`, `float[]`, a unit such as `nt[]`). A list of \
                             sequences states its length, `seq[4]`",
                            c.name.name,
                            c.ty.base.as_str()
                        ),
                    );
                }
                Some(hir::ANY_LENGTH)
            } else {
                count
            };
            if c.ty.base == BaseType::Text && c.ty.count.is_some() {
                self.error(
                    codes::TEXT_COLUMN,
                    c.ty.span,
                    format!(
                        "a `text` column holds one string per row; `{}` cannot be a list",
                        c.name.name
                    ),
                );
            }
            columns.push(hir::Column {
                name: c.name.name.clone(),
                // A component column is a `seq` column for everything after the encoding
                // checks (`spec/encoding.md` 2).
                base: match c.ty.base {
                    BaseType::Component(_) => BaseType::Seq,
                    other => other,
                },
                count,
                len: None,
            });
        }
        let mut rows: Vec<hir::Row> = Vec::new();
        let mut seen: HashMap<&str, Span> = HashMap::new();
        for r in &t.rows {
            let name = r.name.text();
            if let Some(first) = seen.insert(name, r.name.span()) {
                self.error(
                    codes::DUPLICATE_ROW,
                    r.name.span(),
                    format!("row `{name}` of table `{}` is declared twice", t.name.name),
                );
                self.label(first, "first declared here");
            }
            if r.cells.len() != columns.len() {
                self.error(
                    codes::ROW_CELL_COUNT,
                    r.span,
                    format!(
                        "row `{name}` has {} cells, but table `{}` has {} columns",
                        r.cells.len(),
                        t.name.name,
                        columns.len()
                    ),
                );
                self.label(decl.span, "the columns are declared here");
                continue;
            }
            let mut cells = Vec::new();
            for (cell, (column, a_column)) in r.cells.iter().zip(columns.iter_mut().zip(&t.columns))
            {
                let listed = a_column.ty.count.is_some() || a_column.ty.open;
                let value = match (&cell.kind, column.count, listed) {
                    (CellKind::List(items), Some(n), _) => {
                        if items.len() != n && n != hir::ANY_LENGTH {
                            self.error(
                                codes::CELL_LIST_LENGTH,
                                cell.span,
                                format!(
                                    "column `{}` holds lists of {n} elements, this list has {}",
                                    column.name,
                                    items.len()
                                ),
                            );
                            self.label(a_column.span, "declared here");
                        }
                        let items: Vec<hir::Cell> = items
                            .iter()
                            .filter_map(|c| self.cell(c, column, a_column))
                            .collect();
                        Some(hir::Cell::List(items))
                    }
                    (CellKind::List(_), None, true) => None,
                    (_, _, true) | (CellKind::List(_), None, false) => {
                        let expected = if listed {
                            format!("a list `[...]` of {}", column.base.as_str())
                        } else {
                            format!("one {}", column.base.as_str())
                        };
                        self.error(
                            codes::CELL_TYPE,
                            cell.span,
                            format!("column `{}` holds {expected}", column.name),
                        );
                        self.label(a_column.span, "declared here");
                        None
                    }
                    _ => self.cell(cell, column, a_column),
                };
                cells.extend(value);
            }
            rows.push(hir::Row {
                name: name.to_string(),
                cells,
                from: froms(&r.from),
            });
        }
        self.tables.push(hir::Table {
            span: decl.span,
            name: t.name.name.clone(),
            columns,
            rows,
            from: froms(&t.from),
        });
        self.unbound.push(None);
    }

    fn cell(
        &mut self,
        cell: &ast::Cell,
        column: &mut hir::Column,
        a_column: &ast::Column,
    ) -> Option<hir::Cell> {
        let value = match (&cell.kind, column.base) {
            (CellKind::Str(s), BaseType::Seq) => {
                let len = self.seq_literal(s, cell.span)?;
                column.len = Some(column.len.map_or(len, |l| l.union(len)));
                Some(hir::Cell::Seq(s.clone()))
            }
            (CellKind::Str(s), BaseType::Text) => Some(hir::Cell::Text(s.clone())),
            (CellKind::Number { negative, number }, BaseType::Int) if !number.float => {
                let v = self.int(number)?;
                Some(hir::Cell::Int(if *negative { -v } else { v }))
            }
            (CellKind::Number { negative, number }, BaseType::Float | BaseType::Quantity(_)) => {
                let v: f64 = number.text.replace('_', "").parse().ok()?;
                let sign = if *negative { "-" } else { "" };
                Some(hir::Cell::Float(
                    if *negative { -v } else { v },
                    format!("{sign}{}", number.text.replace('_', "")),
                ))
            }
            _ => None,
        };
        if value.is_none()
            && !matches!((&cell.kind, column.base), (CellKind::Str(_), BaseType::Seq))
        {
            let found = match &cell.kind {
                CellKind::Str(_) => "a string",
                CellKind::Number { number, .. } if number.float => "a float",
                CellKind::Number { .. } => "an int",
                CellKind::List(_) => "a list",
            };
            if !matches!(&cell.kind, CellKind::Number { number, .. } if !number.float && column.base == BaseType::Int)
            {
                self.error(
                    codes::CELL_TYPE,
                    cell.span,
                    format!(
                        "column `{}` holds {} values, found {found}",
                        column.name,
                        column.base.as_str()
                    ),
                );
                self.label(a_column.span, "declared here");
            }
        }
        value
    }

    fn record(
        &mut self,
        decl: &'a ast::Decl,
        r: &'a ast::Record,
        sig: &'static Sig,
    ) -> hir::Record {
        self.ctx = Ctx::default();
        let call = self.call(
            r.name.span,
            &r.args,
            Span::new(r.name.span.start, r.args.span.end),
            sig,
        );
        hir::Record {
            span: decl.span,
            name: r.name.name.clone(),
            call,
            from: froms(&r.from),
        }
    }

    fn conditions_rules(&mut self, call: &hir::Call) {
        for (field, lo, hi) in builtins::PLAUSIBLE {
            let Some(e) = call.arg(field).and_then(|a| a.value.expr()) else {
                continue;
            };
            let hir::ExprKind::Quantity {
                value,
                number,
                unit,
            } = &e.kind
            else {
                continue;
            };
            if *value <= 0.0 || (*value >= *lo && *value <= *hi) {
                continue;
            }
            let written = value / builtins::unit_scale(*unit);
            let fits: Vec<Unit> = Dim::Concentration
                .units()
                .iter()
                .copied()
                .filter(|u| {
                    let v = written * builtins::unit_scale(*u);
                    v >= *lo && v <= *hi
                })
                .collect();
            let mut d = Diagnostic::warning(
                codes::IMPLAUSIBLE_UNIT,
                e.span,
                format!(
                    "`{field}: {number} {}` is outside the plausible range ({} to {})",
                    unit.as_str(),
                    molar(*lo),
                    molar(*hi)
                ),
            );
            if let [unit] = fits[..] {
                let fixed = format!("{number} {}", unit.as_str());
                d.message.push_str(&format!("; did you mean `{fixed}`?"));
                d = d.with_fix(e.span, fixed);
            }
            self.diags.push(d);
        }
    }

    fn sample_rules(&mut self, call: &hir::Call) {
        let Some(ids) = call.arg("ids") else { return };
        let n = ids.value.list().len();
        if !matches!(ids.value.kind, hir::ValueKind::List(_)) {
            return;
        }
        if n == 0 {
            self.error(
                codes::SAMPLE_IDS,
                ids.value.span,
                "`ids` needs at least one id column",
            );
        } else if n != 1 && call.word("level") == Some("transcripts") {
            self.error(
                codes::SAMPLE_IDS,
                ids.value.span,
                format!("`level: transcripts` needs exactly one id column, found {n}"),
            );
        }
    }

    fn site(&mut self, decl: &'a ast::Decl, site: &'a ast::Site) {
        let c = &site.call;
        if c.plugin.is_some() {
            self.extern_misplaced(c);
            return;
        }
        let sig = match builtins::lookup(&c.name.name) {
            Some(sig) if sig.kind == Kind::Windows => sig,
            Some(sig) => {
                self.error(
                    codes::WRONG_CALL_KIND,
                    c.name.span,
                    format!(
                        "`{}` is {}; write `site = windows(...)`",
                        sig.name,
                        sig.kind.describe()
                    ),
                );
                return;
            }
            None => {
                self.unknown(
                    codes::UNKNOWN_FUNCTION,
                    c.name.span,
                    "function",
                    &c.name.name,
                    &["windows"],
                    false,
                );
                return;
            }
        };
        self.ctx = Ctx::default();
        let call = self.call(c.name.span, &c.args, c.span, sig);
        let Some(source) = call.arg("source").and_then(|a| a.value.call()) else {
            return;
        };
        if let Some(mask) = source.arg("mask") {
            if source.word("masked") != Some("drop") {
                self.error(
                    codes::MASK_NEEDS_DROP,
                    mask.value.span,
                    "`mask` names bases to skip and needs `masked: drop`",
                );
            }
        }
        let whole = |e: &hir::Expr| {
            e.constant()
                .filter(|v| *v >= 0.0 && v.fract() == 0.0)
                .map(|v| v as u64)
        };
        let mut ok = true;
        let length = call.arg("length").and_then(|a| {
            let len = match &a.value.kind {
                hir::ValueKind::Expr(e) => whole(e).map(Len::exact),
                hir::ValueKind::Range(lo, hi) => Some(Len {
                    min: whole(lo)?,
                    max: whole(hi)?,
                }),
                _ => None,
            };
            ok &= len.is_some();
            Some((len?, a.value.span))
        });
        let mut parts: Vec<hir::SitePart> = Vec::new();
        let parts_arg = call.arg("parts");
        if let Some(a) = parts_arg {
            let mut seen: HashMap<&str, Span> = HashMap::new();
            for v in a.value.list() {
                let hir::ValueKind::PartSpec { name, len } = &v.kind else {
                    ok = false;
                    continue;
                };
                if let Some(first) = seen.insert(name, v.span) {
                    self.error(
                        codes::DUPLICATE_SITE_PART,
                        v.span,
                        format!("site part `{name}` is declared twice"),
                    );
                    self.label(first, "first declared here");
                    ok = false;
                }
                parts.push(hir::SitePart {
                    name: name.clone(),
                    declared: *len,
                    len: *len,
                });
            }
            ok &= matches!(a.value.kind, hir::ValueKind::List(_));
        }
        if !ok {
            return;
        }
        let sum = parts.iter().fold(Len::exact(0), |s, p| s.plus(p.declared));
        let show = |l: Len| {
            if l.min == l.max {
                format!("{} nt", l.min)
            } else {
                format!("{} nt .. {} nt", l.min, l.max)
            }
        };
        let len = match (length, parts_arg) {
            (Some((len, _)), None) => len,
            (None, Some(a)) => {
                if let Some(p) = parts.iter().find(|p| p.declared.min != p.declared.max) {
                    let message = format!(
                        "`windows` needs `length`: part `{}` has a variable length",
                        p.name
                    );
                    self.error(codes::MISSING_LENGTH, c.name.span, message);
                    self.label(a.value.span, "the parts do not fix the window length");
                    return;
                }
                sum
            }
            (None, None) => {
                self.error(
                    codes::MISSING_LENGTH,
                    c.name.span,
                    "`windows` needs `length` (or `parts` of fixed lengths)",
                );
                return;
            }
            (Some((len, span)), Some(a)) => {
                if sum.max < len.min || sum.min > len.max {
                    self.error(
                        codes::PART_LENGTHS,
                        span,
                        format!(
                            "the parts sum to {}, which cannot equal the window length {}",
                            show(sum),
                            show(len)
                        ),
                    );
                    self.label(a.value.span, format!("these parts sum to {}", show(sum)));
                    return;
                }
                for part in &mut parts {
                    let d = part.declared;
                    let (others_min, others_max) = (sum.min - d.min, sum.max - d.max);
                    part.len = Len {
                        min: d.min.max(len.min.saturating_sub(others_max)),
                        max: d.max.min(len.max.saturating_sub(others_min)),
                    };
                }
                Len {
                    min: len.min.max(sum.min),
                    max: len.max.min(sum.max),
                }
            }
        };
        self.transcripts_without_gene(source);
        let source_name = source.name;
        let source_span = source.span;
        self.site = Some(hir::Site {
            span: decl.span,
            call,
            source: source_name,
            len,
            parts,
            from: froms(&site.from),
        });
        // Check 18: the target kind fits the source.
        for i in 0..self.targets.len() {
            let t = &self.targets[i];
            let gene_source = matches!(source_name, "mrna" | "cds" | "utr");
            let needs = match t.kind {
                hir::TargetKind::Gene | hir::TargetKind::Transcript if !gene_source => {
                    "`mrna`, `cds` or `utr`"
                }
                hir::TargetKind::Region if source_name != "genome" => "`genome`",
                _ => continue,
            };
            let (span, message) = (
                t.span,
                format!(
                    "a `{}` target needs the source {needs}, but the site uses `{source_name}`",
                    t.kind.as_str()
                ),
            );
            self.error(codes::TARGET_SOURCE, span, message);
            self.label(source_span, "the source");
        }
    }

    fn modify(
        &mut self,
        decl: &'a ast::Decl,
        r: &'a ast::Record,
        seen: &mut HashMap<usize, Span>,
    ) -> Option<hir::Record> {
        // A name from a `text` column is read at the level of the oligo (`design.rs`).
        self.design.current_modify = match self.names.get(r.name.name.as_str()) {
            Some((DeclRef::Sequence(i), _)) => Some(*i),
            _ => None,
        };
        let record = self.record(decl, r, builtins::lookup("modify")?);
        self.design.current_modify = None;
        let oligo = match self.names.get(r.name.name.as_str()).copied() {
            Some((DeclRef::Sequence(i), _)) if self.is_oligo(i) => i,
            Some((d, span)) => {
                let what = self.describe(d);
                self.error(
                    codes::MODIFY_NOT_OLIGO,
                    r.name.span,
                    format!("`modify` needs an oligo, but `{}` is {what}", r.name.name),
                );
                self.label(span, "declared here");
                return None;
            }
            None => {
                let names = self.decl_names(|d| matches!(d, DeclRef::Sequence(_)));
                self.unknown(
                    codes::UNKNOWN_NAME,
                    r.name.span,
                    "oligo",
                    &r.name.name,
                    &names,
                    false,
                );
                return None;
            }
        };
        if let Some(first) = seen.insert(oligo, r.name.span) {
            self.error(
                codes::DUPLICATE_MODIFY,
                r.name.span,
                format!(
                    "`{}` already has a `modify`; write one per oligo",
                    r.name.name
                ),
            );
            self.label(first, "first `modify`");
        }
        // The sites (check 16) need the whole protocol: `crate::modify`.
        let _ = self.ensure_seq(oligo, r.name.span);
        Some(record)
    }

    /// Measurements that a top-level `require` holds at 1 or below (for the `pool_limit` warning).
    fn at_most_one(cond: &hir::Cond, out: &mut HashSet<usize>) {
        match cond {
            hir::Cond::And(a, b) => {
                Self::at_most_one(a, out);
                Self::at_most_one(b, out);
            }
            hir::Cond::Compare(l, op, r) => {
                if let (
                    hir::ExprKind::Ref {
                        decl: DeclRef::Measure(m),
                        ..
                    },
                    Some(v),
                ) = (&l.kind, r.constant())
                {
                    let limit = match op {
                        ast::CmpOp::Le | ast::CmpOp::Eq => v <= 1.0,
                        ast::CmpOp::Lt => v <= 2.0,
                        _ => false,
                    };
                    if limit {
                        out.insert(*m);
                    }
                }
            }
            _ => {}
        }
    }

    fn step(
        &mut self,
        s: &'a ast::Step,
        last: bool,
        at_most_one: &HashSet<usize>,
    ) -> Option<hir::Step> {
        let c = &s.call;
        let (sig, info) = if c.plugin.is_some() {
            let (sig, info) = self.extern_call(c, ast::SigKind::Step)?;
            (sig, Some(info))
        } else {
            (self.step_sig(c)?, None)
        };
        self.ctx = Ctx {
            pre_selection: true,
            ..Ctx::default()
        };
        let mut call = self.call(c.name.span, &c.args, c.span, sig);
        if let Some(info) = info {
            self.extern_rules(&mut call, info, c.name.span);
            return Some(hir::Step {
                call,
                from: froms(&s.from),
            });
        }
        let source = self.site.as_ref().map(|s| s.source);
        let gene_source = source.is_none_or(|s| matches!(s, "mrna" | "cds" | "utr"));
        match call.name {
            "avoid_clusters" => {
                if source.is_some_and(|s| s != "genome") {
                    self.error(
                        codes::STEP_SOURCE,
                        c.name.span,
                        format!(
                            "`avoid_clusters` works on genome positions and needs the `genome` source; the site uses `{}`",
                            source.unwrap_or("")
                        ),
                    );
                }
                if let Some(m) = call.arg("m") {
                    if matches!(&m.value.kind, hir::ValueKind::List(items) if items.is_empty()) {
                        self.error(
                            codes::STEP_ARGUMENTS,
                            m.value.span,
                            "`avoid_clusters` needs at least one `mapped_sites` measurement",
                        );
                    }
                }
            }
            "spacing" => match (call.arg("gap"), call.arg("overlap")) {
                (None, None) => self.error(
                    codes::STEP_ARGUMENTS,
                    c.name.span,
                    "`spacing` needs a gap (`spacing(3 nt)`) or the overlap it allows \
                     (`spacing(overlap: 5 nt)`)",
                ),
                (Some(_), Some(o)) => self.error(
                    codes::STEP_ARGUMENTS,
                    o.value.span,
                    "`spacing` takes a gap or an overlap, not both: a gap of `g` nt keeps \
                     windows `g` nt apart, an overlap of `o` nt lets them share up to `o` nt",
                ),
                _ => {}
            },
            "isoform_coverage" => {
                if !last {
                    self.error(
                        codes::ISOFORM_NOT_LAST,
                        c.name.span,
                        "`isoform_coverage` evaluates the final selection and must be the last step",
                    );
                }
                if !gene_source {
                    self.error(
                        codes::STEP_SOURCE,
                        c.name.span,
                        format!(
                            "`isoform_coverage` needs a gene source (`mrna`, `cds` or `utr`); the site uses `{}`",
                            source.unwrap_or("")
                        ),
                    );
                }
            }
            "take_evenly" | "take_uniform" | "take_best" => {
                if call.arg("count").is_none() && call.arg("per_target").is_none() {
                    self.error(
                        codes::STEP_ARGUMENTS,
                        c.name.span,
                        format!("`{}` needs a count, `per_target`, or both", call.name),
                    );
                }
                // Check 77: the key of `per:` names groups, so its values are whole.
                if let Some(per) = call.arg("per") {
                    if let Some(hir::ExprKind::Ref {
                        decl: DeclRef::Measure(i),
                        name,
                    }) = per.value.expr().map(|e| &e.kind)
                    {
                        if !self.discrete(*i, 0) {
                            let ty = match &self.measures[*i] {
                                Slot::Done(m) => article(&m.ty),
                                _ => "a measurement".into(),
                            };
                            self.error(
                                codes::STEP_MEASUREMENT,
                                per.value.span,
                                format!(
                                    "`per:` groups the units of a target by the value of a \
                                     measurement, so the value must be discrete: an `int`, a \
                                     `bool`, or a position or length in whole nt (`start`, \
                                     `end`, `length`, `nearest_junction`, ...). `{name}` is \
                                     {ty} that need not be whole; a class is written with \
                                     `count(...)` or `lookup`"
                                ),
                            );
                        }
                    }
                }
                if let Some(by) = call.arg("by") {
                    if matches!(&by.value.kind, hir::ValueKind::List(keys) if keys.is_empty()) {
                        self.error(
                            codes::STEP_ARGUMENTS,
                            by.value.span,
                            "`by` of `take_best` needs at least one sort key",
                        );
                    }
                    if let hir::ValueKind::Map(entries) = &by.value.kind {
                        let positive = entries.iter().any(|(_, v)| {
                            v.expr()
                                .and_then(hir::Expr::constant)
                                .is_none_or(|w| w > 0.0)
                        });
                        if !positive {
                            self.error(
                                codes::STEP_ARGUMENTS,
                                by.value.span,
                                "`by` needs at least one measurement with a weight above 0",
                            );
                        }
                    }
                }
            }
            "pool_limit" => {
                for m in call.args_named("m") {
                    if let Some(hir::ExprKind::Ref {
                        decl: DeclRef::Measure(i),
                        name,
                    }) = m.value.expr().map(|e| &e.kind)
                    {
                        if at_most_one.contains(i) {
                            self.diags.push(Diagnostic::warning(
                                codes::POOL_LIMIT_NO_EFFECT,
                                m.value.span,
                                format!(
                                    "a `require` already keeps `{name}` at 1 or below, so no unit has an off-target gene and `pool_limit` has no effect"
                                ),
                            ));
                        }
                    }
                }
            }
            "offtarget_pool" => {
                // `min_value:` weighs transcripts by the sample of the measurement.
                let measured = call
                    .arg("m")
                    .and_then(|m| match m.value.expr().map(|e| &e.kind) {
                        Some(hir::ExprKind::Ref {
                            decl: DeclRef::Measure(i),
                            name,
                        }) => Some((*i, name.clone())),
                        _ => None,
                    });
                if let (Some(min), Some((i, name))) = (call.arg("min_value"), measured) {
                    let sampled = self
                        .ensure_measure(i, min.value.span)
                        .map(|m| m.call.arg("expression").is_some());
                    if sampled == Some(false) {
                        self.error(
                            codes::OFFTARGET_POOL_NO_SAMPLE,
                            min.value.span,
                            format!(
                                "`min_value:` compares the expression of off-target transcripts, \
                                 but `{name}` has no `expression:` sample; add one to `{name}` \
                                 or leave `min_value:` out"
                            ),
                        );
                    }
                }
            }
            "cross_hybridization" | "dimer_limit" => {
                if call.name == "dimer_limit" {
                    self.thermo_rules(&call, c.name.span);
                    if call.arg("oligos").is_none() {
                        self.error(
                            codes::MISSING_ARGUMENT,
                            c.name.span,
                            "`dimer_limit` needs the argument `oligos:` (a list of oligo or part \
                             names), or an `experiment { hybridize NAME at ... }` block whose \
                             names it takes",
                        );
                    }
                }
                for pair in call.arg("allow").map_or(&[][..], |a| a.value.list()) {
                    let Some(pair) = pair.call() else { continue };
                    for a in &pair.args {
                        self.allow_operand(a);
                    }
                }
            }
            _ => {}
        }
        // A sort key that puts the worst first: `order` keys and the `by` keys of `take_best`.
        let keys: Vec<&hir::Value> = match call.name {
            "order" => call.args_named("key").map(|a| &a.value).collect(),
            "take_best" => match call.arg("by").map(|a| &a.value) {
                Some(v) if matches!(v.kind, hir::ValueKind::List(_)) => v.list().iter().collect(),
                Some(v) => vec![v],
                None => Vec::new(),
            },
            _ => Vec::new(),
        };
        for key in keys {
            let hir::ValueKind::SortKey {
                measure,
                name,
                descending: true,
            } = &key.kind
            else {
                continue;
            };
            let Slot::Done(m) = &self.measures[*measure] else {
                continue;
            };
            if builtins::LOWER_IS_BETTER.contains(&m.call.name) {
                let message = format!(
                    "`{name}` is a `{}` measurement, where lower is better; `descending` puts the worst first",
                    m.call.name
                );
                self.diags.push(Diagnostic::warning(
                    codes::DESCENDING_LOWER_BETTER,
                    key.span,
                    message,
                ));
            }
        }
        Some(hir::Step {
            call,
            from: froms(&s.from),
        })
    }

    /// The built-in step that an entry of `select` calls.
    fn step_sig(&mut self, c: &ast::Call) -> Option<&'static Sig> {
        match builtins::lookup(&c.name.name) {
            Some(sig) if sig.kind == Kind::Step => Some(sig),
            Some(sig) => {
                self.error(
                    codes::WRONG_CALL_KIND,
                    c.name.span,
                    format!(
                        "`{}` is {}, not a select step",
                        sig.name,
                        sig.kind.describe()
                    ),
                );
                None
            }
            None => {
                let names = builtins::names(&[Kind::Step]);
                self.unknown(
                    codes::UNKNOWN_FUNCTION,
                    c.name.span,
                    "select step",
                    &c.name.name,
                    &names,
                    false,
                );
                None
            }
        }
    }

    /// Check 17: an `allow` operand is an oligo, or a part that is a `+` operand of an emitted oligo.
    fn allow_operand(&mut self, arg: &hir::Arg) {
        fn operands(e: &hir::Expr, out: &mut Vec<usize>) {
            match &e.kind {
                hir::ExprKind::Add(a, b) => {
                    operands(a, out);
                    operands(b, out);
                }
                hir::ExprKind::Ref {
                    decl: DeclRef::Sequence(i),
                    ..
                } => out.push(*i),
                _ => {}
            }
        }
        let Some(hir::ExprKind::Ref {
            decl: DeclRef::Sequence(i),
            name,
        }) = arg.value.expr().map(|e| &e.kind)
        else {
            return;
        };
        if self.is_oligo(*i) {
            return;
        }
        let mut found = Vec::new();
        for (j, (_, def, oligo)) in self.a_seqs.iter().enumerate() {
            if let (true, true, Slot::Done(s)) = (
                *oligo,
                self.emitted.contains(def.name.name.as_str()),
                &self.seqs[j],
            ) {
                operands(&s.expr, &mut found);
            }
        }
        if !found.contains(i) {
            self.error(
                codes::BAD_ALLOW_PAIR,
                arg.value.span,
                format!(
                    "part `{name}` is not a `+` operand of an emitted oligo, so its place in an oligo is unknown; name an oligo or such a part"
                ),
            );
        }
    }

    fn numeric_measures(&mut self) -> String {
        let mut names = Vec::new();
        for i in 0..self.measures.len() {
            let design = self.design.is_measure(i);
            if let Some(m) = self.ensure_measure(i, Span::default()) {
                if m.ty.is_numeric() && !design {
                    names.push(m.name.clone());
                }
            }
        }
        format!("[{}]", names.join(", "))
    }

    pub fn default_text(&mut self, req: builtins::Req) -> Option<String> {
        match req {
            builtins::Req::Default(text) => Some(text.to_string()),
            builtins::Req::DefaultNumericMeasures => Some(self.numeric_measures()),
            _ => None,
        }
    }
}

fn molar(v: f64) -> String {
    let (scaled, unit) = if v >= 1.0 {
        (v, "M")
    } else if v >= 1e-3 {
        (v * 1e3, "mM")
    } else if v >= 1e-6 {
        (v * 1e6, "uM")
    } else {
        (v * 1e9, "nM")
    };
    format!("{} {unit}", (scaled * 1e6).round() / 1e6)
}

pub(crate) fn article(ty: &Type) -> String {
    match ty {
        Type::Int | Type::Enum | Type::Error => format!("an {ty}"),
        Type::Conditions => "a `conditions` name".into(),
        _ => format!("a {ty}"),
    }
}

/// The result of checking one file.
pub struct Checked {
    /// Errors and warnings, in source order.
    pub diagnostics: Vec<Diagnostic>,
    /// The resolved protocol; `None` when there is an error.
    pub protocol: Option<hir::Protocol>,
    /// Defaulted arguments, for `fmt --explicit`.
    pub(crate) inserts: Vec<Insert>,
    /// The encoding declarations (`spec/encoding.md`), checked and lowered.
    pub encoding: Option<crate::encoding::Encoding>,
}

/// Checks a file that parsed without errors and passed `check_structure`.
pub fn check(file: &ast::File) -> Checked {
    check_dialect(file, false)
}

/// [`check`], or with `python` the rules of a protocol translated from U-Probe YAML for the
/// `uprobe` profile, where two things U-Probe accepts are accepted with its meaning:
/// a `positions` range from a positive to a negative position (`5..-5`: from the 5th base to
/// the 5th from the end; `E0208` otherwise) and a `spread` of measurements of different
/// types (the difference of the plain numbers, with warning `W0011`; `E0514` otherwise).
pub fn check_dialect(file: &ast::File, python: bool) -> Checked {
    // Codebooks, imaging plans and component tables are checked and lowered to tables first.
    let mut accept_diagnostics = Vec::new();
    let accepted = acceptances(file, &mut accept_diagnostics);
    let lowered = match crate::encoding::lower(file) {
        Ok(lowered) => lowered,
        Err(mut diagnostics) => {
            diagnostics.append(&mut accept_diagnostics);
            diagnostics.sort_by_key(|d| (d.span.start, d.span.end));
            return Checked {
                diagnostics,
                protocol: None,
                inserts: Vec::new(),
                encoding: None,
            };
        }
    };
    let file = lowered.file.as_ref().unwrap_or(file);
    let mut c = Checker {
        python,
        diags: Vec::new(),
        names: HashMap::new(),
        a_seqs: Vec::new(),
        a_measures: Vec::new(),
        targets: Vec::new(),
        tables: Vec::new(),
        unbound: Vec::new(),
        reported_unbound: HashSet::new(),
        reduction: None,
        conditions: Vec::new(),
        samples: Vec::new(),
        site: None,
        seqs: Vec::new(),
        measures: Vec::new(),
        order: Vec::new(),
        used: HashSet::new(),
        stack: Vec::new(),
        deps: vec![Deps::default()],
        ctx: Ctx::default(),
        in_default: 0,
        inserts: Vec::new(),
        emitted: HashSet::new(),
        emit_names: Vec::new(),
        experiment: None,
        cells: Cells::default(),
        seq_args: false,
        mod_name: false,
        loop_vars: Vec::new(),
        copies: 1,
        peak: 1,
        templates: Vec::new(),
        template_names: HashMap::new(),
        template_spans: HashMap::new(),
        frames: Vec::new(),
        defining_templates: Vec::new(),
        expansions: 0,
        plugins: Vec::new(),
        used_plugins: HashSet::new(),
        has_reference: false,
        design: crate::design::Design::default(),
        complexes: crate::complex::Complexes::default(),
    };
    let mut protocol = c.run(file);
    if let Some(p) = &mut protocol {
        p.accepted_reference_hits = accepted;
    }
    let mut diagnostics = c.diags;
    diagnostics.append(&mut accept_diagnostics);
    diagnostics.extend(lowered.diagnostics);
    for sample in &lowered.samples {
        let read = format!("sample `{sample}`");
        diagnostics.retain(|d| d.code != codes::UNUSED_SAMPLE || !d.message.contains(&read));
    }
    for table in &lowered.consumed {
        let read = format!("`{table}`");
        diagnostics.retain(|d| {
            !(d.code == codes::UNUSED_TABLE || d.code == codes::UNUSED_ROW)
                || !d.message.contains(&read)
        });
    }
    let ok = !upl_syntax::diagnostic::has_errors(&diagnostics);
    let relax = crate::relax::check(
        file,
        protocol.as_ref().filter(|_| ok),
        python,
        &mut diagnostics,
    );
    if let Some(p) = &mut protocol {
        p.relax = relax;
    }
    if let Some(table) = crate::relax::threshold_table(file) {
        let read = format!("`{table}`");
        diagnostics.retain(|d| d.code != codes::UNUSED_TABLE || !d.message.contains(&read));
    }
    if let Some(p) = protocol
        .as_ref()
        .filter(|_| !upl_syntax::diagnostic::has_errors(&diagnostics))
    {
        let mut found = crate::lints::lints(file, p, &diagnostics);
        diagnostics.append(&mut found);
        diagnostics.append(&mut crate::modify::check(p));
    }
    diagnostics.sort_by_key(|d| (d.span.start, d.span.end));
    let ok = !upl_syntax::diagnostic::has_errors(&diagnostics);
    Checked {
        diagnostics,
        protocol: protocol.filter(|_| ok),
        inserts: c.inserts,
        encoding: lowered.encoding,
    }
}

impl<'a> Checker<'a> {
    /// The arguments of `reference NAME(...)` (`upl.md` 5): the files of an inline reference
    /// (`fasta: "..."`, `gtf: "..."`, `index_dir: "..."`: named strings, `fasta` required as
    /// soon as one of them is written; warns `W0016`, a protocol that names its files does
    /// not run on another machine) and the setting `min_intron: N nt` (`upl.md` 9.2), which
    /// may stand alone on a reference of the registry.
    fn reference_args(
        &mut self,
        decl: Span,
        name: &str,
        args: &ast::Args,
    ) -> (Option<hir::ReferenceFiles>, Option<u32>) {
        const FILES: [&str; 3] = ["fasta", "gtf", "index_dir"];
        const KEYS: [&str; 4] = ["fasta", "gtf", "index_dir", "min_intron"];
        let mut files = hir::ReferenceFiles::default();
        let mut min_intron = None;
        let mut seen: Vec<&str> = Vec::new();
        let mut ok = true;
        for arg in &args.args {
            let Some(key) = &arg.name else {
                self.error(
                    codes::TOO_MANY_POSITIONAL,
                    arg.span,
                    "the arguments of a reference are named: the files of an inline reference \
                     (`fasta: \"genome.fa\"`, `gtf: \"genes.gtf\"`, `index_dir: \"DIR\"`) and \
                     `min_intron: 20 nt`",
                );
                ok = false;
                continue;
            };
            let key_name = key.name.as_str();
            if !KEYS.contains(&key_name) {
                self.unknown(
                    codes::UNKNOWN_ARGUMENT,
                    key.span,
                    "argument of a reference",
                    key_name,
                    &KEYS,
                    false,
                );
                ok = false;
                continue;
            }
            let key_name = KEYS.into_iter().find(|k| *k == key_name).unwrap_or("fasta");
            if seen.contains(&key_name) {
                self.error(
                    codes::DUPLICATE_ARGUMENT,
                    key.span,
                    format!("argument `{key_name}` given twice"),
                );
                ok = false;
                continue;
            }
            seen.push(key_name);
            if key_name == "min_intron" {
                // A whole number of nt, 1 or more: exons that abut never have a junction.
                let nt = match &arg.value.kind {
                    ast::ValueKind::Expr(ast::Expr {
                        kind:
                            ast::ExprKind::Quantity(ast::Quantity {
                                number,
                                unit: ast::Unit::Nt,
                                ..
                            }),
                        ..
                    }) if !number.float => number.text.parse::<u32>().ok().filter(|n| *n >= 1),
                    _ => None,
                };
                match nt {
                    Some(nt) => min_intron = Some(nt),
                    None => {
                        self.error(
                            codes::TYPE_MISMATCH,
                            arg.value.span,
                            "`min_intron` of a reference is a length of 1 nt or more, a whole \
                             number: `min_intron: 20 nt` (`1 nt` counts every gap between two \
                             exons as a junction)",
                        );
                        ok = false;
                    }
                }
                continue;
            }
            let text = match &arg.value.kind {
                ast::ValueKind::Expr(ast::Expr {
                    kind: ast::ExprKind::Str(s),
                    ..
                }) if !s.is_empty() => s.clone(),
                _ => {
                    self.error(
                        codes::TYPE_MISMATCH,
                        arg.value.span,
                        format!("`{key_name}` of an inline reference is a path, in quotes"),
                    );
                    ok = false;
                    continue;
                }
            };
            match key_name {
                "fasta" => files.fasta = text,
                "gtf" => files.gtf = Some(text),
                _ => files.index_dir = Some(text),
            }
        }
        let inline = seen.iter().any(|k| FILES.contains(k));
        if (inline || seen.is_empty()) && ok && !seen.contains(&"fasta") {
            self.error(
                codes::MISSING_ARGUMENT,
                args.span,
                "an inline reference needs `fasta:`, the genome FASTA (and `gtf:` for gene \
                 targets)",
            );
            ok = false;
        }
        if !ok {
            return (None, None);
        }
        if !inline {
            return (None, min_intron);
        }
        self.diags.push(Diagnostic::warning(
            codes::INLINE_REFERENCE,
            decl,
            format!(
                "reference `{name}` names its files in the protocol, which then runs only where \
                 those files are; for a protocol meant to be shared, register them (`uprobe-upl \
                 genome add {name} --fasta ...`) and write `reference {name}`"
            ),
        ));
        (Some(files), min_intron)
    }

    /// Check 31: a protocol without `reference` may not read the reference. `reference` is
    /// optional exactly when every target is a `sequence`, the source is `literal()`, and no
    /// measurement, select step or external function needs the reference (the last is `E0713`).
    fn reference_needed(
        &mut self,
        protocol: Span,
        measures: &Option<Vec<hir::Measure>>,
        select: &[hir::Step],
    ) {
        let mut why: Vec<(Span, String)> = Vec::new();
        if let Some(t) = self
            .targets
            .iter()
            .find(|t| t.kind != hir::TargetKind::Sequence)
        {
            let what = match t.kind {
                hir::TargetKind::Gene | hir::TargetKind::Transcript => {
                    "is looked up in the annotation of the reference"
                }
                _ => "is read from the genome of the reference",
            };
            why.push((
                t.span,
                format!("the `{}` target `{}` {what}", t.kind.as_str(), t.name),
            ));
        }
        if let Some(s) = self.site.as_ref().filter(|s| s.source != "literal") {
            why.push((
                s.span,
                format!(
                    "the source `{}` takes its windows from the reference; `literal()` does not",
                    s.source
                ),
            ));
        }
        for m in measures.iter().flatten() {
            if !m.call.is_external() && m.call.needs_reference() {
                why.push((
                    m.span,
                    format!(
                        "the measurement `{}` (`{}`) {} the reference",
                        m.name,
                        m.call.name,
                        if builtins::SUBJECT.contains(&m.call.name) {
                            "reads a transcript of"
                        } else {
                            "searches"
                        }
                    ),
                ));
            }
        }
        for s in select {
            if !s.call.is_external() && s.call.needs_reference() {
                why.push((
                    s.call.span,
                    format!("the select step `{}` reads the reference", s.call.name),
                ));
            }
        }
        let Some((_, first)) = why.first() else {
            return;
        };
        self.error(
            codes::REFERENCE_NEEDED,
            protocol,
            format!(
                "the protocol has no `reference` declaration, but {first}; add `reference NAME` \
                 (a key of the reference registry)"
            ),
        );
        for (span, text) in why {
            self.label(span, text);
        }
    }

    fn run(&mut self, file: &'a ast::File) -> Option<hir::Protocol> {
        // Pass 1: the protocol namespace.
        let mut counts = [0usize; 3];
        let mut a_tables = Vec::new();
        let mut a_conditions = Vec::new();
        let mut a_samples = Vec::new();
        for decl in &file.decls {
            match &decl.kind {
                DeclKind::Table(t) => {
                    self.register(&t.name, DeclRef::Table(counts[0]));
                    counts[0] += 1;
                    a_tables.push((decl, t));
                }
                DeclKind::Conditions(r) => {
                    self.register(&r.name, DeclRef::Conditions(counts[1]));
                    counts[1] += 1;
                    a_conditions.push((decl, r));
                }
                DeclKind::Sample(r) => {
                    self.register(&r.name, DeclRef::Sample(counts[2]));
                    counts[2] += 1;
                    a_samples.push((decl, r));
                }
                DeclKind::Part(d) | DeclKind::Oligo(d) => {
                    self.register(&d.name, DeclRef::Sequence(self.a_seqs.len()));
                    self.a_seqs
                        .push((decl, d, matches!(decl.kind, DeclKind::Oligo(_))));
                    self.seqs.push(Slot::Todo);
                }
                DeclKind::Measure(m) => {
                    self.register(&m.name, DeclRef::Measure(self.a_measures.len()));
                    self.a_measures.push((decl, m));
                    self.measures.push(Slot::Todo);
                }
                DeclKind::Template(t) => self.register_template(t),
                DeclKind::Complex(r) => self.register_complex(decl, r),
                DeclKind::Emit(e) => {
                    self.emitted.extend(e.names.iter().map(|n| n.name.as_str()));
                    self.emit_names
                        .extend(e.names.iter().map(|n| n.name.as_str()));
                }
                _ => {}
            }
        }
        self.complex_name_clashes();
        let find = |want: &str| file.decls.iter().find(|d| d.kind.keyword() == want);
        self.has_reference = find("reference").is_some();
        self.externs(file);

        // Pass 2: tables, targets, records, site.
        for (decl, t) in &a_tables {
            self.table(decl, t);
        }
        if let Some(DeclKind::Targets(t)) = find("targets").map(|d| &d.kind) {
            self.targets(t);
        }
        let conditions_sig = builtins::lookup("conditions")?;
        for (decl, r) in &a_conditions {
            let record = self.record(decl, r, conditions_sig);
            self.conditions_rules(&record.call);
            self.conditions.push(record);
        }
        let sample_sig = builtins::lookup("sample")?;
        for (decl, r) in &a_samples {
            let record = self.record(decl, r, sample_sig);
            self.sample_rules(&record.call);
            self.samples.push(record);
        }
        let mut order: Vec<Item> = (0..self.tables.len())
            .map(|i| Item::Decl(DeclRef::Table(i)))
            .chain((0..self.conditions.len()).map(|i| Item::Decl(DeclRef::Conditions(i))))
            .chain((0..self.samples.len()).map(|i| Item::Decl(DeclRef::Sample(i))))
            .collect();
        order.push(Item::Site);
        let site_decl = find("site");
        if let Some((decl, DeclKind::Site(s))) = site_decl.map(|d| (d, &d.kind)) {
            self.site(decl, s);
        }
        if let Some((_, DeclKind::Experiment(e))) = find("experiment").map(|d| (d, &d.kind)) {
            self.experiment(e);
        }

        // Templates are declared before anything calls them.
        self.templates_declared();

        // Pass 3: parts, oligos and measurements, each after what it reads.
        for i in 0..self.a_seqs.len() {
            self.ensure_seq(i, self.a_seqs[i].1.name.span);
        }
        for i in 0..self.a_measures.len() {
            self.ensure_measure(i, self.a_measures[i].1.name.span);
        }
        let complexes = self.finish_complexes();
        order.append(&mut self.order);
        self.design_levels();
        self.hybridized_strand();

        // Pass 4: modify, require, select, emit, summary.
        let mut modifications = Vec::new();
        let mut modified = HashMap::new();
        for decl in &file.decls {
            if let DeclKind::Modify(r) = &decl.kind {
                if let Some(m) = self.modify(decl, r, &mut modified) {
                    order.push(Item::Modify(modifications.len()));
                    modifications.push(m);
                }
            }
        }
        let mut requires = Vec::new();
        let mut at_most_one = HashSet::new();
        for decl in &file.decls {
            if let DeclKind::Require(r) = &decl.kind {
                self.ctx = Ctx {
                    cond: true,
                    pre_selection: true,
                    allow_index: false,
                    arith: false,
                };
                self.deps.push(Deps::default());
                self.design.current_require = Some(requires.len());
                let cond = self.cond(&r.cond);
                self.design.current_require = None;
                let deps = self.deps.pop().unwrap_or_default();
                Self::at_most_one(&cond, &mut at_most_one);
                order.push(Item::Require(requires.len()));
                requires.push(hir::Require {
                    span: decl.span,
                    cond,
                    reads: deps.reads,
                    from: froms(&r.from),
                    design: None,
                });
            }
        }
        let mut select = None;
        if let Some(DeclKind::Select(s)) = find("select").map(|d| &d.kind) {
            let mut steps = Vec::new();
            for (i, step) in s.steps.iter().enumerate() {
                steps.extend(self.step(step, i + 1 == s.steps.len(), &at_most_one));
            }
            order.push(Item::Select);
            select = Some(steps);
        }
        self.ctx = Ctx::default();
        let mut emit = Vec::new();
        let emit_decl = find("emit");
        if let Some(DeclKind::Emit(e)) = emit_decl.map(|d| &d.kind) {
            let mut seen: HashMap<&str, Span> = HashMap::new();
            for n in &e.names {
                match self.names.get(n.name.as_str()).copied() {
                    Some((DeclRef::Sequence(i), span)) if self.a_seqs[i].1.per.is_some() => {
                        let per = self.a_seqs[i]
                            .1
                            .per
                            .as_ref()
                            .map_or(String::new(), |p| p.text());
                        self.error(
                            codes::DESIGN_EMITTED,
                            n.span,
                            format!(
                                "`emit` names the oligos of a unit, one set per candidate; \
                                 `{}` is built `{per}` and is written to the design-level \
                                 table without being emitted",
                                n.name
                            ),
                        );
                        self.label(span, "declared here");
                    }
                    Some((DeclRef::Sequence(i), _)) if self.is_oligo(i) => {
                        if let Some(first) = seen.insert(&n.name, n.span) {
                            self.error(
                                codes::DUPLICATE_EMIT,
                                n.span,
                                format!("`{}` is emitted twice", n.name),
                            );
                            self.label(first, "first emitted here");
                        } else {
                            emit.push(i);
                        }
                    }
                    Some((d, span)) => {
                        let what = self.describe(d);
                        let hint = if matches!(d, DeclRef::Sequence(_)) {
                            "; declare it with `oligo` to synthesise it"
                        } else {
                            ""
                        };
                        self.error(
                            codes::EMIT_NOT_OLIGO,
                            n.span,
                            format!("`emit` names oligos, but `{}` is {what}{hint}", n.name),
                        );
                        self.label(span, "declared here");
                    }
                    None => {
                        let names = self.decl_names(|d| matches!(d, DeclRef::Sequence(_)));
                        self.unknown(codes::UNKNOWN_NAME, n.span, "oligo", &n.name, &names, false);
                    }
                }
            }
            for (_, def, oligo) in self.a_seqs.clone() {
                if oligo && def.per.is_none() && !self.emitted.contains(def.name.name.as_str()) {
                    let mut names: Vec<&str> = e.names.iter().map(|n| n.name.as_str()).collect();
                    names.push(&def.name.name);
                    self.error(
                        codes::OLIGO_NOT_EMITTED,
                        def.name.span,
                        format!(
                            "oligo `{}` is not named by `emit`; emit it, or declare it with `part`",
                            def.name.name
                        ),
                    );
                    let end = e.names.last().map_or(Span::default(), |n| n.span);
                    self.label(end, format!("`emit {}` would emit it", names.join(", ")));
                }
            }
            order.push(Item::Emit);
        }
        let summary_sig = builtins::lookup("summary")?;
        let summary_decl = find("summary");
        let summary = match summary_decl.map(|d| (d, &d.kind)) {
            Some((decl, DeclKind::Summary(s))) => {
                let head = Span::new(decl.span.start, decl.span.start + "summary".len());
                self.call(head, &s.args, decl.span, summary_sig)
            }
            _ => {
                let empty = ast::Args {
                    span: Span::default(),
                    args: Vec::new(),
                };
                self.in_default += 1;
                let call = self.call(Span::default(), &empty, Span::default(), summary_sig);
                self.in_default -= 1;
                call
            }
        };
        order.push(Item::Summary);
        self.design_uses(&mut requires, select.as_deref(), &summary);
        self.distinct_rules(select.as_deref());

        // Unused declarations.
        self.templates_unused();
        for (name, (decl, span)) in self.names.clone() {
            if self.used.contains(&decl) {
                continue;
            }
            let (code, message) = match decl {
                DeclRef::Measure(_) => (
                    codes::UNUSED_MEASURE,
                    format!("measurement `{name}` is read by no `require`, select step or measurement and is not in `summary(columns:)`"),
                ),
                DeclRef::Sequence(i) if !self.is_oligo(i) => (
                    codes::UNUSED_PART,
                    format!("part `{name}` is read by no oligo, part or measurement"),
                ),
                DeclRef::Table(_) => (codes::UNUSED_TABLE, format!("no expression reads table `{name}`")),
                DeclRef::Sample(_) => (
                    codes::UNUSED_SAMPLE,
                    format!("sample `{name}` has no effect: no `mapped_genes` names it in `expression:`"),
                ),
                _ => continue,
            };
            self.diags.push(Diagnostic::warning(code, span, message));
        }

        let plugins = self.finish_plugins();

        let done = |slot: Slot<hir::Sequence>| match slot {
            Slot::Done(s) => Some(s),
            _ => None,
        };
        let sequences: Option<Vec<_>> = std::mem::take(&mut self.seqs)
            .into_iter()
            .map(done)
            .collect();
        let measures: Option<Vec<_>> = std::mem::take(&mut self.measures)
            .into_iter()
            .map(|slot| match slot {
                Slot::Done(m) => Some(m),
                _ => None,
            })
            .collect();
        let header = file.protocol.as_ref()?;
        let reference = match find("reference").map(|d| (d.span, &d.kind)) {
            Some((span, DeclKind::Reference(r))) => {
                let (files, min_intron) = r.args.as_ref().map_or((None, None), |args| {
                    self.reference_args(span, r.name.text(), args)
                });
                Some(hir::Reference {
                    span,
                    name: r.name.text().to_string(),
                    from: froms(&r.from),
                    files,
                    min_intron,
                })
            }
            _ => None,
        };
        if reference.is_none() {
            self.reference_needed(
                header.name.span,
                &measures,
                select.as_deref().unwrap_or(&[]),
            );
        }
        emit_decl?;
        Some(hir::Protocol {
            legacy_salt: self.experiment.as_ref().is_some_and(|e| e.legacy_salt),
            cdna: self
                .experiment
                .as_ref()
                .filter(|e| e.target.as_ref().is_some_and(|(w, _)| w == "cdna"))
                .map(|e| hir::Cdna {
                    hybridize: e.hybridize.as_ref().map(|h| {
                        let subjects = h.subjects.iter().map(|(n, _)| n.clone()).collect();
                        (subjects, h.at.clone())
                    }),
                }),
            name: header.name.name.clone(),
            description: header.description.as_ref().map(|d| d.value.clone()),
            reference,
            plugins,
            targets: std::mem::take(&mut self.targets),
            tables: std::mem::take(&mut self.tables),
            conditions: std::mem::take(&mut self.conditions),
            samples: std::mem::take(&mut self.samples),
            site: self.site.take()?,
            sequences: sequences?,
            modifications,
            measures: measures?,
            requires,
            select,
            emit,
            summary,
            summary_written: summary_decl.is_some(),
            order,
            relax: None,
            accepted_reference_hits: Vec::new(),
            complexes,
        })
    }
}

/// The `accept reference_hits` clauses of a file (`upl.md` 21.8, check 59), in declaration
/// order, read before the encoding declarations are lowered (a codebook consumes its
/// readouts table). The reason is required (`E0570`); the clause stands on a declaration
/// the reference check reads: a design-level oligo, or a table with a sequence column
/// (`E0571`).
fn acceptances(file: &ast::File, diags: &mut Vec<Diagnostic>) -> Vec<hir::Acceptance> {
    let mut out = Vec::new();
    for decl in &file.decls {
        let Some(accept) = decl.kind.accept() else {
            continue;
        };
        let (declaration, name, refused) = match &decl.kind {
            DeclKind::Table(t) => {
                let sequences = t.orthogonal.is_some()
                    || t.columns
                        .iter()
                        .any(|c| matches!(c.ty.base, BaseType::Seq | BaseType::Component(_)));
                let refused = (!sequences).then(|| {
                    format!(
                        "table `{}` has no sequence column: the reference check `W0610` reads nothing from it, so there is nothing to accept; remove the clause",
                        t.name.name
                    )
                });
                ("table", &t.name.name, refused)
            }
            DeclKind::Oligo(d) | DeclKind::Part(d) => {
                let oligo = matches!(decl.kind, DeclKind::Oligo(_));
                let refused = d.per.is_none().then(|| {
                    format!(
                        "{} `{}` {}: the reference check `W0610` reads design-level oligos (`oligo NAME per ...`) and the sequences of tables, not the probes, so there is nothing to accept here; the specificity of a probe is measured (`mapped_genes`, `offtarget_dg`); remove the clause",
                        if oligo { "oligo" } else { "part" },
                        d.name.name,
                        if oligo {
                            "is built per candidate"
                        } else {
                            "is a part"
                        },
                    )
                });
                ("oligo", &d.name.name, refused)
            }
            _ => continue,
        };
        if let Some(message) = refused {
            diags.push(Diagnostic::error(
                codes::ACCEPT_NOT_CHECKED,
                accept.span,
                message,
            ));
            continue;
        }
        if accept.reason.value.trim().is_empty() {
            diags.push(Diagnostic::error(
                codes::ACCEPT_REASON,
                accept.reason.span,
                format!(
                    "`accept reference_hits` on {declaration} `{name}` needs a reason: say in the string why this sequence may share runs with the reference (\"binds poly(A) by design\")"
                ),
            ));
            continue;
        }
        out.push(hir::Acceptance {
            declaration,
            name: name.clone(),
            reason: accept.reason.value.clone(),
        });
    }
    out
}
