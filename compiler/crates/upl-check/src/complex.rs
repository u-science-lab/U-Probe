//! Multi-strand complexes (`upl.md` section 23): `complex NAME(strands: [...], helices:
//! [pair(a, b), ...], junction: E from "...")` and the measurements `complex_fraction` and
//! `complex_dg`.
//!
//! A complex is declared, not predicted: the strands, and which part of one strand pairs
//! with which part of another. This module checks that every `pair` names two parts that
//! are where it says and are reverse complements by the way they are written, that the
//! helices hold the strands together, and derives the junctions (helix ends that meet on a
//! strand with no base between them). The energy of a junction is not in any parameter
//! table of the compiler: it is the user's number and has to be written with its source.

use std::collections::HashMap;

use upl_syntax::ast;
use upl_syntax::{Diagnostic, Span};

use crate::builtins::{Dim, Ty};
use crate::check::{froms, Cells, Checker, Deps, Slot};
use crate::codes;
use crate::hir::{self, DeclRef, Expr, ExprKind, Type};

/// The most strands of one complex (`upl_thermo::complex::MAX_STRANDS`): its assembly
/// states are enumerated.
pub const MAX_STRANDS: usize = 8;

/// The word that names the target strand in `strands:` and `without:`.
pub const TARGET: &str = "target";

/// One piece of a strand written out as the concatenation it is: a literal in the
/// orientation it has there, or anything else by name, as it is or reverse-complemented.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Piece {
    Lit(String),
    Sym { key: String, rc: bool },
}

impl Piece {
    fn text(&self) -> String {
        match self {
            Piece::Lit(s) => hir::quote(s),
            Piece::Sym { key, rc: false } => key.clone(),
            Piece::Sym { key, rc: true } => format!("rc({key})"),
        }
    }
    /// The piece on the opposite strand of a helix.
    fn complement(&self) -> Piece {
        match self {
            Piece::Lit(s) => Piece::Lit(revcomp(s)),
            Piece::Sym { key, rc } => Piece::Sym {
                key: key.clone(),
                rc: !rc,
            },
        }
    }
}

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'a' => 't',
            'c' => 'g',
            'g' => 'c',
            't' => 'a',
            other => other,
        })
        .collect()
}

fn pieces_text(pieces: &[Piece]) -> String {
    let texts: Vec<String> = pieces.iter().map(Piece::text).collect();
    texts.join(" + ")
}

/// What the checker keeps of a complex until the protocol is assembled.
#[derive(Default)]
pub(crate) struct Complexes<'a> {
    pub decls: Vec<(&'a ast::Decl, &'a ast::Record)>,
    pub names: HashMap<&'a str, usize>,
    pub slots: Vec<Slot<Option<hir::Complex>>>,
    pub used: Vec<bool>,
}

impl<'a> Checker<'a> {
    /// Pass 1: the name of a `complex`. Complexes have a namespace of their own (only the
    /// complex measurements read it), but a name declared twice, or one that is also a
    /// table, part, oligo, measurement or conditions, is refused: one name, one thing.
    pub(crate) fn register_complex(&mut self, decl: &'a ast::Decl, r: &'a ast::Record) {
        let name = r.name.name.as_str();
        let first = self
            .complexes
            .names
            .get(name)
            .map(|i| self.complexes.decls[*i].1.name.span)
            .or_else(|| self.names.get(name).map(|(_, span)| *span))
            .or_else(|| self.template_spans.get(name).copied());
        if let Some(first) = first {
            self.error(
                codes::DUPLICATE_NAME,
                r.name.span,
                format!("`{name}` is declared twice"),
            );
            self.label(first, "first declared here");
            return;
        }
        self.complexes
            .names
            .insert(name, self.complexes.decls.len());
        self.complexes.decls.push((decl, r));
        self.complexes.slots.push(Slot::Todo);
        self.complexes.used.push(false);
    }

    /// A name declared after the complexes were registered that one of them already has.
    pub(crate) fn complex_name_clashes(&mut self) {
        for i in 0..self.complexes.decls.len() {
            let id = &self.complexes.decls[i].1.name;
            if let Some((_, span)) = self.names.get(id.name.as_str()).copied() {
                self.error(
                    codes::DUPLICATE_NAME,
                    id.span,
                    format!("`{}` is declared twice", id.name),
                );
                self.label(span, "also declared here");
            }
        }
    }

    /// Checks complex `i` on first use.
    pub(crate) fn ensure_complex(&mut self, i: usize) -> Option<&hir::Complex> {
        if let Slot::Todo = self.complexes.slots[i] {
            self.complexes.slots[i] = Slot::Busy;
            let (decl, r) = self.complexes.decls[i];
            let saved = std::mem::take(&mut self.ctx);
            let cells = std::mem::replace(&mut self.cells, Cells::Constant);
            self.deps.push(Deps::default());
            let checked = self.complex(decl, r);
            let deps = self.deps.pop().unwrap_or_default();
            self.cells = cells;
            self.ctx = saved;
            self.complexes.slots[i] = Slot::Done(checked.map(|mut c| {
                c.index_dependent = deps.index;
                c.reads = deps.reads;
                c
            }));
        }
        match &self.complexes.slots[i] {
            Slot::Done(c) => c.as_ref(),
            _ => None,
        }
    }

    /// The pieces of a sequence expression, 5' to 3': concatenations, `rc` and the names of
    /// parts are written out; everything else is one piece.
    fn pieces(&self, e: &Expr, rc: bool, out: &mut Vec<Piece>) {
        let sym = |key: String| Piece::Sym { key, rc };
        match &e.kind {
            ExprKind::Add(a, b) if e.ty == Type::Seq => {
                let (first, second) = if rc { (b, a) } else { (a, b) };
                self.pieces(first, rc, out);
                self.pieces(second, rc, out);
            }
            ExprKind::Call(c) if c.name == "rc" => {
                if let Some(inner) = c.args.first().and_then(|a| a.value.expr()) {
                    self.pieces(inner, !rc, out);
                }
            }
            ExprKind::Seq(s) if s.is_empty() => {}
            ExprKind::Seq(s) => out.push(Piece::Lit(if rc { revcomp(s) } else { s.clone() })),
            ExprKind::Site => {
                let parts = self.site.as_ref().map_or(&[][..], |s| &s.parts[..]);
                if parts.is_empty() {
                    out.push(sym("site".into()));
                } else {
                    let mut named: Vec<Piece> = parts
                        .iter()
                        .map(|p| sym(format!("site.{}", p.name)))
                        .collect();
                    if rc {
                        named.reverse();
                    }
                    out.append(&mut named);
                }
            }
            ExprKind::SitePart(_, name) => out.push(sym(format!("site.{name}"))),
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                name,
            } => match self.seqs.get(*i) {
                Some(Slot::Done(s)) => match &s.expr.kind {
                    ExprKind::Add(..)
                    | ExprKind::Seq(_)
                    | ExprKind::Site
                    | ExprKind::SitePart(..)
                    | ExprKind::Ref { .. } => self.pieces(&s.expr, rc, out),
                    ExprKind::Call(c) if c.name == "rc" => self.pieces(&s.expr, rc, out),
                    _ => out.push(sym(name.clone())),
                },
                _ => out.push(sym(name.clone())),
            },
            _ => out.push(sym(e.text())),
        }
    }

    fn complex(&mut self, decl: &'a ast::Decl, r: &'a ast::Record) -> Option<hir::Complex> {
        let name = r.name.name.as_str();
        let before = self.diags.len();
        let mut strands_arg = None;
        let mut helices_arg = None;
        let mut junction_arg = None;
        let mut seen: HashMap<&str, Span> = HashMap::new();
        for arg in &r.args.args {
            let Some(id) = &arg.name else {
                self.error(
                    codes::TOO_MANY_POSITIONAL,
                    arg.span,
                    "`complex` takes no positional argument; its arguments are named: \
                     `strands:`, `helices:`, `junction:`",
                );
                continue;
            };
            if let Some(first) = seen.insert(id.name.as_str(), id.span) {
                self.error(
                    codes::DUPLICATE_ARGUMENT,
                    id.span,
                    format!("`{}` is given twice", id.name),
                );
                self.label(first, "first given here");
                continue;
            }
            match id.name.as_str() {
                "strands" => strands_arg = Some(arg),
                "helices" => helices_arg = Some(arg),
                "junction" => junction_arg = Some(arg),
                other => self.unknown(
                    codes::UNKNOWN_ARGUMENT,
                    id.span,
                    "argument of `complex`",
                    other,
                    &["strands", "helices", "junction"],
                    false,
                ),
            }
        }
        for (arg, what, describe) in [
            (
                strands_arg,
                "strands",
                "the list of its strands: oligos by name, and `target` first for the target",
            ),
            (
                helices_arg,
                "helices",
                "the list of its helices, each `pair(PART, PART)`",
            ),
        ] {
            if arg.is_none() {
                self.error(
                    codes::MISSING_ARGUMENT,
                    r.name.span,
                    format!(
                        "`complex` needs the argument `{what}:` ({describe}); it has no default"
                    ),
                );
            }
        }

        // The junction energy: required, with its source.
        let mut junction = None;
        match junction_arg {
            None => self.error(
                codes::COMPLEX_JUNCTION,
                r.name.span,
                format!(
                    "complex `{name}` has no `junction:`. The free energy of a junction between \
                     helices is in no parameter table of the compiler (coaxial stacking and \
                     multibranch parameters for DNA are not published in usable form, \
                     `spec/thermo.md` 16), so it has no default: write the value you assume \
                     and where it is from, e.g. `junction: 0 kcal/mol from \"assumed, not \
                     measured\"`"
                ),
            ),
            Some(arg) => {
                let before = self.diags.len();
                let value = self.value(&arg.value, &Ty::Qty(Dim::Energy), "junction");
                let reported = self.diags.len() > before;
                let constant = value
                    .expr()
                    .filter(|e| e.ty == Type::Quantity(Dim::Energy))
                    .and_then(|e| e.constant().map(|v| (v, e.text())));
                match constant {
                    Some((v, text)) if v.is_finite() => junction = Some((v, text)),
                    _ if reported || value.ty == Type::Error => {}
                    _ => self.error(
                        codes::TYPE_MISMATCH,
                        arg.value.span,
                        "`junction:` is one constant free energy, e.g. `0 kcal/mol` or \
                         `-1.5 kcal/mol`",
                    ),
                }
                if arg.from.is_empty() {
                    self.error(
                        codes::COMPLEX_JUNCTION,
                        arg.span,
                        format!(
                            "the junction energy of complex `{name}` has no source. It is a \
                             number you supply, not one of the compiler's parameters: say where \
                             it is from, e.g. `junction: {} from \"assumed, not measured\"`",
                            junction
                                .as_ref()
                                .map_or("0 kcal/mol".to_string(), |(_, t)| t.clone())
                        ),
                    );
                }
            }
        }

        // The strands.
        let mut strands: Vec<hir::Strand> = Vec::new();
        let mut strand_spans: Vec<Span> = Vec::new();
        if let Some(arg) = strands_arg {
            let items: &[ast::Value] = match &arg.value.kind {
                ast::ValueKind::List(items) => items,
                _ => {
                    self.error(
                        codes::TYPE_MISMATCH,
                        arg.value.span,
                        "`strands:` is a list of names, e.g. `[target, probe_5, probe_3]`",
                    );
                    &[]
                }
            };
            for (k, item) in items.iter().enumerate() {
                let ast::ValueKind::Expr(e) = &item.kind else {
                    self.error(
                        codes::COMPLEX_STRANDS,
                        item.span,
                        "a strand is the name of an oligo, or `target`",
                    );
                    continue;
                };
                // `NAME * n`: n copies of the strand on n identical sites (section 23.5).
                let (e, copies) = match &e.kind {
                    ast::ExprKind::Binary {
                        op: ast::BinOp::Mul,
                        lhs,
                        rhs,
                    } => {
                        let n = match (&lhs.kind, &rhs.kind) {
                            (ast::ExprKind::Name(_), ast::ExprKind::Number(n)) if !n.float => {
                                n.text.replace('_', "").parse::<usize>().ok()
                            }
                            _ => None,
                        };
                        match n {
                            Some(n) if n >= 2 => (&**lhs, n),
                            Some(_) => {
                                self.error(
                                    codes::COMPLEX_COPIES,
                                    item.span,
                                    "`NAME * n` is n copies of a strand, with n at least 2; \
                                     one copy is the name alone",
                                );
                                continue;
                            }
                            None => {
                                self.error(
                                    codes::COMPLEX_COPIES,
                                    item.span,
                                    "copies of a strand are written `NAME * n`: the name of \
                                     an oligo and a whole number, e.g. `secondary * 4`",
                                );
                                continue;
                            }
                        }
                    }
                    _ => (e, 1),
                };
                let strand_name = match &e.kind {
                    ast::ExprKind::Name(n) => n.clone(),
                    ast::ExprKind::Site => {
                        self.error(
                            codes::COMPLEX_STRANDS,
                            item.span,
                            "the target strand is written `target`; `site` is the window on \
                             it, and the parts of `site` are what `pair` names",
                        );
                        continue;
                    }
                    _ => {
                        self.error(
                            codes::COMPLEX_STRANDS,
                            item.span,
                            "a strand is the name of an oligo, or `target`; an expression \
                             has no name to remove it by: declare it as an `oligo`",
                        );
                        continue;
                    }
                };
                if let Some(first) = strands.iter().position(|s| s.name == strand_name) {
                    self.error(
                        codes::COMPLEX_STRANDS,
                        item.span,
                        format!(
                            "strand `{strand_name}` is listed twice; one entry is one \
                             molecule of the complex. Copies of a strand that bind identical \
                             sites of another are written `{strand_name} * n` (`upl.md` 23.5)"
                        ),
                    );
                    self.label(strand_spans[first], "first listed here");
                    continue;
                }
                // `target` is the target strand unless the protocol declares that name.
                if strand_name == TARGET && !self.names.contains_key(TARGET) {
                    if copies > 1 {
                        self.error(
                            codes::COMPLEX_COPIES,
                            item.span,
                            "`target` takes no copies: the target is the strand the sites \
                             are on, not a strand of a known concentration that binds them",
                        );
                        continue;
                    }
                    if k != 0 {
                        self.error(
                            codes::COMPLEX_STRANDS,
                            item.span,
                            "`target` is listed first: it is the strand every assembly state \
                             holds, and the fractions are fractions of it",
                        );
                        continue;
                    }
                    let site = ast::Expr {
                        span: item.span,
                        kind: ast::ExprKind::Site,
                    };
                    let expr = self.expr(&site, true);
                    strands.push(hir::Strand {
                        name: TARGET.into(),
                        oligo: None,
                        expr,
                        copies: 1,
                    });
                    strand_spans.push(item.span);
                    continue;
                }
                match self.names.get(strand_name.as_str()).copied() {
                    Some((DeclRef::Sequence(i), _)) if self.is_oligo(i) => {
                        let expr = self.expr(e, true);
                        if expr.ty != Type::Seq {
                            continue;
                        }
                        if copies > 1 && strands.is_empty() {
                            self.error(
                                codes::COMPLEX_COPIES,
                                item.span,
                                format!(
                                    "the first strand is the one the fractions are fractions \
                                     of and takes no copies: list the strand that carries \
                                     the {copies} sites first and `{strand_name} * {copies}` \
                                     after it"
                                ),
                            );
                            continue;
                        }
                        strands.push(hir::Strand {
                            name: strand_name,
                            oligo: Some(i),
                            expr,
                            copies,
                        });
                        strand_spans.push(item.span);
                    }
                    Some((d, declared)) => {
                        let what = self.describe(d);
                        let hint = if matches!(d, DeclRef::Sequence(_)) {
                            "; a strand is a molecule: declare it with `oligo` (`per design` \
                             for one that is not emitted per unit)"
                        } else {
                            ""
                        };
                        self.error(
                            codes::COMPLEX_STRANDS,
                            item.span,
                            format!(
                                "a strand is an oligo or `target`, but `{strand_name}` is \
                                 {what}{hint}"
                            ),
                        );
                        self.label(declared, "declared here");
                    }
                    None => {
                        let mut names = self
                            .decl_names(|d| matches!(d, DeclRef::Sequence(i) if self.is_oligo(i)));
                        names.push(TARGET);
                        self.unknown(
                            codes::UNKNOWN_NAME,
                            item.span,
                            "oligo",
                            &strand_name,
                            &names,
                            false,
                        );
                    }
                }
            }
            if self.diags.len() == before && strands.len() < 2 {
                self.error(
                    codes::COMPLEX_STRANDS,
                    arg.value.span,
                    format!(
                        "complex `{name}` lists {} strand{}; a complex has at least two (one \
                         strand folded on itself is `hairpin_dg`)",
                        strands.len(),
                        if strands.len() == 1 { "" } else { "s" }
                    ),
                );
            }
            if strands.len() > MAX_STRANDS {
                self.error(
                    codes::COMPLEX_STRANDS,
                    arg.value.span,
                    format!(
                        "complex `{name}` lists {} strands; at most {MAX_STRANDS} are \
                         supported (every assembly state is enumerated)",
                        strands.len()
                    ),
                );
            }
        }

        // The target type: the parameter set of the helices on the target.
        let has_target = strands.first().is_some_and(|s| s.oligo.is_none());
        let target = if has_target {
            let t = self.target_type();
            if t.is_none() {
                let source = self.site.as_ref().map_or("", |s| s.source);
                self.error(
                    codes::TARGET_TYPE_UNKNOWN,
                    strand_spans[0],
                    format!(
                        "complex `{name}` has the target as a strand and needs its type: the \
                         site source `{source}` does not say whether the probes bind RNA or \
                         DNA; write `target rna` or `target dna` in `experiment {{ }}`"
                    ),
                );
            }
            t
        } else {
            None
        };

        // The helices.
        let mut helices_ast: Vec<(&ast::Call, &ast::Expr, &ast::Expr)> = Vec::new();
        if let Some(arg) = helices_arg {
            let items: &[ast::Value] = match &arg.value.kind {
                ast::ValueKind::List(items) => items,
                _ => {
                    self.error(
                        codes::TYPE_MISMATCH,
                        arg.value.span,
                        "`helices:` is a list of `pair(PART, PART)`",
                    );
                    &[]
                }
            };
            for item in items {
                let call = match &item.kind {
                    ast::ValueKind::Expr(ast::Expr {
                        kind: ast::ExprKind::Call(c),
                        ..
                    }) if c.plugin.is_none() && c.name.name == "pair" => c,
                    _ => {
                        self.error(
                            codes::TYPE_MISMATCH,
                            item.span,
                            "a helix is written `pair(PART, PART)`: two parts of two strands \
                             that pair over their whole length",
                        );
                        continue;
                    }
                };
                let operands: Vec<&ast::Expr> = call
                    .args
                    .args
                    .iter()
                    .filter_map(|a| match (&a.name, &a.value.kind) {
                        (None, ast::ValueKind::Expr(e)) => Some(e),
                        _ => None,
                    })
                    .collect();
                if operands.len() != 2 || call.args.args.len() != 2 {
                    self.error(
                        codes::TYPE_MISMATCH,
                        call.span,
                        "`pair` takes two sequences, positionally: `pair(PART, PART)`",
                    );
                    continue;
                }
                helices_ast.push((call, operands[0], operands[1]));
            }
            if self.diags.len() == before && helices_ast.is_empty() {
                self.error(
                    codes::COMPLEX_DISCONNECTED,
                    arg.value.span,
                    format!(
                        "complex `{name}` declares no helix: nothing holds its strands together"
                    ),
                );
            }
        }
        // Copies are n identical independent sites: one helix between two oligos, n times.
        let copies = strands.iter().map(|s| s.copies).max().unwrap_or(1);
        if self.diags.len() == before
            && copies > 1
            && (strands.len() != 2 || helices_ast.len() != 1 || has_target)
        {
            // Every copied strand with its own count: the count of one is not put on the
            // name of another.
            let all: Vec<String> = strands
                .iter()
                .filter(|s| s.copies > 1)
                .map(|s| format!("`{} * {}`", s.name, s.copies))
                .collect();
            let (copied, sites) = strands
                .iter()
                .find(|s| s.copies > 1)
                .map_or(("", copies), |s| (s.name.as_str(), s.copies));
            let each = if all.len() > 1 {
                format!("as `{copied} * {sites}`: ")
            } else {
                String::new()
            };
            self.error(
                codes::COMPLEX_NOT_SITES,
                r.name.span,
                format!(
                    "complex `{name}` has {} and {} strands, {} helices{}: \
                     copies are modelled as identical independent sites, which is one helix \
                     between two oligos, repeated ({each}{sites} sites on one strand, one \
                     `{copied}` on each). What copies mean next to other helices or a \
                     junction is not defined in this version; declare the copies as a \
                     complex of their own",
                    all.join(" and "),
                    strands.len(),
                    helices_ast.len(),
                    if has_target {
                        ", the target among them"
                    } else {
                        ""
                    }
                ),
            );
        }
        let checked: Vec<(Expr, Expr)> = helices_ast
            .iter()
            .map(|(_, a, b)| (self.expr(a, true), self.expr(b, true)))
            .collect();
        for (x, e) in checked
            .iter()
            .zip(&helices_ast)
            .flat_map(|((a, b), (_, ea, eb))| [(a, ea), (b, eb)])
        {
            if !matches!(x.ty, Type::Seq | Type::Error) {
                self.error(
                    codes::TYPE_MISMATCH,
                    e.span,
                    format!(
                        "`pair` takes two sequences, but this is {}",
                        crate::check::article(&x.ty)
                    ),
                );
            }
        }
        if self.diags.len() > before {
            return None;
        }

        // Where each operand is: the strands written out as the pieces they concatenate.
        let cdna = target == Some("cdna");
        let layout: Vec<Vec<Piece>> = strands
            .iter()
            .map(|s| {
                let mut out = Vec::new();
                // First-strand cDNA is the reverse complement of the window.
                self.pieces(&s.expr, s.oligo.is_none() && cdna, &mut out);
                out
            })
            .collect();
        let describe_strands = || -> String {
            strands
                .iter()
                .zip(&layout)
                .map(|(s, pieces)| format!("`{}` = {}", s.name, pieces_text(pieces)))
                .collect::<Vec<_>>()
                .join("; ")
        };
        let mut helices: Vec<hir::Helix> = Vec::new();
        let mut sites: Vec<(usize, usize)> = Vec::new();
        for ((call, ea, eb), (xa, xb)) in helices_ast.iter().zip(checked) {
            let mut sides: Vec<(usize, (usize, usize), Vec<Piece>)> = Vec::new();
            let mut ok = true;
            for (x, e) in [(&xa, ea), (&xb, eb)] {
                let mut want = Vec::new();
                self.pieces(x, false, &mut want);
                let mut found: Vec<(usize, usize)> = Vec::new();
                if !want.is_empty() {
                    for (si, pieces) in layout.iter().enumerate() {
                        for p in 0..pieces.len().saturating_sub(want.len() - 1) {
                            if pieces[p..p + want.len()] == want[..] {
                                found.push((si, p));
                            }
                        }
                    }
                }
                // With `NAME * n` the part occurs once on the copied strand and once per
                // copy on the other, without overlap.
                let on_carrier = copies > 1 && !found.is_empty() && found.iter().all(|f| f.0 == 0);
                if on_carrier {
                    let apart = found.windows(2).all(|w| w[0].1 + want.len() <= w[1].1);
                    if found.len() == copies && apart {
                        sites = found.iter().map(|(_, p)| (*p, p + want.len())).collect();
                        sides.push((0, sites[0], want));
                    } else {
                        ok = false;
                        let copied = &strands[1];
                        self.error(
                            codes::COMPLEX_SITES,
                            e.span,
                            format!(
                                "`{}` occurs {} time{} on `{}`{}, and `{}` says {copies} \
                                 copies: every copy binds a site of its own, so the paired \
                                 part stands exactly {copies} times on the other strand. The \
                                 strands: {}",
                                x.text(),
                                found.len(),
                                if found.len() == 1 { "" } else { "s" },
                                strands[0].name,
                                if apart { "" } else { " (overlapping)" },
                                copied.text(),
                                describe_strands()
                            ),
                        );
                    }
                    continue;
                }
                match found[..] {
                    [(si, p)] => sides.push((si, (p, p + want.len()), want)),
                    [] => {
                        ok = false;
                        self.error(
                            codes::COMPLEX_PAIR_OPERAND,
                            e.span,
                            format!(
                                "`{}` is not a part of a strand of `{name}`: written out it is \
                                 {}, and no listed strand holds that as a contiguous piece. \
                                 The strands: {}. A `pair` names parts the strands are built \
                                 from, not sequences that happen to occur in them",
                                x.text(),
                                if want.is_empty() {
                                    "empty".to_string()
                                } else {
                                    pieces_text(&want)
                                },
                                describe_strands()
                            ),
                        );
                    }
                    _ => {
                        ok = false;
                        let places: Vec<String> = found
                            .iter()
                            .map(|(si, p)| format!("`{}` at piece {}", strands[*si].name, p + 1))
                            .collect();
                        self.error(
                            codes::COMPLEX_PAIR_OPERAND,
                            e.span,
                            format!(
                                "`{}` occurs {} times in the strands of `{name}` ({}): which \
                                 copy pairs is not said. The strands: {}. Give the copy a \
                                 part of its own, or pair a longer piece that occurs once",
                                x.text(),
                                found.len(),
                                places.join(", "),
                                describe_strands()
                            ),
                        );
                    }
                }
            }
            if !ok {
                continue;
            }
            let (sa, ra, pa) = sides.remove(0);
            let (sb, rb, pb) = sides.remove(0);
            let mirrored: Vec<Piece> = pb.iter().rev().map(Piece::complement).collect();
            if pa != mirrored {
                self.error(
                    codes::COMPLEX_NOT_COMPLEMENTARY,
                    call.span,
                    format!(
                        "`{}` and `{}` are not reverse complements by construction: the \
                         first is {}, the reverse complement of the second is {}. A helix is \
                         declared between a part and the `rc(...)` of the same part, so that \
                         it pairs in every candidate; build one side from the other",
                        xa.text(),
                        xb.text(),
                        pieces_text(&pa),
                        pieces_text(&mirrored)
                    ),
                );
                continue;
            }
            if sa == sb {
                self.error(
                    codes::COMPLEX_HELIX,
                    call.span,
                    format!(
                        "both parts of this `pair` are on strand `{}`: a helix within one \
                         strand is a hairpin, which a complex does not declare (the fold of \
                         each strand alone is taken into account as its competitor)",
                        strands[sa].name
                    ),
                );
                continue;
            }
            let overlap = helices.iter().find(|h| {
                [&h.a, &h.b].into_iter().any(|side| {
                    [(sa, ra), (sb, rb)].into_iter().any(|(s, r)| {
                        side.strand == s && side.pieces.0 < r.1 && r.0 < side.pieces.1
                    })
                })
            });
            if let Some(other) = overlap {
                let text = other.text();
                self.error(
                    codes::COMPLEX_HELIX,
                    call.span,
                    format!(
                        "this `pair` uses a part that `{text}` already pairs: a base is in \
                         one helix at most"
                    ),
                );
                continue;
            }
            let on_target = |s: usize| strands[s].oligo.is_none();
            helices.push(hir::Helix {
                scored: usize::from(on_target(sa)),
                a: hir::HelixSide {
                    strand: sa,
                    expr: xa,
                    pieces: ra,
                },
                b: hir::HelixSide {
                    strand: sb,
                    expr: xb,
                    pieces: rb,
                },
            });
        }
        if self.diags.len() > before {
            return None;
        }

        // The helices hold the strands together.
        let groups = components(strands.len(), &helices, None);
        if groups.len() > 1 {
            let texts: Vec<String> = groups
                .iter()
                .map(|g| {
                    let names: Vec<&str> = g.iter().map(|s| strands[*s].name.as_str()).collect();
                    format!("[{}]", names.join(", "))
                })
                .collect();
            self.error(
                codes::COMPLEX_DISCONNECTED,
                r.name.span,
                format!(
                    "the helices of `{name}` do not connect its strands: {} have no helix \
                     between them. Every strand of a complex pairs with another one, directly \
                     or through others",
                    texts.join(" and ")
                ),
            );
            return None;
        }
        let (junction, junction_text) = junction?;
        if copies > 1 && sites.len() != copies {
            // Both parts are on one strand, or neither on the first: reported above.
            self.error(
                codes::COMPLEX_SITES,
                r.name.span,
                format!(
                    "the helix of `{name}` does not place its {copies} sites on `{}`: one \
                     operand of the `pair` is the part of `{}` that binds, the other the \
                     part that stands {copies} times on `{}`",
                    strands[0].name,
                    strands[1].text(),
                    strands[0].name
                ),
            );
            return None;
        }
        if sites.windows(2).any(|w| w[0].1 == w[1].0) && junction != 0.0 {
            self.error(
                codes::COMPLEX_NOT_SITES,
                junction_arg.map_or(r.name.span, |a| a.value.span),
                format!(
                    "the sites of `{name}` stand next to each other on `{}` with no base \
                     between them, so two bound copies stack across a nick, and `junction: \
                     {junction_text}` would make a site depend on its neighbour. Independent \
                     sites are all this version models: write `junction: 0 kcal/mol` (the \
                     sites are then taken as independent, which is an assumption), or put a \
                     spacer between the sites",
                    strands[0].name
                ),
            );
            return None;
        }
        Some(hir::Complex {
            span: decl.span,
            name: name.to_string(),
            junctions: junctions(&helices),
            strands,
            helices,
            junction,
            junction_text,
            junction_from: junction_arg.map_or(Vec::new(), |a| froms(&a.from)),
            target,
            index_dependent: false,
            reads: Vec::new(),
            from: froms(&r.from),
            sites,
        })
    }

    /// The rules of `complex_fraction` and `complex_dg` beyond their signature: the complex
    /// and the strand of `without:` by name, the sequences the executor needs, and the
    /// warning every complex measurement carries.
    pub(crate) fn complex_measure(&mut self, call: &mut hir::Call, c: &ast::Call) {
        let function = call.name;
        let named = |call: &hir::Call, arg: &str| -> Option<(String, Span)> {
            let a = call.arg(arg)?;
            match &a.value.expr()?.kind {
                ExprKind::Str(s) => Some((s.clone(), a.value.span)),
                _ => None,
            }
        };
        let word = |call: &mut hir::Call, arg: &str, text: &str| {
            if let Some(a) = call.args.iter_mut().find(|a| a.name == arg) {
                if let hir::ValueKind::Expr(e) = &mut a.value.kind {
                    e.kind = ExprKind::Word(text.to_string());
                    e.ty = Type::Enum;
                }
                a.value.ty = Type::Enum;
            }
        };
        let Some((name, span)) = named(call, "complex") else {
            return;
        };
        word(call, "complex", &name);
        let without = named(call, "without");
        if let Some((w, _)) = &without {
            word(call, "without", w);
        }
        let Some(&i) = self.complexes.names.get(name.as_str()) else {
            let names: Vec<&str> = self.complexes.names.keys().copied().collect();
            if names.is_empty() {
                self.error(
                    codes::UNKNOWN_NAME,
                    span,
                    format!(
                        "`{function}` measures a declared complex, and the protocol declares \
                         none: `complex {name}(strands: [...], helices: [pair(a, b), ...], \
                         junction: E from \"...\")`"
                    ),
                );
            } else {
                self.unknown(codes::UNKNOWN_NAME, span, "complex", &name, &names, false);
            }
            return;
        };
        self.complexes.used[i] = true;
        let Some(complex) = self.ensure_complex(i).cloned() else {
            return;
        };
        let mut removed = None;
        if let Some((w, wspan)) = &without {
            match complex.strands.iter().position(|s| &s.name == w) {
                Some(k) => removed = Some(k),
                None => {
                    let names: Vec<&str> =
                        complex.strands.iter().map(|s| s.name.as_str()).collect();
                    self.error(
                        codes::COMPLEX_WITHOUT,
                        *wspan,
                        format!(
                            "`without:` names a strand of the complex, but `{w}` is not one \
                             of `{name}`; its strands are `{}`",
                            names.join("`, `")
                        ),
                    );
                    return;
                }
            }
        }
        if let Some(k) = removed {
            let groups = components(complex.strands.len(), &complex.helices, Some(k));
            if groups.len() != 1 {
                let texts: Vec<String> = groups
                    .iter()
                    .map(|g| {
                        let names: Vec<&str> = g
                            .iter()
                            .map(|s| complex.strands[*s].name.as_str())
                            .collect();
                        format!("[{}]", names.join(", "))
                    })
                    .collect();
                let rest = if texts.is_empty() {
                    "no strand is left".to_string()
                } else {
                    format!("{} have no helix between them", texts.join(" and "))
                };
                self.error(
                    codes::COMPLEX_DISCONNECTED,
                    without.as_ref().map_or(span, |(_, s)| *s),
                    format!(
                        "without `{}` the helices of `{name}` do not connect what is left: \
                         {rest}. Nothing declared holds the rest together, so the answer is \
                         0 by declaration and there is nothing to measure",
                        complex.strands[k].name
                    ),
                );
                return;
            }
        }
        let Some(sites) = self.complex_sites(call, c, &complex, span) else {
            return;
        };
        // What the complex reads, this measurement reads.
        if let Some(d) = self.deps.last_mut() {
            for r in &complex.reads {
                if !d.reads.contains(r) {
                    d.reads.push(*r);
                }
            }
            d.index |= complex.index_dependent;
        }
        let list = |items: Vec<Expr>| hir::Value {
            span: c.span,
            ty: Type::List(Box::new(Type::Seq), None),
            kind: hir::ValueKind::List(
                items
                    .into_iter()
                    .map(|e| hir::Value {
                        span: e.span,
                        ty: Type::Seq,
                        kind: hir::ValueKind::Expr(e),
                    })
                    .collect(),
            ),
        };
        for (arg, items) in [
            (
                hir::COMPLEX_STRANDS,
                complex.strands.iter().map(|s| s.expr.clone()).collect(),
            ),
            (
                hir::COMPLEX_HELICES,
                complex
                    .helices
                    .iter()
                    .map(|h| h.scored_expr().clone())
                    .collect(),
            ),
        ] {
            call.args.push(hir::Arg {
                name: arg,
                positional: false,
                value: list(items),
                defaulted: true,
                from: Vec::new(),
            });
        }
        if sites {
            call.args.push(hir::Arg {
                name: hir::COMPLEX_MODEL,
                positional: false,
                value: hir::Value {
                    span: c.span,
                    ty: Type::Enum,
                    kind: hir::ValueKind::Expr(crate::expr::plain(
                        c.span,
                        Type::Enum,
                        ExprKind::Word(hir::COMPLEX_MODEL_SITES.to_string()),
                    )),
                },
                defaulted: true,
                from: Vec::new(),
            });
        }
        // The two models say different things about themselves: the independent-sites
        // evaluation has no junction term and no `without:`.
        let uncalibrated = if sites {
            let n = complex.copies();
            format!(
                "`{function}` of `{name}` is computed from the one declared helix alone, as \
                 {n} independent site{}: the helix is taken as fully formed or absent on \
                 each site, no junction energy enters, nothing else may pair, and the model \
                 is not calibrated against any measured complex. Use the value to compare \
                 designs and conditions, not as a yield. It is not comparable with \
                 `bound_fraction` of the paired part alone: the hairpin of the whole \
                 binding strand enters here, and both strands are finite",
                if n == 1 { "" } else { "s" }
            )
        } else {
            format!(
                "`{function}` of `{name}` is computed from the declared helices alone, with \
                 the junction energy you supplied ({}): every helix is taken as fully formed \
                 or absent, nothing else may pair, and the model is not calibrated against \
                 any measured complex. Use the value to rank candidates and to compare \
                 `without:` against the whole, not as a yield. It is not comparable with \
                 `bound_fraction` of a single helix: the hairpin of each whole strand it \
                 recruits, an initiation per strand and the junction term enter here",
                complex.junction_text
            )
        };
        self.diags.push(Diagnostic::warning(
            codes::COMPLEX_UNCALIBRATED,
            c.name.span,
            uncalibrated,
        ));
        if sites {
            let n = complex.copies();
            let then = if call.arg("then").is_some() {
                " Each `then:` step is the equilibrium at the totals divided by `dilution:`, \
                 and the value is the lowest of the steps: with the free strand washed away \
                 the equilibrium is the complex fallen apart, and whether it survives a wash \
                 is a matter of how slowly it does, which is not modelled."
            } else {
                ""
            };
            self.diags.push(Diagnostic::warning(
                codes::COMPLEX_SITES_EQUILIBRIUM,
                c.name.span,
                format!(
                    "`{function}` of `{name}` is the equilibrium of {n} identical independent \
                     site{} with both strands at their stated totals.{then} Kinetic stability \
                     (rates, lifetimes), modified nucleotides (a strand is scored as DNA) and \
                     a strand that bridges two sites or two carriers are not modelled",
                    if n == 1 { "" } else { "s" }
                ),
            ));
        }
    }

    /// The rules of a complex measurement that is evaluated as identical independent sites
    /// with both strands finite (`upl.md` 23.5): whether this one is, and if so that the
    /// complex has the form, that its steps and dilution can be used, and that every strand
    /// has a concentration. `None` after an error.
    fn complex_sites(
        &mut self,
        call: &hir::Call,
        c: &ast::Call,
        complex: &hir::Complex,
        span: Span,
    ) -> Option<bool> {
        let function = call.name;
        let name = complex.name.as_str();
        let conditions_of = |v: &hir::Value| match v.expr().map(|e| &e.kind) {
            Some(ExprKind::Ref {
                decl: DeclRef::Conditions(ci),
                name,
            }) => Some((*ci, name.clone())),
            _ => None,
        };
        let at = call.arg("at").and_then(|a| conditions_of(&a.value));
        // The strands the conditions of `at:` give a concentration of their own.
        let listed: Vec<String> = at
            .as_ref()
            .and_then(|(ci, _)| self.conditions[*ci].call.arg("strands"))
            .map_or(Vec::new(), |a| match &a.value.kind {
                hir::ValueKind::Map(entries) => entries.iter().map(|(k, _)| k.clone()).collect(),
                _ => Vec::new(),
            });
        let has_map = at
            .as_ref()
            .is_some_and(|(ci, _)| self.conditions[*ci].call.arg("strands").is_some());
        let has_probe = at
            .as_ref()
            .is_some_and(|(ci, _)| self.conditions[*ci].call.arg("probe").is_some());
        let named: Vec<&str> = complex
            .strands
            .iter()
            .filter(|s| listed.contains(&s.name))
            .map(|s| s.name.as_str())
            .collect();
        let then = call.arg("then");
        let dilution = call.arg("dilution");
        let copies = complex.copies();
        if function == "complex_dg" {
            if copies > 1 {
                let copied = complex.strands.iter().find(|s| s.copies > 1)?;
                self.error(
                    codes::COMPLEX_COPIES,
                    span,
                    format!(
                        "`complex_dg` is not defined for `{name}`, which has `{}`: the \
                         complex is {copies} independent sites and has no single free \
                         energy. One site is `duplex_dg` of the paired part; how full the \
                         sites are is `complex_occupancy({name}, at: CONDITIONS)`",
                        copied.text()
                    ),
                );
                return None;
            }
            return Some(false);
        }
        let why = if function == "complex_occupancy" {
            Some("`complex_occupancy` is the occupancy of one site".to_string())
        } else if copies > 1 {
            None // The declaration was checked to have the form.
        } else if then.is_some() || dilution.is_some() {
            Some("`then:` and `dilution:` follow a complex of identical sites".to_string())
        } else if !named.is_empty() {
            let (_, cname) = at.as_ref()?;
            Some(format!(
                "conditions `{cname}` give `{}` a concentration of its own (`strands:`), and \
                 a complex with one is evaluated with both strands finite",
                named.join("`, `")
            ))
        } else {
            // The evaluation of section 23.2: one concentration, the anchor scarce.
            if has_map && !has_probe {
                let (ci, cname) = at.as_ref()?;
                self.error(
                    codes::CONDITIONS_FIELD,
                    call.arg("at").map_or(span, |a| a.value.span),
                    format!(
                        "`{function}` reads `probe`, which conditions `{cname}` do not \
                         declare: their `strands:` names no strand of `{name}`"
                    ),
                );
                let decl_span = self.conditions[*ci].span;
                self.label(decl_span, format!("`{cname}` has no `probe`"));
                return None;
            }
            return Some(false);
        };
        let before = self.diags.len();
        if !complex.is_sites() {
            let why = why.unwrap_or_default();
            let has_target = complex.has_target();
            self.error(
                codes::COMPLEX_NOT_SITES,
                span,
                format!(
                    "{why}, and that is defined for one helix between two oligos (identical \
                     independent sites); `{name}` has {} strands and {} helices{}. For a \
                     complex of more strands every strand but the first is at the one \
                     `probe` concentration and nothing is followed through later steps \
                     (`upl.md` 23.2): measure it at conditions whose `strands:` names none \
                     of its strands, without `then:`",
                    complex.strands.len(),
                    complex.helices.len(),
                    if has_target {
                        ", and the target, which has no concentration in this model, is one \
                         of them"
                    } else {
                        ""
                    }
                ),
            );
            return None;
        }
        // Later steps and the dilution before them.
        match (then, dilution) {
            (None, Some(d)) => self.error(
                codes::COMPLEX_THEN,
                d.value.span,
                "`dilution:` is the dilution before the steps of `then:`, and there is no \
                 `then:`. A complex diluted at the conditions it was assembled at is `then: \
                 [THE_SAME_CONDITIONS], dilution: d`",
            ),
            (Some(t), _) if t.value.list().is_empty() => self.error(
                codes::COMPLEX_THEN,
                t.value.span,
                "`then:` lists the later steps, each the name of a `conditions` \
                 declaration; an empty list is no step",
            ),
            _ => {}
        }
        if let Some(d) = dilution {
            let constant = d.value.expr().and_then(|e| e.constant());
            if constant.is_none() && d.value.ty != Type::Error {
                self.error(
                    codes::COMPLEX_THEN,
                    d.value.span,
                    "`dilution:` is one constant factor of at least 1, e.g. `dilution: 20`",
                );
            }
        }
        // Each step declares what the helix model reads; the concentrations are those of
        // `at:`, so a step needs no `probe`.
        for step in then.map_or(&[][..], |t| t.value.list()) {
            let Some((ci, cname)) = conditions_of(step) else {
                continue;
            };
            for read in ["temperature", "sodium"] {
                if self.conditions[ci].call.arg(read).is_none() {
                    self.error(
                        codes::CONDITIONS_FIELD,
                        step.span,
                        format!(
                            "`{function}` reads `{read}` of every step of `then:`, which \
                             conditions `{cname}` do not declare"
                        ),
                    );
                    let decl_span = self.conditions[ci].span;
                    self.label(
                        decl_span,
                        format!("`{cname}` has no `{read}` and it has no default"),
                    );
                }
            }
        }
        // A concentration for each strand: its own, or `probe`.
        if !has_probe {
            if let Some((ci, cname)) = &at {
                let missing: Vec<&str> = complex
                    .strands
                    .iter()
                    .filter(|s| !listed.contains(&s.name))
                    .map(|s| s.name.as_str())
                    .collect();
                if !missing.is_empty() {
                    let arg = call.arg("at");
                    self.error(
                        codes::CONDITIONS_FIELD,
                        arg.filter(|a| !a.defaulted)
                            .map_or(c.name.span, |a| a.value.span),
                        format!(
                            "`{function}` needs a concentration for `{}`: conditions \
                             `{cname}` have no entry for it in `strands:` and no `probe`, \
                             which is what a strand without an entry is at",
                            missing.join("`, `")
                        ),
                    );
                    let decl_span = self.conditions[*ci].span;
                    self.label(decl_span, format!("`{cname}` is declared here"));
                }
            }
        }
        (self.diags.len() == before).then_some(true)
    }

    /// After the measurements: the complexes nothing measures, and the checked complexes.
    pub(crate) fn finish_complexes(&mut self) -> Vec<hir::Complex> {
        let mut out = Vec::new();
        for i in 0..self.complexes.decls.len() {
            let checked = self.ensure_complex(i).cloned();
            let id = &self.complexes.decls[i].1.name;
            if checked.is_some() && !self.complexes.used[i] {
                self.diags.push(Diagnostic::warning(
                    codes::UNUSED_COMPLEX,
                    id.span,
                    format!(
                        "complex `{}` is read by no measurement; measure it with \
                         `complex_fraction({}, at: CONDITIONS)` or `complex_dg`",
                        id.name, id.name
                    ),
                ));
            }
            out.extend(checked);
        }
        out
    }
}

/// The groups of strands the helices connect, each ascending, without the strand `without`.
fn components(strands: usize, helices: &[hir::Helix], without: Option<usize>) -> Vec<Vec<usize>> {
    let mut group: Vec<usize> = (0..strands).collect();
    fn root(group: &[usize], mut i: usize) -> usize {
        while group[i] != i {
            i = group[i];
        }
        i
    }
    for h in helices {
        let (a, b) = (h.a.strand, h.b.strand);
        if without == Some(a) || without == Some(b) {
            continue;
        }
        let (ra, rb) = (root(&group, a), root(&group, b));
        if ra != rb {
            group[ra.max(rb)] = ra.min(rb);
        }
    }
    let mut out: Vec<Vec<usize>> = Vec::new();
    for s in (0..strands).filter(|s| without != Some(*s)) {
        let r = root(&group, s);
        match out.iter_mut().find(|g| g[0] == r) {
            Some(g) => g.push(s),
            None => out.push(vec![s]),
        }
    }
    out
}

/// The junctions of a set of helices: helix ends that meet on a strand with no piece
/// between them, grouped. A helix has two ends; at each, one side has its 5' end and the
/// other its 3' end.
pub fn junctions(helices: &[hir::Helix]) -> Vec<hir::Junction> {
    // End 2h is where side `a` of helix h has its 5' end (and `b` its 3' end); end 2h + 1
    // is where `a` has its 3' end.
    let n = helices.len() * 2;
    let mut group: Vec<usize> = (0..n).collect();
    fn root(group: &[usize], mut i: usize) -> usize {
        while group[i] != i {
            i = group[i];
        }
        i
    }
    let mut edges = vec![0usize; n];
    // (strand, piece boundary) -> the end of the helix whose side stops there (3' end of
    // the side) and the one whose side starts there (5' end).
    let mut stops: HashMap<(usize, usize), usize> = HashMap::new();
    let mut starts: HashMap<(usize, usize), usize> = HashMap::new();
    for (h, helix) in helices.iter().enumerate() {
        starts.insert((helix.a.strand, helix.a.pieces.0), 2 * h);
        stops.insert((helix.a.strand, helix.a.pieces.1), 2 * h + 1);
        starts.insert((helix.b.strand, helix.b.pieces.0), 2 * h + 1);
        stops.insert((helix.b.strand, helix.b.pieces.1), 2 * h);
    }
    let mut pairs: Vec<(usize, usize)> = stops
        .iter()
        .filter_map(|(at, e)| starts.get(at).map(|f| (*e, *f)))
        .collect();
    pairs.sort_unstable();
    let mut links: Vec<(usize, usize)> = Vec::new();
    for (e, f) in pairs {
        let (re, rf) = (root(&group, e), root(&group, f));
        if re != rf {
            group[re.max(rf)] = re.min(rf);
        }
        links.push((e, f));
    }
    for (e, _) in &links {
        edges[root(&group, *e)] += 1;
    }
    let mut out = Vec::new();
    for (r, links_of) in edges.iter().enumerate() {
        if root(&group, r) != r {
            continue;
        }
        let ends: Vec<usize> = (0..n).filter(|e| root(&group, *e) == r).collect();
        if ends.len() < 2 {
            continue;
        }
        let mut members: Vec<usize> = ends.iter().map(|e| e / 2).collect();
        members.dedup();
        out.push(hir::Junction {
            helices: members,
            closed: *links_of >= ends.len(),
        });
    }
    out
}
