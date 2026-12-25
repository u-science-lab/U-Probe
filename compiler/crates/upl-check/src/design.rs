//! Design-level oligos (`upl.md` 21): `oligo NAME per design | per target | per row of TABLE`.
//!
//! Such an oligo is built once per design, per target or per table row, never per candidate.
//! The expressions are checked like any other (`expr.rs`); this module decides, once every
//! part, oligo and measurement is checked, what each of them may read at its level, which
//! measurements and requirements are design-level, and which parts belong to the
//! design-level table alone. Nothing here runs for a protocol without a `per` clause, except
//! the report of the table reads that were held back (`Checker::table_read`).

use std::collections::HashSet;

use upl_syntax::ast;
use upl_syntax::Span;

use crate::check::{Checker, Slot};
use crate::codes;
use crate::hir::{self, DeclRef, ExprKind, Per, ValueKind};

/// The measurement functions that need nothing but sequences and conditions: the ones a
/// design-level oligo can be measured with (`upl.md` 21.4). Of the thermodynamic ones these
/// are all that read no subject and no reference.
pub const MEASURES: &[&str] = &[
    "gc",
    "base_fraction",
    "length",
    "max_homopolymer",
    "max_window_count",
    "tm",
    "fold",
    "rna_dna_dg37",
    "self_match",
    "matches",
    "hairpin_dg",
    "dimer_dg",
    "duplex_dg",
    "bound_fraction",
];

/// Who read a table column of a table some target does not bind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Owner {
    Decl(DeclRef),
    Require(usize),
    Other,
}

#[derive(Default)]
pub(crate) struct Design {
    /// The protocol declares a design-level oligo.
    pub active: bool,
    /// Reads of a table that some target does not bind, held until the levels are known: a
    /// row-level oligo reads its table without any target binding it.
    pub pending: Vec<(usize, Span, Owner)>,
    pub flushed: bool,
    /// The `require` being checked.
    pub current_require: Option<usize>,
    /// The oligo whose `modify` is being checked, and the table columns its record reads
    /// (the name of a modification from a `text` column): (oligo, table, place).
    pub current_modify: Option<usize>,
    pub modify_reads: Vec<(usize, usize, Span)>,
    /// The level of each sequence that is a design-level oligo.
    per: Vec<Option<Per>>,
    /// The design-level oligo each measurement belongs to.
    of: Vec<Option<usize>>,
    /// Per part: the levels of the design-level oligos and measurements that read it.
    readers: Vec<Vec<Per>>,
    /// Parts only design-level declarations read.
    design_only: Vec<bool>,
    /// The level of each design-level `require`.
    requires: Vec<Option<Per>>,
}

impl Design {
    /// Whether measurement `i` is design-level (not a column of the probe table).
    pub fn is_measure(&self, i: usize) -> bool {
        self.of.get(i).copied().flatten().is_some()
    }
}

/// What an expression reads, directly.
#[derive(Default, Clone)]
struct Reads {
    site: Option<Span>,
    index: Option<Span>,
    cells: Vec<(usize, Span)>,
    seqs: Vec<(usize, Span)>,
    measures: Vec<(usize, Span)>,
}

fn scan_expr(e: &hir::Expr, out: &mut Reads) {
    match &e.kind {
        ExprKind::Site | ExprKind::SitePart(..) => {
            out.site.get_or_insert(e.span);
        }
        ExprKind::Index => {
            out.index.get_or_insert(e.span);
        }
        ExprKind::Cell { table, .. } => out.cells.push((*table, e.span)),
        ExprKind::Ref { decl, .. } => match decl {
            DeclRef::Sequence(i) => out.seqs.push((*i, e.span)),
            DeclRef::Measure(i) => out.measures.push((*i, e.span)),
            _ => {}
        },
        ExprKind::Call(c) => scan_call(c, out),
        ExprKind::Neg(a) => scan_expr(a, out),
        ExprKind::Add(a, b) => {
            scan_expr(a, out);
            scan_expr(b, out);
        }
        ExprKind::Element(base, _) => scan_expr(base, out),
        ExprKind::Slice(base, a, b) => {
            scan_expr(base, out);
            for p in [a, b] {
                if let hir::Pos::Cell { table, .. } = p {
                    out.cells.push((*table, e.span));
                }
            }
        }
        ExprKind::If(c, a, b) => {
            scan_cond(c, out);
            scan_expr(a, out);
            scan_expr(b, out);
        }
        _ => {}
    }
}

fn scan_value(v: &hir::Value, out: &mut Reads) {
    match &v.kind {
        ValueKind::Expr(e) => scan_expr(e, out),
        ValueKind::Range(a, b) => {
            scan_expr(a, out);
            scan_expr(b, out);
        }
        ValueKind::SortKey { measure, .. } => out.measures.push((*measure, v.span)),
        ValueKind::List(items) => items.iter().for_each(|i| scan_value(i, out)),
        ValueKind::Map(entries) => entries.iter().for_each(|(_, i)| scan_value(i, out)),
        ValueKind::PartSpec { .. } => {}
        ValueKind::Arith(a) => a.each_expr(&mut |e| scan_expr(e, out)),
    }
}

fn scan_call(c: &hir::Call, out: &mut Reads) {
    c.args.iter().for_each(|a| scan_value(&a.value, out));
}

fn scan_cond(c: &hir::Cond, out: &mut Reads) {
    c.each_expr(&mut |e| scan_expr(e, out));
}

/// One read reached from a declaration: `at` is where the declaration itself reads (the
/// name of a part when the read is inside that part), `inner` where the read is.
#[derive(Clone, Copy)]
struct Via {
    at: Span,
    inner: Option<Span>,
}

/// Everything a declaration reads, the parts it reads written out; design-level oligos are
/// not followed (each is checked at its own level).
#[derive(Default)]
struct Closure {
    site: Option<Via>,
    index: Option<Via>,
    cells: Vec<(usize, Via)>,
    /// Design-level oligos, in reading order.
    oligos: Vec<(usize, Via)>,
    measures: Vec<(usize, Via)>,
    /// The parts read, directly or through a part.
    parts: Vec<usize>,
}

impl<'a> Checker<'a> {
    fn seq_done(&self, i: usize) -> Option<&hir::Sequence> {
        match self.seqs.get(i) {
            Some(Slot::Done(s)) => Some(s),
            _ => None,
        }
    }

    fn measure_done(&self, i: usize) -> Option<&hir::Measure> {
        match self.measures.get(i) {
            Some(Slot::Done(m)) => Some(m),
            _ => None,
        }
    }

    fn level_text(&self, per: Per) -> String {
        match per {
            Per::Design => "once for the design".into(),
            Per::Target => "once per target".into(),
            Per::Row(t) => format!("once per row of `{}`", self.tables[t].name),
        }
    }

    fn closure_of(&self, direct: &Reads) -> Closure {
        let mut out = Closure::default();
        let mut seen = HashSet::new();
        self.close(direct, None, &mut out, &mut seen);
        out
    }

    fn close(&self, reads: &Reads, at: Option<Span>, out: &mut Closure, seen: &mut HashSet<usize>) {
        let via = |span: Span| match at {
            Some(at) => Via {
                at,
                inner: Some(span),
            },
            None => Via {
                at: span,
                inner: None,
            },
        };
        if let Some(span) = reads.site {
            out.site.get_or_insert(via(span));
        }
        if let Some(span) = reads.index {
            out.index.get_or_insert(via(span));
        }
        out.cells
            .extend(reads.cells.iter().map(|(t, s)| (*t, via(*s))));
        out.measures
            .extend(reads.measures.iter().map(|(m, s)| (*m, via(*s))));
        for &(i, span) in &reads.seqs {
            if self.design.per[i].is_some() {
                out.oligos.push((i, via(span)));
            } else if let Some(s) = self.seq_done(i) {
                if !out.parts.contains(&i) {
                    out.parts.push(i);
                }
                // A part is written out once per reader: the first path to it is reported.
                if seen.insert(i) {
                    let mut inner = Reads::default();
                    scan_expr(&s.expr, &mut inner);
                    self.close(&inner, Some(at.unwrap_or(span)), out, seen);
                }
            }
        }
    }

    /// Reports what `what` (built at `level`) reads and its level does not have. Returns
    /// whether it reads nothing of the kind.
    fn level_rules(&mut self, what: &str, level: Per, c: &Closure, measures: bool) -> bool {
        let before = self.diags.len();
        let built = self.level_text(level);
        if let Some(v) = c.site {
            self.error(
                codes::DESIGN_READS_WINDOW,
                v.at,
                format!(
                    "{what} is built {built}, not per candidate: it cannot read `site` or a \
                     part built from it"
                ),
            );
            if let Some(inner) = v.inner {
                self.label(inner, "`site` is read here");
            }
        }
        if let Some(v) = c.index {
            self.error(
                codes::DESIGN_READS_INDEX,
                v.at,
                format!(
                    "{what} is built {built}: `index` numbers the units of a target and has \
                     no value here"
                ),
            );
            if let Some(inner) = v.inner {
                self.label(inner, "`index` is read here");
            }
        }
        if !measures {
            if let Some(&(m, v)) = c.measures.first() {
                let name = self
                    .measure_done(m)
                    .map_or(String::new(), |m| m.name.clone());
                self.error(
                    codes::DESIGN_READS_WINDOW,
                    v.at,
                    format!(
                        "{what} is built {built}, not per candidate: it cannot read the \
                         measurement `{name}`; a condition here compares constant ints"
                    ),
                );
                if let Some(inner) = v.inner {
                    self.label(inner, format!("`{name}` is read here"));
                }
            }
        }
        if let Some(&(t, v)) = c.cells.iter().find(|(t, _)| !level.has_table(*t)) {
            let table = self.tables[t].name.clone();
            let hint = match level {
                Per::Design => format!(
                    "a column of `{table}` has a value per row; declare the oligo `per row \
                     of {table}` or `per target`"
                ),
                _ => format!("it reads the columns of its own table, not of `{table}`"),
            };
            self.error(
                codes::DESIGN_LEVEL_READ,
                v.at,
                format!("{what} is built {built}: {hint}"),
            );
            if let Some(inner) = v.inner {
                self.label(inner, format!("table `{table}` is read here"));
            }
        }
        for &(o, v) in &c.oligos {
            let Some(other) = self.design.per[o] else {
                continue;
            };
            if level.may_read(other) {
                // The row a target binds: every target has to bind one (check 15).
                if let (Per::Target, Per::Row(t)) = (level, other) {
                    self.design.pending.push((t, v.at, Owner::Other));
                }
                continue;
            }
            let name = self.seq_done(o).map_or(String::new(), |s| s.name.clone());
            let theirs = self.level_text(other);
            self.error(
                codes::DESIGN_LEVEL_READ,
                v.at,
                format!(
                    "{what} is built {built} and cannot read `{name}`, which is built {theirs}"
                ),
            );
            if let Some(inner) = v.inner {
                self.label(inner, format!("`{name}` is read here"));
            }
            break;
        }
        self.diags.len() == before
    }

    /// After every part, oligo and measurement is checked: the level of each design-level
    /// oligo and of each measurement of one.
    pub(crate) fn design_levels(&mut self) {
        let n = self.a_seqs.len();
        self.design.per = vec![None; n];
        self.design.of = vec![None; self.a_measures.len()];
        self.design.readers = vec![Vec::new(); n];
        self.design.design_only = vec![false; n];
        for i in 0..n {
            let Some(per) = &self.a_seqs[i].1.per else {
                continue;
            };
            let level = match &per.level {
                ast::PerLevel::Design => Per::Design,
                ast::PerLevel::Target => Per::Target,
                ast::PerLevel::Row(table) => match self.names.get(table.name.as_str()).copied() {
                    Some((DeclRef::Table(t), _)) => {
                        self.used.insert(DeclRef::Table(t));
                        Per::Row(t)
                    }
                    Some((d, span)) => {
                        let what = self.describe(d);
                        self.error(
                            codes::WRONG_NAME_KIND,
                            table.span,
                            format!("`per row of` names a table, but `{}` is {what}", table.name),
                        );
                        self.label(span, "declared here");
                        Per::Target
                    }
                    None => {
                        let names = self.decl_names(|d| matches!(d, DeclRef::Table(_)));
                        self.unknown(
                            codes::UNKNOWN_NAME,
                            table.span,
                            "table",
                            &table.name,
                            &names,
                            false,
                        );
                        Per::Target
                    }
                },
            };
            self.design.per[i] = Some(level);
            self.design.active = true;
        }
        if !self.design.active {
            return;
        }
        for i in 0..n {
            let Some(level) = self.design.per[i] else {
                continue;
            };
            let Some(s) = self.seq_done(i) else {
                continue;
            };
            let name = s.name.clone();
            let mut direct = Reads::default();
            scan_expr(&s.expr, &mut direct);
            let c = self.closure_of(&direct);
            self.level_rules(&format!("oligo `{name}`"), level, &c, false);
            for &p in &c.parts {
                self.design.readers[p].push(level);
            }
            if let Some(Slot::Done(s)) = self.seqs.get_mut(i) {
                s.per = Some(level);
            }
        }
        for i in 0..self.a_measures.len() {
            let Some(m) = self.measure_done(i) else {
                continue;
            };
            let (name, function, external) = (m.name.clone(), m.call.name, m.call.is_external());
            let ast_measure = self.a_measures[i].1;
            let function_span = ast_measure
                .call()
                .map_or(ast_measure.body.span, |c| c.name.span);
            let mut direct = Reads::default();
            scan_call(&m.call, &mut direct);
            let c = self.closure_of(&direct);
            let Some(&(of, _)) = c.oligos.first() else {
                continue;
            };
            // A measurement of a candidate may read a design-level oligo as it reads a part.
            if c.site.is_some() || c.index.is_some() || !c.measures.is_empty() {
                continue;
            }
            let level = self.design.per[of].unwrap_or(Per::Design);
            let oligo = self.seq_done(of).map_or(String::new(), |s| s.name.clone());
            if external || !MEASURES.contains(&function) {
                self.error(
                    codes::DESIGN_MEASURE_FUNCTION,
                    function_span,
                    format!(
                        "`{name}` measures the design-level oligo `{oligo}` and nothing of a \
                         candidate, but `{function}` is not available for one in this version; \
                         a design-level oligo is measured with the functions that read only \
                         sequences and conditions: {}",
                        MEASURES.join(", ")
                    ),
                );
            }
            let what = format!("measurement `{name}` of the design-level oligo `{oligo}`");
            self.level_rules(&what, level, &c, true);
            for &p in &c.parts {
                self.design.readers[p].push(level);
            }
            self.design.of[i] = Some(of);
            // Reported in the design-level table, read by a `require` or not.
            self.used.insert(DeclRef::Measure(i));
            if let Some(Slot::Done(m)) = self.measures.get_mut(i) {
                m.of = Some(of);
            }
        }
    }

    /// After `require`, `select`, `emit` and `summary`: where design-level names are used,
    /// which parts belong to the design-level table alone, and the table reads held back.
    pub(crate) fn design_uses(
        &mut self,
        requires: &mut [hir::Require],
        select: Option<&[hir::Step]>,
        summary: &hir::Call,
    ) {
        if !self.design.active {
            self.flush_unbound();
            return;
        }
        // The record of a `modify` is a constant of each instance: it reads the columns
        // the level of its oligo has.
        for (oligo, table, span) in std::mem::take(&mut self.design.modify_reads) {
            let Some(level) = self.design.per.get(oligo).copied().flatten() else {
                continue;
            };
            if level.has_table(table) {
                continue;
            }
            let name = self
                .seq_done(oligo)
                .map_or(String::new(), |s| s.name.clone());
            let built = self.level_text(level);
            let table = self.tables[table].name.clone();
            let hint = match level {
                Per::Design => format!(
                    "a column of `{table}` has a value per row; declare the oligo `per row \
                     of {table}` or `per target`"
                ),
                _ => format!("it reads the columns of its own table, not of `{table}`"),
            };
            self.error(
                codes::DESIGN_LEVEL_READ,
                span,
                format!("the `modify` of oligo `{name}`, which is built {built}: {hint}"),
            );
        }
        self.design.requires = vec![None; requires.len()];
        for (ri, r) in requires.iter_mut().enumerate() {
            let mut direct = Reads::default();
            scan_cond(&r.cond, &mut direct);
            let read: Vec<(usize, Span)> = direct.measures.clone();
            let design: Vec<(usize, Per)> = read
                .iter()
                .filter_map(|(m, _)| {
                    let of = self.design.of[*m]?;
                    Some((*m, self.design.per[of].unwrap_or(Per::Design)))
                })
                .collect();
            let Some(&(first, level)) = design.first() else {
                continue;
            };
            let name =
                |c: &Self, m: usize| c.measure_done(m).map_or(String::new(), |m| m.name.clone());
            if let Some((other, _)) = read.iter().find(|(m, _)| !self.design.is_measure(*m)) {
                let (a, b) = (name(self, first), name(self, *other));
                self.error(
                    codes::DESIGN_REQUIRE_MIXED,
                    r.span,
                    format!(
                        "a `require` is a filter of candidates or a check of design-level \
                         oligos, not both: `{a}` measures a design-level oligo, `{b}` a \
                         candidate; write two `require`s"
                    ),
                );
                continue;
            }
            if let Some(&(other, theirs)) = design.iter().find(|(_, l)| *l != level) {
                let (a, b) = (name(self, first), name(self, other));
                let (mine, theirs) = (self.level_text(level), self.level_text(theirs));
                self.error(
                    codes::DESIGN_REQUIRE_MIXED,
                    r.span,
                    format!(
                        "`{a}` has one value {mine} and `{b}` one {theirs}: a design-level \
                         `require` checks the oligos of one level; write two `require`s"
                    ),
                );
                continue;
            }
            let c = self.closure_of(&Reads {
                measures: Vec::new(),
                ..direct
            });
            self.level_rules("this design-level requirement", level, &c, true);
            r.design = Some(level);
            self.design.requires[ri] = Some(level);
        }

        // Where a design-level name cannot stand: anything that works on candidates.
        let mut misuse: Vec<(Span, String)> = Vec::new();
        let mut window_parts: Vec<usize> = Vec::new();
        let design_seq = |c: &Self, i: usize| c.design.per[i].is_some();
        let mut note = |c: &Self, reads: &Reads, place: &str, seqs: bool| {
            if seqs {
                for &(i, span) in &reads.seqs {
                    if design_seq(c, i) {
                        let name = c.seq_done(i).map_or(String::new(), |s| s.name.clone());
                        misuse.push((
                            span,
                            format!(
                                "{place} works on the candidates and their emitted oligos; \
                                 `{name}` is a design-level oligo"
                            ),
                        ));
                    }
                }
            }
            for &(m, span) in &reads.measures {
                if c.design.is_measure(m) {
                    let name = c.measure_done(m).map_or(String::new(), |m| m.name.clone());
                    misuse.push((
                        span,
                        format!(
                            "{place} reads measurements of candidates; `{name}` is a \
                             measurement of a design-level oligo (it may be read by a \
                             `require` of its own)"
                        ),
                    ));
                }
            }
        };
        for step in select.unwrap_or(&[]) {
            let mut reads = Reads::default();
            scan_call(&step.call, &mut reads);
            note(self, &reads, &format!("`{}`", step.call.name), true);
            window_parts.extend(reads.seqs.iter().map(|(i, _)| *i));
        }
        if !summary.args.iter().all(|a| a.defaulted) {
            let mut reads = Reads::default();
            scan_call(summary, &mut reads);
            note(self, &reads, "`summary`", true);
        }
        for i in 0..self.a_seqs.len() {
            if self.design.per[i].is_some() {
                continue;
            }
            let Some(s) = self.seq_done(i) else {
                continue;
            };
            let mut reads = Reads::default();
            scan_expr(&s.expr, &mut reads);
            note(self, &reads, "a part or oligo of a candidate", false);
            // The row the target binds.
            for &(o, span) in &reads.seqs {
                if let Some(Per::Row(t)) = self.design.per[o] {
                    self.design
                        .pending
                        .push((t, span, Owner::Decl(DeclRef::Sequence(i))));
                }
            }
        }
        for i in 0..self.a_measures.len() {
            if self.design.is_measure(i) {
                continue;
            }
            let Some(m) = self.measure_done(i) else {
                continue;
            };
            let mut reads = Reads::default();
            scan_call(&m.call, &mut reads);
            note(self, &reads, "a measurement of a candidate", false);
            window_parts.extend(reads.seqs.iter().map(|(i, _)| *i));
            for &(o, span) in &reads.seqs {
                if let Some(Per::Row(t)) = self.design.per[o] {
                    self.design.pending.push((t, span, Owner::Other));
                }
            }
        }
        for (span, message) in misuse {
            self.error(codes::DESIGN_IN_SELECTION, span, message);
        }
        if let Some(h) = self.experiment.as_ref().and_then(|e| e.hybridize.clone()) {
            for (subject, span) in h.named() {
                let Some((DeclRef::Sequence(i), _)) = self.names.get(subject.as_str()).copied()
                else {
                    continue;
                };
                window_parts.push(i);
                if self.design.per[i].is_some() {
                    self.error(
                        codes::DESIGN_IN_SELECTION,
                        *span,
                        format!(
                            "`hybridize` names what binds the target in a candidate; \
                             `{subject}` is a design-level oligo"
                        ),
                    );
                }
            }
        }

        // Parts that only design-level declarations read are not columns of the probe table.
        let n = self.a_seqs.len();
        let mut window = vec![false; n];
        for i in window_parts {
            window[i] = true;
        }
        for (i, of_candidates) in window.iter_mut().enumerate() {
            // An emitted oligo, or a part nothing design-level reads.
            if self.design.per[i].is_none()
                && (self.is_oligo(i) || self.design.readers[i].is_empty())
            {
                *of_candidates = true;
            }
        }
        loop {
            let mut changed = false;
            for i in 0..n {
                if !window[i] || self.design.per[i].is_some() {
                    continue;
                }
                let Some(s) = self.seq_done(i) else {
                    continue;
                };
                let mut reads = Reads::default();
                scan_expr(&s.expr, &mut reads);
                for (j, _) in reads.seqs {
                    if !window[j] && self.design.per[j].is_none() {
                        window[j] = true;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        for (i, of_candidates) in window.iter().enumerate() {
            let only = !of_candidates && self.design.per[i].is_none();
            self.design.design_only[i] = only;
            if let Some(Slot::Done(s)) = self.seqs.get_mut(i) {
                s.design_only = only;
            }
        }

        // An oligo declared per target or per row whose instances are all the same.
        for i in 0..n {
            let Some(level) = self.design.per[i].filter(|l| *l != Per::Design) else {
                continue;
            };
            let Some(s) = self.seq_done(i) else {
                continue;
            };
            let name = s.name.clone();
            let mut direct = Reads::default();
            scan_expr(&s.expr, &mut direct);
            let c = self.closure_of(&direct);
            let varies = c.cells.iter().any(|(t, _)| level.has_table(*t))
                || c.oligos
                    .iter()
                    .any(|(o, _)| self.design.per[*o] != Some(Per::Design));
            if !varies {
                let Some(per) = &self.a_seqs[i].1.per else {
                    continue;
                };
                let (span, written) = (per.span, per.text());
                let what = match level {
                    Per::Row(t) => format!("no column of `{}`", self.tables[t].name),
                    _ => "no table column".to_string(),
                };
                self.diags.push(
                    upl_syntax::Diagnostic::warning(
                        codes::DESIGN_LEVEL_CONSTANT,
                        span,
                        format!(
                            "oligo `{name}` is declared `{written}` but reads {what}: every \
                             instance is the same sequence; declare it `per design`"
                        ),
                    )
                    .with_fix(span, "per design"),
                );
            }
        }
        self.flush_unbound();
    }

    /// Reports the table reads held back (check 15), except those of a declaration that is
    /// built per row of that table.
    pub(crate) fn flush_unbound(&mut self) {
        self.design.flushed = true;
        for (table, span, owner) in std::mem::take(&mut self.design.pending) {
            let level = |c: &Self, i: usize| c.design.per.get(i).copied().flatten();
            // A level other than `target` reads no row through a target: its own table is
            // read row by row, any other table is an error of its own (`E0564`).
            let excused = match owner {
                Owner::Decl(DeclRef::Sequence(i)) => match level(self, i) {
                    Some(l) => l != Per::Target,
                    None => {
                        self.design.design_only.get(i).copied().unwrap_or(false)
                            && !self.design.readers[i].contains(&Per::Target)
                    }
                },
                Owner::Decl(DeclRef::Measure(m)) => self
                    .design
                    .of
                    .get(m)
                    .copied()
                    .flatten()
                    .and_then(|of| level(self, of))
                    .is_some_and(|l| l != Per::Target),
                Owner::Require(r) => self
                    .design
                    .requires
                    .get(r)
                    .copied()
                    .flatten()
                    .is_some_and(|l| l != Per::Target),
                _ => false,
            };
            if !excused {
                self.report_unbound(table, span);
            }
        }
    }
}
