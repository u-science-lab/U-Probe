//! Rules of the measurements against named subjects, `subject_mismatches`, `subject_dg` and
//! `subject_bound` (`compiler/spec/upl.md` 9.1), beyond their signatures: the strand of the
//! measured sequence, the target type that subjects taken from targets need, and subjects
//! that no target of the protocol has.

use crate::check::{Checker, Slot};
use crate::codes;
use crate::experiment::Side;
use crate::hir::{self, DeclRef, ExprKind, TargetKind, ValueKind};
use upl_syntax::{Diagnostic, Span};

impl hir::Call {
    /// The subject constructors of `on:` (one, or the elements of a list), in order.
    pub fn subjects(&self) -> Vec<&hir::Call> {
        let Some(on) = self.arg("on") else {
            return Vec::new();
        };
        match &on.value.kind {
            ValueKind::List(items) => items.iter().filter_map(hir::Value::call).collect(),
            _ => on.value.call().into_iter().collect(),
        }
    }
}

/// Which strands of `site` a sequence expression carries: `(sense, antisense)`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Strands {
    sense: bool,
    antisense: bool,
    /// A piece of the site whose orientation is not followed (under `reverse`, a template,
    /// an unresolved name): the expression has no one orientation.
    opaque: bool,
}

impl Strands {
    fn union(self, o: Strands) -> Strands {
        Strands {
            sense: self.sense || o.sense,
            antisense: self.antisense || o.antisense,
            opaque: self.opaque || o.opaque,
        }
    }
}

impl Checker<'_> {
    /// The pieces of `site` in `e`, by orientation: `site` and its parts are sense, `rc` of
    /// them antisense; `reverse` of a piece is neither (it pairs with nothing of the target).
    fn site_strands(&self, e: &hir::Expr, depth: usize) -> Strands {
        if depth > 64 {
            return Strands::default();
        }
        match &e.kind {
            ExprKind::Site | ExprKind::SitePart(..) => Strands {
                sense: true,
                antisense: false,
                opaque: false,
            },
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } => match self.seqs.get(*i) {
                Some(Slot::Done(s)) => self.site_strands(&s.expr, depth + 1),
                _ => Strands {
                    opaque: true,
                    ..Strands::default()
                },
            },
            ExprKind::Add(a, b) => self
                .site_strands(a, depth + 1)
                .union(self.site_strands(b, depth + 1)),
            ExprKind::Slice(base, ..) => self.site_strands(base, depth + 1),
            ExprKind::If(_, a, b) => self
                .site_strands(a, depth + 1)
                .union(self.site_strands(b, depth + 1)),
            ExprKind::Call(c) if c.name == "rc" => {
                let inner = c
                    .args
                    .first()
                    .and_then(|a| a.value.expr())
                    .map(|x| self.site_strands(x, depth + 1))
                    .unwrap_or_default();
                Strands {
                    sense: inner.antisense,
                    antisense: inner.sense,
                    opaque: inner.opaque,
                }
            }
            // Any other call over a piece of the site (`reverse`, a helper): not followed.
            ExprKind::Call(c) => {
                let inner = c
                    .args
                    .iter()
                    .filter_map(|a| a.value.expr())
                    .map(|x| self.site_strands(x, depth + 1))
                    .fold(Strands::default(), Strands::union);
                Strands {
                    sense: false,
                    antisense: false,
                    opaque: inner.sense || inner.antisense || inner.opaque,
                }
            }
            ExprKind::Element(base, _) => self.site_strands(base, depth + 1),
            ExprKind::Error => Strands {
                opaque: true,
                ..Strands::default()
            },
            _ => Strands::default(),
        }
    }

    /// The one orientation of the pieces of `site` in `e`: `None` when it has no piece of
    /// the site, pieces of both orientations, or a piece whose orientation is not followed.
    pub(crate) fn site_side(&self, e: &hir::Expr) -> Option<Side> {
        let s = self.site_strands(e, 0);
        match (s.sense, s.antisense, s.opaque) {
            (true, false, false) => Some(Side::Sense),
            (false, true, false) => Some(Side::Antisense),
            _ => None,
        }
    }

    /// The expression of the part or oligo `i`, once checked.
    pub(crate) fn seq_expr(&self, i: usize) -> Option<&hir::Expr> {
        match self.seqs.get(i) {
            Some(Slot::Done(s)) => Some(&s.expr),
            _ => None,
        }
    }

    /// Whether the subject `c` is, for the target `t`, statically without a sequence: the
    /// target itself, a target without a sibling, an empty literal or cell. `None`: known
    /// only at binding.
    pub(crate) fn subject_empty(&self, c: &hir::Call, t: usize) -> Option<bool> {
        let target = &self.targets[t];
        let gene = |x: &hir::Target| x.transcript.as_ref().map(|(_, g)| g.clone());
        match c.name {
            "target" => {
                let name = c.arg("name")?.value.expr().and_then(|e| match &e.kind {
                    ExprKind::Str(s) => Some(s.as_str()),
                    _ => None,
                })?;
                Some(target.name == name)
            }
            "sibling_targets" => {
                let own = gene(target);
                Some(
                    own.is_none()
                        || !self.targets.iter().enumerate().any(|(i, x)| {
                            i != t && x.kind == TargetKind::Transcript && gene(x) == own
                        }),
                )
            }
            "sibling_transcripts" => match target.kind {
                TargetKind::Gene | TargetKind::Transcript => None,
                _ => Some(true),
            },
            "transcript" => None,
            _ => {
                let e = c.arg("s")?.value.expr()?;
                match &e.kind {
                    ExprKind::Seq(s) => Some(s.is_empty()),
                    ExprKind::Cell { table, column, .. } => {
                        let (_, row) = target.bindings.iter().find(|(ti, _)| ti == table)?;
                        let cell = self
                            .tables
                            .get(*table)?
                            .rows
                            .get(*row)?
                            .cells
                            .get(*column)?;
                        let empty =
                            |cell: &hir::Cell| matches!(cell, hir::Cell::Seq(s) if s.is_empty());
                        Some(match cell {
                            hir::Cell::List(items) => items.iter().all(empty),
                            other => empty(other),
                        })
                    }
                    _ => None,
                }
            }
        }
    }

    /// The rules of one `subject_*` call (`upl.md` 9.1, checks 49-52).
    pub(crate) fn subject_rules(&mut self, call: &hir::Call, name_span: Span) {
        let name = call.name;
        let subjects = call.subjects();
        if subjects.is_empty() {
            // `on:` is missing or wrong: already reported.
            return;
        }
        let on_span = call.arg("on").map_or(name_span, |a| a.value.span);

        // Check 51: a transcript subject has an id.
        for c in subjects.iter().filter(|c| c.name == "transcript") {
            let Some(id) = c.arg("id").and_then(|a| a.value.expr()) else {
                continue;
            };
            if let ExprKind::Str(text) = &id.kind {
                if text.trim().is_empty() || text.trim().contains(char::is_whitespace) {
                    self.error(
                        codes::SUBJECT_ID,
                        id.span,
                        format!(
                            "the id of a transcript subject is the `transcript_id` of the \
                             annotation, a string without white space, found {}",
                            hir::quote(text)
                        ),
                    );
                }
            }
        }

        // Check 50: a subject read from a target or from the reference has a molecule type.
        let target_type = call.word("target");
        let of_targets = subjects.iter().find(|c| {
            matches!(
                c.name,
                "target" | "sibling_targets" | "transcript" | "sibling_transcripts"
            )
        });
        if let (Some(c), None) = (of_targets, target_type) {
            let source = self.site.as_ref().map_or("", |s| s.source);
            let (c_name, c_span) = (c.name, c.span);
            self.error(
                codes::TARGET_TYPE_UNKNOWN,
                c_span,
                format!(
                    "`{c_name}(...)` as a subject of `{name}` needs `target: rna` (the \
                     sequence is an RNA, read as written) or `target: dna` (a double-stranded \
                     DNA, read on both strands): the site source `{source}` does not say it; \
                     write it in the call or as `target` in `experiment {{ }}`, or give the \
                     sequence as `rna(\"...\")`, `dna(\"...\")` or `dsdna(\"...\")`"
                ),
            );
        }

        // Check 49: a sense piece of the site does not pair with a subject of the same sense.
        if let Some(s) = call.arg("s").and_then(|a| a.value.expr()) {
            let strands = self.site_strands(s, 0);
            let of_reference = |c: &&&hir::Call| {
                matches!(
                    c.name,
                    "target" | "sibling_targets" | "transcript" | "sibling_transcripts"
                )
            };
            let same_sense = subjects
                .iter()
                .find(|c| c.name == "rna" || (of_reference(c) && target_type == Some("rna")));
            // First-strand cDNA is the reverse complement of the transcript: there the
            // copy of the subject is the antisense sequence.
            let cdna = subjects
                .iter()
                .find(|c| of_reference(c) && target_type == Some("cdna"));
            if let (Some(Side::Antisense), Some(c)) = (self.site_side(s), cdna) {
                let c_text = c.text();
                let mut d = Diagnostic::error(
                    codes::SUBJECT_SENSE,
                    s.span,
                    format!(
                        "`{name}` measures `{}` as the oligo, but it is the antisense sequence \
                         of the target: with `target: cdna` the subject `{c_text}` is the \
                         first-strand cDNA, itself the reverse complement of the transcript, \
                         so the oligo is a copy of it, not its complement, and would be \
                         measured as not binding it. Measure the probe-side sequence, which \
                         on cDNA is the sense sequence",
                        s.text()
                    ),
                );
                if let ExprKind::Call(inner) = &s.kind {
                    if let (true, Some(x)) = (
                        inner.name == "rc",
                        inner.args.first().and_then(|a| a.value.expr()),
                    ) {
                        d = d.with_fix(s.span, x.text());
                    }
                }
                d = d.with_label(c.span, "a first-strand cDNA: the antisense of the target");
                self.diags.push(d);
            }
            if let (true, false, Some(c)) = (strands.sense, strands.antisense, same_sense) {
                let c_text = c.text();
                let mut d = Diagnostic::error(
                    codes::SUBJECT_SENSE,
                    s.span,
                    format!(
                        "`{name}` measures `{}` as the oligo, but it is the sense sequence of \
                         the target: it is a copy of the subject `{c_text}`, not its \
                         complement, and would be measured as not binding it. Measure the \
                         probe-side sequence",
                        s.text()
                    ),
                )
                .with_fix(s.span, format!("rc({})", s.text()));
                d = d.with_label(c.span, "an RNA of the same sense as the target");
                self.diags.push(d);
            }
        }

        // Check 52: some target has a subject.
        if !self.targets.is_empty() {
            let every_empty = (0..self.targets.len()).all(|t| {
                subjects
                    .iter()
                    .all(|c| self.subject_empty(c, t) == Some(true))
            });
            if every_empty {
                let why = match subjects.as_slice() {
                    [c] if c.name == "target" => {
                        "the named target is the only target, and a target is never its own \
                         subject"
                    }
                    [c] if c.name == "sibling_targets" => {
                        "no two `transcript` targets of the protocol state the same gene"
                    }
                    [c] if c.name == "sibling_transcripts" => {
                        "only a `gene` or `transcript` target has transcripts of its own gene"
                    }
                    _ => "each is empty, or is the candidate's own target, for every target",
                };
                self.error(
                    codes::SUBJECT_EMPTY,
                    on_span,
                    format!(
                        "`{name}` has no subject for any target of the protocol ({why}): the \
                         measurement would say of every candidate that it binds nothing"
                    ),
                );
            }
        }
    }
}

impl Checker<'_> {
    /// How many pieces of `site` the expression holds: every `site`, site part or slice of
    /// one, read through parts, slices, concatenations and `rc`; a conditional counts its
    /// larger branch. Two arms of a padlock are two pieces.
    pub(crate) fn site_pieces(&self, e: &hir::Expr) -> usize {
        self.count_pieces(e, 0)
    }

    fn count_pieces(&self, e: &hir::Expr, depth: usize) -> usize {
        if depth > 64 {
            return 0;
        }
        match &e.kind {
            ExprKind::Site | ExprKind::SitePart(..) => 1,
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } => match self.seqs.get(*i) {
                Some(Slot::Done(s)) => self.count_pieces(&s.expr, depth + 1),
                _ => 0,
            },
            ExprKind::Add(a, b) => {
                self.count_pieces(a, depth + 1) + self.count_pieces(b, depth + 1)
            }
            ExprKind::Slice(base, ..) | ExprKind::Element(base, _) => {
                self.count_pieces(base, depth + 1)
            }
            ExprKind::If(_, a, b) => self
                .count_pieces(a, depth + 1)
                .max(self.count_pieces(b, depth + 1)),
            ExprKind::Call(c) => c
                .args
                .iter()
                .filter_map(|a| a.value.expr())
                .map(|x| self.count_pieces(x, depth + 1))
                .sum(),
            _ => 0,
        }
    }

    /// Whether the expression holds a piece of `site` at all, in any orientation or under
    /// any function.
    pub(crate) fn reads_site(&self, e: &hir::Expr) -> bool {
        let s = self.site_strands(e, 0);
        s.sense || s.antisense || s.opaque
    }
}
