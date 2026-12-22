//! The `experiment` block (`upl.md` section 18) and the rules of the thermodynamic
//! measurements and steps that read it (`spec/thermo.md` 11).
//!
//! The block is resolved once. A thermodynamic call that leaves out `at:`, `target:` or
//! `wash:` (`dimer_limit`: `oligos:`) gets them from the block as defaulted arguments, so the
//! plan, the executor and the lock see fully resolved calls and a single salt policy for the protocol.

use crate::builtins::{self, Param, Sig};
use crate::check::Checker;
use crate::codes;
use crate::hir::{self, DeclRef};
use upl_syntax::ast::{self, ExperimentItemKind};
use upl_syntax::{Diagnostic, Span};

/// The resolved `experiment` block.
#[derive(Debug, Clone, Default)]
pub(crate) struct Experiment {
    pub legacy_salt: bool,
    /// `target rna|dna|cdna`, with the span of the word.
    pub target: Option<(String, Span)>,
    /// `hybridize SUBJECT at CONDITIONS`: the subject (an oligo or part name, or `probes`),
    /// the conditions and the span of the line.
    pub hybridize: Option<(String, String, Span)>,
    /// The span of the subject of `hybridize`.
    pub hybridized: Option<Span>,
    /// `wash at CONDITIONS`.
    pub wash: Option<(String, Span)>,
}

/// The target type a window source implies: transcripts are RNA, the genome is DNA, a literal
/// sequence says nothing.
pub fn inferred_target(source: &str) -> Option<&'static str> {
    match source {
        "mrna" | "cds" | "utr" => Some("rna"),
        "genome" => Some("dna"),
        _ => None,
    }
}

/// Whether a window source gives spliced RNA, the only template of first-strand cDNA
/// (`target cdna`, `upl.md` 18).
pub fn spliced_source(source: &str) -> bool {
    matches!(source, "mrna" | "cds" | "utr")
}

/// The words of a target type: `rna`, `dna`, and `cdna` (the first-strand cDNA of the
/// source transcript: DNA, of the opposite sense).
pub const TARGET_WORDS: &[&str] = &["rna", "dna", "cdna"];

impl Checker<'_> {
    /// Resolves the names of the block and reports repeated lines.
    pub(crate) fn experiment(&mut self, e: &ast::Experiment) {
        let mut out = Experiment {
            ..Experiment::default()
        };
        let mut first: [Option<Span>; 4] = [None; 4];
        for item in &e.items {
            let (slot, word) = match &item.kind {
                ExperimentItemKind::SaltModel(_) => (3, "salt_model"),
                ExperimentItemKind::Target(_) => (0, "target"),
                ExperimentItemKind::Hybridize { .. } => (1, "hybridize"),
                ExperimentItemKind::Wash { .. } => (2, "wash"),
                // Checked with the codebook (`crate::encoding`).
                ExperimentItemKind::Image { .. } | ExperimentItemKind::Amplify(_) => continue,
            };
            if let Some(span) = first[slot] {
                self.error(
                    codes::EXPERIMENT_ITEM,
                    item.span,
                    format!("`{word}` is given twice in `experiment`; write it once"),
                );
                self.label(span, "first given here");
                continue;
            }
            first[slot] = Some(item.span);
            match &item.kind {
                ExperimentItemKind::SaltModel(w) => match w.name.as_str() {
                    "auto" => (),
                    "santalucia" => out.legacy_salt = true,
                    _ => self.unknown(
                        codes::SALT_MODEL,
                        w.span,
                        "value of `salt_model`",
                        &w.name,
                        &["auto", "santalucia"],
                        false,
                    ),
                },
                ExperimentItemKind::Target(w) => {
                    if TARGET_WORDS.contains(&w.name.as_str()) {
                        out.target = Some((w.name.clone(), w.span));
                    } else {
                        self.unknown(
                            codes::UNKNOWN_WORD,
                            w.span,
                            "value of `target`",
                            &w.name,
                            TARGET_WORDS,
                            false,
                        );
                    }
                }
                ExperimentItemKind::Hybridize { subject, at } => {
                    let ok_subject = subject.name == "probes" || self.subject(subject);
                    let ok_at = self.conditions_name(at);
                    if ok_subject && ok_at {
                        out.hybridize = Some((subject.name.clone(), at.name.clone(), item.span));
                        out.hybridized = Some(subject.span);
                    }
                }
                ExperimentItemKind::Wash { at } => {
                    if self.conditions_name(at) {
                        out.wash = Some((at.name.clone(), item.span));
                    }
                }
                ExperimentItemKind::Image { .. } | ExperimentItemKind::Amplify(_) => {}
            }
        }
        if let (Some(span), None) = (first[2], first[1]) {
            self.error(
                codes::EXPERIMENT_ITEM,
                span,
                "`wash` needs `hybridize NAME at CONDITIONS` in the same `experiment`: a site \
                 counts as bound when it is bound at the hybridisation and still at the wash",
            );
        }
        if let (Some((word, span)), Some(site)) = (&out.target, &self.site) {
            let source = site.source;
            if word == "cdna" {
                // First-strand cDNA is copied from the source's spliced RNA: no warning
                // there, and no meaning on another source.
                if !spliced_source(source) {
                    let span = *span;
                    self.cdna_source_error(span, "`target cdna`", source);
                }
            } else if let Some(implied) = inferred_target(source).filter(|t| t != word) {
                let hint = if word == "dna" && spliced_source(source) {
                    "; if the probes bind the reverse-transcribed first strand, write `target \
                     cdna`"
                } else {
                    ""
                };
                self.diags.push(Diagnostic::warning(
                    codes::TARGET_TYPE_SOURCE,
                    *span,
                    format!(
                        "`target {word}`, but the site source `{source}` gives {implied}: the \
                         thermodynamic measurements use the {word} parameters{hint}"
                    ),
                ));
            }
        }
        self.experiment = Some(out);
    }

    /// The subject of `hybridize`: an oligo or a part.
    fn subject(&mut self, id: &ast::Ident) -> bool {
        match self.names.get(id.name.as_str()).copied() {
            Some((d @ DeclRef::Sequence(_), _)) => {
                self.used.insert(d);
                true
            }
            Some((d, span)) => {
                let what = self.describe(d);
                self.error(
                    codes::WRONG_NAME_KIND,
                    id.span,
                    format!(
                        "`{}` is {what}; `hybridize` names an oligo or part, or `probes` (every \
                         emitted oligo)",
                        id.name
                    ),
                );
                self.label(span, "declared here");
                false
            }
            None => {
                let mut names = self.decl_names(|d| matches!(d, DeclRef::Sequence(_)));
                names.push("probes");
                self.unknown(
                    codes::UNKNOWN_NAME,
                    id.span,
                    "oligo or part",
                    &id.name,
                    &names,
                    false,
                );
                false
            }
        }
    }

    /// A conditions name of the block.
    fn conditions_name(&mut self, id: &ast::Ident) -> bool {
        match self.names.get(id.name.as_str()).copied() {
            Some((d @ DeclRef::Conditions(_), _)) => {
                self.used.insert(d);
                true
            }
            Some((d, span)) => {
                let what = self.describe(d);
                self.error(
                    codes::WRONG_NAME_KIND,
                    id.span,
                    format!(
                        "`{}` is {what}; `at` names a `conditions` declaration",
                        id.name
                    ),
                );
                self.label(span, "declared here");
                false
            }
            None => {
                let names = self.decl_names(|d| matches!(d, DeclRef::Conditions(_)));
                self.unknown(
                    codes::UNKNOWN_NAME,
                    id.span,
                    "conditions",
                    &id.name,
                    &names,
                    false,
                );
                false
            }
        }
    }

    /// `E0540`: `cdna` with a source that is not spliced RNA.
    fn cdna_source_error(&mut self, span: Span, what: &str, source: &str) {
        let why = match source {
            "genome" => "`genome()` windows are genomic DNA (`target dna`)",
            "literal" => {
                "a `literal()` window is a given sequence; state the strand the probes bind \
                 with `target rna` or `target dna`"
            }
            _ => "this source has no transcript",
        };
        self.error(
            codes::CDNA_SOURCE,
            span,
            format!(
                "{what} is the first-strand cDNA of the source transcript and needs a \
                 spliced-RNA source (`mrna()`, `cds()` or `utr()`): {why}"
            ),
        );
    }

    /// `target: cdna` written in a call of a protocol whose source is not spliced RNA
    /// (`E0540`). A defaulted `cdna` comes from the block, which has reported it.
    pub(crate) fn cdna_source_rule(&mut self, call: &hir::Call) {
        let Some(arg) = call.arg("target").filter(|a| !a.defaulted) else {
            return;
        };
        if arg.value.word() != Some("cdna") {
            return;
        }
        let Some(source) = self.site.as_ref().map(|s| s.source) else {
            return;
        };
        if !spliced_source(source) {
            self.cdna_source_error(arg.value.span, "`target: cdna`", source);
        }
    }

    /// The target type of the protocol: `target` of the block, else what the source implies.
    pub(crate) fn target_type(&self) -> Option<&'static str> {
        match self.experiment.as_ref().and_then(|e| e.target.as_ref()) {
            Some((w, _)) if w == "rna" => Some("rna"),
            Some((w, _)) if w == "cdna" => Some("cdna"),
            Some(_) => Some("dna"),
            None => self.site.as_ref().and_then(|s| inferred_target(s.source)),
        }
    }

    /// The value the `experiment` block (or the source, for `target`) gives a parameter of a
    /// thermodynamic call that the call leaves out; `None` for every other parameter.
    pub(crate) fn context_default(&self, sig: &Sig, p: &Param, args: &ast::Args) -> Option<String> {
        let contextual =
            builtins::THERMO.contains(&sig.name) || builtins::SUBJECT.contains(&sig.name);
        if !contextual || sig.params.iter().all(|q| q.name != p.name) {
            return None;
        }
        let given = |name: &str| {
            args.args
                .iter()
                .any(|a| a.name.as_ref().is_some_and(|n| n.name == name))
        };
        let e = self.experiment.as_ref();
        match p.name {
            "at" => e?.hybridize.as_ref().map(|(_, at, _)| at.clone()),
            // The wash rule belongs to the experiment's own conditions: a call that names its
            // conditions with `at:` measures there, and adds a wash only with `wash:`.
            "wash" if !given("at") => e?.wash.as_ref().map(|(at, _)| at.clone()),
            "target" => self.target_type().map(str::to_string),
            // The off-target measurements search the transcripts for an RNA target and the
            // genome for a DNA one (`spec/thermo.md` 12).
            "scope" => {
                let written = args.args.iter().find_map(|a| {
                    let named = a.name.as_ref().is_some_and(|n| n.name == "target");
                    match &a.value.kind {
                        ast::ValueKind::Expr(ast::Expr {
                            kind: ast::ExprKind::Name(w),
                            ..
                        }) if named => Some(w.as_str()),
                        _ => None,
                    }
                });
                match written.or_else(|| self.target_type())? {
                    // First-strand cDNA is copied from the transcripts.
                    "rna" | "cdna" => Some("transcriptome".into()),
                    "dna" => Some("genome".into()),
                    _ => None,
                }
            }
            "oligos" => {
                let (subject, ..) = e?.hybridize.as_ref()?;
                if subject == "probes" {
                    let names: Vec<&str> = self
                        .emit_names
                        .iter()
                        .copied()
                        .filter(|n| matches!(self.names.get(n), Some((DeclRef::Sequence(_), _))))
                        .collect();
                    (!names.is_empty()).then(|| format!("[{}]", names.join(", ")))
                } else {
                    Some(format!("[{subject}]"))
                }
            }
            _ => None,
        }
    }

    /// `target:` on `hairpin_dg` or `dimer_dg`: reported, and left out of the call.
    pub(crate) fn strip_target(&mut self, sig: &Sig, args: &ast::Args) -> Option<ast::Args> {
        if !matches!(sig.name, "hairpin_dg" | "dimer_dg") {
            return None;
        }
        let at = args
            .args
            .iter()
            .position(|a| a.name.as_ref().is_some_and(|n| n.name == "target"))?;
        let what = if sig.name == "hairpin_dg" {
            "a hairpin is one DNA strand folded on itself"
        } else {
            "a dimer is two DNA probe strands"
        };
        self.error(
            codes::TARGET_TYPE_NOT_APPLICABLE,
            args.args[at].span,
            format!(
                "`{}` takes no `target:`: {what}, always scored with the DNA/DNA parameters",
                sig.name
            ),
        );
        let mut out = args.clone();
        out.args.remove(at);
        Some(out)
    }

    /// Rules of a thermodynamic measurement or `dimer_limit` beyond its signature: its
    /// conditions (given or from the block), the fields they need, and the target type.
    pub(crate) fn thermo_rules(&mut self, call: &hir::Call, name_span: Span) {
        let name = call.name;
        if call.arg("at").is_none() {
            self.error(
                codes::MISSING_ARGUMENT,
                name_span,
                format!(
                    "`{name}` needs the argument `at:` (the name of a `conditions` \
                     declaration), or an `experiment {{ hybridize ... at CONDITIONS }}` block \
                     to take it from"
                ),
            );
        }
        let needs_target =
            matches!(name, "duplex_dg" | "bound_fraction") || builtins::OFFTARGET.contains(&name);
        if needs_target && call.arg("target").is_none() {
            let source = self.site.as_ref().map_or("", |s| s.source);
            self.error(
                codes::TARGET_TYPE_UNKNOWN,
                name_span,
                format!(
                    "`{name}` needs `target: rna` or `target: dna`: the site source `{source}` \
                     does not say which strand the probes bind; write it in the call or as \
                     `target` in `experiment {{ }}`"
                ),
            );
        }
        for field in ["at", "wash"] {
            let Some(arg) = call.arg(field) else { continue };
            let Some(hir::ExprKind::Ref {
                decl: DeclRef::Conditions(ci),
                name: cname,
            }) = arg.value.expr().map(|e| &e.kind)
            else {
                continue;
            };
            let span = if arg.defaulted {
                name_span
            } else {
                arg.value.span
            };
            for read in builtins::thermo_reads(name) {
                let declared = self.conditions[*ci].call.arg(read).is_some();
                if builtins::NO_DEFAULT_FIELDS.contains(read) && !declared {
                    let from = if arg.defaulted {
                        " (from the `experiment` block)"
                    } else {
                        ""
                    };
                    self.error(
                        codes::CONDITIONS_FIELD,
                        span,
                        format!(
                            "`{name}` reads `{read}`, which conditions `{cname}`{from} do not \
                             declare"
                        ),
                    );
                    let decl_span = self.conditions[*ci].span;
                    self.label(
                        decl_span,
                        format!("`{cname}` has no `{read}` and it has no default"),
                    );
                }
            }
        }
        if builtins::OFFTARGET.contains(&name)
            && call.word("scope") == Some("genome")
            && call.arg("expression").is_some()
        {
            let span = call.arg("expression").map_or(name_span, |a| a.value.span);
            self.error(
                codes::OFFTARGET_GENOME_EXPRESSION,
                span,
                format!(
                    "`{name}` with `scope: genome` takes no `expression:`: genome sites are not \
                     transcripts that a sample weighs; use `scope: transcriptome`"
                ),
            );
        }
        if builtins::OFFTARGET.contains(&name) && call.word("seed") == Some("one_mismatch") {
            if let Some(floor) = call
                .arg("seed_floor")
                .filter(|a| !a.defaulted)
                .and_then(|a| a.value.expr())
                .filter(|e| {
                    e.constant()
                        .is_some_and(|v| v < builtins::ONE_MISMATCH_MIN_FLOOR)
                })
            {
                self.error(
                    codes::ONE_MISMATCH_SEED_SHORT,
                    floor.span,
                    format!(
                        "`seed: one_mismatch` needs a `seed_floor` of at least 12 nt, not {}: \
                         copies of shorter stretches with a substitution occur thousands of \
                         times per seed in a transcriptome, and the recall would search most \
                         of it for every probe",
                        floor.text()
                    ),
                );
            }
        }
        if needs_target && call.word("target") == Some("rna") {
            if let Some(s) = call
                .arg("s")
                .and_then(|a| a.value.expr())
                .filter(|s| s.sense)
            {
                self.diags.push(Diagnostic::warning(
                    codes::THERMO_ON_SENSE,
                    s.span,
                    format!(
                        "`{name}` scores `{}` as the probe, but it is the sense sequence of the \
                         RNA target, which no probe binds; measure the probe-side sequence, \
                         e.g. `rc(site)`",
                        s.text()
                    ),
                ));
            }
        }
        // The same rule on first-strand cDNA, inverted: the cDNA is the reverse complement
        // of the window, so the probe side is the sense sequence.
        if needs_target && call.word("target") == Some("cdna") {
            if let Some(s) = call.arg("s").and_then(|a| a.value.expr()) {
                if self.site_side(s) == Some(Side::Antisense) {
                    self.diags.push(Diagnostic::warning(
                        codes::THERMO_ON_SENSE,
                        s.span,
                        format!(
                            "`{name}` scores `{}` as the probe, but it is the antisense \
                             sequence, a copy of the first-strand cDNA, which no probe for the \
                             cDNA binds; measure the probe-side sequence, which on cDNA is \
                             the sense sequence (`site`). For an oligo that binds the RNA \
                             itself, such as a reverse-transcription primer, write `target: \
                             rna` in the call",
                            s.text()
                        ),
                    ));
                }
            }
        }
    }

    /// The oligo that `hybridize` names pairs with the target (`W0023`, `upl.md` 18): on an
    /// RNA target its pieces of the site are reverse complements, on first-strand cDNA they
    /// are in sense. Reported only when the block names the oligo (not `probes`), the source
    /// is spliced RNA, the target type is stated or follows from the source, and every piece
    /// of the site in the oligo has the one wrong orientation.
    pub(crate) fn hybridized_strand(&mut self) {
        let Some(e) = self.experiment.as_ref() else {
            return;
        };
        let (Some((subject, ..)), Some(span)) = (e.hybridize.as_ref(), e.hybridized) else {
            return;
        };
        let Some((DeclRef::Sequence(i), decl_span)) = self.names.get(subject.as_str()).copied()
        else {
            return;
        };
        let Some(expr) = self.seq_expr(i) else {
            return;
        };
        // Only a spliced source makes the window the sense of the RNA: a genome window is
        // the + strand whatever strand the gene is on, a literal is what was given.
        if !self.site.as_ref().is_some_and(|s| spliced_source(s.source)) {
            return;
        }
        let (target, side) = (self.target_type(), self.site_side(expr));
        let subject = subject.clone();
        let message = match (target, side) {
            (Some("rna"), Some(Side::Sense)) => format!(
                "`{subject}` is hybridised to an RNA target, but every piece of the site in it \
                 is the sense sequence, a copy of the RNA, which it cannot pair with. Build \
                 the binding part from `rc(site)`; if the probes bind the reverse-transcribed \
                 first strand, state `target cdna` in `experiment`"
            ),
            (Some("cdna"), Some(Side::Antisense)) => format!(
                "`{subject}` is hybridised to first-strand cDNA, but every piece of the site \
                 in it is the reverse complement, a copy of the cDNA, which it cannot pair \
                 with. On cDNA the binding part is the sense sequence (`site`, without \
                 `rc`); if the probes bind the RNA itself, state `target rna`"
            ),
            _ => return,
        };
        self.diags.push(
            Diagnostic::warning(codes::HYBRIDIZED_STRAND, span, message)
                .with_label(decl_span, "declared here"),
        );
    }
}

/// The one orientation of the pieces of `site` in a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Sense,
    Antisense,
}
