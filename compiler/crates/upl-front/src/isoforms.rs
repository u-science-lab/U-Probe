//! `isoform_coverage` against the oligos it has to evaluate, looked at when a UPL protocol
//! file is read (`upl.md` 13, check 48). The step reads, per emitted oligo, which window
//! parts the oligo reverse-complements; an oligo it cannot read makes it report
//! `insufficient_data` for every target at run time. Whether it can is a property of the
//! plan, so the protocol is lowered here and asked with the executor's own function
//! (`upl_exec::optimise::isoform_binding`): what `check` says is what `run` does.
//!
//! With a `transcript` target this is an error (`E0538`), and `rc` of a concatenation of
//! whole window parts is read as the parts (`upl.md` D94). Without one it is a warning
//! (`W0021`): U-Probe 0.7.0 runs such a protocol and reports `insufficient_data`
//! (`python-behaviours.md` 43), and a protocol of gene targets keeps that result. A YAML
//! protocol is not looked at: it has the 0.7.0 behaviour by definition.

use crate::{Format, Source};
use upl_check::codes;
use upl_check::hir::TargetKind;
use upl_syntax::Diagnostic;

pub(crate) fn attach(source: &mut Source) {
    if source.format != Format::Upl {
        return;
    }
    let Some(protocol) = source.protocol() else {
        return;
    };
    let Some(step) = protocol
        .select
        .iter()
        .flatten()
        .find(|s| s.call.external.is_none() && s.call.name == "isoform_coverage")
    else {
        return;
    };
    let passes = source.passes(false);
    let Ok(plan) = upl_plan::compile(protocol, passes.as_deref()) else {
        return;
    };
    let Err(reason) = upl_exec::optimise::isoform_binding(&plan) else {
        return;
    };
    let strict = protocol
        .targets
        .iter()
        .any(|t| t.kind == TargetKind::Transcript);
    // With a transcript target `rc` of a concatenation of whole parts is read (`upl.md`
    // D94); the 0.7.0 reading, kept for gene targets, wants the parts one by one.
    let not_read = if strict {
        "a slice or `reverse` of the window, and `rc` of a concatenation that holds anything \
         but whole window parts, is not read"
    } else {
        "a slice, `reverse` or `rc` of a concatenation of the window is not read (write \
         `rc(site.b) + rc(site.a)` for `rc(site.a + site.b)`)"
    };
    let message = format!(
        "`isoform_coverage` cannot evaluate the emitted oligos: {reason}. It reads which \
         window parts an oligo reverse-complements, written as `rc(site)` or `rc(site.PART)` \
         operands of the oligo (directly or through a `part`); every emitted oligo needs one, \
         and {not_read}"
    );
    let span = step.call.span;
    let diagnostic = if strict {
        Diagnostic::error(codes::ISOFORM_OLIGO, span, message)
    } else {
        Diagnostic::warning(
            codes::ISOFORM_OLIGO_NOTE,
            span,
            format!("{message}; the run will report `insufficient_data` for every target"),
        )
    };
    if let Some(analysis) = &mut source.analysis {
        analysis.diagnostics.push(diagnostic);
        analysis
            .diagnostics
            .sort_by_key(|d| (d.span.start, d.span.end));
        if strict {
            analysis.protocol = None;
        }
    }
}
