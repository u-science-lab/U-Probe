//! The expression tables of the `sample` declarations, looked at when the protocol file is
//! read (`upl.md` 13, check 51): a missing file is `E0518`, a file without the named `ids`
//! and `value` columns or with a non-numeric value column is `E0519`, at the `file:`
//! argument. The file is found as `run` finds it (a relative path is relative to the
//! directory of the protocol file) and read by the reader of the executor
//! (`upl_ref::read_expression_table`), so a table that passes here is not refused with
//! `E0754` for its form at run time. What needs the annotation of the reference (whether the
//! identifiers are those of its genes or transcripts) stays a run-time check.
//!
//! Only a UPL file on disk is looked at: text without a path (`load_text`), a YAML protocol
//! and a sample that comes from an imported library are left to `run`.

use crate::{Format, Source};
use std::path::Path;
use upl_check::codes;
use upl_check::hir::{ExprKind, Value};
use upl_ref::TableFault;
use upl_syntax::Diagnostic;

fn string(value: &Value) -> Option<&str> {
    match &value.expr()?.kind {
        ExprKind::Str(s) => Some(s),
        _ => None,
    }
}

pub(crate) fn attach(source: &mut Source, path: &Path) {
    if source.format != Format::Upl {
        return;
    }
    let Some(protocol) = source.protocol() else {
        return;
    };
    let base = path.parent();
    let mut found = Vec::new();
    for sample in &protocol.samples {
        let Some(arg) = sample.call.arg("file") else {
            continue;
        };
        let Some(file) = string(&arg.value) else {
            continue;
        };
        // The argument is written in this file (not in an imported one).
        let span = arg.value.span;
        if !source
            .text
            .get(span.start..span.end)
            .is_some_and(|written| written.contains(file) && written.starts_with('"'))
        {
            continue;
        }
        let ids: Vec<String> = sample
            .call
            .arg("ids")
            .map(|a| {
                a.value
                    .list()
                    .iter()
                    .filter_map(string)
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
        let Some(value) = sample.call.arg("value").and_then(|a| string(&a.value)) else {
            continue;
        };
        let full = match base {
            Some(b) if !Path::new(file).is_absolute() => b.join(file),
            _ => Path::new(file).to_path_buf(),
        };
        match upl_ref::read_expression_table(&full, file, &ids, value) {
            Ok(_) => {}
            Err(TableFault::Missing(_)) => found.push(Diagnostic::error(
                codes::SAMPLE_FILE_MISSING,
                span,
                format!(
                    "sample `{}`: there is no file {} (a relative path is relative to the \
                     directory of the protocol file)",
                    sample.name,
                    full.display()
                ),
            )),
            Err(TableFault::Format(message)) => found.push(Diagnostic::error(
                codes::SAMPLE_FILE_FORMAT,
                span,
                format!("sample `{}`: {message}", sample.name),
            )),
        }
    }
    if found.is_empty() {
        return;
    }
    if let Some(analysis) = &mut source.analysis {
        analysis.diagnostics.append(&mut found);
        analysis
            .diagnostics
            .sort_by_key(|d| (d.span.start, d.span.end));
        analysis.protocol = None;
    }
}
