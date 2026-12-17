//! Diagnostics of a protocol that spans several files (`compiler/spec/import.md`).
//!
//! The file a protocol is read from has the byte offsets `0..len`. Every imported file gets
//! a range of its own behind it (`base .. base + len`), so a span alone says which file it is
//! in. The renderers here show each span in its file; with one file they print exactly what
//! [`crate::diagnostic::render_text`] and [`crate::diagnostic::to_json`] print.

use crate::diagnostic::{snippet, Diagnostic};
use crate::span::{LineIndex, Span};

/// One file of the address space.
#[derive(Debug, Clone, Copy)]
pub struct FileRef<'a> {
    /// The path shown in messages.
    pub name: &'a str,
    pub text: &'a str,
    /// The offset of the first byte of the file.
    pub base: usize,
}

struct Located<'a> {
    file: &'a FileRef<'a>,
    index: LineIndex<'a>,
    span: Span,
}

/// The file of a span (the last one that starts at or before it) and the span within it.
fn locate<'a>(files: &'a [FileRef<'a>], span: Span) -> Located<'a> {
    let file = files
        .iter()
        .filter(|f| f.base <= span.start)
        .max_by_key(|f| f.base)
        .unwrap_or(&files[0]);
    let start = span.start.saturating_sub(file.base);
    Located {
        file,
        index: LineIndex::new(file.text),
        span: Span::new(start, span.end.saturating_sub(file.base).max(start)),
    }
}

/// [`crate::diagnostic::render_text`] over several files. `files` must not be empty; the
/// first entry is the file the protocol was read from.
pub fn render_text(diagnostics: &[Diagnostic], files: &[FileRef<'_>]) -> String {
    let mut out = String::new();
    for d in diagnostics {
        let at = locate(files, d.span);
        let (line, col) = at.index.line_col(at.span.start);
        out.push_str(&format!(
            "{}[{}]: {}\n",
            d.severity.as_str(),
            d.code,
            d.message
        ));
        out.push_str(&format!("  --> {}:{line}:{col}\n", at.file.name));
        snippet(&mut out, &at.index, at.span, '^');
        for label in &d.labels {
            let at = locate(files, label.span);
            let (l, c) = at.index.line_col(at.span.start);
            out.push_str(&format!(
                "  note: {}:{l}:{c}: {}\n",
                at.file.name, label.message
            ));
            snippet(&mut out, &at.index, at.span, '-');
        }
        if let Some(fix) = &d.fix {
            let at = locate(files, fix.span);
            let (l, c) = at.index.line_col(at.span.start);
            if fix.span.is_empty() {
                out.push_str(&format!("  fix: insert `{}` at {l}:{c}\n", fix.replacement));
            } else if fix.replacement.is_empty() {
                out.push_str(&format!("  fix: delete the text at {l}:{c}\n"));
            } else {
                out.push_str(&format!(
                    "  fix: replace with `{}` at {l}:{c}\n",
                    fix.replacement
                ));
            }
        }
        out.push('\n');
    }
    out
}

/// [`crate::diagnostic::to_json`] over several files: `file` is the file of the primary span,
/// offsets, lines and columns count within the file of each span, and a label or fix in
/// another file than the diagnostic carries its own `file`.
pub fn to_json(diagnostics: &[Diagnostic], files: &[FileRef<'_>]) -> serde_json::Value {
    let span_json = |at: &Located<'_>| {
        let (line, column) = at.index.line_col(at.span.start);
        let (end_line, end_column) = at.index.line_col(at.span.end);
        serde_json::json!({
            "start": at.span.start,
            "end": at.span.end,
            "from": { "line": line, "column": column },
            "to": { "line": end_line, "column": end_column },
        })
    };
    let items: Vec<serde_json::Value> = diagnostics
        .iter()
        .map(|d| {
            let primary = locate(files, d.span);
            let elsewhere = |at: &Located<'_>, mut v: serde_json::Value| {
                if at.file.base != primary.file.base {
                    v["file"] = serde_json::json!(at.file.name);
                }
                v
            };
            serde_json::json!({
                "code": d.code,
                "severity": d.severity,
                "message": d.message,
                "file": primary.file.name,
                "span": span_json(&primary),
                "labels": d.labels.iter().map(|l| {
                    let at = locate(files, l.span);
                    elsewhere(&at, serde_json::json!({
                        "span": span_json(&at),
                        "message": l.message,
                    }))
                }).collect::<Vec<_>>(),
                "fix": d.fix.as_ref().map(|f| {
                    let at = locate(files, f.span);
                    elsewhere(&at, serde_json::json!({
                        "span": span_json(&at),
                        "replacement": f.replacement,
                    }))
                }),
            })
        })
        .collect();
    serde_json::Value::Array(items)
}
