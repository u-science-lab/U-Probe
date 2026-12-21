//! The one diagnostic type of the compiler, with text and JSON rendering.
//!
//! Codes are stable; the list lives in `compiler/spec/diagnostics.md`.

use crate::span::{LineIndex, Span};
use serde::Serialize;

/// Stable diagnostic codes of the syntax layer (`E0001`-`E0099`).
pub mod codes {
    pub const UNEXPECTED_CHARACTER: &str = "E0001";
    pub const UNTERMINATED_STRING: &str = "E0002";
    pub const INVALID_ESCAPE: &str = "E0003";
    pub const NON_ASCII: &str = "E0004";
    pub const UNKNOWN_UNIT: &str = "E0005";

    pub const EXPECTED_TOKEN: &str = "E0010";
    pub const MISSING_PROTOCOL: &str = "E0011";
    pub const EXPECTED_DECLARATION: &str = "E0012";
    pub const KEYWORD_AS_NAME: &str = "E0013";
    pub const UNCLOSED_DELIMITER: &str = "E0014";
    pub const EXPECTED_EXPRESSION: &str = "E0015";
    pub const TRAILING_COMMA: &str = "E0016";
    pub const POSITIONAL_AFTER_NAMED: &str = "E0017";
    pub const EMPTY_BLOCK: &str = "E0018";
    pub const BAD_RANGE: &str = "E0019";
    pub const EXPECTED_NAME: &str = "E0020";
    pub const NESTING_TOO_DEEP: &str = "E0021";
    pub const BAD_COLUMN_TYPE: &str = "E0022";
    pub const BAD_CELL: &str = "E0023";
    pub const DUPLICATE_PROTOCOL: &str = "E0024";
    pub const BAD_EXTERN_TYPE: &str = "E0025";

    pub const MISSING_DECLARATION: &str = "E0030";
    pub const REPEATED_DECLARATION: &str = "E0031";

    pub const YAML_KEY: &str = "E0041";
    pub const YAML_LIST_ITEM: &str = "E0042";
    pub const HASH_COMMENT: &str = "E0043";
    pub const QUOTED_KEY: &str = "E0044";
    pub const YAML_BOOLEAN: &str = "E0045";

    /// A code of the checker (`upl-check`, "table column used as an argument of `windows`")
    /// that the parser reports where the grammar has no place for the column: a part length
    /// (`parts: [name TABLE.column]`). Listed with the checker's codes, not in [`ALL`].
    pub const COLUMN_AS_PART_LENGTH: &str = "E0411";

    /// Every code of this crate with its one-line title.
    pub const ALL: &[(&str, &str)] = &[
        (UNEXPECTED_CHARACTER, "unexpected character"),
        (UNTERMINATED_STRING, "unterminated string literal"),
        (INVALID_ESCAPE, "invalid escape in a string literal"),
        (NON_ASCII, "non-ASCII character outside a string literal"),
        (UNKNOWN_UNIT, "unknown unit after a number"),
        (EXPECTED_TOKEN, "expected a different token"),
        (
            MISSING_PROTOCOL,
            "file does not start with a protocol header",
        ),
        (EXPECTED_DECLARATION, "expected a declaration"),
        (KEYWORD_AS_NAME, "keyword used as a name"),
        (UNCLOSED_DELIMITER, "unclosed or mismatched delimiter"),
        (EXPECTED_EXPRESSION, "expected an expression or value"),
        (TRAILING_COMMA, "trailing comma"),
        (
            POSITIONAL_AFTER_NAMED,
            "positional argument after a named one",
        ),
        (EMPTY_BLOCK, "empty targets block, table or column list"),
        (BAD_RANGE, "malformed range"),
        (EXPECTED_NAME, "expected a name (identifier or string)"),
        (NESTING_TOO_DEEP, "nesting too deep"),
        (BAD_COLUMN_TYPE, "unknown table column type"),
        (BAD_CELL, "invalid table cell"),
        (DUPLICATE_PROTOCOL, "protocol header repeated or not first"),
        (BAD_EXTERN_TYPE, "unknown type in an extern signature"),
        (MISSING_DECLARATION, "required declaration missing"),
        (REPEATED_DECLARATION, "single declaration repeated"),
        (
            YAML_KEY,
            "YAML `key: value` where a declaration is expected",
        ),
        (YAML_LIST_ITEM, "YAML `- item` list line"),
        (HASH_COMMENT, "`#` comment; comments start with `//`"),
        (QUOTED_KEY, "quoted key"),
        (
            YAML_BOOLEAN,
            "YAML boolean, or a step switched with true/false",
        ),
    ];
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    Error,
    Warning,
}

impl Severity {
    pub fn as_str(self) -> &'static str {
        match self {
            Severity::Error => "error",
            Severity::Warning => "warning",
        }
    }
}

/// A secondary span with its own message.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Label {
    pub span: Span,
    pub message: String,
}

/// A mechanical repair: replace the text at `span` with `replacement`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Fix {
    pub span: Span,
    pub replacement: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Diagnostic {
    pub code: &'static str,
    pub severity: Severity,
    pub message: String,
    /// Primary span.
    pub span: Span,
    /// Secondary labelled spans.
    pub labels: Vec<Label>,
    pub fix: Option<Fix>,
}

impl Diagnostic {
    pub fn error(code: &'static str, span: Span, message: impl Into<String>) -> Diagnostic {
        Diagnostic {
            code,
            severity: Severity::Error,
            message: message.into(),
            span,
            labels: Vec::new(),
            fix: None,
        }
    }

    pub fn warning(code: &'static str, span: Span, message: impl Into<String>) -> Diagnostic {
        Diagnostic {
            severity: Severity::Warning,
            ..Diagnostic::error(code, span, message)
        }
    }

    pub fn with_label(mut self, span: Span, message: impl Into<String>) -> Diagnostic {
        self.labels.push(Label {
            span,
            message: message.into(),
        });
        self
    }

    pub fn with_fix(mut self, span: Span, replacement: impl Into<String>) -> Diagnostic {
        self.fix = Some(Fix {
            span,
            replacement: replacement.into(),
        });
        self
    }

    pub fn is_error(&self) -> bool {
        self.severity == Severity::Error
    }
}

/// True when at least one diagnostic is an error.
pub fn has_errors(diagnostics: &[Diagnostic]) -> bool {
    diagnostics.iter().any(Diagnostic::is_error)
}

/// Renders diagnostics as text: `severity[code]: message`, `file:line:col`, the source line and
/// a caret underline; then secondary labels and the fix.
pub fn render_text(diagnostics: &[Diagnostic], file: &str, src: &str) -> String {
    let index = LineIndex::new(src);
    let mut out = String::new();
    for d in diagnostics {
        let (line, col) = index.line_col(d.span.start);
        out.push_str(&format!(
            "{}[{}]: {}\n",
            d.severity.as_str(),
            d.code,
            d.message
        ));
        out.push_str(&format!("  --> {file}:{line}:{col}\n"));
        snippet(&mut out, &index, d.span, '^');
        for label in &d.labels {
            let (l, c) = index.line_col(label.span.start);
            out.push_str(&format!("  note: {file}:{l}:{c}: {}\n", label.message));
            snippet(&mut out, &index, label.span, '-');
        }
        if let Some(fix) = &d.fix {
            let (l, c) = index.line_col(fix.span.start);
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

pub(crate) fn snippet(out: &mut String, index: &LineIndex<'_>, span: Span, mark: char) {
    let (line, col) = index.line_col(span.start);
    let text = index.line_text(line);
    let (end_line, end_col) = index.line_col(span.end.max(span.start));
    let line_chars = text.chars().count();
    let width = if end_line == line {
        end_col.saturating_sub(col).max(1)
    } else {
        (line_chars + 1).saturating_sub(col).max(1)
    };
    let gutter = line.to_string();
    let pad = " ".repeat(gutter.len());
    out.push_str(&format!(" {pad} |\n"));
    out.push_str(&format!(" {gutter} | {text}\n"));
    // Keep tabs so the underline lines up with the source line.
    let lead: String = text
        .chars()
        .take(col - 1)
        .map(|c| if c == '\t' { '\t' } else { ' ' })
        .collect();
    let marks: String = std::iter::repeat_n(mark, width).collect();
    out.push_str(&format!(" {pad} | {lead}{marks}\n"));
}

#[derive(Serialize)]
struct Position {
    line: usize,
    column: usize,
}

/// Renders diagnostics as a JSON array. Every span carries byte offsets and the 1-based line and
/// column of its start and end.
pub fn to_json(diagnostics: &[Diagnostic], file: &str, src: &str) -> serde_json::Value {
    let index = LineIndex::new(src);
    let span_json = |span: Span| {
        let (line, column) = index.line_col(span.start);
        let (end_line, end_column) = index.line_col(span.end.max(span.start));
        serde_json::json!({
            "start": span.start,
            "end": span.end,
            "from": Position { line, column },
            "to": Position { line: end_line, column: end_column },
        })
    };
    let items: Vec<serde_json::Value> = diagnostics
        .iter()
        .map(|d| {
            serde_json::json!({
                "code": d.code,
                "severity": d.severity,
                "message": d.message,
                "file": file,
                "span": span_json(d.span),
                "labels": d.labels.iter().map(|l| serde_json::json!({
                    "span": span_json(l.span),
                    "message": l.message,
                })).collect::<Vec<_>>(),
                "fix": d.fix.as_ref().map(|f| serde_json::json!({
                    "span": span_json(f.span),
                    "replacement": f.replacement,
                })),
            })
        })
        .collect();
    serde_json::Value::Array(items)
}
