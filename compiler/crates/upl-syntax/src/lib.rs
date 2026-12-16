//! Syntax layer of UPL, the source language of the U-Probe compiler: lexer, parser, syntax
//! tree, diagnostics and formatter. The language is specified in `compiler/spec/upl.md`, the
//! canonical layout in `compiler/spec/format.md`, the diagnostic codes in
//! `compiler/spec/diagnostics.md`.
//!
//! ```
//! let parsed = upl_syntax::parse("protocol p\nreference hg38 // human\n");
//! assert!(parsed.diagnostics.is_empty());
//! assert_eq!(parsed.file.decls.len(), 1);
//! assert_eq!(upl_syntax::format("protocol p reference   hg38").unwrap(), "protocol p\n\nreference hg38\n");
//! ```
//!
//! # Comment attachment
//!
//! Comments are not tokens; the parser attaches each one to a node so that the formatter can
//! print it back. *Items* are the nodes that carry comments ([`ast::Trivia`]): the protocol
//! header, declarations, targets, table rows, arguments and select steps.
//!
//! 1. **Trailing.** A comment that starts on the line where the previous token ends is the
//!    trailing comment of the innermost item that is complete at that point. For an argument
//!    the comma after it still belongs to it: in `f(a, // note` the note trails `a`.
//! 2. **Leading.** Any other comment in front of the first token of an item is a leading
//!    comment of that item (the innermost one starting there). Empty lines do not detach a
//!    comment; they are recorded (`blank_before`, `blank_after`) and printed back.
//! 3. **Dangling.** Comments in front of the `}` of `targets`, `table` or `select`, and
//!    comments after the last declaration, have no item to lead; they are kept in the
//!    `dangling` list of the block or of the file.
//! 4. **Hoisting.** A comment anywhere else (inside an expression, between a declaration and
//!    its `from`, in front of a `)` or `]`, inside a list or map) is moved to the end of the
//!    leading comments of the innermost item around it. Formatting therefore moves such a
//!    comment up, once; no comment is ever dropped.

pub mod ast;
pub mod diagnostic;
pub mod files;
pub mod format;
pub mod lexer;
pub mod parser;
pub mod span;

pub use diagnostic::{codes, Diagnostic, Fix, Label, Severity};
pub use format::{extern_sig_text, format, format_file};
pub use parser::{check_structure, parse, parse_at, Parse};
pub use span::{LineIndex, Span};
