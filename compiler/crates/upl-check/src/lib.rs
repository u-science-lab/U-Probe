//! Semantic checker of UPL (`compiler/spec/upl.md` sections 3-13).
//!
//! [`analyze`] parses a source text and checks it: the result holds every diagnostic and, when
//! there is no error, the resolved protocol ([`hir::Protocol`]): names resolved, values typed,
//! calls matched against the one signature table ([`builtins::BUILTINS`]), defaults filled in
//! and marked, static lengths computed. [`explain`] renders the resolved protocol as JSON
//! (`compiler/spec/explain.md`) or text; [`format_explicit`] prints the source with every
//! defaulted argument written out.
//!
//! ```
//! let a = upl_check::analyze("protocol p reference hg38 targets { gene GAPDH }
//!   site = windows(mrna(), length: 20 nt) oligo probe = rc(site) emit probe");
//! assert!(a.diagnostics.is_empty());
//! let p = a.protocol.unwrap();
//! assert_eq!(p.sequences[0].len.unwrap().min, 20);
//! assert!(p.site.call.arg("step").unwrap().defaulted);
//! ```

mod arith;
pub mod builtins;
mod check;
pub mod codes;
pub mod complex;
pub mod design;
pub mod encoding;
mod experiment;
pub mod explain;
mod explicit;
mod expr;
mod externs;
pub mod hir;
pub mod import;
mod lints;
pub mod lna;
pub mod modify;
pub mod relax;
mod subject;
mod template;
pub mod util;

pub use check::{check, check_dialect, Checked, KEYWORDS};
pub use explicit::explicit;
use upl_syntax::diagnostic::has_errors;
use upl_syntax::{ast, Diagnostic};

/// A parsed and checked source text.
pub struct Analysis {
    pub file: ast::File,
    /// Syntax errors alone when there are any; otherwise structure and checker diagnostics.
    pub diagnostics: Vec<Diagnostic>,
    /// The resolved protocol; `None` when there is an error.
    pub protocol: Option<hir::Protocol>,
    checked: Option<Checked>,
    /// The codebook, imaging plans and notices (`spec/encoding.md`); `None` when the protocol
    /// uses none.
    pub encoding: Option<encoding::Encoding>,
    /// The imported files and names (`spec/import.md`); empty without `import`.
    pub imports: import::Imports,
    /// The file is a library (`library NAME`): it is checked, and has no protocol.
    pub library: bool,
}

impl Analysis {
    pub fn has_errors(&self) -> bool {
        has_errors(&self.diagnostics)
    }
}

/// Parses and checks a source text.
pub fn analyze(src: &str) -> Analysis {
    analyze_dialect(src, false)
}

/// [`analyze`] with the rules of [`check_dialect`].
pub fn analyze_dialect(src: &str, python: bool) -> Analysis {
    let parsed = upl_syntax::parse(src);
    if has_errors(&parsed.diagnostics) {
        return Analysis {
            file: parsed.file,
            diagnostics: parsed.diagnostics,
            protocol: None,
            checked: None,
            encoding: None,
            imports: import::Imports::default(),
            library: false,
        };
    }
    if import::concerns(&parsed.file) {
        return import::analyze_parsed(parsed, python, "", &mut import::NoFiles);
    }
    let mut diagnostics = parsed.diagnostics;
    diagnostics.extend(upl_syntax::check_structure(&parsed.file));
    let structure_ok = !has_errors(&diagnostics);
    let mut checked = check_dialect(&parsed.file, python);
    diagnostics.append(&mut checked.diagnostics);
    diagnostics.sort_by_key(|d| (d.span.start, d.span.end));
    Analysis {
        protocol: checked.protocol.clone().filter(|_| structure_ok),
        encoding: checked.encoding.clone(),
        file: parsed.file,
        diagnostics,
        checked: Some(checked),
        imports: import::Imports::default(),
        library: false,
    }
}

/// The canonical form of a source text with every defaulted argument written out
/// (`uprobe fmt --explicit`). Fails with the diagnostics when the file has an error.
pub fn format_explicit(src: &str) -> Result<String, Vec<Diagnostic>> {
    let analysis = analyze(src);
    match (&analysis.checked, analysis.has_errors()) {
        (Some(checked), false) => Ok(upl_syntax::format_file(&explicit(&analysis.file, checked))),
        _ => Err(analysis.diagnostics),
    }
}
