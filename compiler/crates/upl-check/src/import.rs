//! `import NAME, ... from "file.upl"` and library files (`compiler/spec/import.md`).
//!
//! Imports are resolved before the checker runs: every imported declaration is copied into
//! the importing file at the place of its `import`, and the checker sees one file. A copy
//! keeps the spans of the library, except for its name, which gets the span of the name in
//! the `import` declaration: what is said about the name (unused, declared twice) is said
//! where the importing file wrote it, what is said about the content points into the library.
//!
//! Spans of an imported file lie behind those of the main file
//! ([`upl_syntax::parse_at`], [`ImportedFile::base`]); [`upl_syntax::files`] renders them.
//! Reading files is left to a [`Loader`], so that the checker needs no file system.

use crate::check::check_dialect;
use crate::{explain, hir, util, Analysis};
use std::collections::HashMap;
use std::rc::Rc;
use upl_syntax::ast::{self, DeclKind, ExprKind, ValueKind};
use upl_syntax::diagnostic::has_errors;
use upl_syntax::{Diagnostic, Span};

/// Stable diagnostic codes of imports and libraries (`E0800`-`E0819`).
pub mod codes {
    pub const BAD_PATH: &str = "E0800";
    pub const CANNOT_READ: &str = "E0801";
    pub const NOT_A_LIBRARY: &str = "E0802";
    pub const LIBRARY_SYNTAX: &str = "E0803";
    pub const CYCLE: &str = "E0804";
    pub const TOO_DEEP: &str = "E0805";
    pub const UNKNOWN_NAME: &str = "E0806";
    pub const NAME_CLASH: &str = "E0807";
    pub const IMPORTED_TWICE: &str = "E0808";
    pub const NOT_IN_LIBRARY: &str = "E0809";
    pub const NOT_CONSTANT: &str = "E0810";
    pub const AMBIGUOUS_NAME: &str = "E0811";

    /// Every code of this module with its one-line title.
    pub const ALL: &[(&str, &str)] = &[
        (BAD_PATH, "invalid import path"),
        (CANNOT_READ, "imported file cannot be read"),
        (NOT_A_LIBRARY, "imported file is not a library"),
        (LIBRARY_SYNTAX, "imported file has syntax errors"),
        (CYCLE, "import cycle"),
        (TOO_DEEP, "imports nested too deep"),
        (UNKNOWN_NAME, "name not declared in the library"),
        (NAME_CLASH, "imported name clashes with another declaration"),
        (IMPORTED_TWICE, "name imported twice"),
        (NOT_IN_LIBRARY, "declaration not allowed in a library"),
        (
            NOT_CONSTANT,
            "`part` of a library is not a sequence constant",
        ),
        (
            AMBIGUOUS_NAME,
            "library declares one name as a plugin and as data",
        ),
    ];
}

/// Longest chain of files importing one another (the importing protocol included).
pub const MAX_DEPTH: usize = 16;

/// The warnings about declarations nothing reads; they do not apply to a library.
const UNUSED: &[&str] = &["W0001", "W0002", "W0003", "W0004", "W0010", "W0020"];

/// A file as a [`Loader`] hands it over.
pub struct Loaded {
    pub text: String,
    /// SHA-256 of the bytes of the file, lower-case hex.
    pub sha256: String,
}

/// Reads imported files. `path` is `/`-separated, relative to the directory of the main file
/// and normalised (no `.`; `..` only at the front). `Err` is the reason shown with `E0801`.
pub trait Loader {
    fn load(&mut self, path: &str) -> Result<Loaded, String>;
}

/// The loader of a text that was not read from a file: nothing can be imported.
pub struct NoFiles;

impl Loader for NoFiles {
    fn load(&mut self, _path: &str) -> Result<Loaded, String> {
        Err("the text was not read from a file, so there is no directory to look in".to_string())
    }
}

/// One imported file.
#[derive(Debug, Clone)]
pub struct ImportedFile {
    /// `/`-separated, relative to the directory of the main file.
    pub path: String,
    pub sha256: String,
    pub text: String,
    /// The offset of the file in the span address space.
    pub base: usize,
}

/// One imported name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ImportedName {
    pub name: String,
    /// `table`, `conditions`, `part`, `template` or `extern`.
    pub kind: &'static str,
    /// The path of the library, relative to the directory of the main file.
    pub file: String,
    pub sha256: String,
}

/// What a file imports.
#[derive(Debug, Clone, Default)]
pub struct Imports {
    /// Every file read, directly or through a library, in the order first read.
    pub files: Vec<ImportedFile>,
    /// The names the file itself imports, in source order.
    pub names: Vec<ImportedName>,
}

impl Imports {
    /// `(path, sha256)` of every imported file (transitively), sorted by path: what a result
    /// depends on besides the main file.
    pub fn list(&self) -> Vec<(String, String)> {
        let mut out: Vec<(String, String)> = self
            .files
            .iter()
            .map(|f| (f.path.clone(), f.sha256.clone()))
            .collect();
        out.sort();
        out
    }
}

/// True when the file has to go through [`analyze_parsed`]: it imports or is a library.
pub fn concerns(file: &ast::File) -> bool {
    file.protocol.as_ref().is_some_and(|p| p.library)
        || file
            .decls
            .iter()
            .any(|d| matches!(d.kind, DeclKind::Import(_)))
}

fn head(decl: &ast::Decl) -> Span {
    Span::new(decl.span.start, decl.span.start + decl.kind.keyword().len())
}

/// The name a declaration can be imported by: (name, kind, is a plugin).
fn importable(kind: &DeclKind) -> Option<(&ast::Ident, &'static str, bool)> {
    match kind {
        DeclKind::Table(t) => Some((&t.name, "table", false)),
        DeclKind::Conditions(r) => Some((&r.name, "conditions", false)),
        DeclKind::Part(d) => Some((&d.name, "part", false)),
        DeclKind::Template(t) => Some((&t.name, "template", false)),
        DeclKind::Extern(e) => Some((&e.name, "extern", true)),
        _ => None,
    }
}

/// The name a declaration puts into the protocol namespace or the plugin namespace.
fn declared(kind: &DeclKind) -> Option<(&ast::Ident, &'static str, bool)> {
    match kind {
        DeclKind::Sample(r) => Some((&r.name, "sample", false)),
        DeclKind::Oligo(d) => Some((&d.name, "oligo", false)),
        DeclKind::Measure(m) => Some((&m.name, "measure", false)),
        DeclKind::Complex(r) => Some((&r.name, "complex", false)),
        other => importable(other),
    }
}

fn set_name_span(kind: &mut DeclKind, span: Span) {
    match kind {
        DeclKind::Table(t) => t.name.span = span,
        DeclKind::Conditions(r) => r.name.span = span,
        DeclKind::Part(d) => d.name.span = span,
        DeclKind::Template(t) => t.name.span = span,
        DeclKind::Extern(e) => e.name.span = span,
        _ => {}
    }
}

/// The first part of a `part` expression that is not a sequence constant.
fn not_constant(e: &ast::Expr) -> Option<(Span, &'static str)> {
    let int = |e: &ast::Expr| match &e.kind {
        ExprKind::Number(n) => !n.float,
        ExprKind::Neg(inner) => matches!(&inner.kind, ExprKind::Number(n) if !n.float),
        _ => false,
    };
    match &e.kind {
        ExprKind::Str(_) => None,
        ExprKind::Paren(inner) => not_constant(inner),
        ExprKind::Add { lhs, rhs } => not_constant(lhs).or_else(|| not_constant(rhs)),
        ExprKind::Slice { base, start, end } => not_constant(base).or_else(|| {
            [start, end]
                .into_iter()
                .find(|p| !int(p))
                .map(|p| (p.span, "a slice position that is not an integer literal"))
        }),
        ExprKind::Call(c)
            if c.plugin.is_none() && matches!(c.name.name.as_str(), "rc" | "reverse") =>
        {
            c.args.args.iter().find_map(|a| match &a.value.kind {
                ValueKind::Expr(inner) => not_constant(inner),
                _ => Some((a.value.span, "this argument")),
            })
        }
        ExprKind::Call(c) => Some((
            c.name.span,
            "a call of another function than `rc` and `reverse`",
        )),
        ExprKind::Site => Some((e.span, "`site`")),
        ExprKind::Name(_) => Some((e.span, "a name")),
        ExprKind::Field { .. } => Some((e.span, "a site part or a table cell")),
        ExprKind::Index { .. } => Some((e.span, "a list element")),
        _ => Some((e.span, "this value")),
    }
}

/// The rules of a library file: only `import`, `extern`, `table`, `conditions`, `template`
/// and constant `part` declarations, and no name that is both a plugin and data.
pub fn library_rules(file: &ast::File) -> Vec<Diagnostic> {
    let mut out = Vec::new();
    let mut names: HashMap<&str, (Span, bool)> = HashMap::new();
    for decl in &file.decls {
        match &decl.kind {
            DeclKind::Import(_)
            | DeclKind::Extern(_)
            | DeclKind::Table(_)
            | DeclKind::Template(_)
            | DeclKind::Conditions(_) => {}
            DeclKind::Part(d) => {
                if let Some((span, what)) = not_constant(&d.expr) {
                    out.push(Diagnostic::error(
                        codes::NOT_CONSTANT,
                        span,
                        format!(
                            "part `{}` of a library must be a sequence constant (string literals, \
                             `+`, `rc`, `reverse`, slices with literal positions); {what} is not \
                             allowed",
                            d.name.name
                        ),
                    ));
                }
            }
            other => out.push(Diagnostic::error(
                codes::NOT_IN_LIBRARY,
                head(decl),
                format!(
                    "`{}` cannot be declared in a library; a library holds only `table`, \
                     `conditions`, constant `part`, `template`, `extern` and `import` \
                     declarations",
                    other.keyword()
                ),
            )),
        }
        if let Some((name, kind, plugin)) = importable(&decl.kind) {
            match names.get(name.name.as_str()) {
                Some((first, first_plugin)) if *first_plugin != plugin => out.push(
                    Diagnostic::error(
                        codes::AMBIGUOUS_NAME,
                        name.span,
                        format!(
                            "`{}` is declared in this library as a plugin (`extern`) and as a \
                             {}; `import {}` could mean either: rename one of them",
                            name.name,
                            if plugin { "data declaration" } else { kind },
                            name.name
                        ),
                    )
                    .with_label(*first, "the other declaration"),
                ),
                Some(_) => {}
                None => {
                    names.insert(name.name.as_str(), (name.span, plugin));
                }
            }
        }
    }
    out
}

/// Checks the form of an import path; `Err` is the reason.
fn path_form(path: &str) -> Result<(), &'static str> {
    let bytes = path.as_bytes();
    if path.is_empty() {
        return Err("the path is empty");
    }
    if path.contains('\\') {
        return Err("directories are separated by `/`, on every system");
    }
    if path.starts_with('/')
        || path.starts_with('~')
        || (bytes.len() > 1 && bytes[1] == b':' && bytes[0].is_ascii_alphabetic())
    {
        return Err(
            "an absolute path names a place on one machine; write the path relative to the \
             directory of this file",
        );
    }
    if !path.ends_with(".upl") {
        return Err("a library is a UPL file: the path must end in `.upl`");
    }
    if path.split('/').any(str::is_empty) {
        return Err("the path has an empty directory name");
    }
    Ok(())
}

/// `path`, written in the file `from`, relative to the directory of the main file.
fn join(from: &str, path: &str) -> String {
    let mut parts: Vec<&str> = match from.rsplit_once('/') {
        Some((dir, _)) => dir.split('/').collect(),
        None => Vec::new(),
    };
    for part in path.split('/') {
        match part {
            "." => {}
            ".." if parts.last().is_some_and(|p| *p != "..") => {
                parts.pop();
            }
            other => parts.push(other),
        }
    }
    parts.join("/")
}

struct Resolver<'l> {
    loader: &'l mut dyn Loader,
    files: Vec<ImportedFile>,
    /// Libraries by path; `None`: read before and not usable.
    libraries: HashMap<String, Option<Rc<ast::File>>>,
    /// Per library: its templates and those they may call, each with its scopes
    /// ([`ast::TemplateScope`]). They follow a template that is imported from the library.
    templates: HashMap<String, Rc<Vec<ast::Decl>>>,
    diags: Vec<Diagnostic>,
    next_base: usize,
}

impl Resolver<'_> {
    /// The library at `key`, read and checked on first use.
    fn library(&mut self, key: &str, at: Span, chain: &mut Vec<String>) -> Option<Rc<ast::File>> {
        if chain.iter().any(|c| c == key) {
            let mut cycle: Vec<&str> = chain
                .iter()
                .skip_while(|c| *c != key)
                .map(String::as_str)
                .collect();
            cycle.push(key);
            self.diags.push(Diagnostic::error(
                codes::CYCLE,
                at,
                format!(
                    "import cycle: {}; a file cannot import from itself, directly or through \
                     other files",
                    cycle.join(" -> ")
                ),
            ));
            return None;
        }
        if chain.len() >= MAX_DEPTH {
            self.diags.push(Diagnostic::error(
                codes::TOO_DEEP,
                at,
                format!(
                    "imports are nested deeper than {MAX_DEPTH} files ({} -> {key})",
                    chain.join(" -> ")
                ),
            ));
            return None;
        }
        if let Some(known) = self.libraries.get(key) {
            return known.clone();
        }
        let library = self.read(key, at, chain);
        self.libraries.insert(key.to_string(), library.clone());
        library
    }

    fn read(&mut self, key: &str, at: Span, chain: &mut Vec<String>) -> Option<Rc<ast::File>> {
        let loaded = if key == crate::encoding::STD_PATH {
            Ok(Loaded {
                text: crate::encoding::std_library(),
                sha256: crate::encoding::std_sha256(),
            })
        } else {
            self.loader.load(key)
        };
        let loaded = match loaded {
            Ok(loaded) => loaded,
            Err(reason) => {
                self.diags.push(Diagnostic::error(
                    codes::CANNOT_READ,
                    at,
                    format!("cannot read the imported file `{key}`: {reason}"),
                ));
                return None;
            }
        };
        let base = self.next_base;
        self.next_base += loaded.text.len() + 1;
        let parsed = upl_syntax::parse_at(&loaded.text, base);
        self.files.push(ImportedFile {
            path: key.to_string(),
            sha256: loaded.sha256,
            text: loaded.text,
            base,
        });
        if has_errors(&parsed.diagnostics) {
            let count = parsed.diagnostics.iter().filter(|d| d.is_error()).count();
            self.diags.push(Diagnostic::error(
                codes::LIBRARY_SYNTAX,
                at,
                format!("the imported file `{key}` has {count} syntax error(s); nothing is imported from it"),
            ));
            self.diags.extend(parsed.diagnostics);
            return None;
        }
        let file = parsed.file;
        match &file.protocol {
            Some(header) if header.library => {}
            header => {
                let mut d = Diagnostic::error(
                    codes::NOT_A_LIBRARY,
                    at,
                    format!(
                        "`{key}` is a protocol, not a library: only a file that starts with \
                         `library NAME` can be imported from; move the shared declarations into \
                         a library file"
                    ),
                );
                if let Some(header) = header {
                    d = d.with_label(header.span, "this header would have to be `library`");
                }
                self.diags.push(d);
                return None;
            }
        }
        self.diags.extend(library_rules(&file));
        // The library's own imports: checked, counted as files of the protocol, not passed on.
        chain.push(key.to_string());
        let (decls, _) = self.resolve(&file, key, base, chain);
        chain.pop();
        let templates = decls
            .into_iter()
            .filter(|d| matches!(d.kind, DeclKind::Template(_)))
            .collect();
        self.templates.insert(key.to_string(), Rc::new(templates));
        Some(Rc::new(file))
    }

    /// Resolves the imports of `file` (at `path`): its declarations with every imported one
    /// in the place of its `import`, and the names imported. `scope` is the offset of the
    /// file in the span address space: the scope of its templates. The templates of a library
    /// that an imported template may call are appended; they are visible in that library
    /// only.
    fn resolve(
        &mut self,
        file: &ast::File,
        path: &str,
        scope: usize,
        chain: &mut Vec<String>,
    ) -> (Vec<ast::Decl>, Vec<ImportedName>) {
        // (namespace is the plugin one, name) -> where it comes from.
        struct Origin {
            span: Span,
            /// For the message: `a table declared in this file`.
            what: String,
            label: &'static str,
            /// The library of an imported name.
            import: Option<String>,
        }
        let mut taken: HashMap<(bool, String), Origin> = HashMap::new();
        for decl in &file.decls {
            if let Some((name, kind, plugin)) = declared(&decl.kind) {
                taken.entry((plugin, name.name.clone())).or_insert(Origin {
                    span: name.span,
                    what: format!("a `{kind}` declared in this file"),
                    label: "declared here",
                    import: None,
                });
            }
        }
        let mut decls = Vec::new();
        let mut names = Vec::new();
        // Libraries whose templates were appended.
        let mut carried: Vec<String> = Vec::new();
        let mut support: Vec<ast::Decl> = Vec::new();
        for decl in &file.decls {
            let DeclKind::Import(import) = &decl.kind else {
                let mut own = decl.clone();
                if let DeclKind::Template(t) = &mut own.kind {
                    t.scope = ast::TemplateScope {
                        visible: scope,
                        body: scope,
                    };
                }
                decls.push(own);
                continue;
            };
            let written = &import.path.value;
            // `std:encoding`: the standard library, generated by the compiler.
            let standard = written == crate::encoding::STD_PATH;
            if let Err(reason) =
                path_form(written).or_else(|r| if standard { Ok(()) } else { Err(r) })
            {
                self.diags.push(Diagnostic::error(
                    codes::BAD_PATH,
                    import.path.span,
                    format!("invalid import path \"{written}\": {reason}"),
                ));
                continue;
            }
            let key = if standard {
                written.clone()
            } else {
                join(path, written)
            };
            let Some(library) = self.library(&key, import.path.span, chain) else {
                continue;
            };
            let sha256 = self
                .files
                .iter()
                .find(|f| f.path == key)
                .map_or(String::new(), |f| f.sha256.clone());
            for name in &import.names {
                let found = library.decls.iter().find_map(|d| {
                    importable(&d.kind)
                        .filter(|(n, _, _)| n.name == name.name)
                        .map(|(n, kind, plugin)| (d, n.span, kind, plugin))
                });
                let Some((source, source_span, kind, plugin)) = found else {
                    self.unknown(name, &key, &library);
                    continue;
                };
                if let Some(first) = taken.get(&(plugin, name.name.clone())) {
                    let same = first.import.as_ref().is_some_and(|k| *k == key);
                    let d = if same {
                        Diagnostic::error(
                            codes::IMPORTED_TWICE,
                            name.span,
                            format!("`{}` is imported twice from `{key}`", name.name),
                        )
                        .with_label(first.span, "first imported here")
                    } else {
                        Diagnostic::error(
                            codes::NAME_CLASH,
                            name.span,
                            format!(
                                "the {kind} `{}` imported from `{key}` has the name of {}; a \
                                 name can be declared once: rename one of the two declarations",
                                name.name, first.what,
                            ),
                        )
                        .with_label(first.span, first.label)
                    };
                    self.diags
                        .push(d.with_label(source_span, format!("declared in `{key}`")));
                    continue;
                }
                taken.insert(
                    (plugin, name.name.clone()),
                    Origin {
                        span: name.span,
                        what: format!("the {kind} imported from `{key}`"),
                        label: "imported here",
                        import: Some(key.clone()),
                    },
                );
                let mut copy = source.clone();
                set_name_span(&mut copy.kind, name.span);
                if let DeclKind::Template(t) = &mut copy.kind {
                    // Called from this file; its body calls the templates of its library.
                    let home = self
                        .files
                        .iter()
                        .find(|f| f.path == key)
                        .map_or(0, |f| f.base);
                    t.scope = ast::TemplateScope {
                        visible: scope,
                        body: home,
                    };
                    if !carried.contains(&key) {
                        carried.push(key.clone());
                        if let Some(templates) = self.templates.get(&key) {
                            support.extend(templates.iter().cloned());
                        }
                    }
                }
                decls.push(copy);
                names.push(ImportedName {
                    name: name.name.clone(),
                    kind,
                    file: key.clone(),
                    sha256: sha256.clone(),
                });
            }
        }
        decls.append(&mut support);
        (decls, names)
    }

    fn unknown(&mut self, name: &ast::Ident, key: &str, library: &ast::File) {
        let candidates: Vec<&str> = library
            .decls
            .iter()
            .filter_map(|d| importable(&d.kind).map(|(n, _, _)| n.name.as_str()))
            .collect();
        let mut message = format!("`{}` is not declared in `{key}`", name.name);
        let other = library.decls.iter().find_map(|d| match &d.kind {
            DeclKind::Import(i) if i.names.iter().any(|n| n.name == name.name) => Some(format!(
                "; that library imports it itself from \"{}\", and an imported name is not \
                 passed on: import it from the file that declares it",
                i.path.value
            )),
            kind => declared(kind)
                .filter(|(n, _, _)| n.name == name.name)
                .map(|(_, kind, _)| format!("; it is a `{kind}` there, which cannot be imported")),
        });
        match (other, util::suggest(&name.name, &candidates)) {
            (Some(other), _) => message.push_str(&other),
            (None, Some(near)) => message.push_str(&format!("; did you mean `{near}`?")),
            (None, None) => {}
        }
        let mut d = Diagnostic::error(codes::UNKNOWN_NAME, name.span, message);
        if let Some(header) = &library.protocol {
            let listed = if candidates.is_empty() {
                "this library declares nothing that can be imported".to_string()
            } else {
                format!("this library declares: {}", candidates.join(", "))
            };
            d = d.with_label(header.name.span, listed);
        }
        self.diags.push(d);
    }
}

/// Checks a parsed file that imports or is a library ([`concerns`]). `path` is the name of
/// the file within its directory (for cycles); `python` as in [`crate::check_dialect`].
///
/// Errors of the imports are reported alone; the checker runs when all imports resolve.
pub fn analyze_parsed(
    parsed: upl_syntax::Parse,
    python: bool,
    path: &str,
    loader: &mut dyn Loader,
) -> Analysis {
    let library = parsed.file.protocol.as_ref().is_some_and(|p| p.library);
    let mut diagnostics = parsed.diagnostics;
    if has_errors(&diagnostics) {
        return Analysis {
            file: parsed.file,
            diagnostics,
            protocol: None,
            checked: None,
            encoding: None,
            imports: Imports::default(),
            library,
        };
    }
    let mut resolver = Resolver {
        loader,
        files: Vec::new(),
        libraries: HashMap::new(),
        templates: HashMap::new(),
        diags: Vec::new(),
        next_base: parsed.file.span.end + 1,
    };
    let mut chain = vec![path.to_string()];
    let (decls, names) = resolver.resolve(&parsed.file, path, 0, &mut chain);
    diagnostics.append(&mut resolver.diags);
    let imports = Imports {
        files: resolver.files,
        names,
    };
    let merged = ast::File {
        span: parsed.file.span,
        protocol: parsed.file.protocol.clone(),
        decls,
        dangling: Vec::new(),
    };
    if library {
        diagnostics.extend(library_rules(&parsed.file));
    } else {
        diagnostics.extend(upl_syntax::check_structure(&merged));
    }
    let resolved = !resolver_failed(&diagnostics);
    let structure_ok = !has_errors(&diagnostics);
    let mut checked = None;
    let mut protocol = None;
    if resolved {
        let mut c = check_dialect(&merged, python);
        if library {
            c.diagnostics.retain(|d| !UNUSED.contains(&d.code));
            c.protocol = None;
        }
        diagnostics.append(&mut c.diagnostics);
        protocol = c.protocol.clone().filter(|_| structure_ok);
        checked = Some(c);
    }
    diagnostics.sort_by_key(|d| (d.span.start, d.span.end));
    Analysis {
        file: parsed.file,
        diagnostics,
        protocol,
        encoding: checked.as_ref().and_then(|c| c.encoding.clone()),
        checked,
        imports,
        library,
    }
}

/// An import did not resolve: the checker would only report the missing names again.
fn resolver_failed(diagnostics: &[Diagnostic]) -> bool {
    // The rules on the content of a library do not stop its names from resolving.
    let content = [
        codes::NOT_IN_LIBRARY,
        codes::NOT_CONSTANT,
        codes::AMBIGUOUS_NAME,
    ];
    diagnostics
        .iter()
        .any(|d| codes::ALL.iter().any(|(code, _)| *code == d.code) && !content.contains(&d.code))
}

/// [`crate::analyze`] for a text read from a file: imports are read through `loader`.
pub fn analyze(src: &str, python: bool, path: &str, loader: &mut dyn Loader) -> Analysis {
    let parsed = upl_syntax::parse(src);
    if concerns(&parsed.file) {
        analyze_parsed(parsed, python, path, loader)
    } else {
        crate::analyze_dialect(src, python)
    }
}

/// [`crate::format_explicit`] of an analysed file (imports stay `import` declarations; the
/// defaults of imported declarations are written out in their library, not here).
pub fn format_explicit(analysis: &Analysis) -> Result<String, Vec<Diagnostic>> {
    match (&analysis.checked, analysis.has_errors()) {
        (Some(checked), false) => Ok(upl_syntax::format_file(&crate::explicit(
            &analysis.file,
            checked,
        ))),
        _ => Err(analysis.diagnostics.clone()),
    }
}

/// [`explain::to_json`] with the imported names: `imports` is added when there are any.
pub fn explain_json(protocol: &hir::Protocol, imports: &Imports) -> serde_json::Value {
    let mut out = explain::to_json(protocol);
    if !imports.names.is_empty() {
        out["imports"] = imports
            .names
            .iter()
            .map(|n| {
                serde_json::json!({
                    "name": n.name,
                    "kind": n.kind,
                    "file": n.file,
                    "sha256": n.sha256,
                })
            })
            .collect();
    }
    out
}

/// [`explain::to_text`] with one line per imported name after the header line.
pub fn explain_text(protocol: &hir::Protocol, imports: &Imports) -> String {
    let text = explain::to_text(protocol);
    if imports.names.is_empty() {
        return text;
    }
    let (header, rest) = text.split_once('\n').unwrap_or((&text, ""));
    let mut out = format!("{header}\nimports\n");
    for n in &imports.names {
        out.push_str(&format!(
            "    {} {}    [from \"{}\", sha256 {}]\n",
            n.kind, n.name, n.file, n.sha256
        ));
    }
    out.push_str(rest);
    out
}
