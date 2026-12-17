//! Imports of a UPL file read from disk (`compiler/spec/import.md`): the loader of library
//! files, and the files of a protocol for showing diagnostics where they belong.

use crate::{Format, Source};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};
use upl_check::import::{Loaded, Loader};
use upl_syntax::files::FileRef;

/// Lower-case hex SHA-256 of the bytes of a file.
pub fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Reads library files below (or, with `..`, next to) the directory of the main file.
struct Directory {
    root: PathBuf,
}

impl Loader for Directory {
    fn load(&mut self, path: &str) -> Result<Loaded, String> {
        let file = path
            .split('/')
            .fold(self.root.clone(), |dir, part| dir.join(part));
        let bytes = std::fs::read(&file).map_err(|e| format!("{} ({})", e, file.display()))?;
        let sha256 = sha256(&bytes);
        let text = String::from_utf8(bytes)
            .map_err(|_| format!("{} is not UTF-8 text", file.display()))?;
        Ok(Loaded { text, sha256 })
    }
}

/// An imported file as the front end keeps it.
pub(crate) struct Imported {
    /// The path shown in messages: next to the name of the main file as given.
    pub shown: String,
    pub text: String,
    pub base: usize,
}

/// Analyses a UPL text read from `path` again with its imports, when it has any (or is a
/// library): `load_text` alone cannot read other files.
pub(crate) fn attach(source: &mut Source, path: &Path) {
    let concerned = source
        .analysis
        .as_ref()
        .is_some_and(|a| upl_check::import::concerns(&a.file));
    if source.format != Format::Upl || !concerned {
        return;
    }
    let root = path.parent().map(Path::to_path_buf).unwrap_or_default();
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut loader = Directory { root: root.clone() };
    let analysis = upl_check::import::analyze(&source.text, false, &name, &mut loader);
    source.imports = analysis.imports.list();
    source.files = analysis
        .imports
        .files
        .iter()
        .map(|f| Imported {
            shown: f
                .path
                .split('/')
                .fold(root.clone(), |dir, part| dir.join(part))
                .display()
                .to_string(),
            text: f.text.clone(),
            base: f.base,
        })
        .collect();
    source.analysis = Some(analysis);
}

impl Source {
    /// The file is a library (`library NAME`): it can be checked and formatted, and holds
    /// no protocol to explain, plan or run.
    pub fn is_library(&self) -> bool {
        self.analysis.as_ref().is_some_and(|a| a.library)
    }

    /// The imported names with their files (empty without `import`).
    pub fn imported(&self) -> upl_check::import::Imports {
        self.analysis
            .as_ref()
            .map(|a| a.imports.clone())
            .unwrap_or_default()
    }

    /// The main file and the imported ones, for [`upl_syntax::files`]; `None` when the
    /// protocol is one file.
    pub(crate) fn file_refs(&self) -> Option<Vec<FileRef<'_>>> {
        if self.files.is_empty() {
            return None;
        }
        let mut out = vec![FileRef {
            name: &self.name,
            text: &self.text,
            base: 0,
        }];
        out.extend(self.files.iter().map(|f| FileRef {
            name: &f.shown,
            text: &f.text,
            base: f.base,
        }));
        Some(out)
    }
}

/// `fmt --explicit` of a UPL file on disk: as `upl_check::format_explicit`, with the imports
/// of the file resolved. `Err` holds the rendered diagnostics.
pub fn format_explicit(path: &Path, text: &str) -> Result<String, String> {
    let mut source = crate::load_text(
        &path.display().to_string(),
        text,
        Format::Upl,
        &crate::Options::default(),
    );
    attach(&mut source, path);
    match &source.analysis {
        Some(analysis) => upl_check::import::format_explicit(analysis)
            .map_err(|_| source.render(&source.front(false))),
        None => Err(String::new()),
    }
}
