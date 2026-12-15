//! The reference registry: the `genomes.yaml` of U-Probe 0.7.0.
//!
//! ```yaml
//! hg38:
//!   fasta: /data/hg38/genome.fa
//!   gtf: /data/hg38/genes.gtf
//!   align_index: [bowtie2]      # no effect here: indexes are found on disk
//!   index_dir: /data/hg38/index # where the index folders are, instead of next to the FASTA
//! ```
//!
//! One top-level key per reference; `fasta`, `gtf`, `index_dir` and `indexes` are read, every
//! other key of an entry (`align_index`, `jellyfish`, `source`, ...) is listed in
//! [`Entry::ignored`] (a run notes the ones it does not know, `W0600`).
//! A relative path is taken relative to the directory of the registry file (0.7.0: relative
//! to the working directory). The reader understands the subset of YAML such files use:
//! block mappings, one-line flow mappings, quoted scalars, comments.

use crate::{ErrorKind, RefError};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    pub name: String,
    pub fasta: Option<PathBuf>,
    pub gtf: Option<PathBuf>,
    /// Keys of the entry that this version does not read.
    pub ignored: Vec<String>,
    /// `index_dir`: where the derived index folders live instead of next to the FASTA.
    pub index_dir: Option<PathBuf>,
    /// `indexes`: prefixes of existing indexes by `<aligner>_<kind>` (`bowtie_transcript`).
    pub indexes: Vec<(String, PathBuf)>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Registry {
    pub path: PathBuf,
    pub entries: Vec<Entry>,
}

fn strip_comment(line: &str) -> &str {
    let mut quote: Option<char> = None;
    let mut previous = ' ';
    for (i, c) in line.char_indices() {
        match quote {
            Some(q) if c == q => quote = None,
            Some(_) => {}
            None if c == '"' || c == '\'' => quote = Some(c),
            None if c == '#' && (i == 0 || previous.is_whitespace()) => return &line[..i],
            None => {}
        }
        previous = c;
    }
    line
}

fn scalar(text: &str) -> String {
    let t = text.trim();
    let quoted = t.len() >= 2
        && ((t.starts_with('"') && t.ends_with('"')) || (t.starts_with('\'') && t.ends_with('\'')));
    if quoted {
        t[1..t.len() - 1].to_string()
    } else {
        t.to_string()
    }
}

/// `key: value` at the top level of a line or of a flow mapping; `None` when there is no
/// key separator (`: ` or a final `:`).
fn key_value(text: &str) -> Option<(String, &str)> {
    let t = text.trim();
    let at = t
        .char_indices()
        .find(|(i, c)| *c == ':' && t[i + 1..].chars().next().is_none_or(char::is_whitespace))?
        .0;
    Some((scalar(&t[..at]), t[at + 1..].trim()))
}

/// The items of a one-line flow mapping `{a: 1, b: [x, y]}`, split at top-level commas.
fn flow_items(text: &str) -> Vec<&str> {
    let inner = &text[1..text.len() - 1];
    let mut out = Vec::new();
    let (mut depth, mut from) = (0i32, 0usize);
    for (i, c) in inner.char_indices() {
        match c {
            '[' | '{' => depth += 1,
            ']' | '}' => depth -= 1,
            ',' if depth == 0 => {
                out.push(&inner[from..i]);
                from = i + 1;
            }
            _ => {}
        }
    }
    out.push(&inner[from..]);
    out
}

impl Registry {
    pub fn load(path: &Path) -> Result<Registry, RefError> {
        let text = std::fs::read_to_string(path).map_err(|e| RefError::io(path, e))?;
        Registry::parse(&text, path)
    }

    pub fn parse(text: &str, path: &Path) -> Result<Registry, RefError> {
        let base = path.parent().unwrap_or(Path::new("."));
        let resolve = |value: &str| -> PathBuf {
            let p = PathBuf::from(scalar(value));
            if p.is_absolute() {
                p
            } else {
                base.join(p)
            }
        };
        let mut entries: Vec<Entry> = Vec::new();
        // Indentation of the keys of the current entry; deeper lines belong to a nested value.
        let mut key_indent: Option<usize> = None;
        let set = |entry: &mut Entry, key: String, value: &str| match key.as_str() {
            "fasta" if !value.is_empty() => entry.fasta = Some(resolve(value)),
            "gtf" if !value.is_empty() => entry.gtf = Some(resolve(value)),
            "index_dir" if !value.is_empty() => entry.index_dir = Some(resolve(value)),
            "indexes" => {
                if value.starts_with('{') && value.ends_with('}') {
                    for item in flow_items(value) {
                        if let Some((k, v)) = key_value(item).filter(|(_, v)| !v.is_empty()) {
                            entry.indexes.push((k, resolve(v)));
                        }
                    }
                }
            }
            _ => entry.ignored.push(key),
        };
        // The key whose block value (deeper lines) is being read.
        let mut block: Option<String> = None;
        for (number, raw) in text.lines().enumerate() {
            let line = strip_comment(raw).trim_end();
            if line.trim().is_empty() || line.trim() == "---" {
                continue;
            }
            let indent = line.len() - line.trim_start().len();
            let bad = |what: &str| RefError::format(path, format!("line {}: {what}", number + 1));
            if indent == 0 {
                let (name, value) = key_value(line)
                    .ok_or_else(|| bad("expected `NAME:` (a reference of the registry)"))?;
                let mut entry = Entry {
                    name,
                    fasta: None,
                    gtf: None,
                    index_dir: None,
                    indexes: Vec::new(),
                    ignored: Vec::new(),
                };
                if value.starts_with('{') && value.ends_with('}') {
                    for item in flow_items(value) {
                        if let Some((key, v)) = key_value(item) {
                            set(&mut entry, key, v);
                        }
                    }
                } else if !value.is_empty() {
                    return Err(bad("a reference must be a mapping with `fasta` and `gtf`"));
                }
                entries.push(entry);
                key_indent = None;
                block = None;
                continue;
            }
            let Some(entry) = entries.last_mut() else {
                return Err(bad("an indented line before the first reference"));
            };
            let level = *key_indent.get_or_insert(indent);
            if indent > level || line.trim_start().starts_with('-') {
                // Inside a nested value: the block mapping of `indexes`, or a block list.
                if block.as_deref() == Some("indexes") && indent > level {
                    if let Some((k, v)) = key_value(line).filter(|(_, v)| !v.is_empty()) {
                        entry.indexes.push((k, resolve(v)));
                    }
                }
                continue;
            }
            let (key, value) = key_value(line).ok_or_else(|| bad("expected `key: value`"))?;
            block = value.is_empty().then(|| key.clone());
            set(entry, key, value);
        }
        Ok(Registry {
            path: path.to_path_buf(),
            entries,
        })
    }

    pub fn names(&self) -> Vec<&str> {
        self.entries.iter().map(|e| e.name.as_str()).collect()
    }

    /// The entry of `reference NAME`.
    pub fn resolve(&self, name: &str) -> Result<&Entry, RefError> {
        self.entries.iter().find(|e| e.name == name).ok_or_else(|| {
            RefError::new(
                ErrorKind::NotFound,
                format!(
                    "reference `{name}` is not in the registry {} (it has: {})",
                    self.path.display(),
                    if self.entries.is_empty() {
                        "no entry".to_string()
                    } else {
                        self.names().join(", ")
                    }
                ),
            )
        })
    }
}
