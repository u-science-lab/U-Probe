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
    /// The values of the keys in [`Entry::ignored`] that are scalars or lists, as text: a
    /// scalar unquoted, a list as `[a, b]`; a nested mapping is not kept. `uprobe-upl genome`
    /// reads them (`description`, `align_index`, `jellyfish`).
    pub values: Vec<(String, String)>,
}

impl Entry {
    /// An entry with neither files nor keys.
    pub fn new(name: &str) -> Entry {
        Entry {
            name: name.to_string(),
            fasta: None,
            gtf: None,
            ignored: Vec::new(),
            index_dir: None,
            indexes: Vec::new(),
            values: Vec::new(),
        }
    }

    /// The value of a key in [`Entry::values`].
    pub fn value(&self, key: &str) -> Option<&str> {
        self.values
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }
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
    if t.len() >= 2 && t.starts_with('\'') && t.ends_with('\'') {
        // YAML single quotes: `''` is one quote.
        return t[1..t.len() - 1].replace("''", "'");
    }
    if t.len() >= 2 && t.starts_with('"') && t.ends_with('"') {
        // The escapes a path or a description can hold.
        let mut out = String::new();
        let mut chars = t[1..t.len() - 1].chars();
        while let Some(c) = chars.next() {
            match (c, c == '\\') {
                (_, true) => match chars.next() {
                    Some('n') => out.push('\n'),
                    Some('t') => out.push('\t'),
                    Some(other) => out.push(other),
                    None => out.push('\\'),
                },
                (c, false) => out.push(c),
            }
        }
        return out;
    }
    t.to_string()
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
            _ => {
                if !value.is_empty() && !value.starts_with('{') {
                    let kept = if value.starts_with('[') {
                        value.to_string()
                    } else {
                        scalar(value)
                    };
                    entry.values.push((key.clone(), kept));
                }
                entry.ignored.push(key);
            }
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
                let mut entry = Entry::new(&name);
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
                } else if let (Some(key), Some(item)) =
                    (block.as_deref(), line.trim_start().strip_prefix('-'))
                {
                    // A block list of a key that is not read: kept as `[a, b]`.
                    let item = scalar(item);
                    match entry.values.iter_mut().find(|(k, _)| k == key) {
                        Some((_, list)) => {
                            list.pop();
                            if list.len() > 1 {
                                list.push_str(", ");
                            }
                            list.push_str(&item);
                            list.push(']');
                        }
                        None => entry.values.push((key.to_string(), format!("[{item}]"))),
                    }
                } else if let (Some(key), Some((k, v))) = (block.as_deref(), key_value(line)) {
                    // A nested mapping of a key that is not read (`source:` of `genome
                    // fetch`): its scalars are kept as `source.release`.
                    if indent > level && !v.is_empty() {
                        entry.values.push((format!("{key}.{k}"), scalar(v)));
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

// ---------------------------------------------------------------------------------------------
// Where the registry is (`compiler/spec/yaml.md`, "The genome registry")

/// The environment variable that names the registry when `-g/--genomes` is not given.
pub const ENV: &str = "UPL_GENOMES";
/// The file name of the registry in the current directory and in the user's directory.
pub const FILE_NAME: &str = "genomes.yaml";

/// How the registry of a command was chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Origin {
    /// `-g/--genomes FILE`.
    Flag,
    /// The environment variable `UPL_GENOMES`.
    Env,
    /// `genomes.yaml` of the current directory.
    CurrentDir,
    /// `$XDG_CONFIG_HOME/uprobe/genomes.yaml`, else `~/.config/uprobe/genomes.yaml`.
    User,
}

impl Origin {
    pub fn describe(self) -> &'static str {
        match self {
            Origin::Flag => "given with --genomes",
            Origin::Env => "named by $UPL_GENOMES",
            Origin::CurrentDir => "genomes.yaml of the current directory",
            Origin::User => "the user's registry",
        }
    }
}

/// A registry file and how it was chosen.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Located {
    pub path: PathBuf,
    pub origin: Origin,
}

impl Located {
    /// `note: reference registry FILE (how)`, for standard error.
    pub fn note(&self) -> String {
        format!(
            "note: reference registry {} ({})",
            self.path.display(),
            self.origin.describe()
        )
    }
}

fn env_path(name: &str) -> Option<PathBuf> {
    std::env::var_os(name)
        .filter(|v| !v.is_empty())
        .map(PathBuf::from)
}

/// The user's registry: `$XDG_CONFIG_HOME/uprobe/genomes.yaml` when `XDG_CONFIG_HOME` is set to
/// an absolute path, else `$HOME/.config/uprobe/genomes.yaml`; `None` without either.
pub fn user_registry() -> Option<PathBuf> {
    let config = env_path("XDG_CONFIG_HOME")
        .filter(|p| p.is_absolute())
        .or_else(|| env_path("HOME").map(|h| h.join(".config")))?;
    Some(config.join("uprobe").join(FILE_NAME))
}

/// The registry a command reads: `flag` (`-g FILE`); else `$UPL_GENOMES`; else `genomes.yaml`
/// of the current directory; else the user's registry ([`user_registry`]). The first two are
/// taken as given (a missing file is reported when it is read); the last two only when they
/// exist. `None` when none applies.
pub fn locate(flag: Option<&Path>) -> Option<Located> {
    if let Some(path) = flag {
        return Some(Located {
            path: path.to_path_buf(),
            origin: Origin::Flag,
        });
    }
    if let Some(path) = env_path(ENV) {
        return Some(Located {
            path,
            origin: Origin::Env,
        });
    }
    let local = PathBuf::from(FILE_NAME);
    if local.is_file() {
        return Some(Located {
            path: local,
            origin: Origin::CurrentDir,
        });
    }
    user_registry().filter(|p| p.is_file()).map(|path| Located {
        path,
        origin: Origin::User,
    })
}

/// The registry a command writes (`uprobe-upl genome fetch | add`): as [`locate`], except that
/// the user's registry is chosen (to be created) when no other applies.
pub fn locate_for_writing(flag: Option<&Path>) -> Result<Located, RefError> {
    if let Some(found) = locate(flag) {
        return Ok(found);
    }
    user_registry()
        .map(|path| Located {
            path,
            origin: Origin::User,
        })
        .ok_or_else(|| {
            RefError::new(
                ErrorKind::NotFound,
                "no registry to write: pass --genomes FILE or set UPL_GENOMES (neither \
                 XDG_CONFIG_HOME nor HOME is set, so there is no user registry)"
                    .to_string(),
            )
        })
}

/// The places [`locate`] looks, in order, with what it found there: for messages when no
/// registry was found.
pub fn searched() -> String {
    let env = match env_path(ENV) {
        Some(p) => format!("${ENV} ({})", p.display()),
        None => format!("${ENV} (not set)"),
    };
    let user = match user_registry() {
        Some(p) => format!("{} (not found)", p.display()),
        None => "the user's registry (neither XDG_CONFIG_HOME nor HOME is set)".to_string(),
    };
    format!("--genomes FILE (not given), {env}, ./{FILE_NAME} (not found), {user}")
}

// ---------------------------------------------------------------------------------------------
// Writing entries

/// A value of a registry entry as `uprobe-upl genome` writes it.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Str(String),
    Int(i64),
    Bool(bool),
    List(Vec<String>),
    Map(Vec<(String, Value)>),
    /// Text kept from the entry being replaced, written as it was read.
    Raw(String),
}

/// A string as a YAML scalar: plain when that reads back as the same string, else in single
/// quotes.
pub fn yaml_scalar(text: &str) -> String {
    let plain = text
        .chars()
        .next()
        .is_some_and(|c| c.is_alphanumeric() || "/._".contains(c))
        && text
            .chars()
            .all(|c| c.is_alphanumeric() || " /._()+,=-~".contains(c))
        && !text.ends_with(' ')
        && !matches!(
            text.to_ascii_lowercase().as_str(),
            "true" | "false" | "yes" | "no" | "on" | "off" | "null" | "y" | "n"
        )
        && text.parse::<f64>().is_err()
        && !text.starts_with("0x")
        && !text.starts_with("0o");
    if plain {
        text.to_string()
    } else {
        format!("'{}'", text.replace('\'', "''"))
    }
}

fn emit_value(key: &str, value: &Value, indent: usize, out: &mut String) {
    let pad = " ".repeat(indent);
    match value {
        Value::Str(s) => out.push_str(&format!("{pad}{key}: {}\n", yaml_scalar(s))),
        Value::Int(n) => out.push_str(&format!("{pad}{key}: {n}\n")),
        Value::Bool(b) => out.push_str(&format!("{pad}{key}: {b}\n")),
        Value::Raw(r) => out.push_str(&format!("{pad}{key}: {r}\n")),
        Value::List(items) if items.is_empty() => out.push_str(&format!("{pad}{key}: []\n")),
        Value::List(items) => {
            out.push_str(&format!("{pad}{key}:\n"));
            for item in items {
                out.push_str(&format!("{pad}  - {}\n", yaml_scalar(item)));
            }
        }
        Value::Map(items) => {
            out.push_str(&format!("{pad}{key}:\n"));
            for (k, v) in items {
                emit_value(k, v, indent + 2, out);
            }
        }
    }
}

/// The text of one registry entry, `NAME:` and its keys in block style.
pub fn entry_text(name: &str, keys: &[(String, Value)]) -> String {
    let mut out = format!("{}:\n", yaml_scalar(name));
    for (k, v) in keys {
        emit_value(k, v, 2, &mut out);
    }
    out
}

/// `text` with the entry `name` replaced by `entry` (the text of [`entry_text`]), or `entry`
/// appended when there is none. Every other line, comments included, is kept.
pub fn upsert(text: &str, name: &str, entry: &str) -> String {
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    let top_level = |line: &str| {
        let l = strip_comment(line).trim_end();
        !l.trim().is_empty() && !l.starts_with(char::is_whitespace) && l.trim() != "---"
    };
    let start = lines.iter().position(|l| {
        top_level(l) && key_value(strip_comment(l).trim_end()).is_some_and(|(k, _)| k == name)
    });
    let Some(start) = start else {
        let mut out = text.to_string();
        if !out.is_empty() && !out.ends_with('\n') {
            out.push('\n');
        }
        if !out.trim().is_empty() && !out.ends_with("\n\n") {
            out.push('\n');
        }
        out.push_str(entry);
        return out;
    };
    // The entry runs to the next top-level line; blank lines and comments at the start of a
    // line just before that line belong to what follows.
    let mut end = lines
        .iter()
        .enumerate()
        .skip(start + 1)
        .find(|(_, l)| top_level(l))
        .map_or(lines.len(), |(i, _)| i);
    while end > start + 1 {
        let l = lines[end - 1];
        if l.trim().is_empty() || l.starts_with('#') {
            end -= 1;
        } else {
            break;
        }
    }
    let mut out: String = lines[..start].concat();
    out.push_str(entry);
    out.push_str(&lines[end..].concat());
    out
}

/// Writes `text` to `path` through a temporary file in the same directory, creating the
/// directory.
pub fn write_atomic(path: &Path, text: &str) -> Result<(), RefError> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| RefError::io(dir, e))?;
    }
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    std::fs::write(&tmp, text).map_err(|e| RefError::io(&tmp, e))?;
    std::fs::rename(&tmp, path).map_err(|e| RefError::io(path, e))
}
