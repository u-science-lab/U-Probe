//! The per-user plugin registry (`plugins.toml`).

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::error::{config_error, io_error, PluginError};

/// File name of the registry inside the configuration directory.
pub const REGISTRY_FILE: &str = "plugins.toml";
/// Per-request timeout of a plugin registered without one.
pub const DEFAULT_TIMEOUT_SECS: u64 = 600;

fn default_timeout() -> u64 {
    DEFAULT_TIMEOUT_SECS
}

/// A file recorded at registration, with its content hash.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FileHash {
    pub path: String,
    pub sha256: String,
}

/// One registered plugin.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Entry {
    pub name: String,
    /// Absolute path of the executable.
    pub command: String,
    #[serde(default)]
    pub args: Vec<String>,
    /// SHA-256 of the executable file.
    pub sha256: String,
    /// Arguments that named an existing regular file at registration (absolute), with hashes.
    #[serde(default)]
    pub files: Vec<FileHash>,
    #[serde(default = "default_timeout")]
    pub timeout_secs: u64,
}

impl Entry {
    /// Re-hash the executable and the recorded files; a difference is
    /// [`PluginError::HashChanged`].
    pub fn verify(&self) -> Result<(), PluginError> {
        let recorded = std::iter::once((&self.command, &self.sha256))
            .chain(self.files.iter().map(|f| (&f.path, &f.sha256)));
        for (path, expected) in recorded {
            // A file that is gone or unreadable has changed, too.
            let same = sha256_file(Path::new(path)).is_ok_and(|actual| &actual == expected);
            if !same {
                return Err(PluginError::HashChanged {
                    plugin: self.name.clone(),
                    path: path.clone(),
                });
            }
        }
        Ok(())
    }
}

#[derive(Default, Serialize, Deserialize)]
struct FileFormat {
    #[serde(default, rename = "plugin")]
    plugins: Vec<Entry>,
}

/// The registered plugins of one configuration directory.
#[derive(Debug, Clone)]
pub struct Registry {
    dir: PathBuf,
    entries: BTreeMap<String, Entry>,
}

/// `$UPL_CONFIG_DIR` if set (and not empty), else `<user config dir>/uprobe-upl`.
pub fn default_config_dir() -> Result<PathBuf, PluginError> {
    match std::env::var_os("UPL_CONFIG_DIR") {
        Some(dir) if !dir.is_empty() => Ok(PathBuf::from(dir)),
        _ => dirs::config_dir()
            .map(|d| d.join("uprobe-upl"))
            .ok_or_else(|| {
                config_error("cannot find the user configuration directory; set UPL_CONFIG_DIR")
            }),
    }
}

/// Lower-case hexadecimal SHA-256 of a file's content.
pub fn sha256_file(path: &Path) -> Result<String, PluginError> {
    let context = || format!("cannot read `{}`", path.display());
    let mut file = fs::File::open(path).map_err(|e| io_error(context(), e))?;
    let mut hasher = Sha256::new();
    let mut buffer = vec![0u8; 1 << 16];
    loop {
        let n = file.read(&mut buffer).map_err(|e| io_error(context(), e))?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect())
}

fn is_plugin_name(name: &str) -> bool {
    let mut chars = name.chars();
    matches!(chars.next(), Some(c) if c.is_ascii_alphabetic() || c == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn absolute(path: &Path) -> Result<String, PluginError> {
    let abs = std::path::absolute(path)
        .map_err(|e| io_error(format!("cannot resolve `{}`", path.display()), e))?;
    abs.to_str()
        .map(str::to_string)
        .ok_or_else(|| config_error(format!("path `{}` is not valid UTF-8", abs.display())))
}

fn is_executable(path: &Path) -> bool {
    let Ok(meta) = fs::metadata(path) else {
        return false;
    };
    if !meta.is_file() {
        return false;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        meta.permissions().mode() & 0o111 != 0
    }
    #[cfg(not(unix))]
    {
        true
    }
}

/// A command without `/` is looked up on `PATH` (now, never again); a path is made absolute.
fn resolve_command(command: &str) -> Result<String, PluginError> {
    if command.is_empty() {
        return Err(config_error("the plugin command is empty"));
    }
    let has_separator = command.contains('/') || command.contains(std::path::MAIN_SEPARATOR);
    if has_separator {
        let path = absolute(Path::new(command))?;
        if !is_executable(Path::new(&path)) {
            return Err(config_error(format!("`{path}` is not an executable file")));
        }
        return Ok(path);
    }
    let path_var = std::env::var_os("PATH").unwrap_or_default();
    for dir in std::env::split_paths(&path_var) {
        if dir.as_os_str().is_empty() {
            continue;
        }
        let candidate = dir.join(command);
        if is_executable(&candidate) {
            return absolute(&candidate);
        }
    }
    Err(config_error(format!(
        "command `{command}` was not found on PATH"
    )))
}

impl Registry {
    /// Load the registry of [`default_config_dir`].
    pub fn load() -> Result<Registry, PluginError> {
        Registry::load_from(default_config_dir()?)
    }

    /// Load the registry of `dir`. A missing file is an empty registry.
    pub fn load_from(dir: impl Into<PathBuf>) -> Result<Registry, PluginError> {
        let dir = dir.into();
        let path = dir.join(REGISTRY_FILE);
        let mut entries = BTreeMap::new();
        match fs::read_to_string(&path) {
            Ok(text) => {
                let file: FileFormat = toml::from_str(&text)
                    .map_err(|e| config_error(format!("cannot read `{}`: {e}", path.display())))?;
                for entry in file.plugins {
                    if !is_plugin_name(&entry.name) {
                        return Err(config_error(format!(
                            "`{}`: `{}` is not a valid plugin name",
                            path.display(),
                            entry.name
                        )));
                    }
                    let name = entry.name.clone();
                    if entries.insert(name.clone(), entry).is_some() {
                        return Err(config_error(format!(
                            "`{}`: plugin `{name}` is listed twice",
                            path.display()
                        )));
                    }
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(io_error(format!("cannot read `{}`", path.display()), e)),
        }
        Ok(Registry { dir, entries })
    }

    /// The directory this registry was loaded from.
    pub fn config_dir(&self) -> &Path {
        &self.dir
    }

    /// The registry file (`config_dir()/plugins.toml`).
    pub fn path(&self) -> PathBuf {
        self.dir.join(REGISTRY_FILE)
    }

    /// Write the registry file, creating the directory if needed.
    pub fn save(&self) -> Result<(), PluginError> {
        let file = FileFormat {
            plugins: self.entries.values().cloned().collect(),
        };
        let body = toml::to_string_pretty(&file)
            .map_err(|e| config_error(format!("cannot serialise the plugin registry: {e}")))?;
        let text = format!(
            "# Plugins registered for uprobe-upl. Written by `uprobe-upl plugin add`; do not edit.\n\n{body}"
        );
        fs::create_dir_all(&self.dir)
            .map_err(|e| io_error(format!("cannot create `{}`", self.dir.display()), e))?;
        let path = self.path();
        let tmp = self
            .dir
            .join(format!("{REGISTRY_FILE}.tmp{}", std::process::id()));
        fs::write(&tmp, text)
            .map_err(|e| io_error(format!("cannot write `{}`", tmp.display()), e))?;
        fs::rename(&tmp, &path).map_err(|e| {
            let _ = fs::remove_file(&tmp);
            io_error(format!("cannot write `{}`", path.display()), e)
        })
    }

    /// Register `name` (replacing an entry of that name). Resolves the command, makes file
    /// arguments absolute and records the content hashes. `timeout_secs` defaults to
    /// [`DEFAULT_TIMEOUT_SECS`]. Call [`Registry::save`] to persist.
    pub fn add(
        &mut self,
        name: &str,
        command: &str,
        args: &[String],
        timeout_secs: Option<u64>,
    ) -> Result<&Entry, PluginError> {
        if !is_plugin_name(name) {
            return Err(config_error(format!(
                "`{name}` is not a valid plugin name (letters, digits and `_`, not starting with a digit)"
            )));
        }
        let timeout_secs = timeout_secs.unwrap_or(DEFAULT_TIMEOUT_SECS);
        if timeout_secs == 0 {
            return Err(config_error("the plugin timeout must be at least 1 s"));
        }
        let command = resolve_command(command)?;
        let sha256 = sha256_file(Path::new(&command))?;
        let mut stored_args = Vec::with_capacity(args.len());
        let mut files: Vec<FileHash> = Vec::new();
        for arg in args {
            let is_file = fs::metadata(arg).is_ok_and(|m| m.is_file());
            if !is_file {
                stored_args.push(arg.clone());
                continue;
            }
            let path = absolute(Path::new(arg))?;
            if !files.iter().any(|f| f.path == path) {
                files.push(FileHash {
                    sha256: sha256_file(Path::new(&path))?,
                    path: path.clone(),
                });
            }
            stored_args.push(path);
        }
        let entry = Entry {
            name: name.to_string(),
            command,
            args: stored_args,
            sha256,
            files,
            timeout_secs,
        };
        self.entries.insert(name.to_string(), entry);
        Ok(&self.entries[name])
    }

    /// Remove `name`; `false` when it was not registered.
    pub fn remove(&mut self, name: &str) -> bool {
        self.entries.remove(name).is_some()
    }

    pub fn get(&self, name: &str) -> Option<&Entry> {
        self.entries.get(name)
    }

    /// Like [`Registry::get`], with [`PluginError::NotRegistered`] for a missing name.
    pub fn require(&self, name: &str) -> Result<&Entry, PluginError> {
        self.get(name).ok_or_else(|| PluginError::NotRegistered {
            name: name.to_string(),
        })
    }

    /// The entries, sorted by name.
    pub fn iter(&self) -> impl Iterator<Item = &Entry> {
        self.entries.values()
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}
