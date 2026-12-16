//! The on-disk cache of external measurement results (`compiler/spec/extern.md` section 7).
//!
//! A result is addressed by the SHA-256 of everything it may depend on ([`Scope`] for what a
//! whole measurement shares, [`Scope::item_key`] for one item). The [`Store`] keeps one
//! directory per scope with immutable shard files, each written to a temporary file and
//! renamed, so that concurrent runs and a run killed half-way leave only complete shards or
//! files that readers skip.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use serde_json::{json, Map, Value};
use sha2::{Digest, Sha256};

use crate::registry::Entry;

/// Version of the key composition and of the shard format; part of every key.
pub const CACHE_FORMAT: u64 = 1;
/// The environment variable that names the per-user cache directory.
pub const CACHE_DIR_VAR: &str = "UPL_CACHE_DIR";
/// The subdirectory of the cache directory that holds plugin results.
pub const PLUGIN_SUBDIR: &str = "plugins";
/// A scope with more shard files than this is merged into one after a measurement.
pub const COMPACT_ABOVE: usize = 32;

const SHARD_EXT: &str = "jsonl";
const SCOPE_FILE: &str = "scope.json";
const TMP_PREFIX: &str = ".tmp-";
const FLOAT_KEY: &str = "$f64";

/// The key of one cached item.
pub type Key = [u8; 32];

/// `$UPL_CACHE_DIR` if set (and not empty), else `<user cache dir>/uprobe-upl`.
pub fn default_cache_dir() -> Option<PathBuf> {
    match std::env::var_os(CACHE_DIR_VAR) {
        Some(dir) if !dir.is_empty() => Some(PathBuf::from(dir)),
        _ => dirs::cache_dir().map(|d| d.join("uprobe-upl")),
    }
}

/// Where plugin results are kept: `plugins/` under `dir` (`--cache-dir`), or under
/// [`default_cache_dir`]. `None`: there is no per-user cache directory on this machine.
pub fn plugin_cache_dir(dir: Option<&Path>) -> Option<PathBuf> {
    dir.map(Path::to_path_buf)
        .or_else(default_cache_dir)
        .map(|d| d.join(PLUGIN_SUBDIR))
}

/// JSON with the keys of every object sorted and no white space.
pub fn canonical(value: &Value) -> String {
    fn write(value: &Value, out: &mut String) {
        match value {
            Value::Object(map) => {
                let mut keys: Vec<&String> = map.keys().collect();
                keys.sort();
                out.push('{');
                for (i, key) in keys.into_iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    out.push_str(&Value::String(key.clone()).to_string());
                    out.push(':');
                    write(&map[key], out);
                }
                out.push('}');
            }
            Value::Array(items) => {
                out.push('[');
                for (i, item) in items.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    write(item, out);
                }
                out.push(']');
            }
            scalar => out.push_str(&scalar.to_string()),
        }
    }
    let mut out = String::new();
    write(value, &mut out);
    out
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn unhex(text: &str) -> Option<Key> {
    if text.len() != 64 || !text.is_ascii() {
        return None;
    }
    let mut key = [0u8; 32];
    for (i, byte) in key.iter_mut().enumerate() {
        *byte = u8::from_str_radix(&text[2 * i..2 * i + 2], 16).ok()?;
    }
    Some(key)
}

/// What identifies a plugin for the cache: the registered name, the hash of its executable,
/// its arguments with every recorded file replaced by the hash of its content, and the
/// version the plugin reports in the handshake. Paths and the timeout are not part of it.
pub fn plugin_identity(entry: &Entry, version: &str) -> Value {
    let args: Vec<Value> = entry
        .args
        .iter()
        .map(|arg| match entry.files.iter().find(|f| &f.path == arg) {
            Some(file) => json!({ "file_sha256": file.sha256 }),
            None => json!(arg),
        })
        .collect();
    json!({
        "name": entry.name,
        "version": version,
        "executable_sha256": entry.sha256,
        "args": args,
    })
}

/// Everything the results of one external measurement share: the key material without the
/// per-item sequences.
#[derive(Clone)]
pub struct Scope {
    plugin: String,
    function: String,
    description: Value,
    id: String,
    hasher: Sha256,
}

impl Scope {
    /// `plugin`: [`plugin_identity`]. `signature`: the canonical bound signature. `args`: the
    /// batch arguments as sent on the wire. `reference`: the identity of the bound reference,
    /// for a function with the flag `reference` only.
    pub fn new(
        plugin: &Value,
        function: &str,
        signature: &str,
        args: &Map<String, Value>,
        reference: Option<&Value>,
    ) -> Scope {
        let mut description = json!({
            "format": CACHE_FORMAT,
            "plugin": plugin,
            "function": function,
            "signature": signature,
            "args": args,
        });
        if let Some(reference) = reference {
            description["reference"] = reference.clone();
        }
        let mut hasher = Sha256::new();
        hasher.update(canonical(&description).as_bytes());
        let id = hex(&hasher.clone().finalize());
        Scope {
            plugin: plugin["name"].as_str().unwrap_or("").to_string(),
            function: function.to_string(),
            description,
            id,
            hasher,
        }
    }

    /// SHA-256 (hexadecimal) of the canonical JSON of the scope.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// The key of one item: SHA-256 over the canonical scope, a line feed, and the canonical
    /// JSON of the item's sequence arguments (the wire item without its `k`).
    pub fn item_key(&self, item: &Value) -> Key {
        let mut sequences = item.as_object().cloned().unwrap_or_default();
        sequences.remove("k");
        let mut hasher = self.hasher.clone();
        hasher.update(b"\n");
        hasher.update(canonical(&Value::Object(sequences)).as_bytes());
        hasher.finalize().into()
    }
}

/// A value as it is stored: every number that is not an integer becomes
/// `{"$f64": "<16 hex digits of its bits>"}`, so that reading it back gives the same bits
/// whatever the JSON parser does with decimal text. `None`: the value itself holds such an
/// object and cannot be stored.
fn encode(value: &Value) -> Option<Value> {
    Some(match value {
        Value::Number(n) if n.is_f64() => {
            json!({ FLOAT_KEY: format!("{:016x}", n.as_f64()?.to_bits()) })
        }
        Value::Array(items) => Value::Array(items.iter().map(encode).collect::<Option<_>>()?),
        Value::Object(map) => {
            if map.contains_key(FLOAT_KEY) {
                return None;
            }
            let mut out = Map::new();
            for (key, item) in map {
                out.insert(key.clone(), encode(item)?);
            }
            Value::Object(out)
        }
        other => other.clone(),
    })
}

fn decode(value: &Value) -> Option<Value> {
    Some(match value {
        Value::Object(map) if map.contains_key(FLOAT_KEY) => {
            let bits = map.get(FLOAT_KEY)?.as_str().filter(|s| s.len() == 16)?;
            if map.len() != 1 {
                return None;
            }
            let number = f64::from_bits(u64::from_str_radix(bits, 16).ok()?);
            Value::Number(serde_json::Number::from_f64(number)?)
        }
        Value::Array(items) => Value::Array(items.iter().map(decode).collect::<Option<_>>()?),
        Value::Object(map) => {
            let mut out = Map::new();
            for (key, item) in map {
                out.insert(key.clone(), decode(item)?);
            }
            Value::Object(out)
        }
        other => other.clone(),
    })
}

/// One cached result: the value and the item's `details`, if the plugin gave any.
#[derive(Debug, Clone, PartialEq)]
pub struct Cached {
    pub value: Value,
    pub details: Option<Value>,
}

/// The entries of one scope in memory, with the shard files they were read from.
#[derive(Default)]
pub struct Loaded {
    pub entries: HashMap<Key, Cached>,
    shards: Vec<PathBuf>,
}

impl Loaded {
    /// The number of shard files of the scope this process knows of.
    pub fn shards(&self) -> usize {
        self.shards.len()
    }
}

/// Totals of one function of one plugin in a store.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Stats {
    pub plugin: String,
    pub function: String,
    /// Distinct argument scopes (plugin version, arguments, ...).
    pub scopes: usize,
    /// Distinct cached items.
    pub entries: usize,
    pub files: usize,
    pub bytes: u64,
}

/// The cache directory of plugin results.
#[derive(Debug, Clone)]
pub struct Store {
    root: PathBuf,
}

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn safe(name: &str) -> String {
    let cleaned: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if cleaned.is_empty() {
        "_".into()
    } else {
        cleaned
    }
}

/// Writes `bytes` to a temporary file of `dir` and renames it to `name`.
fn write_atomic(dir: &Path, name: &str, bytes: &[u8]) -> io::Result<PathBuf> {
    fs::create_dir_all(dir)?;
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.subsec_nanos());
    let tmp = dir.join(format!(
        "{TMP_PREFIX}{}-{nanos}-{}",
        std::process::id(),
        COUNTER.fetch_add(1, Ordering::Relaxed)
    ));
    let path = dir.join(name);
    let written = fs::File::create(&tmp)
        .and_then(|mut file| file.write_all(bytes))
        .and_then(|()| fs::rename(&tmp, &path));
    if written.is_err() {
        let _ = fs::remove_file(&tmp);
    }
    written.map(|()| path)
}

/// The entries of a shard file. Anything unreadable is skipped: a file of another scope or
/// format gives nothing, a line that does not parse (a truncated file) is ignored.
fn read_shard(path: &Path, scope_id: Option<&str>, mut each: impl FnMut(Key, &Value)) {
    let Ok(file) = fs::File::open(path) else {
        return;
    };
    let mut lines = BufReader::new(file).split(b'\n');
    let header = lines
        .next()
        .and_then(Result::ok)
        .and_then(|line| serde_json::from_slice::<Value>(&line).ok());
    let Some(header) = header else { return };
    if header["upl_plugin_cache"].as_u64() != Some(CACHE_FORMAT)
        || scope_id.is_some_and(|id| header["scope"].as_str() != Some(id))
    {
        return;
    }
    for line in lines {
        let Ok(line) = line else { return };
        let Ok(entry) = serde_json::from_slice::<Value>(&line) else {
            continue;
        };
        if let Some(key) = entry["i"].as_str().and_then(unhex) {
            each(key, &entry);
        }
    }
}

fn shard_files(dir: &Path) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|x| x == SHARD_EXT))
        .filter(|p| {
            p.file_name()
                .is_some_and(|n| !n.to_string_lossy().starts_with('.'))
        })
        .collect();
    files.sort();
    files
}

fn subdirs(dir: &Path) -> Vec<PathBuf> {
    let mut dirs: Vec<PathBuf> = fs::read_dir(dir)
        .into_iter()
        .flatten()
        .flatten()
        .map(|e| e.path())
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    dirs
}

fn name_of(path: &Path) -> String {
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

impl Store {
    /// The store at `root`, which need not exist (for reading, `stats` and `clear`).
    pub fn at(root: impl Into<PathBuf>) -> Store {
        Store { root: root.into() }
    }

    /// Creates `root` if needed and checks that a file can be written there.
    pub fn open(root: impl Into<PathBuf>) -> io::Result<Store> {
        let store = Store::at(root);
        if store.root.as_os_str().is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::NotFound,
                format!("no per-user cache directory; set {CACHE_DIR_VAR} or give --cache-dir"),
            ));
        }
        let probe = write_atomic(&store.root, ".probe", b"")?;
        let _ = fs::remove_file(probe);
        Ok(store)
    }

    pub fn root(&self) -> &Path {
        &self.root
    }

    /// `<root>/<plugin>/<function>/<first 32 hex digits of the scope id>`.
    pub fn scope_dir(&self, scope: &Scope) -> PathBuf {
        self.root
            .join(safe(&scope.plugin))
            .join(safe(&scope.function))
            .join(&scope.id[..32])
    }

    /// Reads every shard of the scope. A missing directory is an empty result.
    pub fn load(&self, scope: &Scope) -> Loaded {
        let mut loaded = Loaded::default();
        for path in shard_files(&self.scope_dir(scope)) {
            read_shard(&path, Some(&scope.id), |key, entry| {
                let value = entry.get("v").and_then(decode);
                let details = match entry.get("d") {
                    None => Some(None),
                    Some(d) => decode(d).map(Some),
                };
                if let (Some(value), Some(details)) = (value, details) {
                    loaded.entries.insert(key, Cached { value, details });
                }
            });
            loaded.shards.push(path);
        }
        loaded
    }

    fn shard_text(scope: &Scope, entries: &mut dyn Iterator<Item = (&Key, &Cached)>) -> String {
        let mut text = format!(
            "{}\n",
            json!({ "upl_plugin_cache": CACHE_FORMAT, "scope": scope.id })
        );
        for (key, cached) in entries {
            let Some(value) = encode(&cached.value) else {
                continue;
            };
            let mut line = Map::new();
            line.insert("i".into(), json!(hex(key)));
            line.insert("v".into(), value);
            if let Some(details) = &cached.details {
                match encode(details) {
                    Some(d) => line.insert("d".into(), d),
                    None => continue,
                };
            }
            text.push_str(&Value::Object(line).to_string());
            text.push('\n');
        }
        text
    }

    fn write_shard(&self, scope: &Scope, text: &str) -> io::Result<PathBuf> {
        let dir = self.scope_dir(scope);
        if !dir.join(SCOPE_FILE).exists() {
            let mut about = scope.description.clone();
            about["scope"] = json!(scope.id);
            write_atomic(&dir, SCOPE_FILE, format!("{about:#}\n").as_bytes())?;
        }
        let name = format!(
            "{}.{SHARD_EXT}",
            &hex(&Sha256::digest(text.as_bytes()))[..32]
        );
        write_atomic(&dir, &name, text.as_bytes())
    }

    /// Adds `entries` (the results of one plugin request) as one new shard file, and to
    /// `loaded`. Nothing is locked: the file is complete when it gets its name.
    pub fn append(
        &self,
        scope: &Scope,
        loaded: &mut Loaded,
        entries: Vec<(Key, Cached)>,
    ) -> io::Result<()> {
        if entries.is_empty() {
            return Ok(());
        }
        let text = Store::shard_text(scope, &mut entries.iter().map(|(k, c)| (k, c)));
        let path = self.write_shard(scope, &text)?;
        if !loaded.shards.contains(&path) {
            loaded.shards.push(path);
        }
        loaded.entries.extend(entries);
        Ok(())
    }

    /// Merges the shards of `loaded` into one file when there are more than
    /// [`COMPACT_ABOVE`]: the merged shard is written first, then the merged ones are
    /// removed. Shards other processes wrote meanwhile are not touched; a reader that lists a
    /// shard and finds it gone has a miss, never a wrong value.
    pub fn compact(&self, scope: &Scope, loaded: &mut Loaded) -> io::Result<()> {
        if loaded.shards.len() <= COMPACT_ABOVE {
            return Ok(());
        }
        let sorted: BTreeMap<&Key, &Cached> = loaded.entries.iter().collect();
        let text = Store::shard_text(scope, &mut sorted.into_iter());
        let merged = self.write_shard(scope, &text)?;
        for old in loaded.shards.drain(..) {
            if old != merged {
                let _ = fs::remove_file(old);
            }
        }
        loaded.shards.push(merged);
        Ok(())
    }

    /// Totals per plugin and function, sorted by name. Temporary files left by killed runs
    /// count as bytes and files, never as entries.
    pub fn stats(&self) -> Vec<Stats> {
        let mut out = Vec::new();
        for plugin in subdirs(&self.root) {
            for function in subdirs(&plugin) {
                let mut stats = Stats {
                    plugin: name_of(&plugin),
                    function: name_of(&function),
                    ..Stats::default()
                };
                for scope in subdirs(&function) {
                    stats.scopes += 1;
                    for file in fs::read_dir(&scope).into_iter().flatten().flatten() {
                        stats.files += 1;
                        stats.bytes += file.metadata().map_or(0, |m| m.len());
                    }
                    let mut keys: HashSet<Key> = HashSet::new();
                    for shard in shard_files(&scope) {
                        read_shard(&shard, None, |key, _| {
                            keys.insert(key);
                        });
                    }
                    stats.entries += keys.len();
                }
                out.push(stats);
            }
        }
        out
    }

    /// Removes the results of `plugin`, or of every plugin. Returns what was there
    /// ([`Store::stats`]) before.
    pub fn clear(&self, plugin: Option<&str>) -> io::Result<Vec<Stats>> {
        let before: Vec<Stats> = self
            .stats()
            .into_iter()
            .filter(|s| plugin.is_none_or(|p| s.plugin == p))
            .collect();
        for dir in subdirs(&self.root) {
            if plugin.is_none_or(|p| name_of(&dir) == p) {
                match fs::remove_dir_all(&dir) {
                    Err(e) if e.kind() != io::ErrorKind::NotFound => return Err(e),
                    _ => {}
                }
            }
        }
        Ok(before)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::registry::FileHash;

    fn entry() -> Entry {
        Entry {
            name: "demo".into(),
            command: "/usr/bin/python3".into(),
            args: vec!["/p/demo.py".into(), "--fast".into()],
            sha256: "aa".into(),
            files: vec![FileHash {
                path: "/p/demo.py".into(),
                sha256: "bb".into(),
            }],
            timeout_secs: 60,
        }
    }

    fn args(model: &str) -> Map<String, Value> {
        let mut args = Map::new();
        args.insert("model".into(), json!(model));
        args.insert("at".into(), json!({"sodium_mM": 390, "temperature_c": 37}));
        args
    }

    fn scope_of(entry: &Entry, version: &str, model: &str) -> Scope {
        Scope::new(
            &plugin_identity(entry, version),
            "toy_tm",
            "measure toy_tm(s:seq)->C",
            &args(model),
            None,
        )
    }

    fn temp(test: &str) -> PathBuf {
        let dir =
            std::env::temp_dir().join(format!("upl-plugin-cache-{}-{test}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        dir
    }

    fn cached(value: Value) -> Cached {
        Cached {
            value,
            details: None,
        }
    }

    #[test]
    fn canonical_sorts_keys_at_every_depth() {
        let a: Value =
            serde_json::from_str(r#"{"b":{"y":1,"x":[2,{"q":1,"p":2}]},"a":"s"}"#).unwrap();
        assert_eq!(
            canonical(&a),
            r#"{"a":"s","b":{"x":[2,{"p":2,"q":1}],"y":1}}"#
        );
    }

    #[test]
    fn every_part_of_the_key_changes_it() {
        let base = scope_of(&entry(), "0.1.0", "salt");
        assert_eq!(base.id(), scope_of(&entry(), "0.1.0", "salt").id());
        assert_eq!(base.id().len(), 64);
        let mut others = vec![
            scope_of(&entry(), "0.1.1", "salt"),
            scope_of(&entry(), "0.1.0", "basic"),
        ];
        let mut e = entry();
        e.sha256 = "ab".into();
        others.push(scope_of(&e, "0.1.0", "salt"));
        let mut e = entry();
        e.files[0].sha256 = "bc".into();
        others.push(scope_of(&e, "0.1.0", "salt"));
        let mut e = entry();
        e.args[1] = "--slow".into();
        others.push(scope_of(&e, "0.1.0", "salt"));
        let mut e = entry();
        e.name = "other".into();
        others.push(scope_of(&e, "0.1.0", "salt"));
        let identity = plugin_identity(&entry(), "0.1.0");
        others.push(Scope::new(
            &identity,
            "gc",
            "measure toy_tm(s:seq)->C",
            &args("salt"),
            None,
        ));
        others.push(Scope::new(
            &identity,
            "toy_tm",
            "measure toy_tm(s:seq)->float",
            &args("salt"),
            None,
        ));
        others.push(Scope::new(
            &identity,
            "toy_tm",
            "measure toy_tm(s:seq)->C",
            &args("salt"),
            Some(&json!({"fasta": {"sha256": "cc"}})),
        ));
        let mut ids: HashSet<String> = others.iter().map(|s| s.id().to_string()).collect();
        ids.insert(base.id().to_string());
        assert_eq!(ids.len(), others.len() + 1);
        // Where the plugin lives and its timeout are not part of the identity.
        let mut e = entry();
        e.command = "/opt/python3".into();
        e.args[0] = "/q/demo.py".into();
        e.files[0].path = "/q/demo.py".into();
        e.timeout_secs = 5;
        assert_eq!(scope_of(&e, "0.1.0", "salt").id(), base.id());
    }

    #[test]
    fn the_item_key_reads_the_sequences_and_not_k() {
        let scope = scope_of(&entry(), "0.1.0", "salt");
        let key = scope.item_key(&json!({"k": 0, "a": "ACGT", "b": "TT"}));
        assert_eq!(
            key,
            scope.item_key(&json!({"b": "TT", "k": 9, "a": "ACGT"}))
        );
        assert_ne!(
            key,
            scope.item_key(&json!({"k": 0, "a": "ACGA", "b": "TT"}))
        );
        assert_ne!(
            key,
            scope.item_key(&json!({"k": 0, "a": "TT", "b": "ACGT"}))
        );
        assert_ne!(
            key,
            scope.item_key(&json!({"k": 0, "a": "ACGTT", "b": "T"}))
        );
        let other = scope_of(&entry(), "0.1.0", "basic");
        assert_ne!(
            key,
            other.item_key(&json!({"k": 0, "a": "ACGT", "b": "TT"}))
        );
    }

    #[test]
    fn values_come_back_bit_for_bit() {
        let dir = temp("roundtrip");
        let store = Store::open(&dir).unwrap();
        let scope = scope_of(&entry(), "0.1.0", "salt");
        let mut loaded = store.load(&scope);
        assert!(loaded.entries.is_empty());
        let values = [
            json!(0.1 + 0.2),
            json!(-0.0),
            json!(5e-324),
            json!(1.7976931348623157e308),
            json!(-6.42),
            json!(3),
            json!(true),
        ];
        let entries: Vec<(Key, Cached)> = values
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let item = json!({"k": i, "s": format!("ACGT{i}")});
                let details = (i % 2 == 0).then(|| json!({"x": [0.3, "t", null], "n": i}));
                (
                    scope.item_key(&item),
                    Cached {
                        value: v.clone(),
                        details,
                    },
                )
            })
            .collect();
        store.append(&scope, &mut loaded, entries.clone()).unwrap();
        let again = store.load(&scope);
        assert_eq!(again.entries.len(), values.len());
        for (key, cached) in &entries {
            let read = &again.entries[key];
            assert_eq!(read, cached);
            assert_eq!(
                read.value.as_f64().map(f64::to_bits),
                cached.value.as_f64().map(f64::to_bits)
            );
            assert_eq!(read.value.is_f64(), cached.value.is_f64());
        }
        // Another scope sees nothing of it.
        assert!(store
            .load(&scope_of(&entry(), "0.2.0", "salt"))
            .entries
            .is_empty());
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn damaged_files_are_misses() {
        let dir = temp("damaged");
        let store = Store::open(&dir).unwrap();
        let scope = scope_of(&entry(), "0.1.0", "salt");
        let mut loaded = Loaded::default();
        let keys: Vec<Key> = (0..4)
            .map(|i| scope.item_key(&json!({"k": i, "s": format!("A{i}")})))
            .collect();
        let entries = keys.iter().map(|k| (*k, cached(json!(1.5)))).collect();
        store.append(&scope, &mut loaded, entries).unwrap();
        let shard = shard_files(&store.scope_dir(&scope)).remove(0);
        let text = fs::read_to_string(&shard).unwrap();
        // Truncated in the middle of the last entry: the complete entries are read.
        fs::write(&shard, &text[..text.len() - 20]).unwrap();
        assert_eq!(store.load(&scope).entries.len(), 3);
        // A value that is not what `encode` writes, a wrong key, garbage, a temporary file.
        let dir_of = store.scope_dir(&scope);
        let header = text.lines().next().unwrap();
        fs::write(
            dir_of.join("zz.jsonl"),
            format!(
                "{header}\n{{\"i\":\"{}\",\"v\":{{\"$f64\":\"xyz\"}}}}\n{{\"i\":\"12\",\"v\":1}}\nnot json\n",
                hex(&[7u8; 32])
            ),
        )
        .unwrap();
        fs::write(dir_of.join("yy.jsonl"), [0xff, 0xfe, 0x00, 0x0a, 0x01]).unwrap();
        fs::write(dir_of.join(".tmp-1-2-3"), &text).unwrap();
        // A shard of another scope dropped into this directory.
        fs::write(
            dir_of.join("xx.jsonl"),
            text.replace(scope.id(), &"0".repeat(64)),
        )
        .unwrap();
        assert_eq!(store.load(&scope).entries.len(), 3);
        fs::write(&shard, "").unwrap();
        assert!(store.load(&scope).entries.is_empty());
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn compaction_keeps_every_entry_in_one_shard() {
        let dir = temp("compact");
        let store = Store::open(&dir).unwrap();
        let scope = scope_of(&entry(), "0.1.0", "salt");
        let mut loaded = store.load(&scope);
        let n = COMPACT_ABOVE + 3;
        for i in 0..n {
            let key = scope.item_key(&json!({"k": 0, "s": format!("A{i}")}));
            store
                .append(&scope, &mut loaded, vec![(key, cached(json!(i)))])
                .unwrap();
        }
        assert_eq!(shard_files(&store.scope_dir(&scope)).len(), n);
        store.compact(&scope, &mut loaded).unwrap();
        assert_eq!(shard_files(&store.scope_dir(&scope)).len(), 1);
        assert_eq!(loaded.shards(), 1);
        assert_eq!(store.load(&scope).entries.len(), n);
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn stats_and_clear() {
        let dir = temp("stats");
        let store = Store::open(&dir).unwrap();
        assert!(store.stats().is_empty());
        let mut other = entry();
        other.name = "nupack".into();
        for (scope, n) in [
            (scope_of(&entry(), "0.1.0", "salt"), 3),
            (scope_of(&entry(), "0.1.0", "basic"), 2),
            (scope_of(&other, "1", "salt"), 1),
        ] {
            let mut loaded = Loaded::default();
            let entries = (0..n)
                .map(|i| {
                    (
                        scope.item_key(&json!({"s": format!("A{i}")})),
                        cached(json!(i)),
                    )
                })
                .collect();
            store.append(&scope, &mut loaded, entries).unwrap();
        }
        let stats = store.stats();
        assert_eq!(stats.len(), 2);
        assert_eq!(
            (stats[0].plugin.as_str(), stats[0].function.as_str()),
            ("demo", "toy_tm")
        );
        assert_eq!((stats[0].scopes, stats[0].entries), (2, 5));
        assert_eq!(stats[0].files, 4);
        assert!(stats[0].bytes > 0);
        assert_eq!((stats[1].plugin.as_str(), stats[1].entries), ("nupack", 1));
        let removed = store.clear(Some("demo")).unwrap();
        assert_eq!(removed.len(), 1);
        assert_eq!(removed[0].entries, 5);
        assert_eq!(store.stats().len(), 1);
        store.clear(None).unwrap();
        assert!(store.stats().is_empty());
        // A store that does not exist is empty, and clearing it is no error.
        let absent = Store::at(dir.join("absent"));
        assert!(absent.stats().is_empty());
        assert!(absent.clear(None).unwrap().is_empty());
        let _ = fs::remove_dir_all(dir);
    }

    #[test]
    fn a_directory_that_cannot_be_made_is_an_error() {
        let dir = temp("unwritable");
        fs::create_dir_all(&dir).unwrap();
        fs::write(dir.join("file"), "x").unwrap();
        assert!(Store::open(dir.join("file").join("plugins")).is_err());
        let _ = fs::remove_dir_all(dir);
    }
}
