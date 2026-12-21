//! Lock verification (`compiler/spec/lock.md`): the `source` and `output` records of the lock
//! file, the comparison of two locks with its classification into errors and notes,
//! `run --locked`, `lock diff` and `lock verify`. Codes `E0760`-`E0763`, `W0760`-`W0762`.

use clap::Subcommand;
use serde_json::{json, Value};
use std::cell::RefCell;
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_syntax::{Diagnostic, Span};

/// The lock file of `--locked` is missing, unreadable or not a lock file.
pub const LOCK_UNUSABLE: &str = "E0760";
/// An input of the run differs from the lock file.
pub const INPUT_DIFFERS: &str = "E0761";
/// The probe table differs from the one the lock file records.
pub const OUTPUT_DIFFERS: &str = "E0762";
/// `lock verify`: no output record in the lock, or the recorded table is not in the directory.
pub const NOTHING_TO_VERIFY: &str = "E0763";
/// A recorded value that cannot change the result differs (platform, paths, lock version).
pub const NOTE_DIFFERS: &str = "W0760";
/// A value is not recorded on one side (a lock of version 1, or one written without the CLI).
pub const NOTE_NOT_RECORDED: &str = "W0761";
/// `lock diff`: the two runs used equivalent back ends and wrote the same table.
pub const NOTE_EQUIVALENT_BACKEND: &str = "W0762";

/// The newest lock version this compiler reads and the one it writes.
pub const LOCK_VERSION: u64 = 2;

/// Keys added by lock version 2: one side without them is a note, not an error.
const VERSION_2_KEYS: &[&str] = &["source", "output", "platform"];

/// The `source` record: the protocol file and the files it imports. `imports`: `(path as
/// written in the protocol, SHA-256 of the file)`, in declaration order.
pub fn source(path: &Path, imports: &[(String, String)]) -> std::io::Result<Value> {
    let bytes = std::fs::read(path)?;
    let file = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    Ok(json!({
        "file": file,
        "sha256": upl_exec::sha256_hex(&bytes),
        "imports": imports
            .iter()
            .map(|(path, sha256)| json!({"path": path, "sha256": sha256}))
            .collect::<Vec<_>>(),
    }))
}

/// The `output` record: the probe table as written (`None`: no probe was designed).
pub fn output(table: Option<&str>, name: &str, profile: &str) -> Value {
    json!({
        "table": table.map(|_| name),
        "sha256": table.map(|text| upl_exec::sha256_hex(text.as_bytes())),
        "rows": table.map_or(0, rows),
        "profile": profile,
    })
}

/// Data rows of a table: its lines less the header.
fn rows(text: &str) -> usize {
    text.lines().count().saturating_sub(1)
}

/// One difference between a lock file (`locked`) and the current state or a second lock
/// (`current`). `None`: the side does not record the value.
#[derive(Debug, Clone, PartialEq)]
pub struct Difference {
    pub error: bool,
    pub code: &'static str,
    /// The path of the value in the lock: `plan.sha256`, `plugins[demo].version`.
    pub what: String,
    pub locked: Option<Value>,
    pub current: Option<Value>,
}

impl Difference {
    fn text(&self) -> String {
        format!(
            "{}[{}]: lock: {}: locked {}, current {}{}",
            if self.error { "error" } else { "note" },
            self.code,
            self.what,
            show(self.locked.as_ref()),
            show(self.current.as_ref()),
            if self.same_result_expected() {
                " (equivalent back end, equal output checksums: same result expected)"
            } else {
                ""
            }
        )
    }

    /// The note of `lock diff` for a back end replaced by an equivalent one (`W0762`).
    fn same_result_expected(&self) -> bool {
        self.code == NOTE_EQUIVALENT_BACKEND
    }

    fn json(&self) -> Value {
        json!({
            "class": if self.error { "error" } else { "note" },
            "same_result_expected": self.same_result_expected(),
            "code": self.code,
            "what": self.what,
            "locked": self.locked,
            "current": self.current,
            "recorded": {"locked": self.locked.is_some(), "current": self.current.is_some()},
        })
    }
}

/// A value on one line; long lists and objects are cut (`--json` has them whole).
fn show(value: Option<&Value>) -> String {
    const LIMIT: usize = 100;
    match value {
        None => "not recorded".to_string(),
        Some(v) => {
            let text = v.to_string();
            if text.chars().count() > LIMIT {
                let cut: String = text.chars().take(LIMIT).collect();
                format!("{cut}...")
            } else {
                text
            }
        }
    }
}

/// Which top-level keys of the lock a comparison covers.
#[derive(Clone, Copy)]
pub enum Keys<'a> {
    All,
    Only(&'a [&'a str]),
    Except(&'a [&'a str]),
}

impl Keys<'_> {
    fn has(self, key: &str) -> bool {
        match self {
            Keys::All => true,
            Keys::Only(keys) => keys.contains(&key),
            Keys::Except(keys) => !keys.contains(&key),
        }
    }
}

/// Error or note, by the place of the value (`lock.md`, "Errors and notes"). Notes: the lock
/// version, the platform, every `path` and the `registry` (where a file lies does not change
/// what is in it; the checksums next to them are compared), the names of the protocol file
/// and of the table.
fn is_note(path: &[String]) -> bool {
    let first = path.first().map(String::as_str);
    let last = path.last().map(String::as_str);
    matches!(first, Some("lock_version" | "platform"))
        || matches!(last, Some("path" | "registry"))
        || (first == Some("source") && last == Some("file"))
        || (matches!(first, Some("output" | "design_oligos")) && last == Some("table"))
}

/// `a.b[label].c`
fn join(path: &[String]) -> String {
    let mut out = String::new();
    for segment in path {
        if !out.is_empty() && !segment.starts_with('[') {
            out.push('.');
        }
        out.push_str(segment);
    }
    out
}

fn push(
    out: &mut Vec<Difference>,
    path: &[String],
    locked: Option<&Value>,
    current: Option<&Value>,
) {
    let note = is_note(path);
    let code = match (note, path.first().map(String::as_str)) {
        (true, _) => NOTE_DIFFERS,
        (false, Some("output")) => OUTPUT_DIFFERS,
        (false, _) => INPUT_DIFFERS,
    };
    out.push(Difference {
        error: !note,
        code,
        what: join(path),
        locked: locked.cloned(),
        current: current.cloned(),
    });
}

/// How the entries of a list of objects are matched: by name (`plugins`), by path as written
/// (`imports`), by back end and measurements (`backends`); other lists by position.
fn label(list: &str, entry: &Value) -> Option<String> {
    let text = |key: &str| entry.get(key).and_then(Value::as_str).map(str::to_string);
    match list {
        "plugins" => text("name"),
        "imports" => text("path"),
        "backends" => {
            let measures: Vec<&str> = entry
                .get("measures")
                .and_then(Value::as_array)
                .map(|m| m.iter().filter_map(Value::as_str).collect())
                .unwrap_or_default();
            text("backend").map(|b| format!("{b}: {}", measures.join(",")))
        }
        _ => None,
    }
}

fn labels(list: &str, entries: &[Value]) -> Option<Vec<String>> {
    let labels: Vec<String> = entries
        .iter()
        .map(|e| label(list, e))
        .collect::<Option<_>>()?;
    let distinct: BTreeSet<&String> = labels.iter().collect();
    (distinct.len() == labels.len()).then_some(labels)
}

fn walk(
    path: &mut Vec<String>,
    locked: Option<&Value>,
    current: Option<&Value>,
    out: &mut Vec<Difference>,
) {
    match (locked, current) {
        (Some(Value::Object(a)), Some(Value::Object(b))) => {
            let keys: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
            for key in keys {
                path.push(key.clone());
                walk(path, a.get(key), b.get(key), out);
                path.pop();
            }
        }
        (Some(Value::Array(a)), Some(Value::Array(b)))
            if a.iter().chain(b).all(Value::is_object) && !(a.is_empty() && b.is_empty()) =>
        {
            let list = path.last().cloned().unwrap_or_default();
            let by_position = |n: usize| (0..n).map(|i| i.to_string()).collect::<Vec<_>>();
            let (in_a, in_b) = match (labels(&list, a), labels(&list, b)) {
                (Some(x), Some(y)) => (x, y),
                _ => (by_position(a.len()), by_position(b.len())),
            };
            let mut order: Vec<&String> = in_a.iter().collect();
            order.extend(in_b.iter().filter(|l| !in_a.contains(l)));
            for l in order {
                let find = |labels: &[String], entries: &'_ [Value]| {
                    labels
                        .iter()
                        .position(|x| x == l)
                        .map(|i| entries[i].clone())
                };
                let (x, y) = (find(&in_a, a), find(&in_b, b));
                path.push(format!("[{l}]"));
                walk(path, x.as_ref(), y.as_ref(), out);
                path.pop();
            }
        }
        (a, b) if a != b => push(out, path, a, b),
        _ => {}
    }
}

/// The differences between two locks over the chosen top-level keys. A key of lock version 2
/// that one side does not record (absent or `null`) is a note.
pub fn compare(locked: &Value, current: &Value, keys: Keys) -> Vec<Difference> {
    let mut out = Vec::new();
    let empty = serde_json::Map::new();
    let a = locked.as_object().unwrap_or(&empty);
    let b = current.as_object().unwrap_or(&empty);
    let all: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
    for key in all {
        if !keys.has(key) {
            continue;
        }
        let x = a.get(key).filter(|v| !v.is_null());
        let y = b.get(key).filter(|v| !v.is_null());
        if VERSION_2_KEYS.contains(&key.as_str()) && (x.is_none() || y.is_none()) {
            if x.is_some() || y.is_some() {
                out.push(Difference {
                    error: false,
                    code: NOTE_NOT_RECORDED,
                    what: key.clone(),
                    locked: x.cloned(),
                    current: y.cloned(),
                });
            }
            continue;
        }
        let mut path = vec![key.clone()];
        walk(&mut path, a.get(key), b.get(key), &mut out);
    }
    out
}

/// Two programs that answer the same search with the same result: the in-process FM-index
/// for Bowtie 1, the in-process k-mer scan for Jellyfish (`native-index.md`), the in-process
/// folder for RNAfold (`native-fold.md`).
fn equivalent_programs(a: &str, b: &str) -> bool {
    const PAIRS: [(&str, &str); 3] = [
        ("upl-index", "bowtie"),
        ("upl-index", "jellyfish"),
        ("upl-fold", "RNAfold"),
    ];
    PAIRS
        .iter()
        .any(|&(native, external)| (a, b) == (native, external) || (b, a) == (native, external))
}

/// `lock diff` only (`lock.md` 3, "Equivalent back ends"): when both locks record the same
/// table (`output.sha256`, `output.rows`), the differences that follow from answering a
/// search with the equivalent implementation (`program`, `version`, the index searched)
/// become notes `W0762`. What says another reference was indexed (`index.built_from.fasta`,
/// `.gtf`) or another search was asked (`parameters`, `index_verified`) stays an error.
/// Returns the number of differences reclassified. `run --locked` does not call this: a
/// lock holds a run to the back end recorded.
fn expect_same_result(locked: &Value, current: &Value, found: &mut [Difference]) -> usize {
    let recorded = |lock: &Value| {
        let output = &lock["output"];
        output["sha256"]
            .as_str()
            .map(|sha| (sha.to_string(), output["rows"].clone()))
    };
    match (recorded(locked), recorded(current)) {
        (Some(a), Some(b)) if a == b => {}
        _ => return 0,
    }
    let entries = |lock: &Value| lock["backends"].as_array().cloned().unwrap_or_default();
    let (a, b) = (entries(locked), entries(current));
    let (Some(in_a), Some(in_b)) = (labels("backends", &a), labels("backends", &b)) else {
        return 0;
    };
    let mut changed = 0;
    for (label, x) in in_a.iter().zip(&a) {
        let Some(y) = in_b.iter().position(|l| l == label).map(|i| &b[i]) else {
            continue;
        };
        let (Some(p), Some(q)) = (x["program"].as_str(), y["program"].as_str()) else {
            continue;
        };
        if !equivalent_programs(p, q) {
            continue;
        }
        let entry = format!("backends[{label}].");
        for d in found.iter_mut().filter(|d| d.error) {
            let Some(field) = d.what.strip_prefix(&entry) else {
                continue;
            };
            let reference = ["index.built_from.fasta", "index.built_from.gtf"]
                .iter()
                .any(|r| field == *r || field.starts_with(&format!("{r}.")));
            let of_the_program = matches!(field, "program" | "version" | "index")
                || (field.starts_with("index.") && !reference);
            if of_the_program {
                d.error = false;
                d.code = NOTE_EQUIVALENT_BACKEND;
                changed += 1;
            }
        }
    }
    changed
}

fn count(differences: &[Difference]) -> (usize, usize) {
    let errors = differences.iter().filter(|d| d.error).count();
    (errors, differences.len() - errors)
}

/// The JSON form of a comparison: `head` (which files) plus `verified`, the counts and the
/// differences.
fn report_json(mut head: Value, differences: &[Difference]) -> Value {
    let (errors, notes) = count(differences);
    head["verified"] = json!(errors == 0);
    head["errors"] = json!(errors);
    head["notes"] = json!(notes);
    head["differences"] = differences.iter().map(Difference::json).collect();
    head
}

fn print_lines(differences: &[Difference]) {
    for d in differences {
        eprintln!("{}", d.text());
    }
}

/// Reads a lock file: one JSON object with a `lock_version` this compiler knows.
pub fn read(path: &Path) -> Result<Value, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("cannot read the lock file {}: {e}", path.display()))?;
    let value: Value = serde_json::from_str(&text)
        .map_err(|e| format!("{} is not a lock file: {e}", path.display()))?;
    match value.get("lock_version").and_then(Value::as_u64) {
        Some(1..=LOCK_VERSION) if value.is_object() => Ok(value),
        Some(v) => Err(format!(
            "{}: lock_version {v} is not known to this compiler (it reads 1 to {LOCK_VERSION})",
            path.display()
        )),
        None => Err(format!(
            "{} is not a lock file: no `lock_version`",
            path.display()
        )),
    }
}

/// The lock file of a locked run: `--lock FILE` when given, else `<name>.lock.json` in the
/// output directory of the run.
pub fn locate(explicit: Option<&Path>, output_dir: &Path, protocol: &str) -> PathBuf {
    match explicit {
        Some(path) => path.to_path_buf(),
        None => output_dir.join(format!("{}.lock.json", upl_exec::file_stem(protocol))),
    }
}

/// The state of one `run --locked`.
pub struct Session {
    path: PathBuf,
    locked: Value,
    source: Value,
    profile: String,
    found: RefCell<Vec<Difference>>,
    /// The last stage compared: `inputs`, `backends`.
    stage: RefCell<String>,
}

impl Session {
    /// Reads the lock file. `Err`: it cannot be used (`E0760`, reported here); exit code 1.
    pub fn open(
        path: PathBuf,
        source: Value,
        profile: &str,
        json: bool,
    ) -> Result<Session, ExitCode> {
        match read(&path) {
            Ok(locked) => Ok(Session {
                path,
                locked,
                source,
                profile: profile.to_string(),
                found: RefCell::new(Vec::new()),
                stage: RefCell::new(String::new()),
            }),
            Err(message) => {
                let message = if path.exists() {
                    format!("--locked: {message}")
                } else {
                    format!(
                        "--locked: there is no lock file {} (a run without --locked writes it; \
                         --lock FILE names another one)",
                        path.display()
                    )
                };
                eprintln!("error[{LOCK_UNUSABLE}]: {message}");
                eprintln!("error: locked run: nothing was run");
                if json {
                    let mut report = report_json(
                        json!({"lock": path.display().to_string(), "stage": "lock"}),
                        &[],
                    );
                    report["verified"] = json!(false);
                    report["errors"] = json!(1);
                    report["error"] = json!({"code": LOCK_UNUSABLE, "message": message});
                    crate::emit(&format!("{report:#}\n"));
                }
                Err(ExitCode::from(1))
            }
        }
    }

    fn failed(&self) -> bool {
        self.found.borrow().iter().any(|d| d.error)
    }

    /// The hook of `upl_exec::Options::verify`: compares what is bound with the lock before
    /// anything is computed.
    pub fn check(&self, stage: &str, current: &Value) -> Result<(), Vec<Diagnostic>> {
        *self.stage.borrow_mut() = stage.to_string();
        let found = if stage == "backends" {
            // `flags_used` of the `thermo` entry is what the run's sequences needed: known
            // only after the run (`lock.md` 1); the table's checksum stands for it.
            let strip = |lock: &Value| {
                let mut lock = lock.clone();
                if let Some(list) = lock["backends"].as_array_mut() {
                    for entry in list.iter_mut().filter_map(Value::as_object_mut) {
                        entry.remove("flags_used");
                    }
                }
                lock
            };
            compare(
                &strip(&self.locked),
                &strip(current),
                Keys::Only(&["backends"]),
            )
        } else {
            let mut current = current.clone();
            current["source"] = self.source.clone();
            let mut found = compare(
                &self.locked,
                &current,
                Keys::Except(&["backends", "output", "design_oligos"]),
            );
            // The profile decides which table is written: known before the run.
            if let Some(locked) = self.locked.pointer("/output/profile") {
                let profile = json!(self.profile);
                if *locked != profile {
                    found.push(Difference {
                        error: true,
                        code: INPUT_DIFFERS,
                        what: "output.profile".into(),
                        locked: Some(locked.clone()),
                        current: Some(profile),
                    });
                }
            }
            found
        };
        let (errors, _) = count(&found);
        self.found.borrow_mut().extend(found);
        if errors == 0 {
            return Ok(());
        }
        Err(vec![Diagnostic::error(
            INPUT_DIFFERS,
            Span::default(),
            format!(
                "the {stage} of this run differ from the lock file {} in {errors} place(s)",
                self.path.display()
            ),
        )])
    }

    /// After a refusal by [`Session::check`]: the differences on standard error (and as JSON
    /// on standard output). `false` when the session did not refuse the run.
    pub fn refused(&self, json: bool) -> bool {
        if !self.failed() {
            return false;
        }
        let stage = self.stage.borrow().clone();
        self.report(&stage, "nothing was run", json);
        true
    }

    fn report(&self, stage: &str, consequence: &str, json: bool) {
        let found = self.found.borrow();
        print_lines(&found);
        let (errors, notes) = count(&found);
        eprintln!(
            "error: locked run: {errors} difference(s) with {} ({notes} note(s)); {consequence}",
            self.path.display()
        );
        if json {
            let head = json!({"lock": self.path.display().to_string(), "stage": stage});
            crate::emit(&format!("{:#}\n", report_json(head, &found)));
        }
    }

    /// After the run, before any file is written: the table against the `output` record.
    /// `false`: the locked run failed, the caller writes nothing and exits with 1.
    pub fn finish(&self, lock: &Value, run_failed: bool, json: bool) -> bool {
        if run_failed {
            let found = self.found.borrow();
            print_lines(&found);
            let message = "locked run: the run failed; no file was written";
            eprintln!("error: {message}");
            if json {
                let head = json!({"lock": self.path.display().to_string(), "stage": "run"});
                let mut report = report_json(head, &found);
                report["verified"] = json!(false);
                report["error"] = json!({"code": null, "message": message});
                crate::emit(&format!("{report:#}\n"));
            }
            return false;
        }
        let found = compare(&self.locked, lock, Keys::Only(&["output", "design_oligos"]));
        self.found.borrow_mut().extend(found);
        if self.failed() {
            self.report("output", "no file was written", json);
            return false;
        }
        let found = self.found.borrow();
        print_lines(&found);
        eprintln!(
            "locked: inputs and probe table match {} ({} note(s))",
            self.path.display(),
            found.len()
        );
        true
    }
}

#[derive(Subcommand)]
pub enum LockCommand {
    /// Compare two lock files: one line per difference, classified as error or note
    /// (exit 0 no error-class difference, 1 otherwise, 2 unreadable file)
    Diff {
        /// The reference side (`locked` in the output)
        a: PathBuf,
        /// The other side (`current` in the output)
        b: PathBuf,
        /// Print one JSON object: {"a", "b", "verified", "errors", "notes", "differences"}
        #[arg(long)]
        json: bool,
    },
    /// Hash the probe table in DIR again and compare with the `output` record of the lock
    /// file in DIR (exit 0 equal, 1 different or nothing to verify, 2 unreadable lock)
    Verify {
        /// The output directory of a run
        dir: PathBuf,
        /// The lock file, instead of the only `*.lock.json` in DIR
        #[arg(long)]
        lock: Option<PathBuf>,
        /// Print one JSON object: {"lock", "table", "verified", "errors", "notes", "differences"}
        #[arg(long)]
        json: bool,
    },
}

pub fn run(command: &LockCommand) -> Result<ExitCode, ExitCode> {
    match command {
        LockCommand::Diff { a, b, json } => diff(a, b, *json),
        LockCommand::Verify { dir, lock, json } => verify(dir, lock.as_deref(), *json),
    }
}

fn usage(message: String) -> ExitCode {
    eprintln!("error: {message}");
    ExitCode::from(2)
}

fn diff(a: &Path, b: &Path, json: bool) -> Result<ExitCode, ExitCode> {
    let locked = read(a).map_err(usage)?;
    let current = read(b).map_err(usage)?;
    let mut found = compare(&locked, &current, Keys::All);
    let expected = expect_same_result(&locked, &current, &mut found);
    let (errors, notes) = count(&found);
    if json {
        let head = json!({
            "a": a.display().to_string(),
            "b": b.display().to_string(),
            "same_result_expected": expected,
        });
        crate::emit(&format!("{:#}\n", report_json(head, &found)));
    } else {
        for d in &found {
            crate::emit(&format!("{}\n", d.text()));
        }
        let same = match expected {
            0 => String::new(),
            n => format!(" ({n} of an equivalent back end: same result expected)"),
        };
        crate::emit(&format!(
            "{}: {errors} error-class difference(s), {notes} note(s){same}\n",
            if errors == 0 {
                "equivalent"
            } else {
                "different"
            }
        ));
    }
    Ok(ExitCode::from(u8::from(errors > 0)))
}

/// The only `*.lock.json` of a directory.
fn only_lock(dir: &Path) -> Result<PathBuf, String> {
    let entries =
        std::fs::read_dir(dir).map_err(|e| format!("cannot read {}: {e}", dir.display()))?;
    let mut locks: Vec<PathBuf> = entries
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            p.file_name()
                .is_some_and(|n| n.to_string_lossy().ends_with(".lock.json"))
        })
        .collect();
    locks.sort();
    match locks.len() {
        1 => Ok(locks.remove(0)),
        0 => Err(format!(
            "no *.lock.json in {} (name one with --lock FILE)",
            dir.display()
        )),
        n => Err(format!(
            "{n} lock files in {}: name one with --lock FILE",
            dir.display()
        )),
    }
}

fn verify(dir: &Path, lock: Option<&Path>, json: bool) -> Result<ExitCode, ExitCode> {
    let path = match lock {
        Some(path) => path.to_path_buf(),
        None => only_lock(dir).map_err(usage)?,
    };
    let locked = read(&path).map_err(usage)?;
    let mut head = json!({"lock": path.display().to_string(), "table": null});
    let nothing = |message: String, head: Value| {
        eprintln!("error[{NOTHING_TO_VERIFY}]: {message}");
        if json {
            let mut report = report_json(head, &[]);
            report["verified"] = json!(false);
            report["errors"] = json!(1);
            report["error"] = json!({"code": NOTHING_TO_VERIFY, "message": message});
            crate::emit(&format!("{report:#}\n"));
        }
        Ok(ExitCode::from(1))
    };
    let Some(record) = locked.get("output").filter(|v| v.is_object()) else {
        return nothing(
            format!(
                "{} has no `output` record (lock version {}; written by `uprobe-upl run` since \
                 lock version 2): nothing to verify",
                path.display(),
                locked["lock_version"]
            ),
            head,
        );
    };
    let profile = record["profile"].as_str().unwrap_or("");
    let current = match record["table"].as_str() {
        // No probe was designed: the run removes a table of that name, there is none to hash.
        None => output(None, "", profile),
        Some(name) => {
            let table = dir.join(name);
            head["table"] = json!(table.display().to_string());
            match std::fs::read_to_string(&table) {
                Ok(text) => output(Some(&text), name, profile),
                Err(e) => {
                    return nothing(
                        format!(
                            "the table {} recorded in {} cannot be read: {e}",
                            table.display(),
                            path.display()
                        ),
                        head,
                    )
                }
            }
        }
    };
    let mut record = record.clone();
    if record.get("profile").is_none() {
        record["profile"] = json!(profile);
    }
    let mut found = compare(
        &json!({ "output": record }),
        &json!({ "output": current }),
        Keys::All,
    );
    // The tables that differ, for the closing line.
    let mut changed: Vec<String> = Vec::new();
    if count(&found).0 > 0 {
        changed.push(head["table"].as_str().unwrap_or("the table").to_string());
    }
    // The table of the design-level oligos (`upl.md` 21), when the run wrote one.
    if let Some(design) = locked.get("design_oligos").filter(|v| v.is_object()) {
        let name = design["table"].as_str().unwrap_or("");
        let table = dir.join(name);
        let current = match std::fs::read_to_string(&table) {
            Ok(text) => json!({
                "table": name,
                "sha256": upl_exec::sha256_hex(text.as_bytes()),
                "rows": rows(&text),
            }),
            Err(e) => {
                return nothing(
                    format!(
                        "the table {} recorded in {} cannot be read: {e}",
                        table.display(),
                        path.display()
                    ),
                    head,
                )
            }
        };
        let differs = compare(
            &json!({ "design_oligos": design }),
            &json!({ "design_oligos": current }),
            Keys::All,
        );
        if count(&differs).0 > 0 {
            changed.push(table.display().to_string());
        }
        found.extend(differs);
    }
    let (errors, _) = count(&found);
    print_lines(&found);
    if json {
        crate::emit(&format!("{:#}\n", report_json(head, &found)));
    } else if errors == 0 {
        match record["table"].as_str() {
            Some(name) => crate::emit(&format!(
                "verified: {} ({} row(s)) matches {}\n",
                dir.join(name).display(),
                record["rows"],
                path.display()
            )),
            None => crate::emit(&format!(
                "verified: {} records a run without a probe table\n",
                path.display()
            )),
        }
    } else {
        let verb = if changed.len() == 1 { "does" } else { "do" };
        eprintln!(
            "error: {} {verb} not match {}",
            changed.join(" and "),
            path.display()
        );
    }
    Ok(ExitCode::from(u8::from(errors > 0)))
}
