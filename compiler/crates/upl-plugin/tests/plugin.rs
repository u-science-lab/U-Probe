//! Integration tests against `compiler/python/examples/demo_plugin.py`.
//!
//! They need `python3` on PATH; without it every test prints a notice and passes.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use serde_json::{json, Map, Value};
use upl_plugin::{Client, Entry, Options, PluginError, Registry};

/// A configuration directory under the system temp dir, unique per test, removed on drop.
struct TempDir(PathBuf);

impl TempDir {
    fn new(test: &str) -> TempDir {
        let dir = std::env::temp_dir().join(format!("upl-plugin-{}-{test}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        TempDir(dir)
    }

    fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn python3() -> Option<PathBuf> {
    let found = std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join("python3"))
        .find(|candidate| candidate.is_file());
    if found.is_none() {
        println!("skipped: python3 not found");
    }
    found
}

fn demo_script() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../python/examples/demo_plugin.py")
        .canonicalize()
        .expect("the demo plugin exists")
}

/// Register the demo plugin in a fresh registry; `None` (after the notice) without python3.
fn demo_entry(test: &str) -> Option<(TempDir, Entry)> {
    python3()?;
    let dir = TempDir::new(test);
    let mut registry = Registry::load_from(dir.path()).unwrap();
    let script = demo_script().to_str().unwrap().to_string();
    let entry = registry
        .add("demo", "python3", &[script], None)
        .unwrap()
        .clone();
    Some((dir, entry))
}

fn quiet() -> Options {
    Options {
        stderr: Some(Box::new(|_| {})),
        ..Options::default()
    }
}

fn with_fault(fault: &str, timeout: Option<Duration>) -> Options {
    Options {
        stderr: Some(Box::new(|_| {})),
        timeout,
        env: vec![("UPL_DEMO_FAULT".to_string(), fault.to_string())],
    }
}

fn no_args() -> Map<String, Value> {
    Map::new()
}

fn args(value: Value) -> Map<String, Value> {
    value.as_object().unwrap().clone()
}

/// Deterministic DNA of 20-39 letters.
fn sequence(seed: u64) -> String {
    let mut state = seed
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    let mut next = || {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize
    };
    let length = 20 + next() % 20;
    (0..length).map(|_| b"ACGT"[next() % 4] as char).collect()
}

fn gc_skew(s: &str) -> f64 {
    let g = s.matches('G').count() as f64;
    let c = s.matches('C').count() as f64;
    (g - c) / (g + c)
}

fn seq_items(n: u64) -> Vec<Value> {
    (0..n).map(|k| json!({"k": k, "s": sequence(k)})).collect()
}

fn candidates(n: usize) -> Vec<Value> {
    (0..n)
        .map(
            |i| json!({"id": format!("T:{i}"), "target": "T", "start": i * 10, "by": (i * 7) % 11}),
        )
        .collect()
}

fn alive(pid: u32) -> bool {
    Command::new("kill")
        .args(["-0", &pid.to_string()])
        .stderr(std::process::Stdio::null())
        .status()
        .unwrap()
        .success()
}

const SIGNATURES: [&str; 4] = [
    "measure gc_skew(s: seq) -> float",
    "measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C",
    "measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy",
    "step thin(by: measure, keep_every: int, seed: int)",
];

#[test]
fn registry_round_trip_and_file_layout() {
    let Some(python) = python3() else { return };
    let dir = TempDir::new("registry");
    let config = dir.path().join("nested").join("config");
    let mut registry = Registry::load_from(&config).unwrap();
    assert!(registry.is_empty());
    assert_eq!(registry.config_dir(), config.as_path());

    let script = demo_script().to_str().unwrap().to_string();
    let entry = registry
        .add(
            "zeta",
            "python3",
            &[script.clone(), "--flag".into()],
            Some(30),
        )
        .unwrap()
        .clone();
    assert_eq!(entry.name, "zeta");
    assert_eq!(Path::new(&entry.command), python.as_path());
    assert_eq!(entry.args, [script.clone(), "--flag".to_string()]);
    assert_eq!(entry.sha256, upl_plugin::sha256_file(&python).unwrap());
    assert_eq!(entry.sha256.len(), 64);
    assert_eq!(entry.files.len(), 1);
    assert_eq!(entry.files[0].path, script);
    assert_eq!(
        entry.files[0].sha256,
        upl_plugin::sha256_file(&demo_script()).unwrap()
    );
    assert_eq!(entry.timeout_secs, 30);
    registry
        .add("alpha", python.to_str().unwrap(), &[], None)
        .unwrap();
    assert_eq!(registry.get("alpha").unwrap().timeout_secs, 600);
    assert!(registry.get("alpha").unwrap().files.is_empty());

    assert!(registry.add("9lives", "python3", &[], None).is_err());
    assert!(registry.add("has-dash", "python3", &[], None).is_err());
    assert!(registry
        .add("ghost", "surely-no-such-command-xyz", &[], None)
        .is_err());
    registry.save().unwrap();

    let text = fs::read_to_string(config.join("plugins.toml")).unwrap();
    assert_eq!(text.matches("[[plugin]]").count(), 2, "{text}");
    assert!(text.contains("name = \"zeta\""), "{text}");
    assert!(text.contains("[[plugin.files]]"), "{text}");
    assert!(text.contains("timeout_secs = 30"), "{text}");
    assert_eq!(fs::read_dir(&config).unwrap().count(), 1);

    let mut reloaded = Registry::load_from(&config).unwrap();
    let names: Vec<&str> = reloaded.iter().map(|e| e.name.as_str()).collect();
    assert_eq!(names, ["alpha", "zeta"]);
    assert_eq!(reloaded.get("zeta"), Some(&entry));
    let listed: Value = serde_json::to_value(reloaded.iter().collect::<Vec<_>>()).unwrap();
    assert_eq!(listed[1]["files"][0]["path"], json!(script));

    // Adding again replaces.
    reloaded.add("zeta", "python3", &[], None).unwrap();
    assert!(reloaded.get("zeta").unwrap().args.is_empty());
    assert!(reloaded.remove("zeta"));
    assert!(!reloaded.remove("zeta"));
    assert!(matches!(
        reloaded.require("zeta"),
        Err(PluginError::NotRegistered { .. })
    ));
    reloaded.save().unwrap();
    let last = Registry::load_from(&config).unwrap();
    assert_eq!(last.len(), 1);
    assert!(last.require("alpha").is_ok());
}

#[test]
fn hash_change_is_detected() {
    if python3().is_none() {
        return;
    }
    let dir = TempDir::new("hash");
    let script = dir.path().join("plugin.py");
    fs::write(&script, "import sys\nsys.exit(0)\n").unwrap();
    let mut registry = Registry::load_from(dir.path()).unwrap();
    let entry = registry
        .add(
            "edited",
            "python3",
            &[script.to_str().unwrap().into()],
            None,
        )
        .unwrap()
        .clone();
    assert!(entry.verify().is_ok());

    fs::write(&script, "import sys\nsys.exit(1)\n").unwrap();
    let error = Client::start_with(&entry, quiet())
        .err()
        .expect("must fail");
    match &error {
        PluginError::HashChanged { plugin, path } => {
            assert_eq!(plugin, "edited");
            assert_eq!(Path::new(path), script.as_path());
        }
        other => panic!("unexpected error: {other}"),
    }
    assert!(
        error.to_string().contains("uprobe-upl plugin add"),
        "{error}"
    );

    fs::remove_file(&script).unwrap();
    assert!(matches!(
        entry.verify(),
        Err(PluginError::HashChanged { .. })
    ));
}

#[test]
fn handshake_and_bind() {
    let Some((_dir, entry)) = demo_entry("bind") else {
        return;
    };
    let client = Client::start_with(&entry, quiet()).unwrap();
    let hello = client.hello();
    assert_eq!(hello.plugin, "demo");
    assert_eq!(hello.version, "0.1.0");
    assert_eq!(hello.protocol, 1);
    assert_eq!(hello.signatures, SIGNATURES);

    let declared: Vec<String> = vec![
        "measure  gc_skew( s:seq )->float".into(),
        "measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy".into(),
        "step    thin(by: measure, keep_every: int, seed: int)".into(),
    ];
    assert_eq!(client.bind(&declared), []);
    assert!(client.shutdown().is_some_and(|status| status.success()));
}

#[test]
fn bind_mismatch_gives_both_forms() {
    let Some((_dir, entry)) = demo_entry("mismatch") else {
        return;
    };
    let client = Client::start_with(&entry, quiet()).unwrap();
    let declared: Vec<String> = vec![
        "measure gc_skew(s: seq) -> int".into(),
        "measure missing(s: seq) -> float".into(),
        "measure thin(s: seq) -> float".into(),
        "measure toy_tm(s: seq, at: conditions, model: basic | salt = basic) -> C".into(),
    ];
    let mismatches = client.bind(&declared);
    assert_eq!(mismatches.len(), 3);
    assert_eq!(mismatches[0].function, "measure gc_skew");
    assert_eq!(mismatches[0].declared, declared[0]);
    assert_eq!(mismatches[0].installed.as_deref(), Some(SIGNATURES[0]));
    assert_eq!(mismatches[1].function, "measure missing");
    assert_eq!(mismatches[1].installed, None);
    assert_eq!(mismatches[2].function, "measure thin");
    assert_eq!(mismatches[2].installed.as_deref(), Some(SIGNATURES[3]));
}

#[test]
fn wrong_registered_name_is_rejected() {
    let Some((_dir, mut entry)) = demo_entry("name") else {
        return;
    };
    entry.name = "other".into();
    let error = Client::start_with(&entry, quiet())
        .err()
        .expect("must fail");
    assert!(matches!(error, PluginError::Protocol { .. }), "{error}");
    assert!(error.to_string().contains("`demo`"), "{error}");
}

#[test]
fn measure_batch_of_1000_items() {
    let Some((_dir, entry)) = demo_entry("batch") else {
        return;
    };
    let mut client = Client::start_with(&entry, quiet()).unwrap();
    let items = seq_items(1000);
    let batch = client
        .measure_batch("gc_skew", &no_args(), &items, None)
        .unwrap();
    assert_eq!(batch.results.len(), 1000);
    assert!(batch.details.is_empty());
    for (item, result) in items.iter().zip(&batch.results) {
        let expected = gc_skew(item["s"].as_str().unwrap());
        let got = result.as_ref().unwrap().as_f64().unwrap();
        assert!(
            (got - expected).abs() < 1e-12,
            "{item}: {got} != {expected}"
        );
    }

    // A unit return type with conditions, and an int one with a quantity argument.
    let hyb = json!({"temperature_c": 37, "sodium_mM": 100, "magnesium_mM": 0});
    let tm = client
        .measure_batch(
            "toy_tm",
            &args(json!({"at": hyb, "model": "salt"})),
            &[json!({"k": 5, "s": "ACGTGG"})],
            None,
        )
        .unwrap();
    let expected = 2.0 * 2.0 + 4.0 * 4.0 + 16.6 * (0.1f64).log10();
    assert!((tm.results[0].as_ref().unwrap().as_f64().unwrap() - expected).abs() < 1e-9);
    let pairs = client
        .measure_batch(
            "pair_score",
            &args(json!({"window": 2})),
            &[json!({"k": 0, "a": "ACGTAC", "b": "ACGT"})],
            None,
        )
        .unwrap();
    assert_eq!(pairs.results, [Ok(json!(4))]);
    client.shutdown();
}

#[test]
fn item_error_does_not_fail_the_batch() {
    let Some((_dir, entry)) = demo_entry("itemerror") else {
        return;
    };
    let mut client = Client::start_with(&entry, quiet()).unwrap();
    // Sent out of order: results come back in the order of the items.
    let items = [
        json!({"k": 2, "s": "GGC"}),
        json!({"k": 0, "s": "AATT"}),
        json!({"k": 1, "s": "CC"}),
    ];
    let batch = client
        .measure_batch("gc_skew", &no_args(), &items, None)
        .unwrap();
    assert_eq!(batch.results[0].as_ref().unwrap().as_f64(), Some(1.0 / 3.0));
    assert_eq!(batch.results[1], Err("no G or C in sequence".to_string()));
    assert_eq!(batch.results[2].as_ref().unwrap().as_f64(), Some(-1.0));
}

#[test]
fn requests_are_checked_before_sending() {
    let Some((_dir, entry)) = demo_entry("precheck") else {
        return;
    };
    let mut client = Client::start_with(&entry, quiet()).unwrap();
    let item = [json!({"k": 0, "s": "GC"})];

    let error = client
        .measure_batch("nope", &no_args(), &item, None)
        .unwrap_err();
    assert!(matches!(error, PluginError::Invalid { .. }), "{error}");
    assert!(
        error
            .to_string()
            .starts_with("plugin `demo`, measure `nope`:"),
        "{error}"
    );
    let error = client
        .measure_batch("thin", &no_args(), &item, None)
        .unwrap_err();
    assert!(error.to_string().contains("selection step"), "{error}");
    let error = client
        .step("gc_skew", &no_args(), &candidates(2), None)
        .unwrap_err();
    assert!(
        error
            .to_string()
            .starts_with("plugin `demo`, step `gc_skew`:"),
        "{error}"
    );
    for bad in [
        vec![json!({"s": "GC"})],
        vec![json!({"k": 1, "s": "GC"}), json!({"k": 1, "s": "GG"})],
    ] {
        let error = client
            .measure_batch("gc_skew", &no_args(), &bad, None)
            .unwrap_err();
        assert!(matches!(error, PluginError::Invalid { .. }), "{error}");
    }

    // The plugin's own refusal is `Failed`, with its message, and the client stays usable.
    let error = client
        .measure_batch("gc_skew", &args(json!({"bogus": 1})), &item, None)
        .unwrap_err();
    match &error {
        PluginError::Failed { message, .. } => assert!(message.contains("bogus"), "{message}"),
        other => panic!("unexpected error: {other}"),
    }
    let batch = client
        .measure_batch("gc_skew", &no_args(), &item, None)
        .unwrap();
    assert_eq!(batch.results, [Ok(json!(0.0))]);
}

#[test]
fn step_returns_a_subset() {
    let Some((_dir, entry)) = demo_entry("step") else {
        return;
    };
    let mut client = Client::start_with(&entry, quiet()).unwrap();
    let sent = candidates(30);

    // keep_every = 1 keeps everything, ordered by `by` and then by id.
    let all = client
        .step(
            "thin",
            &args(json!({"keep_every": 1, "seed": 4})),
            &sent,
            None,
        )
        .unwrap();
    let mut expected: Vec<(u64, String)> = sent
        .iter()
        .map(|c| {
            (
                c["by"].as_u64().unwrap(),
                c["id"].as_str().unwrap().to_string(),
            )
        })
        .collect();
    expected.sort();
    let expected: Vec<String> = expected.into_iter().map(|(_, id)| id).collect();
    assert_eq!(all, expected);

    let thin = args(json!({"keep_every": 3, "seed": 11}));
    let kept = client.step("thin", &thin, &sent, None).unwrap();
    assert_eq!(kept.len(), 10);
    assert!(kept.iter().all(|id| expected.contains(id)));
    assert_eq!(client.step("thin", &thin, &sent, None).unwrap(), kept);
}

#[test]
fn step_returning_an_unsent_id_is_rejected() {
    let Some((_dir, entry)) = demo_entry("extraid") else {
        return;
    };
    let mut client = Client::start_with(&entry, with_fault("extra_id", None)).unwrap();
    let error = client
        .step(
            "thin",
            &args(json!({"keep_every": 2, "seed": 1})),
            &candidates(6),
            None,
        )
        .unwrap_err();
    assert!(matches!(error, PluginError::Invalid { .. }), "{error}");
    let text = error.to_string();
    assert!(text.starts_with("plugin `demo`, step `thin`:"), "{text}");
    assert!(text.contains("never-sent"), "{text}");
}

#[test]
fn duplicate_answer_is_rejected() {
    let Some((_dir, entry)) = demo_entry("dup") else {
        return;
    };
    let mut client = Client::start_with(&entry, with_fault("dup", None)).unwrap();
    let error = client
        .measure_batch("gc_skew", &no_args(), &seq_items(5), None)
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "plugin `demo`, measure `gc_skew`: item 0 was answered twice"
    );
}

#[test]
fn nan_is_rejected() {
    let Some((_dir, entry)) = demo_entry("nan") else {
        return;
    };
    let mut client = Client::start_with(&entry, with_fault("nan", None)).unwrap();
    let error = client
        .measure_batch("gc_skew", &no_args(), &seq_items(3), None)
        .unwrap_err();
    assert!(matches!(error, PluginError::Protocol { .. }), "{error}");
    assert!(error.to_string().contains("NaN"), "{error}");
    // The conversation is out of step: the plugin is gone.
    assert!(matches!(
        client.measure_batch("gc_skew", &no_args(), &seq_items(1), None),
        Err(PluginError::Exited { .. })
    ));
}

#[test]
fn hang_is_killed_at_the_timeout() {
    let Some((_dir, entry)) = demo_entry("hang") else {
        return;
    };
    let options = with_fault("hang", Some(Duration::from_secs(1)));
    let mut client = Client::start_with(&entry, options).unwrap();
    let pid = client.pid();
    let started = Instant::now();
    let error = client
        .measure_batch("gc_skew", &no_args(), &seq_items(2), None)
        .unwrap_err();
    let elapsed = started.elapsed();
    assert!(matches!(error, PluginError::Timeout { .. }), "{error}");
    assert!(elapsed >= Duration::from_millis(900), "{elapsed:?}");
    assert!(elapsed < Duration::from_secs(5), "{elapsed:?}");
    assert!(!alive(pid));
}

#[test]
fn exit_mid_request_is_reported() {
    let Some((_dir, entry)) = demo_entry("exit") else {
        return;
    };
    let options = with_fault("exit", Some(Duration::from_secs(30)));
    let mut client = Client::start_with(&entry, options).unwrap();
    let started = Instant::now();
    let error = client
        .step(
            "thin",
            &args(json!({"keep_every": 2, "seed": 1})),
            &candidates(4),
            None,
        )
        .unwrap_err();
    assert!(started.elapsed() < Duration::from_secs(10));
    match &error {
        PluginError::Exited { plugin, status } => {
            assert_eq!(plugin, "demo");
            assert_eq!(status.and_then(|s| s.code()), Some(3));
        }
        other => panic!("unexpected error: {other}"),
    }
}

#[test]
fn flood_does_not_deadlock_and_stderr_is_captured() {
    let Some((_dir, entry)) = demo_entry("flood") else {
        return;
    };
    let lines: Arc<Mutex<Vec<String>>> = Arc::default();
    let sink = Arc::clone(&lines);
    let options = Options {
        stderr: Some(Box::new(move |line| {
            sink.lock().unwrap().push(line.to_string())
        })),
        timeout: Some(Duration::from_secs(60)),
        env: vec![("UPL_DEMO_FAULT".into(), "flood".into())],
    };
    let mut client = Client::start_with(&entry, options).unwrap();
    let items = seq_items(1000);
    let batch = client
        .measure_batch("gc_skew", &no_args(), &items, None)
        .unwrap();
    assert_eq!(batch.results.len(), 1000);
    assert!(batch.results.iter().all(Result::is_ok));
    assert_eq!(batch.details.len(), 1000);
    assert_eq!(batch.details[&999]["blob"].as_str().unwrap().len(), 2000);
    client.shutdown();

    // The forwarding thread may still be delivering.
    let deadline = Instant::now() + Duration::from_secs(10);
    while lines.lock().unwrap().len() < 20000 && Instant::now() < deadline {
        std::thread::sleep(Duration::from_millis(20));
    }
    let lines = lines.lock().unwrap();
    assert_eq!(lines.len(), 20000);
    assert!(lines[0].starts_with("flood 00000 x"), "{}", lines[0]);
    assert!(lines[19999].starts_with("flood 19999 x"));
}

#[test]
fn drop_kills_the_child() {
    let Some((_dir, entry)) = demo_entry("drop") else {
        return;
    };
    let client = Client::start_with(&entry, quiet()).unwrap();
    let pid = client.pid();
    assert!(alive(pid));
    drop(client);
    assert!(!alive(pid));
}
