//! `uprobe-upl plugin`: registry commands and binding of `extern` blocks, against the demo
//! plugin `compiler/python/examples/demo_plugin.py`. The tests need `python3` on `PATH` and
//! are skipped with a message when it is missing.

use serde_json::Value;
use std::path::PathBuf;
use std::process::{Command, Output};

fn compiler_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn python3() -> Option<PathBuf> {
    let found = std::env::split_paths(&std::env::var_os("PATH")?)
        .map(|dir| dir.join("python3"))
        .find(|p| p.is_file());
    if found.is_none() {
        eprintln!("skipped: python3 not found on PATH");
    }
    found
}

/// A configuration directory of its own for one test.
struct Config(PathBuf);

impl Config {
    fn new(test: &str) -> Config {
        let dir = std::env::temp_dir().join(format!(
            "uprobe-upl-plugin-cli-{}-{test}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Config(dir)
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
            .args(args)
            .env("UPL_CONFIG_DIR", &self.0)
            .output()
            .unwrap()
    }

    fn add_demo(&self, python: &std::path::Path) {
        let script = compiler_dir().join("python/examples/demo_plugin.py");
        let out = self.run(&[
            "plugin",
            "add",
            "demo",
            "--timeout",
            "60",
            "--",
            python.to_str().unwrap(),
            script.to_str().unwrap(),
        ]);
        assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    }

    fn file(&self, name: &str, text: &str) -> String {
        let path = self.0.join(name);
        std::fs::write(&path, text).unwrap();
        path.display().to_string()
    }
}

impl Drop for Config {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).to_string()
}

fn example() -> (String, String) {
    let path = compiler_dir().join("examples/extern_demo.upl");
    let src = std::fs::read_to_string(&path).unwrap();
    (path.display().to_string(), src)
}

/// The `extern demo { ... }` block of the example, as written.
fn example_block(src: &str) -> String {
    let start = src.find("extern demo {").unwrap();
    let end = start + src[start..].find("\n}\n").unwrap() + 3;
    src[start..end].to_string()
}

#[test]
fn add_list_remove() {
    let Some(python) = python3() else { return };
    let config = Config::new("registry");
    let out = config.run(&["plugin", "list"]);
    assert_eq!(out.status.code(), Some(0));
    assert!(text(&out.stdout).contains("no plugins registered"));

    config.add_demo(&python);
    let out = config.run(&["plugin", "list", "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let plugin = &json["plugins"][0];
    assert_eq!(plugin["name"], "demo");
    assert_eq!(plugin["timeout_secs"], 60);
    assert!(std::path::Path::new(plugin["command"].as_str().unwrap()).is_absolute());
    assert_eq!(plugin["sha256"].as_str().unwrap().len(), 64);
    assert!(plugin["files"][0]["path"]
        .as_str()
        .unwrap()
        .ends_with("demo_plugin.py"));
    assert!(json["config"].as_str().unwrap().ends_with("plugins.toml"));
    assert!(text(&config.run(&["plugin", "list"]).stdout).starts_with("demo\t"));

    // A name that is not an identifier, and a command that does not exist.
    let out = config.run(&["plugin", "add", "not-a-name", "--", "python3"]);
    assert_eq!(out.status.code(), Some(1), "{}", text(&out.stderr));
    let out = config.run(&["plugin", "add", "ghost", "--", "/nonexistent/plugin"]);
    assert_eq!(out.status.code(), Some(1));
    // Usage: no command after `--`.
    assert_eq!(config.run(&["plugin", "add", "x"]).status.code(), Some(2));

    assert_eq!(
        config.run(&["plugin", "remove", "demo"]).status.code(),
        Some(0)
    );
    assert_eq!(
        config.run(&["plugin", "remove", "demo"]).status.code(),
        Some(1)
    );
    let out = config.run(&["plugin", "describe", "demo"]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stderr).contains("demo"), "{}", text(&out.stderr));
}

#[test]
fn describe_prints_the_extern_block_of_the_example() {
    let Some(python) = python3() else { return };
    let config = Config::new("describe");
    config.add_demo(&python);
    let out = config.run(&["plugin", "describe", "demo"]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let (_, src) = example();
    assert_eq!(text(&out.stdout), example_block(&src));
}

#[test]
fn check_binds_the_example() {
    let Some(python) = python3() else { return };
    let config = Config::new("bind");
    let (path, _) = example();

    // Not registered: one diagnostic at the plugin name, with the command to run.
    let out = config.run(&["plugin", "check", &path, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let d = &json["files"][0]["diagnostics"];
    assert_eq!(d.as_array().unwrap().len(), 1);
    assert_eq!(d[0]["code"], "E0720");
    assert!(d[0]["message"]
        .as_str()
        .unwrap()
        .contains("uprobe-upl plugin add demo -- COMMAND"));
    // The static check does not need the plugin.
    assert_eq!(config.run(&["check", &path]).status.code(), Some(0));

    config.add_demo(&python);
    let out = config.run(&["plugin", "check", &path]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(text(&out.stdout).ends_with("ok, 1 plugin(s) bound\n"));
    let out = config.run(&["plugin", "check", &path, "--json"]);
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["files"][0]["valid"], true);

    // A file without extern blocks, a file with a syntax error, a missing file.
    let plain = compiler_dir().join("examples/hcr_v3.upl");
    let out = config.run(&["plugin", "check", plain.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(0));
    assert!(text(&out.stdout).ends_with("ok, no extern blocks\n"));
    let broken = config.file("broken.upl", "protocol p extern demo { measure }");
    assert_eq!(
        config.run(&["plugin", "check", &broken]).status.code(),
        Some(1)
    );
    assert_eq!(
        config
            .run(&["plugin", "check", "/nonexistent.upl"])
            .status
            .code(),
        Some(2)
    );
}

#[test]
fn signature_mismatch_quotes_both_forms() {
    let Some(python) = python3() else { return };
    let config = Config::new("mismatch");
    config.add_demo(&python);
    let (_, src) = example();
    let changed = src.replace("keep_every: int", "keep_every: float").replace(
        "measure gc_skew(s: seq) -> float",
        "measure gc_skew(s: seq) -> float\n  measure missing(s: seq) -> int",
    );
    let path = config.file("changed.upl", &changed);
    let out = config.run(&["plugin", "check", &path, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let diagnostics = json["files"][0]["diagnostics"].as_array().unwrap();
    assert_eq!(diagnostics.len(), 2, "{diagnostics:#?}");

    let missing = &diagnostics[0];
    assert_eq!(missing["code"], "E0721");
    let span = &missing["span"];
    let at =
        &changed[span["start"].as_u64().unwrap() as usize..span["end"].as_u64().unwrap() as usize];
    assert_eq!(at, "missing");

    let mismatch = &diagnostics[1];
    assert_eq!(mismatch["code"], "E0722");
    let message = mismatch["message"].as_str().unwrap();
    assert!(
        message.contains("declared: `step thin(by: measure, keep_every: float, seed: int)`"),
        "{message}"
    );
    assert!(
        message.contains("installed: `step thin(by: measure, keep_every: int, seed: int)`"),
        "{message}"
    );
    let span = &mismatch["span"];
    let at =
        &changed[span["start"].as_u64().unwrap() as usize..span["end"].as_u64().unwrap() as usize];
    assert_eq!(
        at,
        "step    thin(by: measure, keep_every: float, seed: int)"
    );
    assert_eq!(
        mismatch["fix"]["replacement"],
        "step thin(by: measure, keep_every: int, seed: int)"
    );

    // Whitespace and flag order do not matter: the block is compared in canonical form.
    let respaced = src.replace(
        "measure pair_score(a: seq, b: seq, window: nt = 2 nt) -> int heavy",
        "measure pair_score( a:seq , b:seq,\n      window : nt=2nt )->int   heavy",
    );
    let path = config.file("respaced.upl", &respaced);
    let out = config.run(&["plugin", "check", &path]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
}

#[test]
fn an_edited_plugin_must_be_registered_again() {
    let Some(python) = python3() else { return };
    let config = Config::new("hash");
    // The copy lives elsewhere; point it at the helper module.
    let script = std::fs::read_to_string(compiler_dir().join("python/examples/demo_plugin.py"))
        .unwrap()
        .replace(
            "os.path.join(os.path.dirname(os.path.abspath(__file__)), \"..\")",
            &format!("{:?}", compiler_dir().join("python").display().to_string()),
        );
    let copy = config.file("copy_plugin.py", &script);
    let out = config.run(&[
        "plugin",
        "add",
        "demo",
        "--",
        python.to_str().unwrap(),
        &copy,
    ]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let (path, _) = example();
    let out = config.run(&["plugin", "check", &path]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    std::fs::write(&copy, format!("{script}\n# edited\n")).unwrap();
    let out = config.run(&["plugin", "check", &path, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let d = &json["files"][0]["diagnostics"][0];
    assert_eq!(d["code"], "E0723");
    assert!(
        d["message"].as_str().unwrap().contains("plugin add"),
        "{}",
        d["message"]
    );
}

/// The tests of the Python helper (`compiler/python/tests`), run with the system `python3`.
#[test]
fn python_helper_tests() {
    let Some(python) = python3() else { return };
    let out = Command::new(python)
        .args(["-m", "unittest", "discover", "-s"])
        .arg(compiler_dir().join("python/tests"))
        .output()
        .unwrap();
    assert!(out.status.success(), "{}", text(&out.stderr));
}
