//! `import` on the command line (`compiler/spec/import.md`): a protocol with imports gives the
//! plan, the plan hash and the run output of the protocol with the declarations written in
//! place; diagnostics name the file they are in.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn examples() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-import-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn write(dir: &Path, name: &str, text: &str) -> String {
    let path = dir.join(name);
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    std::fs::write(&path, text).unwrap();
    path.display().to_string()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// `import_demo.upl` with the declarations of the library in the place of its import.
fn inlined() -> String {
    let main = std::fs::read_to_string(examples().join("import_demo.upl")).unwrap();
    let library = std::fs::read_to_string(examples().join("lab/readouts.upl")).unwrap();
    let header = library.find("library readouts").expect("the header line");
    let (_, declarations) = library[header..].split_once('\n').unwrap();
    let import = "import readout, hyb, spacer from \"lab/readouts.upl\"\n";
    assert!(main.contains(import));
    main.replace(import, declarations)
}

#[test]
fn the_examples_check_and_are_canonical() {
    let demo = examples().join("import_demo.upl").display().to_string();
    let library = examples().join("lab/readouts.upl").display().to_string();
    let out = run(&["check", &demo, &library]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(out.stderr.is_empty(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("import_demo.upl: ok\n"));
    assert!(text(&out.stdout).contains("readouts.upl: ok\n"));
    assert_eq!(
        run(&["fmt", "--check", &demo, &library]).status.code(),
        Some(0)
    );
    assert_eq!(run(&["parse", &library]).status.code(), Some(0));
    // The inlined form is the same protocol to the checker.
    let dir = scratch("examples");
    let flat = write(&dir, "import_demo.upl", &inlined());
    let out = run(&["check", &flat]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
}

#[test]
fn plan_and_run_are_those_of_the_inlined_protocol() {
    let demo = examples().join("import_demo.upl").display().to_string();
    let dir = scratch("identity");
    let flat = write(&dir, "import_demo.upl", &inlined());

    for extra in [&[][..], &["--no-opt"][..]] {
        let a = run(&[&["plan", &demo], extra].concat());
        let b = run(&[&["plan", &flat], extra].concat());
        assert_eq!(a.status.code(), Some(0), "{}", text(&a.stderr));
        assert!(!a.stdout.is_empty());
        assert_eq!(text(&a.stdout), text(&b.stdout));
        assert_eq!(text(&a.stderr), text(&b.stderr));
    }
    let json = |file: &str| -> Value {
        let out = run(&["plan", file, "--json"]);
        let mut v: Value = serde_json::from_slice(&out.stdout).unwrap();
        v.as_object_mut().unwrap().remove("file");
        v
    };
    assert_eq!(json(&demo), json(&flat));

    let (out_a, out_b) = (dir.join("a"), dir.join("b"));
    let a = run(&["run", &demo, "-o", &out_a.display().to_string(), "--json"]);
    let b = run(&["run", &flat, "-o", &out_b.display().to_string(), "--json"]);
    assert_eq!(a.status.code(), Some(0), "{}", text(&a.stderr));
    assert_eq!(b.status.code(), Some(0), "{}", text(&b.stderr));
    let read = |dir: &Path, name: &str| std::fs::read_to_string(dir.join(name)).unwrap();
    let table = read(&out_a, "import_demo_probes.tsv");
    assert!(table.lines().count() > 2, "{table}");
    assert!(
        table.contains("TTATCCTCCTTCAATACATCCC"),
        "spacer and readout R1: {table}"
    );
    assert_eq!(table, read(&out_b, "import_demo_probes.tsv"));
    assert_eq!(read(&out_a, "summary.json"), read(&out_b, "summary.json"));
    assert_eq!(text(&a.stdout), text(&b.stdout));
    let lock = |dir: &Path| -> Value {
        serde_json::from_str(&read(dir, "import_demo.lock.json")).unwrap()
    };
    let (lock_a, lock_b) = (lock(&out_a), lock(&out_b));
    assert!(lock_a["plan"]["sha256"]
        .as_str()
        .is_some_and(|s| s.len() == 64));
    assert_eq!(lock_a["plan"], lock_b["plan"]);
    assert_eq!(lock_a["backends"], lock_b["backends"]);
}

#[test]
fn explain_lists_the_imports() {
    let demo = examples().join("import_demo.upl").display().to_string();
    let out = run(&["explain", &demo, "--json"]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let imports = json["imports"].as_array().unwrap();
    let listed: Vec<(&str, &str)> = imports
        .iter()
        .map(|i| (i["name"].as_str().unwrap(), i["kind"].as_str().unwrap()))
        .collect();
    assert_eq!(
        listed,
        [
            ("readout", "table"),
            ("hyb", "conditions"),
            ("spacer", "part")
        ]
    );
    for i in imports {
        assert_eq!(i["file"], "lab/readouts.upl");
        let sha = i["sha256"].as_str().unwrap();
        assert!(sha.len() == 64 && sha.bytes().all(|b| b.is_ascii_hexdigit()));
    }
    let shown = text(&run(&["explain", &demo]).stdout);
    assert!(shown.contains("imports\n    table readout    [from \"lab/readouts.upl\", sha256 "));

    // Apart from `imports`, the explanation is that of the inlined protocol; a protocol
    // without imports has no such key.
    let dir = scratch("explain");
    let flat = write(&dir, "import_demo.upl", &inlined());
    let flat_json: Value =
        serde_json::from_slice(&run(&["explain", &flat, "--json"]).stdout).unwrap();
    assert!(flat_json.get("imports").is_none());
    let mut without = json.clone();
    without.as_object_mut().unwrap().remove("imports");
    assert_eq!(without, flat_json);
}

#[test]
fn diagnostics_name_the_file_they_are_in() {
    let dir = scratch("diagnostics");
    write(
        &dir,
        "lab/buffer.upl",
        "library buffer\n\nconditions hyb(temperature: 37, sodium: 390 mM, probe: 5 nM)\n",
    );
    let main = write(
        &dir,
        "main.upl",
        "protocol p
import hyb from \"lab/buffer.upl\"
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site)
measure probe_tm = tm(site, at: hyb)
require probe_tm >= 37 C
emit probe
",
    );
    let library = dir.join("lab").join("buffer.upl").display().to_string();
    let out = run(&["check", &main]);
    assert_eq!(out.status.code(), Some(1));
    let shown = text(&out.stderr);
    assert!(shown.contains("error[E0203]"), "{shown}");
    assert!(
        shown.contains(&format!("  --> {library}:3:29\n")),
        "{shown}"
    );
    assert!(shown.contains(" 3 | conditions hyb(temperature: 37, sodium: 390 mM, probe: 5 nM)\n"));
    assert!(text(&out.stdout).contains("main.upl: 1 error(s), 0 warning(s)"));

    let out = run(&["check", &main, "--json"]);
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let file = &json["files"][0];
    assert_eq!(file["path"], main.as_str());
    assert_eq!(file["valid"], false);
    let d = &file["diagnostics"][0];
    assert_eq!(d["code"], "E0203");
    assert_eq!(d["file"], library.as_str());
    assert_eq!(d["span"]["from"]["line"], 3);
    assert_eq!(d["span"]["from"]["column"], 29);
    assert_eq!(d["span"]["start"], 44);

    // An unused import is warned about in the importing file, at the imported name.
    write(
        &dir,
        "lab/buffer.upl",
        "library buffer\ntable t(a: seq) { R = [\"ACGT\"] }\n",
    );
    let unused = write(
        &dir,
        "unused.upl",
        "protocol p
import t from \"lab/buffer.upl\"
targets { sequence t1 = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site)
emit probe
",
    );
    let out = run(&["check", &unused, "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let d = &json["files"][0]["diagnostics"][0];
    assert_eq!(d["code"], "W0003");
    assert_eq!(d["file"], unused.as_str());
    assert_eq!(d["span"]["from"]["line"], 2);
    assert_eq!(d["span"]["from"]["column"], 8);

    // A missing library, and a clash with labels in both files.
    let missing = write(
        &dir,
        "missing.upl",
        "protocol p\nimport x from \"nowhere/x.upl\"\n",
    );
    let out = run(&["check", &missing]);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        text(&out.stderr).contains("error[E0801]: cannot read the imported file `nowhere/x.upl`")
    );
    let clash = write(
        &dir,
        "clash.upl",
        "protocol p\nimport t from \"lab/buffer.upl\"\npart t = \"ACGT\"\n",
    );
    let out = run(&["check", &clash]);
    let shown = text(&out.stderr);
    assert!(shown.contains("error[E0807]"), "{shown}");
    assert!(
        shown.contains(&format!("  note: {clash}:3:6: declared here")),
        "{shown}"
    );
    assert!(
        shown.contains(&format!(
            "  note: {library}:2:7: declared in `lab/buffer.upl`"
        )),
        "{shown}"
    );
}

#[test]
fn fmt_and_the_commands_that_need_a_protocol() {
    let dir = scratch("fmt");
    let library = write(
        &dir,
        "lab/lib.upl",
        "library lab\npart spacer=\"TT\"\nconditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)",
    );
    let main = write(
        &dir,
        "main.upl",
        "protocol p
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = rc(site) + spacer
measure probe_tm = tm(site, at: hyb)
require probe_tm >= 37 C
emit probe
import spacer,hyb from \"lab/lib.upl\"
",
    );
    let out = run(&["fmt", &main]);
    assert_eq!(out.status.code(), Some(0));
    assert!(text(&out.stdout)
        .starts_with("protocol p\n\nimport spacer, hyb from \"lab/lib.upl\"\n\ntargets {"));
    let out = run(&["fmt", "--explicit", &main]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let explicit = text(&out.stdout);
    assert!(explicit.contains("import spacer, hyb from \"lab/lib.upl\"\n"));
    assert!(explicit.contains("step: 1 nt"));
    assert!(explicit.contains("tm(site, at: hyb, method: primer3)"));
    assert!(!explicit.contains("conditions"));

    let out = run(&["fmt", &library]);
    assert_eq!(
        text(&out.stdout),
        "library lab\n\nconditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)\n\npart spacer = \"TT\"\n"
    );
    let out = run(&["fmt", "--explicit", &library]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("magnesium: 0 mM"));

    assert_eq!(run(&["check", &library]).status.code(), Some(0));
    for command in ["explain", "plan", "run"] {
        let out = run(&[
            command,
            &library,
            "-o",
            &dir.join("out").display().to_string(),
        ][..if command == "run" { 4 } else { 2 }]);
        assert_eq!(out.status.code(), Some(1), "{command}");
        assert!(
            text(&out.stderr).contains("is a library"),
            "{command}: {}",
            text(&out.stderr)
        );
        assert!(out.stdout.is_empty());
    }
}
