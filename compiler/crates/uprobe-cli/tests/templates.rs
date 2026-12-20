//! Templates on the command line (`compiler/spec/upl.md` section 20): the example pair
//! checks and is canonical; a protocol that calls an imported template gives the plan, the
//! plan hash, the table and the lock of the protocol with the body written out by hand;
//! `explain` and `plan` print the expansion; a problem of a call names both files.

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
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-templates-{}-{test}",
        std::process::id()
    ));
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

const CALL: &str = "oligo probe = alternating(rc(site), spacer, readout.arm, unit: index)\n";
const BY_HAND: &str = "oligo probe = if mod(index, 2) == 1 then rc(site) + spacer + readout.arm + spacer + readout.arm else readout.arm + spacer + readout.arm + spacer + rc(site)\n";

/// `template_demo.upl` with the body of the template written out in the oligo and without
/// the import of the template, next to a copy of the library of readouts it still imports.
fn by_hand(dir: &Path) -> String {
    let main = std::fs::read_to_string(examples().join("template_demo.upl")).unwrap();
    let import = "import alternating from \"lab/layouts.upl\"\n";
    assert!(main.contains(import) && main.contains(CALL));
    let readouts = std::fs::read_to_string(examples().join("lab/readouts.upl")).unwrap();
    write(dir, "lab/readouts.upl", &readouts);
    write(
        dir,
        "template_demo.upl",
        &main.replace(import, "").replace(CALL, BY_HAND),
    )
}

#[test]
fn the_examples_check_and_are_canonical() {
    let demo = examples().join("template_demo.upl").display().to_string();
    let library = examples().join("lab/layouts.upl").display().to_string();
    let out = run(&["check", &demo, &library]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    assert!(out.stderr.is_empty(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("template_demo.upl: ok\n"));
    assert!(text(&out.stdout).contains("layouts.upl: ok\n"));
    assert_eq!(
        run(&["fmt", "--check", &demo, &library]).status.code(),
        Some(0)
    );
    // `fmt --explicit` keeps the template and the call.
    let explicit = text(&run(&["fmt", "--explicit", &demo]).stdout);
    assert!(explicit.contains(CALL), "{explicit}");
    let explicit = text(&run(&["fmt", "--explicit", &library]).stdout);
    assert_eq!(
        explicit,
        std::fs::read_to_string(examples().join("lab/layouts.upl")).unwrap()
    );
    // The syntax tree of the library holds the templates.
    let out = run(&["parse", &library]);
    assert_eq!(out.status.code(), Some(0));
    let tree: Value = serde_json::from_slice(&out.stdout).unwrap();
    let shown = tree.to_string();
    assert_eq!(shown.matches("\"Template\"").count(), 3, "{shown}");
    assert!(!shown.contains("\"scope\""), "{shown}");
    // A library has no plan.
    assert_ne!(run(&["plan", &library]).status.code(), Some(0));
}

#[test]
fn plan_run_and_lock_are_those_of_the_body_written_out() {
    let demo = examples().join("template_demo.upl").display().to_string();
    let dir = scratch("identity");
    let flat = by_hand(&dir);

    for extra in [&[][..], &["--no-opt"][..]] {
        let a = run(&[&["plan", &demo], extra].concat());
        let b = run(&[&["plan", &flat], extra].concat());
        assert_eq!(a.status.code(), Some(0), "{}", text(&a.stderr));
        assert_eq!(b.status.code(), Some(0), "{}", text(&b.stderr));
        assert!(!a.stdout.is_empty());
        assert_eq!(text(&a.stdout), text(&b.stdout));
        assert_eq!(text(&a.stderr), text(&b.stderr));
    }
    // The plan prints the expansion and names no template.
    let plan = text(&run(&["plan", &demo]).stdout);
    assert!(
        plan.contains("build    probe[69] = if mod(index, 2) == 1 then rc(site) + spacer + readout.arm + spacer + readout.arm else readout.arm + spacer + readout.arm + spacer + rc(site)"),
        "{plan}"
    );
    assert!(!plan.contains("alternating") && !plan.contains("tailed"));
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
    let table = read(&out_a, "template_demo_probes.tsv");
    assert!(table.lines().count() > 2, "{table}");
    // Unit 1 carries the arms at the 3' end, unit 2 at the 5' end (spacer `TT`, readout R1).
    let probes: Vec<&str> = table
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(5).unwrap())
        .collect();
    assert!(probes[0].ends_with("TTATCCTCCTTCAATACATCCCTTATCCTCCTTCAATACATCCC"));
    assert!(probes[1].starts_with("ATCCTCCTTCAATACATCCCTTATCCTCCTTCAATACATCCCTT"));
    assert_eq!(table, read(&out_b, "template_demo_probes.tsv"));
    assert_eq!(read(&out_a, "summary.json"), read(&out_b, "summary.json"));
    assert_eq!(text(&a.stdout), text(&b.stdout));

    // The lock: equal apart from `source`, which records the bytes of the files read.
    let lock = |dir: &Path| -> Value {
        serde_json::from_str(&read(dir, "template_demo.lock.json")).unwrap()
    };
    let (mut lock_a, mut lock_b) = (lock(&out_a), lock(&out_b));
    assert!(lock_a["plan"]["sha256"]
        .as_str()
        .is_some_and(|s| s.len() == 64));
    assert_eq!(lock_a["plan"], lock_b["plan"]);
    assert_eq!(lock_a["output"], lock_b["output"]);
    let imports = |lock: &Value| -> Vec<String> {
        lock["source"]["imports"]
            .as_array()
            .unwrap()
            .iter()
            .map(|i| i["path"].as_str().unwrap().to_string())
            .collect()
    };
    assert_eq!(imports(&lock_a), ["lab/layouts.upl", "lab/readouts.upl"]);
    assert_eq!(imports(&lock_b), ["lab/readouts.upl"]);
    lock_a.as_object_mut().unwrap().remove("source");
    lock_b.as_object_mut().unwrap().remove("source");
    assert_eq!(lock_a, lock_b);

    // A locked rerun holds the protocol to the library of the template too.
    let again = run(&["run", &demo, "-o", &out_a.display().to_string(), "--locked"]);
    assert_eq!(again.status.code(), Some(0), "{}", text(&again.stderr));
}

#[test]
fn explain_prints_the_expansion_and_lists_the_import() {
    let demo = examples().join("template_demo.upl").display().to_string();
    let out = run(&["explain", &demo, "--json"]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let listed: Vec<(&str, &str, &str)> = json["imports"]
        .as_array()
        .unwrap()
        .iter()
        .map(|i| {
            (
                i["name"].as_str().unwrap(),
                i["kind"].as_str().unwrap(),
                i["file"].as_str().unwrap(),
            )
        })
        .collect();
    assert_eq!(
        listed,
        [
            ("readout", "table", "lab/readouts.upl"),
            ("hyb", "conditions", "lab/readouts.upl"),
            ("spacer", "part", "lab/readouts.upl"),
            ("alternating", "template", "lab/layouts.upl"),
        ]
    );
    let shown = text(&run(&["explain", &demo]).stdout);
    assert!(
        shown.contains("    template alternating    [from \"lab/layouts.upl\", sha256 "),
        "{shown}"
    );
    assert!(shown.contains(
        "oligo probe = if mod(index, 2) == 1 then rc(site) + spacer + readout.arm + spacer + readout.arm else readout.arm + spacer + readout.arm + spacer + rc(site)    [length 69 nt; index-dependent: built after selection]"
    ), "{shown}");

    // Apart from `imports`, the explanation is that of the body written out by hand.
    let dir = scratch("explain");
    let flat = by_hand(&dir);
    let mut flat_json: Value =
        serde_json::from_slice(&run(&["explain", &flat, "--json"]).stdout).unwrap();
    let mut without = json.clone();
    without.as_object_mut().unwrap().remove("imports");
    flat_json.as_object_mut().unwrap().remove("imports");
    assert_eq!(without, flat_json);
}

#[test]
fn a_problem_of_a_call_names_the_call_and_the_place_in_the_library() {
    let dir = scratch("diagnostics");
    write(
        &dir,
        "lab/cut.upl",
        "library cut\n\ntemplate head(s: seq, n: int) = s[1 .. n]\n",
    );
    let main = write(
        &dir,
        "main.upl",
        "protocol p
import head from \"lab/cut.upl\"
targets { sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGC\" }
site = windows(literal(), length: 25 nt)
oligo probe = head(rc(site), n: 30)
emit probe
",
    );
    let library = dir.join("lab").join("cut.upl").display().to_string();
    let out = run(&["check", &main]);
    assert_eq!(out.status.code(), Some(1));
    let shown = text(&out.stderr);
    assert!(
        shown.contains("error[E0402]: position 30 is outside `rc(site)`, whose length is 25 nt"),
        "{shown}"
    );
    assert!(shown.contains(&format!("  --> {main}:5:15\n")), "{shown}");
    assert!(
        shown.contains(&format!(
            "  note: {library}:3:40: in the body of template `head`\n"
        )),
        "{shown}"
    );
    assert!(shown.contains(" 3 | template head(s: seq, n: int) = s[1 .. n]\n"));

    let out = run(&["check", &main, "--json"]);
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let d = &json["files"][0]["diagnostics"][0];
    assert_eq!(d["code"], "E0402");
    assert_eq!(d["file"], main.as_str());
    assert_eq!(d["span"]["from"]["line"], 5);
    assert_eq!(d["labels"][0]["file"], library.as_str());
    assert_eq!(d["labels"][0]["span"]["from"]["line"], 3);
    assert_eq!(d["labels"][0]["span"]["from"]["column"], 40);

    // The library itself is fine: the problem belongs to this call.
    let out = run(&["check", &library]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
}
