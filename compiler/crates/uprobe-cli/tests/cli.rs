//! The command line: exit codes and the JSON shapes of `check` and `explain`.

use serde_json::Value;
use std::path::PathBuf;
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn example(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name)
        .display()
        .to_string()
}

fn scratch(name: &str, text: &str) -> String {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.display().to_string()
}

const BROKEN: &str = "protocol p\nreference hg38\ntargets {\n  gene GAPDH\n}\nsite = windows(mrna(), length: 20)\noligo probe = rc(site)\nemit probe\n";

#[test]
fn check_exit_codes_and_json() {
    let ok = run(&["check", &example("hcr_v3.upl"), &example("merfish.upl")]);
    assert_eq!(ok.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&ok.stdout).contains("hcr_v3.upl: ok"));

    let broken = scratch("broken.upl", BROKEN);
    let bad = run(&["check", &broken]);
    assert_eq!(bad.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&bad.stderr).contains("error[E0203]"));

    let out = run(&["check", &example("hcr_v3.upl"), &broken, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let files = json["files"].as_array().unwrap();
    assert_eq!(files.len(), 2);
    assert_eq!(files[0]["valid"], true);
    assert_eq!(files[0]["diagnostics"], Value::Array(Vec::new()));
    assert_eq!(files[1]["valid"], false);
    assert_eq!(files[1]["path"], broken.as_str());
    let d = &files[1]["diagnostics"][0];
    assert_eq!(d["code"], "E0203");
    assert_eq!(d["span"]["from"]["line"], 6);
    assert_eq!(d["fix"]["replacement"], " nt");

    // Warnings alone do not fail.
    let warned = scratch(
        "warned.upl",
        &BROKEN
            .replace("length: 20", "length: 20 nt")
            .replace("emit probe", "part unused = site\nemit probe"),
    );
    let out = run(&["check", &warned, "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["files"][0]["valid"], true);
    assert_eq!(json["files"][0]["diagnostics"][0]["severity"], "warning");

    assert_eq!(run(&["check"]).status.code(), Some(2));
    assert_eq!(run(&["check", "/no/such/file.upl"]).status.code(), Some(2));
    assert_eq!(run(&["explain"]).status.code(), Some(2));
}

#[test]
fn explain_text_and_json() {
    let out = run(&["explain", &example("smfish_stellaris.upl"), "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["explain_version"], 1);
    assert_eq!(json["protocol"]["name"], "smfish_stellaris");
    let site = json["declarations"]
        .as_array()
        .unwrap()
        .iter()
        .find(|d| d["kind"] == "site")
        .unwrap();
    let step = site["args"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["name"] == "step")
        .unwrap();
    assert_eq!(
        (&step["value"], &step["defaulted"]),
        (&Value::from("1 nt"), &Value::Bool(true))
    );
    assert!(!json["after_binding"].as_array().unwrap().is_empty());

    let text = run(&["explain", &example("smfish_stellaris.upl")]);
    assert_eq!(text.status.code(), Some(0));
    assert!(
        String::from_utf8_lossy(&text.stdout).contains("known only after binding to a reference")
    );

    let bad = run(&["explain", &scratch("broken2.upl", BROKEN), "--json"]);
    assert_eq!(bad.status.code(), Some(1));
    assert!(bad.stdout.is_empty());
}

#[test]
fn fmt_explicit_needs_a_valid_file_and_plain_fmt_does_not() {
    let broken = scratch("broken3.upl", BROKEN);
    let plain = run(&["fmt", &broken]);
    assert_eq!(plain.status.code(), Some(0));
    assert_eq!(
        String::from_utf8_lossy(&plain.stdout),
        BROKEN
            .replace("\noligo", "\n\noligo")
            .replace("\nreference", "\n\nreference")
            .replace("\ntargets", "\n\ntargets")
            .replace("\nsite", "\n\nsite")
            .replace("\nemit", "\n\nemit")
    );
    let explicit = run(&["fmt", "--explicit", &broken]);
    assert_eq!(explicit.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&explicit.stderr).contains("E0203"));

    let fixed = scratch("fixed.upl", &BROKEN.replace("length: 20", "length: 20 nt"));
    let explicit = run(&["fmt", "--explicit", &fixed]);
    assert_eq!(explicit.status.code(), Some(0));
    let text = String::from_utf8_lossy(&explicit.stdout).into_owned();
    assert!(
        text.contains("site = windows(mrna(transcripts: all), length: 20 nt, step: 1 nt)"),
        "{text}"
    );
    assert!(text.contains("summary(columns: [], stats: [count, mean, std, min, max], report: none, embed_raw: false)"), "{text}");
    // --write then --check: the explicit form is stable.
    assert_eq!(
        run(&["fmt", "--explicit", "--write", &fixed]).status.code(),
        Some(0)
    );
    assert_eq!(
        run(&["fmt", "--explicit", "--check", &fixed]).status.code(),
        Some(0)
    );
    assert_eq!(run(&["check", &fixed]).status.code(), Some(0));
}

const PROTOCOL: &str = "genome: hg38\ntargets: [GAPDH]\nencoding: {}\nextracts:\n  target_region: {source: mRNA, length: 30}\nprobes:\n  p:\n    template: '{b}'\n    parts:\n      b: {expr: rc(target_region)}\nattributes:\n  gc: {target: target_region, type: gc_content}\npost_process:\n  filters:\n    gc: {condition: gc >= 0.4}\nsummary: {attributes: [gc]}\n";

#[test]
fn migrate_exit_codes_json_and_output_file() {
    let yaml = scratch("protocol.yaml", PROTOCOL);
    let out = run(&["migrate", &yaml]);
    assert_eq!(out.status.code(), Some(0));
    let upl = String::from_utf8_lossy(&out.stdout).to_string();
    assert!(upl.contains("oligo p = rc(site)") && upl.contains("require gc >= 0.4"));

    // The written file passes `check`.
    let target = scratch("protocol.upl", "");
    let out = run(&["migrate", &yaml, "-o", &target]);
    assert_eq!(out.status.code(), Some(0));
    assert!(out.stdout.is_empty());
    assert_eq!(std::fs::read_to_string(&target).unwrap(), upl);
    assert_eq!(run(&["check", &target]).status.code(), Some(0));

    let out = run(&["migrate", &yaml, "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["exact"], true);
    assert_eq!(json["output"].as_str().unwrap(), upl);
    assert!(json["diagnostics"].is_array());

    // An unknown key: translated, reported, not exact.
    let extra = scratch("extra.yaml", &format!("{PROTOCOL}mystery: 1\n"));
    let out = run(&["migrate", &extra, "--json"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["exact"], false);
    assert_eq!(json["diagnostics"][0]["code"], "M0003");
    assert_eq!(json["diagnostics"][0]["line"], 17);

    // Not translated: exit 1, a null output, the reason on stderr without --json.
    let broken = scratch("broken.yaml", "probes: {p: {template: ACGT}}\n");
    let out = run(&["migrate", &broken]);
    assert_eq!(out.status.code(), Some(1));
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("error[M0002]"));
    let out = run(&["migrate", &broken, "--json"]);
    assert_eq!(out.status.code(), Some(1));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert!(json["output"].is_null() && json["exact"] == false);

    assert_eq!(
        run(&["migrate", "/nonexistent/protocol.yaml"])
            .status
            .code(),
        Some(2)
    );
}

#[test]
fn plan_text_json_and_pass_selection() {
    let file = example("hcr_v3.upl");
    let text = run(&["plan", &file]);
    assert_eq!(text.status.code(), Some(0));
    let text = String::from_utf8_lossy(&text.stdout).into_owned();
    assert!(text.starts_with(
        "plan hcr_v3: reference hg38, 2 target(s), passes fold, dead, cse, finalize, filters, batch"
    ));
    assert!(text.contains("filter   odd_tm >= 37 C  [waits for odd_tm (n2)]"));
    assert!(text.contains("[align; transcriptome/end_to_end; reference;"));

    // The literal plan: one conjunction after every measurement, and a full second build.
    let literal = run(&["plan", &file, "--no-opt"]);
    let literal = String::from_utf8_lossy(&literal.stdout).into_owned();
    assert!(literal.contains("unoptimised"));
    assert!(literal.contains("target_mapped_genes <= 1 and odd_tm >= 37 C and even_tm >= 37 C"));
    assert!(literal.contains("(again)"));

    let out = run(&["plan", &file, "--json", "--passes", "filters,fold"]);
    assert_eq!(out.status.code(), Some(0));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["plan_version"], 1);
    assert_eq!(json["passes"], serde_json::json!(["fold", "filters"]));
    assert_eq!(json["targets"][1]["name"], "ACTB");
    assert_eq!(json["nodes"][0]["op"], "extract");
    let nodes = json["nodes"].as_array().unwrap();
    assert_eq!(nodes.last().unwrap()["op"], "emit");
    assert!(nodes.iter().filter(|n| n["op"] == "filter").count() == 3);
    let schedule = json["schedule"].as_array().unwrap();
    assert_eq!(schedule[0]["action"], "extract");
    assert!(schedule.iter().all(|s| s["alive"].is_array()));
    assert_eq!(json["diagnostics"], serde_json::json!([]));

    // Notes of the passes are diagnostics: on standard error as text, in the object as JSON.
    let noted = scratch(
        "noted.upl",
        &BROKEN.replace("length: 20", "length: 20 nt").replace(
            "emit probe",
            "measure n = length(probe)\nrequire n <= 25 nt\nemit probe",
        ),
    );
    let out = run(&["plan", &noted]);
    assert_eq!(out.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&out.stderr).contains("warning[W0101]"));
    let out = run(&["plan", &noted, "--json"]);
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(json["diagnostics"][0]["code"], "W0101");

    assert_eq!(
        run(&["plan", &file, "--passes", "nope"]).status.code(),
        Some(2)
    );
    assert_eq!(
        run(&["plan", &file, "--no-opt", "--passes", "fold"])
            .status
            .code(),
        Some(2)
    );
    let bad = run(&["plan", &scratch("broken3.upl", BROKEN), "--json"]);
    assert_eq!(bad.status.code(), Some(1));
    assert!(bad.stdout.is_empty());
}

#[test]
fn run_writes_table_and_summary_with_the_exit_codes_of_0_7_0() {
    let protocol = |floor: &str| {
        format!(
            "protocol cli_run reference none
             targets {{ sequence t = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGCTAAGCTTCGGATCCAAGG\" }}
             site = windows(literal(), length: 25 nt)
             oligo probe = rc(site)
             measure g = gc(site)
             require g >= {floor}
             emit probe"
        )
    };
    let dir = std::env::temp_dir().join(format!("upl-cli-run-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let out = dir.display().to_string();
    // Probes: exit 0; --json prints summary.json on standard output, the log on standard error.
    let file = scratch("run_ok.upl", &protocol("0.4"));
    let done = run(&["run", &file, "-o", &out, "--json"]);
    assert_eq!(done.status.code(), Some(0));
    let printed = String::from_utf8(done.stdout).unwrap();
    assert_eq!(
        printed,
        std::fs::read_to_string(dir.join("summary.json")).unwrap()
    );
    let summary: serde_json::Value = serde_json::from_str(&printed).unwrap();
    assert_eq!(summary["status"], "ok");
    let table = std::fs::read_to_string(dir.join("cli_run_probes.tsv")).unwrap();
    assert!(table.starts_with("target\tsite\tstart\tend\tindex\tprobe\tg\n"));
    assert!(String::from_utf8(done.stderr).unwrap().contains("wrote "));
    // Times: in the log and, with --timings, in timings.json; never in the summary or lock.
    assert!(!dir.join("timings.json").exists());
    let timed = run(&["run", &file, "-o", &out, "--timings"]);
    assert_eq!(timed.status.code(), Some(0));
    let log = String::from_utf8(timed.stderr).unwrap();
    assert!(log
        .lines()
        .any(|l| l.contains("extract") && l.ends_with(" s")));
    let timings: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("timings.json")).unwrap()).unwrap();
    let steps = timings["steps"].as_array().unwrap();
    assert_eq!(steps[0]["action"], "extract");
    assert!(steps.iter().all(|s| s["seconds"].is_number()));
    assert!(timings["total"].is_number() && timings["phases"]["schedule"].is_number());
    assert_eq!(
        printed,
        std::fs::read_to_string(dir.join("summary.json")).unwrap(),
        "the summary does not change with --timings"
    );
    let lock = std::fs::read_to_string(dir.join("cli_run.lock.json")).unwrap();
    assert!(!printed.contains("timings") && !lock.contains("seconds"));
    // --no-opt: the same table.
    let lowered = run(&["run", &file, "-o", &out, "--no-opt"]);
    assert_eq!(lowered.status.code(), Some(0));
    assert!(lowered.stdout.is_empty());
    assert_eq!(
        std::fs::read_to_string(dir.join("cli_run_probes.tsv")).unwrap(),
        table
    );
    // No probe: exit 3, no table.
    let file = scratch("run_none.upl", &protocol("0.99"));
    assert_eq!(run(&["run", &file, "-o", &out]).status.code(), Some(3));
    assert!(!dir.join("cli_run_probes.tsv").exists());
    // Not executable (a reference-backed example without a registry) and a protocol with
    // errors: exit 1.
    let stellaris = run(&["run", &example("smfish_stellaris.upl"), "-o", &out]);
    assert_eq!(stellaris.status.code(), Some(1));
    assert!(String::from_utf8(stellaris.stderr)
        .unwrap()
        .contains("E0600"));
    let file = scratch("run_bad.upl", "protocol p reference none emit nothing");
    assert_eq!(run(&["run", &file, "-o", &out]).status.code(), Some(1));
    // Unreadable file: exit 2.
    assert_eq!(run(&["run", "no/such/file.upl"]).status.code(), Some(2));
    let _ = std::fs::remove_dir_all(&dir);
}
