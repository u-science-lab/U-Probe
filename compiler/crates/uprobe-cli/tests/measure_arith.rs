//! Measure expressions on the command line (`compiler/spec/upl.md` section 22): the
//! bundled example `soft_score.upl` checks, is canonical and runs on its literal targets;
//! the table is the same with and without the optimisation passes; the lock file round
//! trips and catches an edited expression; `explain`, `plan` and `audit` show the
//! expression.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn example() -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/soft_score.upl")
        .display()
        .to_string()
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-measure-arith-{}-{test}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn read(dir: &Path, name: &str) -> String {
    std::fs::read_to_string(dir.join(name)).unwrap()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

type Row = std::collections::HashMap<String, String>;

fn rows(tsv: &str) -> Vec<Row> {
    let mut lines = tsv.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(h, c)| (h.to_string(), c.to_string()))
                .collect()
        })
        .collect()
}

#[test]
fn the_example_checks_and_is_canonical() {
    let file = example();
    let check = run(&["check", &file]);
    assert_eq!(check.status.code(), Some(0), "{}", text(&check.stderr));
    assert!(text(&check.stdout).ends_with("soft_score.upl: ok\n"));
    assert!(check.stderr.is_empty(), "{}", text(&check.stderr));
    let fmt = run(&["fmt", "--check", &file]);
    assert_eq!(fmt.status.code(), Some(0), "{}", text(&fmt.stderr));
    // Formatting what the formatter printed changes nothing.
    let once = run(&["fmt", &file]);
    let dir = scratch("fmt");
    let copy = dir.join("soft_score.upl");
    std::fs::write(&copy, &once.stdout).unwrap();
    assert_eq!(
        text(&run(&["fmt", &path(&copy)]).stdout),
        text(&once.stdout)
    );
    assert_eq!(text(&once.stdout), std::fs::read_to_string(&file).unwrap());
}

#[test]
fn the_example_runs_and_selects_by_its_score() {
    let dir = scratch("run");
    let (optimised, literal) = (dir.join("optimised"), dir.join("literal"));
    let a = run(&["run", &example(), "-o", &path(&optimised)]);
    assert_eq!(a.status.code(), Some(0), "{}", text(&a.stderr));
    let b = run(&["run", &example(), "-o", &path(&literal), "--no-opt"]);
    assert_eq!(b.status.code(), Some(0), "{}", text(&b.stderr));
    // Byte for byte the same table and summary, whatever the plan.
    let table = read(&optimised, "soft_score_probes.tsv");
    assert_eq!(table, read(&literal, "soft_score_probes.tsv"));
    // The summary too, apart from the record of the passes and steps that ran.
    let summary = |dir: &Path| -> Value {
        let mut v: Value = serde_json::from_str(&read(dir, "summary.json")).unwrap();
        v.as_object_mut().unwrap().remove("execution");
        v
    };
    assert_eq!(summary(&optimised), summary(&literal));

    let kept = rows(&table);
    assert_eq!(kept.len(), 8, "four per target:\n{table}");
    let num = |r: &Row, c: &str| -> f64 { r[c].parse().unwrap() };
    for r in &kept {
        // score = junction_weight / (1 + flags), from the columns of the same row.
        assert_eq!(
            num(r, "score"),
            num(r, "junction_weight") / (1.0 + num(r, "flags"))
        );
        // The lookup: the weight of the dinucleotide at the nick.
        let expected = match r["junction"].as_str() {
            "AT" | "TA" | "GA" | "AG" => 1.0,
            "GC" | "CG" | "CC" | "GG" => 0.1,
            _ => 0.5,
        };
        assert_eq!(num(r, "junction_weight"), expected, "{}", r["junction"]);
        // The flags, counted again.
        let gc = num(r, "target_gc");
        let flags = u8::from(!(0.4..=0.6).contains(&gc))
            + u8::from(num(r, "longest_run") >= 4.0)
            + u8::from(num(r, "arm_tm_gap") > 5.0);
        assert_eq!(r["flags"], flags.to_string());
        // The hard filter still removes.
        assert!(num(r, "longest_run") < 5.0);
    }
    // Soft: a flagged candidate is kept when its score is among the best of its target.
    assert!(kept.iter().any(|r| r["flags"] != "0"), "{table}");

    // The same protocol without the selection: the kept ones are the four highest scores
    // of each target.
    let all_src = std::fs::read_to_string(example())
        .unwrap()
        .replace("select {\n  take_best(4, by: score descending)\n}\n", "");
    assert!(!all_src.contains("take_best"));
    let all_file = dir.join("all.upl");
    std::fs::write(&all_file, all_src).unwrap();
    let all_out = dir.join("all");
    let c = run(&["run", &path(&all_file), "-o", &path(&all_out)]);
    assert_eq!(c.status.code(), Some(0), "{}", text(&c.stderr));
    let all = rows(&read(&all_out, "soft_score_probes.tsv"));
    assert!(all.len() > 50);
    for target in ["reporter_a", "reporter_b"] {
        let mut scores: Vec<f64> = all
            .iter()
            .filter(|r| r["target"] == target)
            .map(|r| num(r, "score"))
            .collect();
        scores.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let mut best: Vec<f64> = kept
            .iter()
            .filter(|r| r["target"] == target)
            .map(|r| num(r, "score"))
            .collect();
        best.sort_by(|a, b| b.partial_cmp(a).unwrap());
        assert_eq!(best, scores[..4], "{target}");
    }
    // Candidates of every class and with every number of flags exist before selection.
    let distinct = |c: &str| {
        all.iter()
            .map(|r| r[c].clone())
            .collect::<std::collections::BTreeSet<_>>()
    };
    assert_eq!(distinct("junction_weight").len(), 3);
    assert!(distinct("flags").len() >= 3, "{:?}", distinct("flags"));

    // The summary reports the derived columns.
    let summary: Value = serde_json::from_str(&read(&optimised, "summary.json")).unwrap();
    let dump = summary.to_string();
    assert!(
        dump.contains("\"score\"") && dump.contains("\"flags\""),
        "{dump}"
    );
}

#[test]
fn the_lock_round_trips_and_names_an_edited_expression() {
    let dir = scratch("lock");
    let file = dir.join("soft_score.upl");
    std::fs::copy(example(), &file).unwrap();
    let out = dir.join("out");
    let first = run(&["run", &path(&file), "-o", &path(&out)]);
    assert_eq!(first.status.code(), Some(0), "{}", text(&first.stderr));
    let table = read(&out, "soft_score_probes.tsv");
    let lock_text = read(&out, "soft_score.lock.json");
    let lock: Value = serde_json::from_str(&lock_text).unwrap();
    let hash = lock["plan"]["sha256"].as_str().unwrap().to_string();
    assert_eq!(hash.len(), 64);

    // `plan --json` gives the hash the lock records.
    let plan = run(&["plan", &path(&file), "--json"]);
    let plan: Value = serde_json::from_slice(&plan.stdout).unwrap();
    assert_eq!(plan["sha256"], hash.as_str());

    // A locked rerun passes, writes the same table and the same lock.
    let again = run(&["run", &path(&file), "-o", &path(&out), "--locked"]);
    assert_eq!(again.status.code(), Some(0), "{}", text(&again.stderr));
    assert_eq!(read(&out, "soft_score_probes.tsv"), table);
    assert_eq!(read(&out, "soft_score.lock.json"), lock_text);
    let verify = run(&["lock", "verify", &path(&out)]);
    assert_eq!(verify.status.code(), Some(0), "{}", text(&verify.stderr));

    // A second run elsewhere gives an equal lock: `lock diff` finds nothing.
    let other = dir.join("other");
    let second = run(&["run", &path(&file), "-o", &path(&other)]);
    assert_eq!(second.status.code(), Some(0));
    let diff = run(&[
        "lock",
        "diff",
        &path(&out.join("soft_score.lock.json")),
        &path(&other.join("soft_score.lock.json")),
    ]);
    assert_eq!(diff.status.code(), Some(0), "{}", text(&diff.stdout));

    // An edited expression is another plan: the locked run refuses before computing.
    let src = std::fs::read_to_string(&file).unwrap();
    for (from, to) in [
        (
            "junction_weight / (1 + flags)",
            "junction_weight / (2 + flags)",
        ),
        ("longest_run >= 4,", "longest_run >= 3,"),
        ("\"GA\": 1.0", "\"GA\": 0.9"),
    ] {
        assert!(src.contains(from), "{from}");
        std::fs::write(&file, src.replace(from, to)).unwrap();
        let refused = run(&["run", &path(&file), "-o", &path(&out), "--locked"]);
        assert_eq!(refused.status.code(), Some(1), "{from}");
        assert!(
            text(&refused.stderr).contains("plan"),
            "{}",
            text(&refused.stderr)
        );
        // Nothing was written.
        assert_eq!(read(&out, "soft_score_probes.tsv"), table);
        assert_eq!(read(&out, "soft_score.lock.json"), lock_text);
    }
    // Layout and parentheses that do not change the tree do not change the plan.
    std::fs::write(
        &file,
        src.replace(
            "measure score = junction_weight / (1 + flags)",
            "measure score =\n  (junction_weight)/( 1+flags )",
        ),
    )
    .unwrap();
    let plan = run(&["plan", &path(&file), "--json"]);
    let plan: Value = serde_json::from_slice(&plan.stdout).unwrap();
    assert_eq!(plan["sha256"], hash.as_str());
}

#[test]
fn explain_and_plan_show_the_expression() {
    let file = example();
    let out = run(&["explain", &file, "--json"]);
    assert_eq!(out.status.code(), Some(0), "{}", text(&out.stderr));
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let decl = |name: &str| -> Value {
        json["declarations"]
            .as_array()
            .unwrap()
            .iter()
            .find(|d| d["kind"] == "measure" && d["name"] == name)
            .unwrap()
            .clone()
    };
    let score = decl("score");
    assert_eq!(score["function"], "arith");
    assert_eq!(score["expr"], "junction_weight / (1 + flags)");
    assert_eq!(score["type"], "float");
    assert_eq!(
        score["reads"],
        serde_json::json!(["junction_weight", "flags"])
    );
    assert_eq!(
        decl("flags")["expr"],
        "count(target_gc < 40 % or target_gc > 60 %, longest_run >= 4, arm_tm_gap > 5 C)"
    );
    assert_eq!(decl("junction_weight")["function"], "lookup");
    let text_form = text(&run(&["explain", &file]).stdout);
    assert!(
        text_form.contains("measure score = junction_weight / (1 + flags)    [float; derived]"),
        "{text_form}"
    );

    for extra in [&[][..], &["--no-opt"][..]] {
        let plan = run(&[&["plan", &file], extra].concat());
        assert_eq!(plan.status.code(), Some(0), "{}", text(&plan.stderr));
        let plan = text(&plan.stdout);
        assert!(
            plan.contains("score: float = junction_weight / (1 + flags)  [cheap; derived"),
            "{plan}"
        );
        assert!(plan.contains(
            "flags: int = count(target_gc < 0.4 or target_gc > 0.6, longest_run >= 4, arm_tm_gap > 5 C)"
        ));
        assert!(plan.contains("take_best(4, by: score descending)"));
    }
    let plan = run(&["plan", &file, "--json"]);
    let plan: Value = serde_json::from_slice(&plan.stdout).unwrap();
    let nodes = plan["nodes"].as_array().unwrap();
    let score = nodes
        .iter()
        .find(|n| {
            n["op"] == "measure"
                && plan["columns"][n["out"].as_u64().unwrap() as usize]["name"] == "score"
        })
        .unwrap();
    assert_eq!(score["function"], "arith");
    assert_eq!(score["backend"], "derived");
    assert_eq!(score["args"][0][1]["arith"]["binary"]["op"], "div");
    // The step that selects reads the derived column.
    let select = nodes.iter().find(|n| n["op"] == "select").unwrap();
    assert_eq!(select["function"], "take_best");
    assert_eq!(select["args"].to_string().matches("sort_key").count(), 1);
}

#[test]
fn audit_evaluates_a_requirement_on_a_derived_measurement() {
    let dir = scratch("audit");
    let out = dir.join("out");
    let ran = run(&["run", &example(), "-o", &path(&out)]);
    assert_eq!(ran.status.code(), Some(0), "{}", text(&ran.stderr));
    let table = out.join("soft_score_probes.tsv");
    // The probes of the run pass the protocol they were designed with.
    let clean = run(&["audit", &path(&table), "-p", &example(), "--format", "json"]);
    assert_eq!(clean.status.code(), Some(0), "{}", text(&clean.stderr));
    let report: Value = serde_json::from_slice(&clean.stdout).unwrap();
    assert_eq!(report["summary"]["errors"], 0, "{report}");

    // The same protocol with a requirement on the score: the flagged probes fail it, and
    // the finding carries the computed value.
    let strict = dir.join("strict.upl");
    let src = std::fs::read_to_string(example()).unwrap().replace(
        "require longest_run < 5\n",
        "require longest_run < 5\nrequire score >= 0.75\n",
    );
    assert!(src.contains("require score >= 0.75"));
    std::fs::write(&strict, src).unwrap();
    let audit = run(&[
        "audit",
        &path(&table),
        "-p",
        &path(&strict),
        "--format",
        "json",
    ]);
    assert_eq!(audit.status.code(), Some(1), "{}", text(&audit.stderr));
    let report: Value = serde_json::from_slice(&audit.stdout).unwrap();
    let low = rows(&std::fs::read_to_string(&table).unwrap())
        .iter()
        .filter(|r| r["score"].parse::<f64>().unwrap() < 0.75)
        .count();
    assert!(low > 0);
    let findings: Vec<&Value> = report["findings"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|f| f["rule"] == "score >= 0.75")
        .collect();
    let failing: usize = findings
        .iter()
        .map(|f| f["probes"].as_array().unwrap().len())
        .sum();
    assert_eq!(failing, low, "{report}");
    assert!(findings.iter().all(|f| f["value"].as_f64().unwrap() < 0.75));
}
