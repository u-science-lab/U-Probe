//! The two bundled examples of `compiler/spec/upl.md` 22.6 and of `per:` on the command
//! line. `base_panel_keepout.upl` (a reduction over a list column, `max_tandem_repeat`,
//! `per:` on a `count`) checks, is canonical and runs on its literal targets; the table is
//! the same with and without the optimisation passes; the lock round trips and catches an
//! edited table or expression; `explain` and `plan` show what was written.
//! `junction_groups.upl` (`nearest_junction`, `per: junction`) runs on the synthetic
//! reference `offt` and gives one padlock per junction. No external program is needed.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn example(name: &str) -> String {
    here()
        .join("../../examples")
        .join(name)
        .display()
        .to_string()
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn run_in(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(args)
        .output()
        .unwrap()
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-lists-groups-{}-{test}",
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
    std::fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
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

fn num(row: &Row, column: &str) -> f64 {
    row[column]
        .parse()
        .unwrap_or_else(|_| panic!("{column} = `{}`", row[column]))
}

#[test]
fn the_examples_check_and_are_canonical() {
    for name in ["base_panel_keepout.upl", "junction_groups.upl"] {
        let file = example(name);
        let check = run(&["check", &file]);
        assert_eq!(check.status.code(), Some(0), "{}", text(&check.stderr));
        assert!(text(&check.stdout).ends_with(&format!("{name}: ok\n")));
        assert!(check.stderr.is_empty(), "{}", text(&check.stderr));
        let fmt = run(&["fmt", "--check", &file]);
        assert_eq!(fmt.status.code(), Some(0), "{name}: {}", text(&fmt.stderr));
        let once = run(&["fmt", &file]);
        assert_eq!(text(&once.stdout), std::fs::read_to_string(&file).unwrap());
    }
}

/// The positions the example lists for `reporter_a`; `reporter_b` lists none.
const BASE_A: [f64; 2] = [45.0, 210.0];
const MARGIN: f64 = 40.0;

#[test]
fn the_keepout_example_runs_and_its_columns_are_those_of_the_definitions() {
    let dir = scratch("run");
    let file = example("base_panel_keepout.upl");
    let (optimised, literal) = (dir.join("optimised"), dir.join("literal"));
    let a = run(&["run", &file, "-o", &path(&optimised)]);
    assert_eq!(a.status.code(), Some(0), "{}", text(&a.stderr));
    let b = run(&["run", &file, "-o", &path(&literal), "--no-opt"]);
    assert_eq!(b.status.code(), Some(0), "{}", text(&b.stderr));
    // Byte for byte the same table, whatever the plan; the summary apart from its record
    // of the passes and steps that ran.
    let table = read(&optimised, "base_panel_keepout_probes.tsv");
    assert_eq!(table, read(&literal, "base_panel_keepout_probes.tsv"));
    let summary = |dir: &Path| -> Value {
        let mut v: Value = serde_json::from_str(&read(dir, "summary.json")).unwrap();
        v.as_object_mut().unwrap().remove("execution");
        v
    };
    assert_eq!(summary(&optimised), summary(&literal));

    // One probe per third of each target, the thirds in order along it.
    let kept = rows(&table);
    let thirds: Vec<(String, String)> = kept
        .iter()
        .map(|r| (r["target"].clone(), r["third"].clone()))
        .collect();
    let expected: Vec<(String, String)> = ["reporter_a", "reporter_b"]
        .iter()
        .flat_map(|t| ["0", "1", "2"].map(|k| (t.to_string(), k.to_string())))
        .collect();
    assert_eq!(thirds, expected, "{table}");
    for r in &kept {
        let centre = num(r, "centre");
        assert_eq!(centre, num(r, "start") + 14.0);
        let nearest = if r["target"] == "reporter_a" {
            BASE_A
                .iter()
                .map(|p| (centre - p).abs())
                .fold(f64::MAX, f64::min)
        } else {
            1_000_000.0
        };
        assert_eq!(num(r, "nearest_base"), nearest);
        assert_eq!(num(r, "clearance"), nearest - MARGIN);
        assert!(num(r, "clearance") >= 0.0 && num(r, "repeats") < 3.0);
        assert_eq!(
            num(r, "third"),
            f64::from(u8::from(centre > 100.0) + u8::from(centre > 200.0))
        );
    }

    // Without the step: every candidate that passes. The kept probe of a third is the one
    // with the highest Tm there (the 5'-most of equals), and no candidate lies inside the
    // margin of a base probe.
    let src = std::fs::read_to_string(&file).unwrap();
    let step = "  take_best(1, by: probe_tm descending, per: third)\n";
    assert!(src.contains(step));
    let all_file = dir.join("all.upl");
    std::fs::write(&all_file, src.replace(step, "  spacing(overlap: 29 nt)\n")).unwrap();
    let all_out = dir.join("all");
    let c = run(&["run", &path(&all_file), "-o", &path(&all_out)]);
    assert_eq!(c.status.code(), Some(0), "{}", text(&c.stderr));
    let all = rows(&read(&all_out, "base_panel_keepout_probes.tsv"));
    assert!(all.len() > 100, "{}", all.len());
    for r in &kept {
        let best = all
            .iter()
            .filter(|x| x["target"] == r["target"] && x["third"] == r["third"])
            .fold(None::<&Row>, |best, x| match best {
                Some(b) if num(b, "probe_tm") >= num(x, "probe_tm") => Some(b),
                _ => Some(x),
            })
            .unwrap();
        assert_eq!(
            r["start"], best["start"],
            "{} third {}",
            r["target"], r["third"]
        );
    }
    for x in all.iter().filter(|x| x["target"] == "reporter_a") {
        let centre = num(x, "centre");
        assert!(
            BASE_A.iter().all(|p| (centre - p).abs() >= MARGIN),
            "{centre}"
        );
    }
    // The requirement removed candidates of `reporter_a` (it has two base probes) and none
    // of `reporter_b` for that reason, and the repeat requirement removed the repeats.
    let of = |t: &str| all.iter().filter(|x| x["target"] == t).count();
    assert!(of("reporter_a") < of("reporter_b"));
    assert!(all
        .iter()
        .all(|x| !x["site"].contains("CAGCAGCAG") && !x["site"].contains("GATAGATAGATA")));
}

#[test]
fn the_lock_round_trips_and_names_an_edited_list() {
    let dir = scratch("lock");
    let file = dir.join("base_panel_keepout.upl");
    std::fs::copy(example("base_panel_keepout.upl"), &file).unwrap();
    let out = dir.join("out");
    let first = run(&["run", &path(&file), "-o", &path(&out)]);
    assert_eq!(first.status.code(), Some(0), "{}", text(&first.stderr));
    let table = read(&out, "base_panel_keepout_probes.tsv");
    let lock_text = read(&out, "base_panel_keepout.lock.json");
    let lock: Value = serde_json::from_str(&lock_text).unwrap();
    let hash = lock["plan"]["sha256"].as_str().unwrap().to_string();
    let plan = run(&["plan", &path(&file), "--json"]);
    let plan: Value = serde_json::from_slice(&plan.stdout).unwrap();
    assert_eq!(plan["sha256"], hash.as_str());

    // A locked rerun passes and writes the same table and the same lock.
    let again = run(&["run", &path(&file), "-o", &path(&out), "--locked"]);
    assert_eq!(again.status.code(), Some(0), "{}", text(&again.stderr));
    assert_eq!(read(&out, "base_panel_keepout_probes.tsv"), table);
    assert_eq!(read(&out, "base_panel_keepout.lock.json"), lock_text);
    let verify = run(&["lock", "verify", &path(&out)]);
    assert_eq!(verify.status.code(), Some(0), "{}", text(&verify.stderr));
    let other = dir.join("other");
    assert_eq!(
        run(&["run", &path(&file), "-o", &path(&other)])
            .status
            .code(),
        Some(0)
    );
    let diff = run(&[
        "lock",
        "diff",
        &path(&out.join("base_panel_keepout.lock.json")),
        &path(&other.join("base_panel_keepout.lock.json")),
    ]);
    assert_eq!(diff.status.code(), Some(0), "{}", text(&diff.stdout));

    // Another list, another `otherwise:`, another unit, another key: another plan, and the
    // locked run refuses before it computes.
    let src = std::fs::read_to_string(&file).unwrap();
    for (from, to) in [
        ("a = [[45, 210], 40]", "a = [[45, 211], 40]"),
        ("a = [[45, 210], 40]", "a = [[45], 40]"),
        ("b = [[], 40]", "b = [[7], 40]"),
        ("otherwise: 1_000_000 nt", "otherwise: 999_999 nt"),
        (
            "min(abs(centre - base_panel.at)",
            "max(abs(centre - base_panel.at)",
        ),
        ("unit: 3 nt .. 4 nt", "unit: 3 nt .. 5 nt"),
        ("per: third", "per: repeats"),
        (", per: third", ""),
    ] {
        assert!(src.contains(from), "{from}");
        std::fs::write(&file, src.replace(from, to)).unwrap();
        let refused = run(&["run", &path(&file), "-o", &path(&out), "--locked"]);
        assert_eq!(refused.status.code(), Some(1), "{from} -> {to}");
        assert!(
            text(&refused.stderr).contains("plan"),
            "{}",
            text(&refused.stderr)
        );
        assert_eq!(read(&out, "base_panel_keepout_probes.tsv"), table);
        assert_eq!(read(&out, "base_panel_keepout.lock.json"), lock_text);
    }
    // Layout that does not change the tree does not change the plan.
    std::fs::write(
        &file,
        src.replace(
            "measure nearest_base = min(abs(centre - base_panel.at), otherwise: 1_000_000 nt)",
            "measure nearest_base = min( abs( (centre) - base_panel.at ),\n  otherwise: 1000000 nt )",
        )
        .replace("a = [[45, 210], 40]", "a = [ [45,210], 40 ]"),
    )
    .unwrap();
    let plan = run(&["plan", &path(&file), "--json"]);
    let plan: Value = serde_json::from_slice(&plan.stdout).unwrap();
    assert_eq!(plan["sha256"], hash.as_str());
}

#[test]
fn explain_and_plan_show_what_was_written() {
    let file = example("base_panel_keepout.upl");
    let explain = text(&run(&["explain", &file]).stdout);
    for line in [
        "table base_panel(at: nt[], margin: nt), 2 rows",
        "measure nearest_base = min(abs(centre - base_panel.at), otherwise: 1_000_000 nt)    [length; derived]",
        "measure clearance = nearest_base - base_panel.margin    [length; derived]",
        "per: third    [written; measurement of int]",
        "unit: 3 nt .. 4 nt",
    ] {
        assert!(explain.contains(line), "`{line}` is not in:\n{explain}");
    }
    let json: Value = serde_json::from_slice(&run(&["explain", &file, "--json"]).stdout).unwrap();
    let decls = json["declarations"].as_array().unwrap();
    let nearest = decls.iter().find(|d| d["name"] == "nearest_base").unwrap();
    assert_eq!(
        nearest["reads"],
        serde_json::json!(["centre", "base_panel"])
    );
    let table = decls.iter().find(|d| d["name"] == "base_panel").unwrap();
    assert_eq!(table["columns"][0]["type"], "nt[]");
    assert_eq!(table["rows"][1]["cells"][0], serde_json::json!([]));

    let plan = text(&run(&["plan", &file]).stdout);
    for line in [
        "  base_panel.at: length[]  reporter_a = [45 nt, 210 nt]; reporter_b = []",
        "nearest_base: length = min(abs(centre - base_panel.at), otherwise: 1000000 nt)  [cheap; derived;",
        "repeats: int = max_tandem_repeat(site, unit: 3 nt .. 4 nt)  [cheap; native; once per distinct (site);",
        "take_best(1, by: probe_tm descending, per: third)  [per target; cheap]",
    ] {
        assert!(plan.contains(line), "`{line}` is not in:\n{plan}");
    }
    // The cheap requirements stand before the Tm of the probe.
    let at = |what: &str| plan.find(what).unwrap_or_else(|| panic!("{what}:\n{plan}"));
    assert!(at("filter   clearance >= 0 nt") < at("probe_tm: temperature = tm("));
    assert!(at("filter   repeats < 3") < at("probe_tm: temperature = tm("));
    // The plan without the passes says the same in the order written.
    let literal = text(&run(&["plan", &file, "--no-opt"]).stdout);
    assert!(literal.contains("take_best(1, by: probe_tm descending, per: third)"));
}

/// `junction_groups.upl` on the fixture: ISO1-201 has three exons (junctions after bases
/// 300 and 500), ISO1-202 skips the second (one junction, after base 300).
#[test]
fn the_junction_example_gives_one_padlock_per_junction() {
    let dir = scratch("junctions");
    let offt = here().join("../upl-exec/tests/refs/offt");
    std::fs::create_dir_all(dir.join("ref")).unwrap();
    for file in ["offt.fa", "offt.gtf", "expr_genes.tsv"] {
        std::fs::copy(offt.join(file), dir.join("ref").join(file)).unwrap();
    }
    std::fs::write(
        dir.join("genomes.yaml"),
        "offt:\n  fasta: ref/offt.fa\n  gtf: ref/offt.gtf\n  index_dir: idx\n",
    )
    .unwrap();
    let mut src = std::fs::read_to_string(example("junction_groups.upl")).unwrap();
    for (from, to) in [
        ("reference hg38", "reference offt"),
        ("\"ENST00000356142\" of RAC1", "\"ISO1-201\" of ISO1"),
        ("\"ENST00000348035\" of RAC1", "\"ISO1-202\" of ISO1"),
    ] {
        assert!(src.contains(from), "{from}");
        src = src.replace(from, to);
    }
    std::fs::write(dir.join("p.upl"), &src).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.status.code(), Some(0), "{}", text(&ran.stderr));
    let table = read(&dir.join("out"), "junction_groups_probes.tsv");
    let kept = rows(&table);
    let groups: Vec<(&str, f64)> = kept
        .iter()
        .map(|r| (r["target"].as_str(), num(r, "junction")))
        .collect();
    assert_eq!(
        groups,
        [
            ("RAC1_incl", 300.0),
            ("RAC1_incl", 500.0),
            ("RAC1_skip", 300.0)
        ],
        "{table}"
    );
    // The same table without the passes.
    let literal = run_in(&dir, &["run", "p.upl", "-o", "literal", "--no-opt"]);
    assert_eq!(literal.status.code(), Some(0), "{}", text(&literal.stderr));
    assert_eq!(
        table,
        read(&dir.join("literal"), "junction_groups_probes.tsv")
    );
    // The lock records the junctions that were used, and a locked rerun passes.
    let lock: Value =
        serde_json::from_str(&read(&dir.join("out"), "junction_groups.lock.json")).unwrap();
    let used = &lock["reference"]["junctions"]["sibling_targets()"];
    assert_eq!(used["RAC1_incl"].as_array().unwrap().len(), 2);
    assert_eq!(used["RAC1_skip"].as_array().unwrap().len(), 1);
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.status.code(), Some(0), "{}", text(&again.stderr));
    assert_eq!(table, read(&dir.join("out"), "junction_groups_probes.tsv"));

    // Every candidate, without the step: `junction` is the position of the junction that
    // `to_junction` measures to, and the kept padlock of a junction is its most even one.
    let step = "  take_best(1, by: arm_tm_spread ascending, per: junction)\n";
    assert!(src.contains(step));
    std::fs::write(
        dir.join("all.upl"),
        src.replace(step, "  spacing(overlap: 39 nt)\n"),
    )
    .unwrap();
    let all = run_in(&dir, &["run", "all.upl", "-o", "all"]);
    assert_eq!(all.status.code(), Some(0), "{}", text(&all.stderr));
    let all = rows(&read(&dir.join("all"), "junction_groups_probes.tsv"));
    // 7 nicks within 3 nt of each of the three junctions.
    assert_eq!(all.len(), 21);
    for r in &all {
        let (nick, junction) = (num(r, "nick"), num(r, "junction"));
        assert!(junction == 300.0 || (junction == 500.0 && r["target"] == "RAC1_incl"));
        assert_eq!((nick - junction).abs(), num(r, "to_junction"));
        assert!(num(r, "to_junction") <= 3.0);
    }
    for r in &kept {
        let best = all
            .iter()
            .filter(|x| x["target"] == r["target"] && x["junction"] == r["junction"])
            .fold(None::<&Row>, |best, x| match best {
                Some(b) if num(b, "arm_tm_spread") <= num(x, "arm_tm_spread") => Some(b),
                _ => Some(x),
            })
            .unwrap();
        assert_eq!(
            r["start"], best["start"],
            "{} {}",
            r["target"], r["junction"]
        );
    }

    // One per target instead (the step of isoform_padlock.upl): a junction of the including
    // isoform is left without a padlock, which is what `per:` is for.
    std::fs::write(dir.join("one.upl"), src.replace(", per: junction", "")).unwrap();
    let one = run_in(&dir, &["run", "one.upl", "-o", "one"]);
    assert_eq!(one.status.code(), Some(0), "{}", text(&one.stderr));
    assert_eq!(
        rows(&read(&dir.join("one"), "junction_groups_probes.tsv")).len(),
        2
    );
}
