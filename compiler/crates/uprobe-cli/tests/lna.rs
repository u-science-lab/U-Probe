//! LNA on the command line (`compiler/spec/upl.md` 7.2): the bundled example through
//! `check`, `plan`, `run`, `run --locked`, `lock verify`, `audit` and `conditions`.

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
        .join("../../examples/lna_probes.upl")
        .display()
        .to_string()
}

fn scratch(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-lna-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn table(path: &Path) -> Vec<std::collections::BTreeMap<String, String>> {
    let content = std::fs::read_to_string(path).unwrap();
    let mut lines = content.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .map(|h| h.to_string())
                .zip(l.split('\t').map(str::to_string))
                .collect()
        })
        .collect()
}

/// The example checks without a warning (every measurement of an LNA carrier is scored
/// with it), and its plan says which measurements carry a mask.
#[test]
fn the_example_checks_clean_and_its_plan_names_the_masks() {
    let out = run(&["check", &example()]);
    let shown = text(&out.stderr) + &text(&out.stdout);
    assert_eq!(out.status.code(), Some(0), "{shown}");
    assert!(!shown.contains("warning["), "{shown}");

    let out = run(&["plan", &example()]);
    let plan = text(&out.stdout);
    let line = |name: &str| {
        plan.lines()
            .find(|l| l.contains(&format!(" {name}: ")))
            .unwrap_or_else(|| panic!("{name}: {plan}"))
            .to_string()
    };
    for scored in ["dg_lna", "bound_lna", "self_dimer"] {
        assert!(line(scored).contains("LNA of probe placed"), "{plan}");
    }
    for plain in ["dg_dna", "bound_dna", "target_gc"] {
        assert!(!line(plain).contains("LNA"), "{plan}");
    }

    let out = run(&["plan", "--json", &example()]);
    let json: Value = serde_json::from_slice(&out.stdout).unwrap();
    let text = json.to_string();
    assert!(
        text.contains("\"lna\":") && text.contains("\"every\""),
        "{text}"
    );
}

/// A run, the same run held to its lock, the table hashed again; the LNA makes the duplex
/// more stable than the same sequence as DNA; `audit` of the result computes what the run
/// computed.
#[test]
fn the_example_runs_and_its_lock_round_trips() {
    let dir = scratch("run");
    let out_dir = dir.join("out").display().to_string();
    let first = run(&["run", &example(), "-o", &out_dir]);
    assert_eq!(first.status.code(), Some(0), "{}", text(&first.stderr));
    let lock_path = dir.join("out/lna_probes.lock.json");
    let lock: Value = serde_json::from_str(&std::fs::read_to_string(&lock_path).unwrap()).unwrap();
    let thermo = lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["backend"] == "thermo")
        .unwrap();
    let lna = &thermo["parameters"]["lna"];
    assert_eq!(
        lna["sets"],
        serde_json::json!(upl_thermo::Spec::dna().lna_set_ids())
    );
    assert_eq!(
        lna["measures"],
        serde_json::json!({"bound_lna": ["probe"], "dg_lna": ["probe"], "self_dimer": ["probe"]})
    );
    let flags = |m: &str| thermo["flags_used"][m]["flags"].to_string();
    assert!(flags("dg_lna").contains("lna_salt_standin"));
    assert!(flags("bound_lna").contains("lna_hairpin_as_dna"));
    assert!(!flags("dg_dna").contains("lna_"));

    let rows = table(&dir.join("out/lna_probes_probes.tsv"));
    assert!(rows.len() >= 2, "{}", rows.len());
    let num =
        |r: &std::collections::BTreeMap<String, String>, c: &str| -> f64 { r[c].parse().unwrap() };
    for r in &rows {
        assert!(num(r, "dg_lna") < num(r, "dg_dna") - 1.0, "{r:?}");
        assert!(num(r, "bound_lna") > num(r, "bound_dna"), "{r:?}");
        assert!(r["probe.modifications"].contains("\"name\": \"LNA\""));
    }

    // The same lock: `--locked` accepts it, and the lock written is the one read.
    let before = std::fs::read(&lock_path).unwrap();
    let again = run(&["run", &example(), "-o", &out_dir, "--locked"]);
    assert_eq!(again.status.code(), Some(0), "{}", text(&again.stderr));
    assert_eq!(std::fs::read(&lock_path).unwrap(), before);
    let verified = run(&["lock", "verify", &out_dir]);
    assert_eq!(
        verified.status.code(),
        Some(0),
        "{}",
        text(&verified.stderr)
    );

    // A lock of the model without LNA is not this run's lock.
    let mut other = lock.clone();
    for b in other["backends"].as_array_mut().unwrap() {
        if b["backend"] == "thermo" {
            b["parameters"].as_object_mut().unwrap().remove("lna");
        }
    }
    std::fs::write(&lock_path, serde_json::to_string_pretty(&other).unwrap()).unwrap();
    let refused = run(&["run", &example(), "-o", &out_dir, "--locked"]);
    assert_ne!(refused.status.code(), Some(0));
    assert!(
        (text(&refused.stderr) + &text(&refused.stdout)).contains("lna"),
        "{}",
        text(&refused.stderr)
    );
    std::fs::write(&lock_path, &before).unwrap();

    // `audit` scores the probes as the run did.
    let probes = dir.join("out/lna_probes_probes.tsv").display().to_string();
    let audit_dir = dir.join("audit").display().to_string();
    let audit = run(&["audit", &probes, "-p", &example(), "-o", &audit_dir]);
    assert_eq!(audit.status.code(), Some(0), "{}", text(&audit.stderr));
    let audited = table(&dir.join("audit/lna_probes_audit_probes.tsv"));
    assert_eq!(audited.len(), rows.len());
    for (a, r) in audited.iter().zip(&rows) {
        for column in ["dg_lna", "bound_lna", "dg_dna", "self_dimer"] {
            assert_eq!(a[column], r[column], "{column}");
        }
    }

    // `conditions` has no LNA terms and says so.
    let swept = run(&["conditions", &probes, "-p", &example()]);
    let shown = text(&swept.stderr);
    assert!(
        shown.contains("warning[W0026]: `conditions` scores every oligo as unmodified DNA")
            && shown.contains("dg_lna"),
        "{shown}"
    );
    let plain = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples/import_demo.upl")
        .display()
        .to_string();
    let swept = run(&["conditions", &probes, "-p", &plain]);
    assert!(!text(&swept.stderr).contains("W0026"));
}
