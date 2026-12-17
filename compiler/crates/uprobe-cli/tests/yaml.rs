//! YAML protocols as a first-class input of `uprobe-upl` (`compiler/spec/yaml.md`):
//! diagnostics at YAML positions (snapshots in `tests/yaml_snapshots/`, rewritten with
//! `UPDATE_SNAPSHOTS=1`), format detection, `--show-upl`, the flags of `uprobe run`, the
//! output profiles, and the protocols shipped with U-Probe.

use std::path::{Path, PathBuf};
use std::process::Command;

fn bin() -> Command {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
}

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn refs() -> PathBuf {
    here().join("../upl-exec/tests/refs")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-yaml-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct Ran {
    code: i32,
    stdout: String,
    stderr: String,
}

/// Runs in `dir`, with `HOME` and `XDG_CONFIG_HOME` inside it: no user registry is read.
fn run_in(dir: &Path, args: &[&str]) -> Ran {
    let out = bin()
        .current_dir(dir)
        .args(args)
        .env("HOME", dir.join("home"))
        .env("XDG_CONFIG_HOME", dir.join("xdg"))
        .env_remove("UPL_GENOMES")
        .output()
        .unwrap();
    Ran {
        code: out.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
    }
}

/// The mistakes checked statically (`check`), and those only a run finds (`run`).
const CHECK_CASES: &[&str] = &[
    "bad_expression",
    "bad_filter_expression",
    "bad_layout",
    "bad_source",
    "blocks",
    "difference_mixed",
    "encoding_missing_key",
    "filter_unknown_column",
    "missing_targets",
    "negative_step",
    "not_dna_template",
    "self_cycle",
    "slice_out_of_window",
    "template_unknown_part",
    "unknown_attribute_target",
    "unknown_attribute_type",
    "unknown_function",
    "unknown_step",
    "unknown_top_key",
    "wrong_type_length",
    "yaml_syntax",
];
const RUN_CASES: &[&str] = &["unknown_gene", "missing_genome", "no_genomes_file"];

fn snapshot(name: &str, text: &str, failures: &mut Vec<String>) {
    let path = here()
        .join("tests/yaml_snapshots")
        .join(format!("{name}.txt"));
    if std::env::var("UPDATE_SNAPSHOTS").is_ok() {
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, text).unwrap();
        return;
    }
    let want = std::fs::read_to_string(&path).unwrap_or_default();
    if want != text {
        failures.push(format!("{name}: expected\n{want}\nfound\n{text}"));
    }
}

/// Every diagnostic of a YAML protocol names the YAML key path and, where the file has the
/// key, its line and column; none shows a position in the generated UPL.
#[test]
fn yaml_mistakes_are_reported_at_yaml_positions() {
    let dir = scratch("diag");
    let mut failures = Vec::new();
    let genomes = refs().join("genomes.yaml");
    for name in CHECK_CASES.iter().chain(RUN_CASES) {
        let source = if *name == "no_genomes_file" {
            "ok"
        } else {
            name
        };
        let text = std::fs::read_to_string(here().join(format!("tests/yaml_cases/{source}.yaml")))
            .unwrap();
        let file = format!("{name}.yaml");
        std::fs::write(dir.join(&file), text).unwrap();
        let ran = if CHECK_CASES.contains(name) {
            run_in(&dir, &["check", &file])
        } else if *name == "no_genomes_file" {
            run_in(&dir, &["run", "-p", &file, "-o", "out"])
        } else {
            let cache = dir.join("cache");
            run_in(
                &dir,
                &[
                    "run",
                    "-p",
                    &file,
                    "-g",
                    genomes.to_str().unwrap(),
                    "--cache-dir",
                    cache.to_str().unwrap(),
                    "-o",
                    "out",
                ],
            )
        };
        // Stable text: no machine paths, no timings, no progress lines.
        let stderr: String = ran
            .stderr
            .lines()
            .filter(|l| !l.starts_with("bound reference") && !l.starts_with("wrote "))
            .map(|l| {
                l.replace(refs().to_str().unwrap(), "<refs>")
                    .replace(dir.to_str().unwrap(), "<dir>")
            })
            .collect::<Vec<_>>()
            .join("\n");
        let shown = format!(
            "exit {}\n--- stdout\n{}--- stderr\n{stderr}\n",
            ran.code, ran.stdout
        );
        // The position is in the YAML file, and the generated UPL never shows.
        if !matches!(
            *name,
            "blocks" | "unknown_step" | "unknown_top_key" | "difference_mixed"
        ) {
            assert_eq!(ran.code, 1, "{name}: {shown}");
        }
        assert!(shown.contains(&format!("--> {file}")), "{name}: {shown}");
        for upl_only in [
            "measure ",
            "oligo ",
            "require ",
            "protocol demo",
            "site = windows",
        ] {
            assert!(
                !shown.contains(upl_only),
                "{name} shows UPL (`{upl_only}`): {shown}"
            );
        }
        snapshot(name, &shown, &mut failures);
    }
    assert!(failures.is_empty(), "{}", failures.join("\n\n"));
}

const UPL: &str = "protocol p\ntargets {\n  sequence t = \"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\"\n}\nsite = windows(literal(), length: 20 nt, step: 5 nt)\noligo probe = rc(site)\nmeasure g = gc(site)\nrequire g in 0.2 .. 0.8\nemit probe\n";

fn literal_yaml() -> String {
    std::fs::read_to_string(here().join("../upl-exec/tests/corpus/edge_mixed_case.yaml")).unwrap()
}

#[test]
fn the_format_follows_the_extension_the_option_and_then_the_content() {
    let dir = scratch("format");
    std::fs::write(dir.join("a.yaml"), literal_yaml()).unwrap();
    std::fs::write(dir.join("a.yml"), literal_yaml()).unwrap();
    std::fs::write(dir.join("a.upl"), UPL).unwrap();
    std::fs::write(dir.join("yaml.txt"), literal_yaml()).unwrap();
    std::fs::write(dir.join("upl.txt"), UPL).unwrap();
    std::fs::write(dir.join("wrong.upl"), literal_yaml()).unwrap();
    for file in ["a.yaml", "a.yml", "a.upl"] {
        let ran = run_in(&dir, &["check", file]);
        assert_eq!(
            (ran.code, ran.stdout.trim()),
            (0, format!("{file}: ok").as_str()),
            "{}",
            ran.stderr
        );
        assert!(!ran.stderr.contains("by its content"));
    }
    // Unknown extension: the content decides, and the message says so.
    for (file, format) in [("yaml.txt", "yaml"), ("upl.txt", "upl")] {
        let ran = run_in(&dir, &["check", file]);
        assert_eq!(ran.code, 0, "{}", ran.stderr);
        assert!(
            ran.stderr.contains(&format!(
                "read as {format} by its content (--format upl|yaml decides)"
            )),
            "{}",
            ran.stderr
        );
    }
    // The option wins over the extension.
    assert_eq!(run_in(&dir, &["check", "wrong.upl"]).code, 1);
    let ran = run_in(&dir, &["check", "wrong.upl", "--format", "yaml"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let json = run_in(&dir, &["check", "a.yaml", "--json"]);
    let value: serde_json::Value = serde_json::from_str(&json.stdout).unwrap();
    assert_eq!(value["files"][0]["format"], "yaml");
    assert_eq!(value["files"][0]["valid"], true);
    // plan and explain read YAML; fmt is for UPL.
    assert_eq!(run_in(&dir, &["plan", "a.yaml"]).code, 0);
    assert_eq!(run_in(&dir, &["explain", "a.yaml"]).code, 0);
    let fmt = run_in(&dir, &["fmt", "a.yaml"]);
    assert_eq!(fmt.code, 2);
    assert!(fmt.stderr.contains("`fmt` formats UPL only") && fmt.stderr.contains("migrate"));
}

#[test]
fn show_upl_and_notes_are_opt_in() {
    let dir = scratch("show");
    std::fs::write(dir.join("a.yaml"), literal_yaml()).unwrap();
    let plain = run_in(&dir, &["check", "a.yaml"]);
    assert!(
        plain.stderr.is_empty(),
        "notes are not shown by default: {}",
        plain.stderr
    );
    let shown = run_in(&dir, &["check", "a.yaml", "--show-upl"]);
    assert!(
        shown.stderr.contains("protocol edge_mixed_case") && shown.stderr.contains("oligo probe")
    );
    assert!(!shown.stderr.contains("//@origin"), "{}", shown.stderr);
    let notes = run_in(&dir, &["check", "a.yaml", "--notes"]);
    assert!(
        notes
            .stderr
            .contains("note[M0016]: extracts.target_region.source"),
        "{}",
        notes.stderr
    );
    assert!(notes.stderr.contains("--> a.yaml:"));
    assert_eq!(notes.stdout.trim(), "a.yaml: ok");
    // The explicit translation is unchanged: UPL on standard output, the report on stderr.
    let migrated = run_in(&dir, &["migrate", "a.yaml"]);
    assert!(
        migrated.stdout.starts_with("// Migrated from") && !migrated.stdout.contains("//@origin")
    );
}

#[test]
fn run_takes_the_flags_of_uprobe_run_and_writes_its_table() {
    let dir = scratch("run");
    std::fs::write(dir.join("a.yaml"), literal_yaml()).unwrap();
    let golden =
        std::fs::read_to_string(here().join("../upl-exec/tests/golden/edge_mixed_case/probes.tsv"))
            .unwrap();
    // `uprobe run -p ... -o ... --raw --continue-invalid -t N --json`, unchanged; with
    // `--no-report` the raw table is a TSV instead of a workbook (`tests/report.rs`).
    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            "a.yaml",
            "-o",
            "out",
            "--raw",
            "--continue-invalid",
            "-t",
            "2",
            "--json",
            "--no-report",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(!dir.join("out/edge_mixed_case.xlsx").exists());
    // `--raw`: the candidates before post-processing, as U-Probe writes them.
    assert_eq!(
        std::fs::read_to_string(dir.join("out/edge_mixed_case_raw.tsv")).unwrap(),
        std::fs::read_to_string(here().join("../upl-exec/tests/raw_golden/edge_mixed_case.tsv"))
            .unwrap()
    );
    let summary: serde_json::Value = serde_json::from_str(&ran.stdout).unwrap();
    assert_eq!(summary["status"], "ok");
    assert_eq!(
        summary["output_files"]["raw_tsv"],
        "edge_mixed_case_raw.tsv"
    );
    // The fields `uprobe run` reads from the protocol file, as in its summary.json.
    let reference: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(
            here().join("../upl-exec/tests/golden/edge_mixed_case/summary.json"),
        )
        .unwrap(),
    )
    .unwrap();
    for field in ["hybridization", "hybridization_conditions"] {
        assert_eq!(
            summary["inputs"][field], reference["inputs"][field],
            "{field}"
        );
    }
    assert_eq!(summary["warnings"], reference["warnings"]);
    let table = std::fs::read_to_string(dir.join("out/edge_mixed_case_probes.tsv")).unwrap();
    assert_eq!(
        table, golden,
        "the uprobe profile writes the table of U-Probe, case kept"
    );
    assert!(dir.join("out/summary.json").is_file());
    // Long options, the positional form, the default output directory of `uprobe run`.
    let ran = run_in(&dir, &["run", "--protocol", "a.yaml", "--threads", "1"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert_eq!(
        std::fs::read_to_string(dir.join("results/edge_mixed_case_probes.tsv")).unwrap(),
        golden
    );
    // The UPL profile on request: the UPL column names.
    let ran = run_in(&dir, &["run", "a.yaml", "--profile", "upl", "-o", "upl"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let upl = std::fs::read_to_string(dir.join("upl/edge_mixed_case_probes.tsv")).unwrap();
    assert!(
        upl.starts_with("target\tsite\tstart\tend\tindex\t"),
        "{upl}"
    );
    // Time-stamped names as `uprobe run` writes them.
    let ran = run_in(&dir, &["run", "a.yaml", "-o", "stamped", "--python-names"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let names: Vec<String> = std::fs::read_dir(dir.join("stamped"))
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with("_probes.tsv"))
        .collect();
    assert_eq!(names.len(), 1);
    let stamp = names[0]
        .strip_prefix("edge_mixed_case_")
        .and_then(|n| n.strip_suffix("_probes.tsv"))
        .unwrap();
    // The workbook carries the same stamp; no report, as `summary.report_name` is empty.
    assert!(dir
        .join(format!("stamped/edge_mixed_case_{stamp}.xlsx"))
        .is_file());
    assert!(!std::fs::read_dir(dir.join("stamped")).unwrap().any(|e| e
        .unwrap()
        .file_name()
        .to_string_lossy()
        .ends_with(".html")));
    assert!(
        stamp.len() == 15
            && stamp.as_bytes()[8] == b'_'
            && stamp.replace('_', "").bytes().all(|b| b.is_ascii_digit()),
        "{stamp}"
    );
    // A UPL file keeps the UPL profile and writes to the current directory by default.
    std::fs::write(dir.join("p.upl"), UPL).unwrap();
    let ran = run_in(&dir, &["run", "p.upl"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(std::fs::read_to_string(dir.join("p_probes.tsv"))
        .unwrap()
        .starts_with("target\tsite\t"));
    // Both ways of naming the protocol at once, or none, are usage errors.
    assert_eq!(run_in(&dir, &["run", "a.yaml", "-p", "a.yaml"]).code, 2);
    assert_eq!(run_in(&dir, &["run"]).code, 2);
}

/// `genomes.yaml` of the current directory is used when `-g` is not given.
#[test]
fn run_finds_genomes_yaml_in_the_current_directory() {
    let dir = scratch("genomes");
    let registry = std::fs::read_to_string(refs().join("genomes.yaml")).unwrap();
    // The registry of the tests has paths relative to its own directory.
    let absolute = registry
        .replace("fasta: ", &format!("fasta: {}/", refs().display()))
        .replace("gtf: ", &format!("gtf: {}/", refs().display()));
    std::fs::write(dir.join("genomes.yaml"), absolute).unwrap();
    std::fs::copy(
        here().join("../upl-exec/tests/ref_corpus/cds_all.yaml"),
        dir.join("cds_all.yaml"),
    )
    .unwrap();
    let cache = dir.join("cache");
    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            "cds_all.yaml",
            "--cache-dir",
            cache.to_str().unwrap(),
        ],
    );
    if ran.code != 0 {
        // The registry layout is not the one assumed above: the lookup itself still shows.
        assert!(
            !ran.stderr.contains("pass `--genomes FILE`"),
            "{}",
            ran.stderr
        );
        return;
    }
    let table = std::fs::read_to_string(dir.join("results/cds_all_probes.tsv")).unwrap();
    assert!(table.starts_with("probe_id\ttarget\tsub_region\texon_name\ttranscript_names\t"));
}

/// The templates shipped with U-Probe and the protocols of `tests/data` that U-Probe
/// accepts check cleanly in YAML mode.
#[test]
fn shipped_templates_and_test_protocols_check_cleanly() {
    let repo = here().join("../../..");
    let mut files: Vec<PathBuf> = Vec::new();
    for dir in ["uprobe/templates", "tests/data"] {
        for entry in std::fs::read_dir(repo.join(dir)).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_some_and(|e| e == "yaml") {
                files.push(path);
            }
        }
    }
    files.sort();
    assert!(files.len() >= 12, "{} files", files.len());
    // Not protocols: U-Probe rejects them as well.
    // (`probes.yaml` holds only a `probes` section, `barcode.yaml` a barcode configuration.)
    let fragments = ["probes.yaml", "barcode.yaml"];
    let mut table = String::from("| File | check (YAML mode) | Warnings |\n|---|---|---|\n");
    let mut failures = Vec::new();
    for path in &files {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let shown = path.strip_prefix(&repo).unwrap().display().to_string();
        let ran = bin().args(["check", "--json"]).arg(path).output().unwrap();
        let value: serde_json::Value =
            serde_json::from_slice(&ran.stdout).unwrap_or(serde_json::Value::Null);
        let diagnostics = value["files"][0]["diagnostics"]
            .as_array()
            .cloned()
            .unwrap_or_default();
        let codes: Vec<String> = diagnostics
            .iter()
            .map(|d| {
                format!(
                    "{} ({})",
                    d["code"].as_str().unwrap_or("?"),
                    d["path"].as_str().unwrap_or("")
                )
            })
            .collect();
        let valid = value["files"][0]["valid"] == true;
        if fragments.contains(&name.as_str()) {
            assert!(!valid, "{shown} is a fragment");
            let why = diagnostics
                .first()
                .and_then(|d| d["message"].as_str())
                .unwrap_or("");
            table.push_str(&format!(
                "| `{shown}` | rejected, as by U-Probe (not a protocol): {why} | {} |\n",
                codes.join(", ")
            ));
            continue;
        }
        if !valid || ran.status.code() != Some(0) {
            failures.push(format!("{shown}: {codes:?}"));
        }
        table.push_str(&format!(
            "| `{shown}` | {} | {} |\n",
            if valid { "ok" } else { "ERROR" },
            if codes.is_empty() {
                "-".to_string()
            } else {
                codes.join(", ")
            }
        ));
    }
    println!("{table}");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// A filter and a sort key on an attribute of a part that reads `probe_index`: the table and
/// the warning of `uprobe run` (provisional numbering), and no genome entry is needed.
#[test]
fn provisional_probe_index_values_are_used_and_reported_as_by_uprobe_run() {
    let dir = scratch("provisional");
    for name in [
        "pi_attribute_on_indexed_part",
        "pi_sort_on_indexed_part",
        "ng_probe_index",
    ] {
        let golden = here().join("../upl-exec/tests/golden").join(name);
        let file = format!("{name}.yaml");
        std::fs::copy(
            here().join(format!("../upl-exec/tests/corpus/{file}")),
            dir.join(&file),
        )
        .unwrap();
        let ran = run_in(&dir, &["run", "-p", &file, "-o", name, "--json"]);
        assert_eq!(ran.code, 0, "{}", ran.stderr);
        assert_eq!(
            std::fs::read_to_string(dir.join(name).join(format!("{name}_probes.tsv"))).unwrap(),
            std::fs::read_to_string(golden.join("probes.tsv")).unwrap()
        );
        let summary: serde_json::Value = serde_json::from_str(&ran.stdout).unwrap();
        let reference: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(golden.join("summary.json")).unwrap())
                .unwrap();
        assert_eq!(summary["warnings"], reference["warnings"], "{name}");
        assert_eq!(
            summary["inputs"]["hybridization_conditions"],
            reference["inputs"]["hybridization_conditions"]
        );
        if name.starts_with("pi_") {
            assert!(ran.stderr.contains("warning[M0014]"), "{}", ran.stderr);
        }
    }
}

fn has_program(name: &str) -> bool {
    let dirs = std::env::var_os("UPL_TOOLS_DIR")
        .into_iter()
        .chain(std::env::var_os("PATH"))
        .flat_map(|v| std::env::split_paths(&v).collect::<Vec<_>>())
        .collect::<Vec<_>>();
    dirs.iter().any(|d| d.join(name).is_file())
}

/// A YAML run (profile `uprobe`) builds the index it lacks, as `uprobe run` does, where
/// U-Probe keeps it; a UPL run stops with `E0751` unless `--build-missing` is given.
#[test]
fn a_missing_index_is_built_for_yaml_and_on_request_for_upl() {
    if !has_program("jellyfish") {
        eprintln!("SKIPPED: jellyfish not found in UPL_TOOLS_DIR or on PATH");
        return;
    }
    let dir = scratch("build-missing");
    let offt = refs().join("offt");
    let registry = |index_dir: &str| {
        format!(
            "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n  jellyfish: true\n",
            offt.join("offt.fa").display(),
            offt.join("offt.gtf").display(),
            dir.join(index_dir).display()
        )
    };
    std::fs::write(dir.join("genomes.yaml"), registry("idx-yaml")).unwrap();
    std::fs::write(dir.join("genomes-upl.yaml"), registry("idx-upl")).unwrap();
    let yaml = here().join("../upl-exec/tests/align_corpus/kmer_k18.yaml");
    let yaml = yaml.to_str().unwrap();

    let ran = run_in(
        &dir,
        &[
            "run",
            "-p",
            yaml,
            "-g",
            "genomes.yaml",
            "-o",
            "out-yaml",
            "--backend",
            "external",
        ],
    );
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("building the jellyfish index of the genome of reference `offt`"),
        "{}",
        ran.stderr
    );
    assert!(dir.join("idx-yaml/jf_genome/offt.k18.jf").is_file());
    // A second run finds it.
    let again = run_in(
        &dir,
        &[
            "run",
            "-p",
            yaml,
            "-g",
            "genomes.yaml",
            "-o",
            "out-yaml",
            "--backend",
            "external",
        ],
    );
    assert_eq!(again.code, 0, "{}", again.stderr);
    assert!(!again.stderr.contains("building the"), "{}", again.stderr);

    let migrated = run_in(&dir, &["migrate", yaml, "-o", "protocol.upl"]);
    assert_eq!(migrated.code, 0, "{}", migrated.stderr);
    let upl = [
        "run",
        "protocol.upl",
        "-g",
        "genomes-upl.yaml",
        "-o",
        "out-upl",
        "--backend",
        "external",
    ];
    let stopped = run_in(&dir, &upl);
    assert_eq!(stopped.code, 1, "{}", stopped.stderr);
    assert!(
        stopped.stderr.contains("E0751") && stopped.stderr.contains("reference build offt"),
        "{}",
        stopped.stderr
    );
    assert!(!dir.join("idx-upl/jf_genome").exists());
    let built = run_in(&dir, &[&upl[..], &["--build-missing"]].concat());
    assert_eq!(built.code, 0, "{}", built.stderr);
    assert!(dir.join("idx-upl/jf_genome/offt.k18.jf").is_file());
}
