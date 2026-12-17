//! The UPL templates of the agent skill (`compiler/skill/u-probe-upl/templates/NAME.upl`) design
//! the same probes as the YAML templates shipped with U-Probe (`uprobe/templates/NAME.yaml`).
//!
//! Each pair is put on the synthetic off-target reference `tests/refs/offt` by the same textual
//! replacement on both files (the reference name and the target names; nothing else changes),
//! the YAML is read through the front end with the `upl` profile (what `uprobe-upl run
//! NAME.yaml --profile upl` runs), both are executed with every index built on demand, and
//! the two probe tables have to be equal byte for byte, as do the stage counts of the summary.
//! Every pair must also keep at least one probe, so that the comparison is not one of two empty
//! tables.
//!
//! The external programs are looked up in `UPL_TOOLS_DIR`, then on `PATH`. Without them the
//! test prints a message on standard error and passes.

#[path = "common/strict.rs"]
mod strict;

use std::io::Write as _;
use std::path::{Path, PathBuf};
use upl_align::tools::Tools;

const PROGRAMS: &[&str] = &[
    "bowtie",
    "bowtie-build",
    "bowtie2",
    "bowtie2-build",
    "jellyfish",
    "RNAfold",
    "blastn",
];

/// Template, its targets as shipped, and the targets of the synthetic reference that take
/// their place (genes without paralogs, so that the strict off-target filters keep probes).
const TEMPLATES: &[(&str, &[(&str, &str)])] = &[
    ("double_hyb_rca", &[("GAPDH", "UNIQ1")]),
    ("hcr_v3", &[("GAPDH", "UNIQ1"), ("ACTB", "UNIQ2")]),
    ("merfish", &[("GAPDH", "UNIQ1")]),
    ("mipseq", &[("Th", "UNIQ1")]),
    (
        "oligopaint",
        &[("chr19:10000001-10050000", "chrA:18301-19300")],
    ),
    ("padlock_iss", &[("Pvalb", "UNIQ1")]),
    ("seqfish_plus", &[("GAPDH", "UNIQ1")]),
    ("smfish_stellaris", &[("GAPDH", "UNIQ1")]),
    ("starmap", &[("Aldoc", "UNIQ1")]),
];

fn tests_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests")
}

fn repository() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn announce(message: &str) {
    let _ = writeln!(std::io::stderr(), "{message}");
}

fn is_word(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// `text` with every occurrence of `old` that is not part of a longer word replaced by `new`.
fn replace_word(text: &str, old: &str, new: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    let mut before = None::<char>;
    while let Some(at) = rest.find(old) {
        let head = &rest[..at];
        let prev = head.chars().next_back().or(before);
        let next = rest[at + old.len()..].chars().next();
        out.push_str(head);
        if prev.is_some_and(is_word) || next.is_some_and(is_word) {
            out.push_str(old);
        } else {
            out.push_str(new);
        }
        before = old.chars().next_back();
        rest = &rest[at + old.len()..];
    }
    out.push_str(rest);
    out
}

/// The same replacement for both languages: the reference line (`genome: X` / `reference X`)
/// and the target names.
fn on_synthetic_reference(text: &str, key: &str, targets: &[(&str, &str)]) -> String {
    let mut seen = false;
    let mut lines: Vec<String> = Vec::new();
    for line in text.lines() {
        if !seen && line.starts_with(key) {
            seen = true;
            lines.push(format!("{key}offt"));
        } else {
            lines.push(line.to_string());
        }
    }
    assert!(seen, "no line starting with `{key}`");
    let mut text = lines.join("\n") + "\n";
    for (old, new) in targets {
        assert!(text.contains(old), "target `{old}` not found");
        text = replace_word(&text, old, new);
    }
    text
}

struct Run {
    tsv: Option<String>,
    summary: serde_json::Value,
}

fn run(src: &str, genomes: &Path, dir: &Path) -> Result<Run, String> {
    let analysis = upl_check::analyze(src);
    let Some(protocol) = &analysis.protocol else {
        let errors: Vec<String> = analysis
            .diagnostics
            .iter()
            .filter(|d| d.is_error())
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect();
        return Err(format!("check: {}", errors.join("; ")));
    };
    let plan = upl_plan::compile(protocol, None).map_err(|e| format!("plan: {e}"))?;
    let spans: Vec<upl_syntax::Span> = protocol.targets.iter().map(|t| t.span).collect();
    let base = tests_dir();
    let options = upl_exec::Options {
        genomes: Some(genomes),
        base_dir: Some(&base),
        gtf_cache: upl_ref::CacheMode::Dir(dir.join("gtf-cache")),
        target_spans: &spans,
        threads: 2,
        build_missing: true,
        work_dir: Some(dir),
        ..upl_exec::Options::default()
    };
    let outcome = upl_exec::run(&plan, &options).map_err(|d| {
        d.iter()
            .map(|d| format!("{}: {}", d.code, d.message))
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(Run {
        tsv: outcome.tsv,
        summary: outcome.summary,
    })
}

#[test]
fn skill_templates_design_the_probes_of_the_yaml_templates() {
    let tools = Tools::from_env();
    let missing: Vec<&str> = PROGRAMS
        .iter()
        .copied()
        .filter(|p| tools.find(p).is_none())
        .collect();
    if !missing.is_empty() {
        announce(&format!(
            "\nSKIPPED: tests/skill_templates.rs did not run: {} not found in UPL_TOOLS_DIR or on PATH.\n",
            missing.join(", ")
        ));
        return;
    }
    let dir = std::env::temp_dir().join(format!("upl-skill-templates-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("idx")).unwrap();
    let reference = tests_dir().join("refs/offt");
    let genomes = dir.join("genomes.yaml");
    std::fs::write(
        &genomes,
        format!(
            "offt:\n  fasta: {}\n  gtf: {}\n  index_dir: {}\n",
            reference.join("offt.fa").display(),
            reference.join("offt.gtf").display(),
            dir.join("idx").display()
        ),
    )
    .unwrap();

    let mut failures: Vec<String> = Vec::new();
    for (name, targets) in TEMPLATES {
        let yaml_path = repository().join(format!("uprobe/templates/{name}.yaml"));
        let upl_path =
            repository().join(format!("compiler/skill/u-probe-upl/templates/{name}.upl"));
        let yaml = on_synthetic_reference(
            &std::fs::read_to_string(&yaml_path).unwrap(),
            "genome: ",
            targets,
        );
        let upl = on_synthetic_reference(
            &std::fs::read_to_string(&upl_path)
                .unwrap_or_else(|e| panic!("{}: {e}", upl_path.display())),
            "reference ",
            targets,
        );
        let yaml_copy = dir.join(format!("{name}.yaml"));
        std::fs::write(&yaml_copy, yaml).unwrap();
        let (translated, _) = strict::front_upl(&yaml_copy);
        let Some(translated) = translated else {
            failures.push(format!("{name}: the YAML template does not translate"));
            continue;
        };
        let a = run(&translated, &genomes, &dir);
        let b = run(&upl, &genomes, &dir);
        let (a, b) = match (a, b) {
            (Ok(a), Ok(b)) => (a, b),
            (a, b) => {
                failures.push(format!(
                    "{name}: yaml: {}; upl: {}",
                    a.err().unwrap_or_else(|| "ok".into()),
                    b.err().unwrap_or_else(|| "ok".into())
                ));
                continue;
            }
        };
        let rows = a
            .tsv
            .as_deref()
            .map_or(0, |t| t.lines().count().saturating_sub(1));
        let mut problems: Vec<String> = Vec::new();
        if a.tsv != b.tsv {
            let (ta, tb) = (
                a.tsv.clone().unwrap_or_default(),
                b.tsv.clone().unwrap_or_default(),
            );
            let line = ta.lines().zip(tb.lines()).position(|(x, y)| x != y);
            problems.push(format!(
                "tables differ ({} vs {} lines; first difference at line {:?}; headers equal: {})",
                ta.lines().count(),
                tb.lines().count(),
                line.map(|l| l + 1),
                ta.lines().next() == tb.lines().next()
            ));
        }
        for key in ["status", "counts", "stages"] {
            if a.summary[key] != b.summary[key] {
                problems.push(format!("summary.{key} differs"));
            }
        }
        if rows == 0 {
            problems.push("no probe: the comparison would be of two empty tables".into());
        }
        if problems.is_empty() {
            announce(&format!(
                "skill template {name}: identical tables, {rows} probes"
            ));
        } else {
            failures.push(format!("{name}: {}", problems.join("; ")));
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert!(
        failures.is_empty(),
        "{} of {} skill templates differ from their YAML templates:\n{}",
        failures.len(),
        TEMPLATES.len(),
        failures.join("\n")
    );
}
