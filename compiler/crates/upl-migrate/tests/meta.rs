//! `meta` survives migration: every key of the `meta` block of the nine bundled templates, and
//! every scalar under it, is readable in the migrated file (a header comment; some also as
//! `from "..."`), and a `from` keeps the labels of its source (`steps (2)-(3)`).
//!
//! Comparison: the comment lines of the output are joined into one text (comment marker and
//! indentation removed, one space between lines), and a YAML scalar is looked up in it after the
//! two changes a comment needs: white space runs become one space, and the non-ASCII characters
//! become their ASCII spelling (UPL allows only ASCII in comments; `ascii` below is the table).

use std::path::PathBuf;
use upl_migrate::yaml::Node;

const TEMPLATES: [&str; 9] = [
    "double_hyb_rca",
    "hcr_v3",
    "merfish",
    "mipseq",
    "oligopaint",
    "padlock_iss",
    "seqfish_plus",
    "smfish_stellaris",
    "starmap",
];

fn template(name: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../uprobe/templates")
        .join(format!("{name}.yaml"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn migrated(yaml: &str, what: &str) -> String {
    let m = upl_migrate::migrate(yaml, &upl_migrate::Options::default());
    assert!(m.exact, "{what}: {}", m.render(what));
    m.output.unwrap_or_else(|| panic!("{what}: no output"))
}

/// The comment text of a UPL file as one line.
fn comments(upl: &str) -> String {
    upl.lines()
        .filter_map(|l| l.trim_start().strip_prefix("//"))
        .map(str::trim)
        .collect::<Vec<_>>()
        .join(" ")
}

/// What a comment holds of a YAML scalar.
fn ascii(text: &str) -> String {
    let mut out = String::new();
    for c in text.chars() {
        match c {
            '\u{b0}' => out.push_str(" deg "),
            '\u{2013}' | '\u{2014}' | '\u{2212}' => out.push('-'),
            '\u{2018}' | '\u{2019}' | '\u{2032}' => out.push('\''),
            '\u{201c}' | '\u{201d}' => out.push('"'),
            '\u{b5}' | '\u{3bc}' => out.push('u'),
            '\u{d7}' => out.push('x'),
            c => {
                assert!(c.is_ascii(), "no ASCII spelling for {c:?} in the test");
                out.push(c)
            }
        }
    }
    out.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Every key and leaf scalar under `node`, with its path.
fn leaves(node: &Node, path: &str, keys: &mut Vec<String>, scalars: &mut Vec<(String, String)>) {
    if let Some(map) = node.as_map() {
        for (k, v) in map {
            let key = k.key_text();
            let sub = format!("{path}.{key}");
            keys.push(key);
            leaves(v, &sub, keys, scalars);
        }
    } else if let Some(seq) = node.as_seq() {
        for (i, v) in seq.iter().enumerate() {
            leaves(v, &format!("{path}[{i}]"), keys, scalars);
        }
    } else {
        scalars.push((path.to_string(), node.key_text()));
    }
}

#[test]
fn every_meta_key_and_value_of_the_templates_is_in_the_output() {
    for name in TEMPLATES {
        let yaml = template(name);
        let root = upl_migrate::yaml::parse(&yaml).expect("template parses");
        let meta = root.get("meta").expect("template has meta");
        let upl = migrated(&yaml, name);
        let text = comments(&upl);
        let (mut keys, mut scalars) = (Vec::new(), Vec::new());
        leaves(meta, "meta", &mut keys, &mut scalars);
        assert!(scalars.len() > 20, "{name}: {} scalars", scalars.len());
        let mut missing = Vec::new();
        for key in &keys {
            if !text.contains(&format!("{key}:")) {
                missing.push(format!("key {key}"));
            }
        }
        for (path, value) in &scalars {
            if !text.contains(&ascii(value)) {
                missing.push(format!("{path} = {value:?}"));
            }
        }
        assert!(
            missing.is_empty(),
            "{name}: not in the output:\n{}",
            missing.join("\n")
        );
        // A top-level key is a line of the block, followed by its value.
        for (key, _, value) in meta.entries() {
            let line = format!("//   {key}:");
            assert!(
                upl.lines()
                    .any(|l| l == line || l.starts_with(&format!("{line} "))),
                "{name}: no line `{line}`"
            );
            if value.as_map().is_none() && value.as_seq().is_none() && key != "description" {
                let first = ascii(&value.key_text());
                let first = first.split(' ').next().unwrap_or("");
                assert!(upl.contains(&format!("{line} {first}")), "{name}: {key}");
            }
        }
    }
}

#[test]
fn tm_window_of_a_template_is_kept() {
    let upl = migrated(&template("starmap"), "starmap");
    for line in [
        "//   tm_window:",
        "//     applied: true",
        "//     value: [56, 70]",
        "//     target: padlock.binding and primer.binding",
        "//     attributes: [padlock_tm, primer_tm]",
        "//     conditions:",
        "//       na_mM: 300",
        "//       probe_nM: 5",
    ] {
        assert!(upl.lines().any(|l| l == line), "no line `{line}` in\n{upl}");
    }
    for name in ["merfish", "oligopaint", "padlock_iss"] {
        let upl = migrated(&template(name), name);
        assert!(
            upl.contains("//   tm_window:\n//     applied: true\n"),
            "{name}"
        );
    }
}

#[test]
fn a_label_in_parentheses_stays_in_from() {
    let upl = migrated(&template("starmap"), "starmap");
    assert!(!upl.contains("steps -:"), "{upl}");
    let from = "from \"Ren 2025, Experimental design, \\\"Padlock and primer probe design\\\", steps (2)-(3):";
    assert_eq!(
        upl.matches(from).count(),
        2,
        "padlock_tm and primer_tm\n{upl}"
    );
}

const SMALL: &str = "\
genome: hg38
targets: [ACTB]
extracts:
  target_region: {source: exon, length: 30, overlap: 0}
probes:
  main: {template: '{b}', parts: {b: {expr: rc(target_region)}}}
encoding: {ACTB: {}}
attributes:
  gc: {target: main, type: gc_content}
post_process:
  filters:
    gc: {condition: gc >= 0.4}
";

#[test]
fn labels_stay_and_asides_go_when_a_source_is_shortened() {
    let cases = [
        (
            "Ren 2025, steps (2)-(3): Picky designs",
            "Ren 2025, steps (2)-(3): Picky designs",
        ),
        (
            "Wang 2018 (Fig. S1A) splits; Ren 2025 step (3) splits",
            "Wang 2018 splits; Ren 2025 step (3) splits",
        ),
        (
            "Raj 2008, panel (a) and note (iii) (see text)",
            "Raj 2008, panel (a) and note (iii)",
        ),
        ("Raj 2008 (2 sites per gene)", "Raj 2008"),
        ("Raj 2008 (n = (2) of 3) end", "Raj 2008 end"),
    ];
    for (source, expected) in cases {
        let yaml = format!(
            "{SMALL}meta:\n  parameter_sources:\n    - parameter: post_process.filters.gc\n      source: '{source}'\n"
        );
        let upl = migrated(&yaml, source);
        assert!(
            upl.contains(&format!("from \"{expected}\"")),
            "{source}:\n{upl}"
        );
    }
}

#[test]
fn free_form_meta_is_written_as_a_block_of_comments() {
    let yaml = format!(
        "{SMALL}meta:\n  name: demo\n  tm_window:\n    applied: true\n    value: [56, 70]\n    conditions: {{na_mM: 300, method: Primer3}}\n    note: >-\n      {}\n  limitations:\n    - first limit\n    - second limit at 37 \u{b0}C\n  parameter_sources:\n    - parameter: post_process.filters.gc\n      source: Xiao 2023\n      quote: said so\n  empty:\n",
        "word ".repeat(40).trim()
    );
    let m = upl_migrate::migrate(&yaml, &upl_migrate::Options::default());
    let upl = m.output.clone().expect("output");
    let expected = "\
// meta (the 0.7.0 `meta` block in full; no design step reads it):
//   name: demo
//   tm_window:
//     applied: true
//     value: [56, 70]
//     conditions:
//       na_mM: 300
//       method: Primer3
";
    assert!(upl.contains(expected), "{upl}");
    for line in [
        "//   limitations: [first limit, second limit at 37 deg C]",
        "//   parameter_sources:",
        "//     - parameter: post_process.filters.gc",
        "//       source: Xiao 2023",
        "//       quote: said so",
        "//   empty:",
    ] {
        assert!(upl.lines().any(|l| l == line), "no line `{line}` in\n{upl}");
    }
    // A long scalar is wrapped; the continuation lines are indented under the key.
    let note: Vec<&str> = upl
        .lines()
        .skip_while(|l| !l.starts_with("//     note: word"))
        .take(3)
        .collect();
    assert_eq!(note.len(), 3, "{upl}");
    assert!(
        note[1].starts_with("//       word") && note[0].len() <= 100,
        "{note:?}"
    );
    assert!(
        upl.lines().all(|l| l.len() <= 100 || !l.starts_with("//")),
        "{upl}"
    );
    // The note says the entries are kept.
    let report = m.render("t");
    assert!(
        report.contains("M0035") && report.contains("`meta.tm_window`"),
        "{report}"
    );
    assert!(
        report.contains("kept as header comments") && !report.contains("not carried into"),
        "{report}"
    );
    // The output still checks and is in canonical form.
    let analysis = upl_check::analyze(&upl);
    assert!(
        analysis.diagnostics.iter().all(|d| !d.is_error()),
        "{:?}",
        analysis.diagnostics
    );
}
