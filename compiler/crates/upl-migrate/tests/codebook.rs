//! `migrate --codebook` (`spec/encoding.md` 11): per-gene readout lists drawn from one readout
//! set become a written codebook next to the encoding table; otherwise a note and nothing more.

use std::path::PathBuf;
use upl_migrate::{migrate, Options, Severity};

fn template(name: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../uprobe/templates")
        .join(format!("{name}.yaml"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn with_codebook() -> Options {
    Options {
        codebook: true,
        ..Options::default()
    }
}

fn notes(m: &upl_migrate::Migration) -> Vec<String> {
    m.diagnostics
        .iter()
        .filter(|d| d.code == "M0040")
        .map(|d| {
            assert_eq!(d.severity, Severity::Note);
            d.message.clone()
        })
        .collect()
}

fn check_clean(upl: &str) {
    let a = upl_check::analyze(upl);
    let errors: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
    assert!(errors.is_empty(), "{errors:?}\n{upl}");
}

#[test]
fn merfish_template_gets_a_written_codebook() {
    let yaml = template("merfish");
    let plain = migrate(&yaml, &Options::default());
    let m = migrate(&yaml, &with_codebook());
    let upl = m.output.clone().expect("translated");
    check_clean(&upl);
    assert!(m.exact, "{:?}", m.diagnostics);
    assert!(upl.contains(
        "table words(bits: int[4]) {\n  GAPDH = [[1, 1, 1, 1]]\n} from \"U-Probe 0.7.0 protocol, encoding.*.readouts\""
    ));
    assert!(upl.contains("table readouts(probe: readout) {\n  R1 = [\"ATCCTCCTTCAATACATCCC\"]\n  R2 = [\"ACACTACCACCATTTCCTAT\"]\n  R3 = [\"ACTCCACTACTACTCACTCT\"]\n  R4 = [\"ACCCTCTAACTTCCATCACA\"]\n}"));
    assert!(upl.contains("codebook code(words: words, distance: 2, readouts: readouts)"));
    // The probes still read the encoding table, as without --codebook.
    assert!(upl.contains("rc(cycle(encoding.readouts, index + 1))"));
    assert_eq!(notes(&m).len(), 1);
    // Without the flag: no codebook and no M0040.
    let plain_upl = plain.output.clone().expect("translated");
    assert!(!plain_upl.contains("codebook") && notes(&plain).is_empty());
    // The flag only adds declarations.
    let removed: String = upl
        .split("\n\n")
        .filter(|block| {
            !block.starts_with("table words")
                && !block.starts_with("table readouts")
                && !block.starts_with("codebook ")
        })
        .collect::<Vec<_>>()
        .join("\n\n");
    assert_eq!(removed, plain_upl);
}

#[test]
fn three_genes_share_a_readout_set_and_the_distance_is_the_minimum() {
    let yaml = template("merfish")
        .replace("targets:\n  - GAPDH\n", "targets:\n  - GAPDH\n  - ACTB\n  - TP53\n")
        .replace(
            "encoding:\n  GAPDH:\n",
            "encoding:\n  ACTB:\n    readouts: [ATCCTCCTTCAATACATCCC, ACACTACCACCATTTCCTAT, ACTCCACTACTACTCACTCT, TTTTTCCCCCAAAAACCCCC]\n  TP53:\n    readouts: [GGGGTTTTTAAAAAGGGGGT, ACACTACCACCATTTCCTAT, ACTCCACTACTACTCACTCT, TTTTTCCCCCAAAAACCCCC]\n  GAPDH:\n",
        );
    let m = migrate(&yaml, &with_codebook());
    let upl = m
        .output
        .clone()
        .unwrap_or_else(|| panic!("{:?}", m.diagnostics));
    check_clean(&upl);
    // Readouts in first-seen order over the targets: GAPDH's four, then ACTB's new one, then TP53's.
    assert!(upl.contains("table words(bits: int[6]) {\n  GAPDH = [[1, 1, 1, 1, 0, 0]]\n  ACTB = [[1, 1, 1, 0, 1, 0]]\n  TP53 = [[0, 1, 1, 0, 1, 1]]\n}"), "{upl}");
    assert!(upl.contains("R5 = [\"TTTTTCCCCCAAAAACCCCC\"]"));
    assert!(upl.contains("codebook code(words: words, distance: 2, readouts: readouts)"));
}

#[test]
fn lists_of_different_lengths_give_a_note_and_nothing_else() {
    let yaml = "
genome: hg38
targets: [GAPDH, ACTB]
encoding:
  GAPDH: {readouts: [ATCCTCCTTCAATACATCCC, ACACTACCACCATTTCCTAT]}
  ACTB: {readouts: [ATCCTCCTTCAATACATCCC]}
extracts: {target_region: {source: mRNA, length: 20}}
probes: {p: {template: '{b}', parts: {b: {expr: rc(target_region)}}}}
attributes: {gc: {target: target_region, type: gc_content}}
post_process: {filters: {gc: {condition: gc >= 0.4 & gc <= 0.6}}}
summary: {report_name: rna_report, attributes: [gc]}
";
    let m = migrate(yaml, &with_codebook());
    let upl = m.output.clone().expect("translated");
    assert!(
        !upl.contains("codebook") && !upl.contains("readout)"),
        "{upl}"
    );
    let n = notes(&m);
    assert_eq!(n.len(), 1, "{n:?}");
    assert!(
        n[0].contains("no codebook is written") && n[0].contains("2 and 1 elements"),
        "{n:?}"
    );
}

#[test]
fn repeated_readouts_and_equal_lists_give_a_note() {
    // seqFISH+ ships placeholder readouts: one sequence four times.
    let m = migrate(&template("seqfish_plus"), &with_codebook());
    check_clean(m.output.as_deref().expect("translated"));
    assert!(!m.output.as_deref().unwrap().contains("codebook"));
    let n = notes(&m);
    assert!(n.len() == 1 && n[0].contains("repeat a readout"), "{n:?}");
    // Two targets with the same readouts cannot be told apart.
    let yaml = template("merfish")
        .replace("targets:\n  - GAPDH\n", "targets:\n  - GAPDH\n  - ACTB\n")
        .replace(
            "encoding:\n  GAPDH:\n",
            "encoding:\n  ACTB:\n    readouts: [ACCCTCTAACTTCCATCACA, ATCCTCCTTCAATACATCCC, ACACTACCACCATTTCCTAT, ACTCCACTACTACTCACTCT]\n  GAPDH:\n",
        );
    let m = migrate(&yaml, &with_codebook());
    assert!(!m
        .output
        .as_deref()
        .expect("translated")
        .contains("codebook"));
    let n = notes(&m);
    assert!(
        n.len() == 1 && n[0].contains("have the same readouts"),
        "{n:?}"
    );
}
