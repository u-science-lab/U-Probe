//! The expression table of a `sample` is looked at when a UPL file is read from disk
//! (`E0518`, `E0519`); protocol text without a path is not.

use std::path::PathBuf;
use upl_front::{load, load_text, Format, Options};

const PROTOCOL: &str = r#"protocol p
reference hg38
targets {
  gene GAPDH
}
sample hela(file: "FILE", ids: ["gene"], value: "TPM", min_value: 1)
site = windows(mrna(transcripts: mane), length: 30 nt)
oligo probe = rc(site)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense, expression: hela)
require genes <= 1
emit probe
"#;

/// A fresh directory holding `p.upl` (with `file` as the sample file) and the given files.
fn dir(name: &str, file: &str, files: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("upl-front-sample-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("data")).unwrap();
    for (path, text) in files {
        std::fs::write(dir.join(path), text).unwrap();
    }
    std::fs::write(dir.join("p.upl"), PROTOCOL.replace("FILE", file)).unwrap();
    dir
}

/// `(code, message, text at the span)` of the errors of `p.upl` in `dir`.
fn errors(dir: &PathBuf) -> Vec<(String, String, String)> {
    let source = load(&dir.join("p.upl"), &Options::default()).unwrap();
    let found: Vec<_> = source
        .checker()
        .iter()
        .filter(|d| d.is_error())
        .map(|d| {
            (
                d.code.to_string(),
                d.message.clone(),
                source.text[d.span.start..d.span.end].to_string(),
            )
        })
        .collect();
    assert_eq!(source.has_errors(), !found.is_empty());
    let _ = std::fs::remove_dir_all(dir);
    found
}

#[test]
fn good_table_relative_to_the_protocol_file() {
    let d = dir(
        "good",
        "data/quant.tsv",
        &[("data/quant.tsv", "# note\ngene\tTPM\nGAPDH\t12.5\nACTB\t\n")],
    );
    assert_eq!(errors(&d), vec![]);
    let d = dir("csv", "q.csv", &[("q.csv", "\"gene\",\"TPM\"\nGAPDH,3\n")]);
    assert_eq!(errors(&d), vec![]);
}

#[test]
fn missing_file_is_reported_at_the_reference() {
    let d = dir("missing", "data/quant.tsv", &[]);
    let found = errors(&d);
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].0, "E0518");
    assert!(found[0].1.contains("sample `hela`") && found[0].1.contains("quant.tsv"));
    assert_eq!(found[0].2, "\"data/quant.tsv\"");
}

#[test]
fn missing_columns_and_non_numeric_values() {
    let d = dir("ids", "q.tsv", &[("q.tsv", "gene_id\tTPM\nGAPDH\t1\n")]);
    let found = errors(&d);
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].0, "E0519");
    assert!(found[0]
        .1
        .contains("ids `gene` is not a column; columns: gene_id, TPM"));
    assert_eq!(found[0].2, "\"q.tsv\"");

    let d = dir("value", "q.tsv", &[("q.tsv", "gene\tFPKM\nGAPDH\t1\n")]);
    let found = errors(&d);
    assert_eq!(found[0].0, "E0519");
    assert!(
        found[0].1.contains("value `TPM` is not a column"),
        "{found:?}"
    );

    let d = dir("text", "q.tsv", &[("q.tsv", "gene\tTPM\nGAPDH\thigh\n")]);
    let found = errors(&d);
    assert_eq!(found[0].0, "E0519");
    assert!(
        found[0].1.contains("the value column `TPM` is not numeric"),
        "{found:?}"
    );

    // A comma-separated table under a name without `.csv` is read as one column.
    let d = dir("sep", "q.txt", &[("q.txt", "gene,TPM\nGAPDH,1\n")]);
    assert_eq!(errors(&d)[0].0, "E0519");
}

#[test]
fn text_without_a_path_is_not_looked_up() {
    let text = PROTOCOL.replace("FILE", "nowhere/quant.tsv");
    let source = load_text("<stdin>", &text, Format::Upl, &Options::default());
    assert!(!source.has_errors(), "{:?}", source.checker());
    assert!(upl_check::analyze(&text).protocol.is_some());
}
