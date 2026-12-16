//! The front end reads the imports of a UPL file (`compiler/spec/import.md`) and lists the
//! files a protocol depends on.

use std::path::PathBuf;
use upl_front::{load, load_text, Format, Options};

fn examples() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

#[test]
fn the_imported_files_of_a_protocol_are_listed_with_their_checksums() {
    let source = load(&examples().join("import_demo.upl"), &Options::default()).unwrap();
    assert!(!source.has_errors());
    assert!(source.front(false).is_empty());
    assert!(source.protocol().is_some() && !source.is_library());
    let bytes = std::fs::read(examples().join("lab/readouts.upl")).unwrap();
    assert_eq!(
        source.imports,
        [("lab/readouts.upl".to_string(), upl_front::sha256(&bytes))]
    );
    // SHA-256 of the empty input, as a fixed point of the helper.
    assert_eq!(
        upl_front::sha256(b""),
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    let names: Vec<String> = source
        .imported()
        .names
        .into_iter()
        .map(|n| n.name)
        .collect();
    assert_eq!(names, ["readout", "hyb", "spacer"]);

    // A protocol without imports has none.
    let plain = load(&examples().join("hcr_v3.upl"), &Options::default()).unwrap();
    assert!(plain.imports.is_empty() && plain.imported().names.is_empty());
}

#[test]
fn a_library_is_valid_without_a_protocol() {
    let source = load(&examples().join("lab/readouts.upl"), &Options::default()).unwrap();
    assert!(source.is_library());
    assert!(!source.has_errors());
    assert!(source.protocol().is_none());
    assert!(source.front(false).is_empty());
    assert!(source.imports.is_empty());
}

#[test]
fn text_without_a_file_cannot_import() {
    let text = std::fs::read_to_string(examples().join("import_demo.upl")).unwrap();
    let source = load_text("stdin", &text, Format::Upl, &Options::default());
    assert!(source.has_errors());
    let shown = source.front(false);
    assert_eq!(shown.len(), 1);
    assert_eq!(shown[0].code, "E0801");
    assert!(source.render(&shown).contains("  --> stdin:6:34\n"));
}
