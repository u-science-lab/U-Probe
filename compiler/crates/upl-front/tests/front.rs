//! The front end: format detection, the source map of a YAML protocol, YAML vocabulary.

use std::path::Path;
use upl_front::{detect, load_text, Detected, Format, Options, Profile};

const YAML: &str = "name: demo
genome: hg38
targets:
- GAPDH
- lit: ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC
encoding: {}
extracts:
  target_region:
    source: mRNA
    length: 30
probes:
  probe:
    template: '{bind}'
    parts:
      bind:
        expr: rc(target_region[0:45])
attributes:
  gc:
    target: target_region
    type: gc_content
post_process:
  filters:
    gc:
      condition: gc >= 0.3
";

#[test]
fn the_format_is_the_option_then_the_extension_then_the_content() {
    let upl = "// a comment\nprotocol p\n";
    assert_eq!(
        detect(Path::new("a.upl"), YAML, None),
        (Format::Upl, Detected::Extension)
    );
    assert_eq!(
        detect(Path::new("a.YML"), upl, None),
        (Format::Yaml, Detected::Extension)
    );
    assert_eq!(
        detect(Path::new("a.upl"), YAML, Some(Format::Yaml)),
        (Format::Yaml, Detected::Option)
    );
    assert_eq!(
        detect(Path::new("a.txt"), upl, None),
        (Format::Upl, Detected::Content)
    );
    assert_eq!(
        detect(Path::new("a"), YAML, None),
        (Format::Yaml, Detected::Content)
    );
    // A YAML key named `protocol` is not a UPL header.
    assert_eq!(
        detect(Path::new("a"), "protocol: x\n", None).0,
        Format::Yaml
    );
}

#[test]
fn profiles_follow_the_format_unless_overridden() {
    let good = YAML.replace("[0:45]", "");
    let yaml = load_text("a.yaml", &good, Format::Yaml, &Options::default());
    assert_eq!(yaml.profile, Profile::Uprobe);
    assert!(!yaml.has_errors(), "{}", yaml.render(&yaml.front(true)));
    // The uprobe profile names every part and keeps every attribute.
    assert_eq!(
        yaml.columns.probes,
        [
            ("probe.bind".into(), "probe_bind".into()),
            ("probe".into(), "probe".into())
        ]
    );
    assert!(yaml.upl.as_ref().unwrap().contains("part probe_bind"));
    assert!(!yaml.passes(false).unwrap().contains(&"dead"));
    let as_upl = load_text(
        "a.yaml",
        &good,
        Format::Yaml,
        &Options {
            profile: Some(Profile::Upl),
            ..Options::default()
        },
    );
    assert_eq!(as_upl.profile, Profile::Upl);
    assert!(as_upl.passes(false).is_none());
    let migrated = upl_migrate::migrate(&good, &upl_migrate::Options::default());
    assert_eq!(
        as_upl.upl, migrated.output,
        "the upl profile checks what `migrate` prints"
    );
    assert!(!migrated.output.unwrap().contains("//@origin"));
}

#[test]
fn every_declaration_of_the_translation_has_a_yaml_origin() {
    let good = YAML.replace("[0:45]", "");
    let source = load_text("a.yaml", &good, Format::Yaml, &Options::default());
    let upl = source.upl.as_ref().unwrap();
    let mut seen = Vec::new();
    for (start, line) in upl.lines().scan(0usize, |at, l| {
        let start = *at;
        *at += l.len() + 1;
        Some((start, l))
    }) {
        let word = line.trim_start();
        let offset = start + (line.len() - word.len());
        let span = upl_syntax::Span::new(offset, offset + 1);
        for (keyword, path) in [
            ("reference ", "genome"),
            ("gene GAPDH", "targets.GAPDH"),
            ("sequence lit", "targets.lit"),
            ("site = ", "extracts.target_region"),
            ("part probe_bind", "probes.probe.bind"),
            ("oligo probe", "probes.probe"),
            ("measure gc", "attributes.gc"),
            ("require gc", "post_process.filters.gc"),
        ] {
            if word.starts_with(keyword) {
                assert_eq!(source.origin(span), Some(path), "{line}");
                seen.push(keyword);
            }
        }
    }
    assert_eq!(seen.len(), 8, "{seen:?}\n{upl}");
}

#[test]
fn a_checker_error_is_shown_at_the_yaml_key_in_yaml_words() {
    let source = load_text("a.yaml", YAML, Format::Yaml, &Options::default());
    assert!(source.has_errors());
    let shown = source.front(false);
    let error = shown.iter().find(|d| d.is_error()).unwrap();
    // The checker's code, not the wrapper M0099; the YAML path; line and column of the key.
    assert_eq!(error.code, "E0402");
    assert_eq!(error.path, "probes.probe.bind");
    assert_eq!(error.line_column(), Some((15, 7)));
    assert!(error.message.contains("`target_region`") && !error.message.contains("`site`"));
    let text = source.render(&shown);
    assert!(
        text.contains("--> a.yaml:15:7") && text.contains("      bind:"),
        "{text}"
    );
    let json = source.json(&shown);
    assert_eq!(json[0]["path"], "probes.probe.bind");
    assert_eq!(json[0]["span"]["from"]["line"], 15);
}

#[test]
fn upl_input_is_unchanged() {
    let source = load_text(
        "a.upl",
        "protocol p\noligo x = rc(site)\n",
        Format::Upl,
        &Options::default(),
    );
    assert_eq!(source.profile, Profile::Upl);
    assert!(source.has_errors());
    let text = source.render(&source.front(false));
    let direct = upl_syntax::diagnostic::render_text(source.checker(), "a.upl", &source.text);
    assert_eq!(text, direct);
}

#[test]
fn barcode_generation_requires_explicit_migration() {
    let yaml = format!("{YAML}\nbarcode_generation: {{strategy: pcr, num_barcodes: 3}}\n");
    let source = load_text("test.yaml", &yaml, Format::Yaml, &Options::default());
    assert!(source.has_errors());
    assert_eq!(source.migration[0].path, "barcode_generation");
}
