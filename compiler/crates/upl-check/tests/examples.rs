//! The bundled examples: they check cleanly, their explicit form checks cleanly and
//! resolves to the same protocol, and `explain --json` is stable (snapshots).

use serde_json::Value;
use std::path::PathBuf;

fn examples() -> Vec<(String, String)> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let mut out: Vec<(String, String)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "upl"))
        .map(|p| {
            (
                p.file_stem().unwrap().to_string_lossy().into_owned(),
                std::fs::read_to_string(&p).unwrap(),
            )
        })
        .collect();
    // A protocol with imports needs its files: `upl-front` and the command line test it. The
    // standard library `std:encoding` is compiled in.
    out.retain(|(_, src)| {
        src.lines()
            .filter(|l| l.starts_with("import "))
            .all(|l| l.ends_with("from \"std:encoding\""))
    });
    out.sort();
    assert_eq!(out.len(), 22);
    out
}

fn explain(name: &str, src: &str) -> Value {
    let a = upl_check::analyze(src);
    // The one expected diagnostic: the 0.7.0 template `double_hyb_rca` computes `fold_score`
    // and reads it nowhere, and the example means what the template does.
    let unexpected: Vec<_> = a
        .diagnostics
        .iter()
        .filter(|d| {
            !(name.starts_with("double_hyb_rca")
                && d.code == "W0001"
                && d.message.contains("`fold_score`"))
        })
        // Every complex measurement says that its model is uncalibrated (`upl.md` 23).
        .filter(|d| !(name.starts_with("three_way_junction") && d.code == "W0035"))
        // And one evaluated as identical sites says what an equilibrium leaves out (23.5).
        .filter(|d| !(name.starts_with("amplifier_complex") && matches!(d.code, "W0035" | "W0038")))
        // The patent notice of HCR is expected where HCR components are emitted.
        .filter(|d| !(name.starts_with("hcr_multiplex") && d.code == "W0850"))
        .cloned()
        .collect();
    assert!(
        unexpected.is_empty(),
        "{name}: {}",
        upl_syntax::diagnostic::render_text(&unexpected, name, src)
    );
    upl_check::explain::to_json(&a.protocol.expect("a protocol without errors is resolved"))
}

/// Removes the written/defaulted flags, the only allowed difference of the explicit form.
fn strip_flags(v: &mut Value) {
    match v {
        Value::Object(map) => {
            map.remove("defaulted");
            map.remove("written");
            map.values_mut().for_each(strip_flags);
        }
        Value::Array(items) => items.iter_mut().for_each(strip_flags),
        _ => {}
    }
}

fn count_defaulted(v: &Value) -> usize {
    match v {
        Value::Object(map) => {
            usize::from(map.get("defaulted") == Some(&Value::Bool(true)))
                + map.values().map(count_defaulted).sum::<usize>()
        }
        Value::Array(items) => items.iter().map(count_defaulted).sum(),
        _ => 0,
    }
}

#[test]
fn examples_check_without_errors_or_warnings() {
    for (name, src) in examples() {
        explain(&name, &src);
    }
}

#[test]
fn explicit_form_checks_and_resolves_to_the_same_protocol() {
    for (name, src) in examples() {
        let mut original = explain(&name, &src);
        assert!(count_defaulted(&original) > 0, "{name} has defaults");
        let explicit = upl_check::format_explicit(&src).unwrap();
        assert_ne!(explicit, src, "{name}");
        let mut resolved = explain(&format!("{name} (explicit)"), &explicit);
        assert_eq!(
            count_defaulted(&resolved),
            0,
            "{name}: nothing is left to default\n{explicit}"
        );
        strip_flags(&mut original);
        strip_flags(&mut resolved);
        assert_eq!(original, resolved, "{name}");
        // The explicit form is canonical and a fixed point.
        assert_eq!(upl_syntax::format(&explicit).unwrap(), explicit, "{name}");
        assert_eq!(
            upl_check::format_explicit(&explicit).unwrap(),
            explicit,
            "{name}"
        );
    }
}

#[test]
fn explain_json_snapshots() {
    let update = std::env::var_os("UPL_UPDATE_SNAPSHOTS").is_some();
    for (name, src) in examples() {
        if name != "smfish_stellaris" && name != "hcr_v3" {
            continue;
        }
        let actual = format!("{:#}\n", explain(&name, &src));
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/snapshots")
            .join(format!("{name}.explain.json"));
        if update {
            std::fs::write(&path, &actual).unwrap();
        }
        let expected = std::fs::read_to_string(&path).unwrap_or_default();
        assert!(
            actual == expected,
            "{name}: explain --json differs from {}; if the change is intended, run the tests with UPL_UPDATE_SNAPSHOTS=1",
            path.display()
        );
    }
}

#[test]
fn explain_lists_lengths_order_and_binding_facts() {
    let (_, src) = examples()
        .into_iter()
        .find(|(n, _)| n == "starmap")
        .unwrap();
    let a = upl_check::analyze(&src);
    let p = a.protocol.unwrap();
    assert_eq!((p.site.len.min, p.site.len.max), (40, 46));
    let padlock = p.sequences.iter().find(|s| s.name == "padlock").unwrap();
    assert_eq!(padlock.len.map(|l| (l.min, l.max)), Some((52, 58)));
    // Every declaration comes after everything it reads.
    let json = upl_check::explain::to_json(&p);
    let decls = json["declarations"].as_array().unwrap();
    let position = |name: &str| decls.iter().position(|d| d["name"] == name).unwrap();
    for d in decls {
        for read in d["reads"].as_array().into_iter().flatten() {
            let me = d["name"].as_str().map_or(usize::MAX, position);
            assert!(position(read.as_str().unwrap()) < me, "{d}");
        }
    }
    let facts: Vec<&str> = json["after_binding"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| f["fact"].as_str().unwrap())
        .collect();
    for fact in [
        "reference_available",
        "gene_in_annotation",
        "gene_transcript",
        "window_count",
        "measurement_values",
    ] {
        assert!(facts.contains(&fact), "{fact}");
    }
    let text = upl_check::explain::to_text(&p);
    assert!(text.contains("step: 1 nt    [default; length]"), "{text}");
}

#[test]
fn index_dependence_is_tracked() {
    let (_, src) = examples()
        .into_iter()
        .find(|(n, _)| n == "merfish")
        .unwrap();
    let p = upl_check::analyze(&src).protocol.unwrap();
    let probe = p
        .sequences
        .iter()
        .find(|s| s.name == "encoding_probe")
        .unwrap();
    assert!(probe.index_dependent);
    assert_eq!(probe.len.map(|l| (l.min, l.max)), Some((132, 132)));
    assert!(p
        .sequences
        .iter()
        .filter(|s| !s.oligo)
        .all(|s| !s.index_dependent));
    assert!(p.measures.iter().all(|m| !m.index_dependent));
}

/// The checker never panics on damaged input: every example with one line removed, and with
/// one line doubled.
#[test]
fn damaged_examples_do_not_panic() {
    for (_, src) in examples() {
        let lines: Vec<&str> = src.lines().collect();
        for skip in 0..lines.len() {
            let mut removed = String::new();
            let mut doubled = String::new();
            for (i, line) in lines.iter().enumerate() {
                if i != skip {
                    removed.push_str(line);
                    removed.push('\n');
                } else {
                    doubled.push_str(line);
                    doubled.push('\n');
                }
                doubled.push_str(line);
                doubled.push('\n');
            }
            for text in [removed, doubled] {
                let a = upl_check::analyze(&text);
                assert_eq!(a.protocol.is_some(), !a.has_errors());
            }
        }
    }
}
