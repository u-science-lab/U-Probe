//! Tests over the bundled example programs in `compiler/examples/`.

use std::path::PathBuf;
use upl_syntax::lexer::comment_texts;
use upl_syntax::{check_structure, format, parse};

fn examples() -> Vec<(String, String)> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let mut out = Vec::new();
    for entry in std::fs::read_dir(&dir).expect("examples directory") {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "upl") {
            let name = path.file_name().unwrap().to_string_lossy().into_owned();
            out.push((name, std::fs::read_to_string(&path).unwrap()));
        }
    }
    out.sort();
    assert!(
        out.len() >= 9,
        "expected the nine example programs, found {}",
        out.len()
    );
    out
}

/// The tree as JSON without spans and layout trivia.
fn shape(src: &str) -> serde_json::Value {
    fn strip(v: &mut serde_json::Value) {
        match v {
            serde_json::Value::Object(map) => {
                for key in ["span", "blank_before", "blank_after"] {
                    map.remove(key);
                }
                map.values_mut().for_each(strip);
            }
            serde_json::Value::Array(items) => items.iter_mut().for_each(strip),
            _ => {}
        }
    }
    let mut v = serde_json::to_value(parse(src).file).unwrap();
    strip(&mut v);
    v
}

fn sorted(mut v: Vec<String>) -> Vec<String> {
    v.sort();
    v
}

#[test]
fn examples_parse_without_diagnostics() {
    for (name, src) in examples() {
        let parsed = parse(&src);
        assert!(
            parsed.diagnostics.is_empty(),
            "{name}: {:?}",
            parsed.diagnostics
        );
        let structure = check_structure(&parsed.file);
        assert!(structure.is_empty(), "{name}: {structure:?}");
        assert!(parsed.file.protocol.is_some(), "{name}");
    }
}

#[test]
fn formatting_is_idempotent() {
    for (name, src) in examples() {
        let once = format(&src).unwrap_or_else(|d| panic!("{name}: {d:?}"));
        let twice = format(&once).unwrap_or_else(|d| panic!("{name}: {d:?}"));
        assert_eq!(once, twice, "{name}: fmt(fmt(x)) != fmt(x)");
    }
}

#[test]
fn formatting_preserves_the_tree() {
    for (name, src) in examples() {
        let once = format(&src).unwrap();
        assert_eq!(
            shape(&src),
            shape(&once),
            "{name}: parse(fmt(x)) != parse(x)"
        );
    }
}

#[test]
fn formatting_preserves_comments() {
    for (name, src) in examples() {
        let before = comment_texts(&src);
        assert!(!before.is_empty(), "{name} has comments");
        let after = comment_texts(&format(&src).unwrap());
        assert_eq!(sorted(before), sorted(after), "{name}: comments changed");
    }
}

#[test]
fn examples_are_in_canonical_form() {
    for (name, src) in examples() {
        let canonical = format(&src).unwrap() == src;
        assert!(
            canonical,
            "{name} is not in canonical form; run `uprobe-upl fmt --write`"
        );
    }
}

#[test]
fn formatted_lines_respect_the_soft_limit() {
    // Only text that cannot be broken (a string, a comment) may pass the limit.
    for (name, src) in examples() {
        for line in format(&src).unwrap().lines() {
            let unbreakable = line.trim_start().starts_with("//")
                || line.trim_start().starts_with("protocol ")
                || line.contains('"');
            assert!(line.chars().count() <= 100 || unbreakable, "{name}: {line}");
        }
    }
}

#[test]
fn truncated_examples_do_not_panic() {
    for (name, src) in examples() {
        let mut cut = 0;
        let mut prefixes = 0;
        while cut <= src.len() {
            let mut at = cut;
            while !src.is_char_boundary(at) {
                at -= 1;
            }
            let prefix = &src[..at];
            let parsed = parse(prefix);
            let _ = check_structure(&parsed.file);
            let _ = serde_json::to_string(&parsed.file).unwrap();
            let _ = upl_syntax::diagnostic::render_text(&parsed.diagnostics, &name, prefix);
            let _ = upl_syntax::diagnostic::to_json(&parsed.diagnostics, &name, prefix);
            for d in &parsed.diagnostics {
                assert!(
                    d.span.start <= d.span.end && d.span.end <= prefix.len(),
                    "{name}@{at}: {d:?}"
                );
            }
            if let Ok(formatted) = format(prefix) {
                assert_eq!(format(&formatted).as_ref(), Ok(&formatted), "{name}@{at}");
            }
            prefixes += 1;
            cut += 37;
        }
        assert!(prefixes > 10, "{name}");
    }
}
