//! The formatter on every `.upl` file of the repository (`format.md`): formatting twice gives
//! what formatting once gives, every comment survives, and an empty line in front of a comment
//! is kept. The files are found by walking `compiler/` when the test runs.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use upl_syntax::lexer::comment_texts;
use upl_syntax::{format, parse};

/// Directories that hold no sources of the repository.
const SKIP_DIRS: &[&str] = &["target", "node_modules", "__pycache__"];

fn walk(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        let name = entry.file_name().to_string_lossy().into_owned();
        let Ok(kind) = entry.file_type() else {
            continue;
        };
        if kind.is_dir() {
            if !name.starts_with('.') && !SKIP_DIRS.contains(&name.as_str()) {
                walk(&path, out);
            }
        } else if kind.is_file() && name.ends_with(".upl") {
            out.push(path);
        }
    }
}

/// Every `.upl` file under `compiler/`, sorted.
fn upl_files() -> Vec<PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut out = Vec::new();
    walk(&root, &mut out);
    out.sort();
    out
}

/// A comment that has a line of its own, and whether an empty line stands in front of it.
struct OwnLine {
    text: String,
    blank_before: bool,
    /// The line before it (empty lines skipped) ends with an opening bracket, or there is none:
    /// an empty line there is not kept.
    opens: bool,
}

fn own_line_comments(src: &str) -> Vec<OwnLine> {
    let lines: Vec<&str> = src.lines().map(str::trim).collect();
    let mut out = Vec::new();
    for (i, line) in lines.iter().enumerate() {
        if !line.starts_with("//") {
            continue;
        }
        let before = lines[..i].iter().rev().find(|l| !l.is_empty());
        out.push(OwnLine {
            text: line.to_string(),
            blank_before: i > 0 && lines[i - 1].is_empty(),
            opens: before.is_none_or(|l| l.ends_with(['{', '(', '['])),
        });
    }
    out
}

/// The kinds of the declarations, in source order.
fn decl_kinds(src: &str) -> Vec<std::mem::Discriminant<upl_syntax::ast::DeclKind>> {
    parse(src)
        .file
        .decls
        .iter()
        .map(|d| std::mem::discriminant(&d.kind))
        .collect()
}

fn sorted(mut v: Vec<String>) -> Vec<String> {
    v.sort();
    v
}

/// The invariants of `format.md` on one source that formats. Returns the formatted text.
#[track_caller]
fn check_invariants(label: &str, src: &str, once: &str) {
    let twice =
        format(once).unwrap_or_else(|d| panic!("{label}: formatted text is invalid: {d:#?}"));
    assert_eq!(once, twice, "{label}: fmt(fmt(x)) != fmt(x)");

    // File layout: no tabs, no trailing white space, one line feed at the end, and several
    // empty lines collapse into one.
    assert!(
        once.ends_with('\n') && !once.ends_with("\n\n"),
        "{label}: end of file"
    );
    assert!(!once.starts_with('\n'), "{label}: empty first line");
    assert!(
        !once.contains("\n\n\n"),
        "{label}: two empty lines in a row"
    );
    for line in once.lines() {
        assert!(!line.contains('\t'), "{label}: tab in `{line}`");
        assert_eq!(line, line.trim_end(), "{label}: trailing white space");
    }

    // Every comment survives; in the same order when the declarations keep theirs (a
    // declaration moves together with its comments).
    let before = comment_texts(src);
    let after = comment_texts(once);
    if decl_kinds(src) == decl_kinds(once) {
        assert_eq!(before, after, "{label}: comments changed or moved");
    } else {
        assert_eq!(sorted(before), sorted(after), "{label}: comments changed");
    }

    // An empty line in front of a comment line is kept (not after an opening bracket).
    let mut kept: BTreeMap<String, i64> = BTreeMap::new();
    for c in own_line_comments(once) {
        if c.blank_before {
            *kept.entry(c.text).or_default() += 1;
        }
    }
    for c in own_line_comments(src) {
        if c.blank_before && !c.opens {
            let n = kept.entry(c.text.clone()).or_default();
            *n -= 1;
            assert!(
                *n >= 0,
                "{label}: the empty line before `{}` is gone",
                c.text
            );
        }
    }
}

#[test]
fn every_upl_file_of_the_repository() {
    let files = upl_files();
    let mut formatted = 0;
    let mut skipped = Vec::new();
    for path in &files {
        let label = path.display().to_string();
        let src = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{label}: {e}"));
        match format(&src) {
            Ok(once) => {
                check_invariants(&label, &src, &once);
                formatted += 1;
            }
            // Fixtures of the diagnostics tests: a file with a syntax error is not formatted.
            Err(_) => skipped.push(label),
        }
    }
    eprintln!(
        "formatted {formatted} of {} .upl files; {} do not parse",
        files.len(),
        skipped.len()
    );
    assert!(
        formatted >= 20,
        "only {formatted} of {} .upl files were formatted; skipped: {skipped:#?}",
        files.len()
    );
    assert!(
        skipped.len() * 4 <= files.len(),
        "{} of {} files do not parse: {skipped:#?}",
        skipped.len(),
        files.len()
    );
}

const HEAD: &str = "protocol p\n\nreference hg38\n\n";

/// `fmt` deleted the empty line in front of a comment inside a block.
#[test]
fn blank_line_before_a_comment_in_a_block_is_kept() {
    let targets = "targets {\n  gene A\n\n  // second group\n  gene B\n}\n";
    let table = "table t(a: seq) {\n  A = [\"ACGT\"]\n\n  // second row\n  B = [\"ACGT\"]\n}\n";
    let select = "select {\n  spacing(0 nt)\n\n  // then\n  limit(3)\n\n  // dangling\n}\n";
    let ext = "extern nupack {\n  measure a(s: seq) -> float\n\n  // b\n  measure b(s: seq) -> float\n}\n";
    for block in [targets, table, select, ext] {
        // `extern` sorts in front of `reference`.
        let src = if block == ext {
            format!("protocol p\n\n{block}")
        } else {
            format!("{HEAD}{block}")
        };
        let once = format(&src).unwrap();
        assert_eq!(once, src);
        check_invariants(block, &src, &once);
    }
}

#[test]
fn blank_line_before_a_comment_of_an_argument_is_kept() {
    let src = format!("{HEAD}measure m = tm(\n  o,\n\n  // the buffer\n  at: hyb\n)\n");
    assert_eq!(format(&src).unwrap(), src);
}

#[test]
fn blank_lines_collapse_and_none_follows_an_opening_bracket() {
    let src = format!(
        "{HEAD}targets {{\n\n  // first\n  gene A\n\n\n\n  // second\n\n\n  gene B\n\n  gene C\n}}\n"
    );
    let want = format!(
        "{HEAD}targets {{\n  // first\n  gene A\n\n  // second\n\n  gene B\n  gene C\n}}\n"
    );
    let once = format(&src).unwrap();
    assert_eq!(once, want);
    assert_eq!(format(&once).unwrap(), once);
}

#[test]
fn blank_line_before_a_comment_of_a_declaration_is_kept() {
    let src = format!(
        "{HEAD}measure a = gc(o) // trailing\n\n// about b\nmeasure b = tm(o)\n\n// the end\n"
    );
    assert_eq!(format(&src).unwrap(), src);
}
