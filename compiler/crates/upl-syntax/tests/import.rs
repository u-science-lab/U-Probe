//! `import` declarations and the `library` header (`compiler/spec/import.md`): parsing, the
//! contextual words, the canonical form, and diagnostics over several files.

use upl_syntax::ast::DeclKind;
use upl_syntax::files::{self, FileRef};
use upl_syntax::{check_structure, format, parse, parse_at, Diagnostic, Span};

fn codes(src: &str) -> Vec<&'static str> {
    parse(src).diagnostics.iter().map(|d| d.code).collect()
}

#[test]
fn import_declarations_parse() {
    let src = "protocol p\nimport readout, hyb from \"lab/readouts.upl\"\nimport spacer from \"parts.upl\" // shared\n";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let imports: Vec<_> = parsed
        .file
        .decls
        .iter()
        .map(|d| match &d.kind {
            DeclKind::Import(i) => i,
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(imports.len(), 2);
    let names: Vec<&str> = imports[0].names.iter().map(|n| n.name.as_str()).collect();
    assert_eq!(names, ["readout", "hyb"]);
    assert_eq!(imports[0].path.value, "lab/readouts.upl");
    assert_eq!(
        &src[imports[0].names[1].span.start..imports[0].names[1].span.end],
        "hyb"
    );
    assert_eq!(parsed.file.decls[0].kind.keyword(), "import");
    assert!(parsed.file.decls[1].trivia.trailing.is_some());
    assert!(!parsed.file.protocol.unwrap().library);
}

#[test]
fn library_header_parses_and_needs_no_protocol_declarations() {
    let parsed = parse("// shared\nlibrary lab \"Lab data\"\npart spacer = \"TT\"\n");
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let header = parsed.file.protocol.as_ref().unwrap();
    assert!(header.library);
    assert_eq!(header.name.name, "lab");
    assert_eq!(header.description.as_ref().unwrap().value, "Lab data");
    // No `targets`, `site`, `emit` required.
    assert!(check_structure(&parsed.file).is_empty());
    // A protocol still needs them.
    assert_eq!(check_structure(&parse("protocol p").file).len(), 3);
}

#[test]
fn import_and_library_are_ordinary_identifiers_elsewhere() {
    let src = "protocol library \"named library\"
        targets { sequence import = \"ACGTACGTACGTACGTACGTACGT\" with import B1 with library L }
        table import(library: seq) { B1 = [\"ACGT\"] }
        table library(import: seq) { L = [\"ACGT\"] }
        site = windows(literal(), length: 20 nt)
        part spacer = import.library + library.import
        oligo probe = rc(site) + spacer
        emit probe";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    assert!(!parsed.file.protocol.as_ref().unwrap().library);
    assert!(parsed
        .file
        .decls
        .iter()
        .all(|d| !matches!(d.kind, DeclKind::Import(_))));
    // `emit import` followed by an import declaration.
    let parsed = parse("protocol p\nemit import\nimport import from \"a.upl\"\n");
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    assert_eq!(parsed.file.decls.len(), 2);
    // The JSON of a tree without `library` is unchanged: no `library` key.
    let json = serde_json::to_value(parse("protocol p").file).unwrap();
    assert!(json["protocol"].get("library").is_none());
}

#[test]
fn malformed_imports_are_syntax_errors() {
    // No names, no `from`, no path, a keyword as a name, a trailing comma, `library` late.
    assert_eq!(codes("protocol p import \"a.upl\""), ["E0010"]);
    assert_eq!(codes("protocol p import from \"a.upl\""), ["E0013"]);
    assert_eq!(codes("protocol p import a \"a.upl\""), ["E0010"]);
    assert_eq!(codes("protocol p import a from a"), ["E0010"]);
    assert_eq!(codes("protocol p import a, from \"a.upl\""), ["E0013"]);
    // (`table` then starts a declaration of its own.)
    assert_eq!(
        codes("protocol p import table from \"a.upl\""),
        ["E0013", "E0013"]
    );
    // `*` is a token since measure expressions (`upl.md` section 22): no name, as above.
    assert_eq!(codes("protocol p import * from \"a.upl\""), ["E0010"]);
    assert_eq!(codes("protocol p\nlibrary q"), ["E0012"]);
    assert_eq!(codes("library"), ["E0010"]);
    // Recovery: the declaration after a broken import is still parsed.
    let parsed = parse("protocol p import a from\nreference hg38");
    assert_eq!(parsed.file.decls.len(), 1);
    // An import ends an unclosed argument list like any declaration start.
    let parsed = parse("protocol p\nconditions hyb(temperature: 37 C\nimport a from \"a.upl\"\n");
    assert_eq!(parsed.diagnostics.len(), 1);
    assert_eq!(parsed.diagnostics[0].code, "E0014");
    assert_eq!(parsed.file.decls.len(), 1);
}

#[test]
fn imports_are_formatted_first_and_in_source_order() {
    let src = "protocol p // header
reference hg38
import   b ,a from   \"z.upl\"
extern nupack { measure dg(s: seq) -> kcal/mol }

// the lab buffer
import hyb from \"lab/buffer.upl\" // v4
";
    let formatted = format(src).unwrap();
    assert_eq!(
        formatted,
        "protocol p // header

import b, a from \"z.upl\"

// the lab buffer
import hyb from \"lab/buffer.upl\" // v4

extern nupack {
  measure dg(s: seq) -> kcal/mol
}

reference hg38
"
    );
    assert_eq!(format(&formatted).unwrap(), formatted);
}

#[test]
fn a_long_import_breaks_at_every_name() {
    let names: Vec<String> = (0..14).map(|i| format!("readout_set_{i}")).collect();
    let src = format!(
        "library l import {} from \"lab/readouts.upl\"",
        names.join(",")
    );
    let formatted = format(&src).unwrap();
    let mut expected = String::from("library l\n\nimport\n");
    for (i, n) in names.iter().enumerate() {
        let comma = if i + 1 < names.len() { "," } else { "" };
        expected.push_str(&format!("  {n}{comma}\n"));
    }
    expected.push_str("  from \"lab/readouts.upl\"\n");
    assert_eq!(formatted, expected);
    assert_eq!(format(&formatted).unwrap(), formatted);
    assert!(formatted.lines().all(|l| l.len() <= 100));
}

#[test]
fn a_library_is_formatted_like_a_protocol() {
    let src = "library lab\npart spacer=\"TT\"\ntable t(a: seq){ R=[\"ACGT\"] }\nimport x from \"other.upl\"";
    assert_eq!(
        format(src).unwrap(),
        "library lab\n\nimport x from \"other.upl\"\n\ntable t(a: seq) {\n  R = [\"ACGT\"]\n}\n\npart spacer = \"TT\"\n"
    );
}

#[test]
fn parse_at_shifts_every_span() {
    let src = "library l\npart a = \"ACGT\"\npart b = ACGT\n";
    let at0 = parse(src);
    let at = parse_at(src, 1000);
    assert_eq!(at.file.span, Span::new(1000, 1000 + src.len()));
    assert_eq!(at.file.decls.len(), at0.file.decls.len());
    for (a, b) in at.file.decls.iter().zip(&at0.file.decls) {
        assert_eq!(a.span, Span::new(b.span.start + 1000, b.span.end + 1000));
        assert_eq!(a.blank_before, b.blank_before);
    }
    assert_eq!(at.file.protocol.unwrap().name.span, Span::new(1008, 1009));
    let d = parse_at("library l part = 3", 50).diagnostics;
    assert_eq!(d.len(), 1);
    assert_eq!(d[0].span.start, 50 + 15);
    assert_eq!(parse_at(src, 0).file, at0.file);
}

#[test]
fn diagnostics_are_shown_in_the_file_of_each_span() {
    let main = "protocol p\nimport hyb from \"lab/b.upl\"\n";
    let lib = "library b\n\nconditions hyb(temperature: 37)\n";
    let base = main.len() + 1;
    let files = [
        FileRef {
            name: "p.upl",
            text: main,
            base: 0,
        },
        FileRef {
            name: "lab/b.upl",
            text: lib,
            base,
        },
    ];
    let at = lib.find("37").unwrap();
    let d = Diagnostic::error("E0203", Span::new(base + at, base + at + 2), "no unit")
        .with_label(Span::new(18, 21), "imported here")
        .with_fix(Span::at(base + at + 2), " C");
    let text = files::render_text(std::slice::from_ref(&d), &files);
    assert_eq!(
        text,
        "error[E0203]: no unit
  --> lab/b.upl:3:29
   |
 3 | conditions hyb(temperature: 37)
   |                             ^^
  note: p.upl:2:8: imported here
   |
 2 | import hyb from \"lab/b.upl\"
   |        ---
  fix: insert ` C` at 3:31

"
    );
    let json = &files::to_json(std::slice::from_ref(&d), &files)[0];
    assert_eq!(json["file"], "lab/b.upl");
    assert_eq!(json["span"]["start"], at);
    assert_eq!(json["span"]["from"]["line"], 3);
    assert_eq!(json["labels"][0]["file"], "p.upl");
    assert_eq!(json["labels"][0]["span"]["from"]["line"], 2);
    assert!(json["fix"].get("file").is_none());

    // One file: exactly the single-file renderers.
    let one = [files[0]];
    let d = Diagnostic::warning("W0003", Span::new(18, 21), "unused").with_label(Span::at(0), "x");
    assert_eq!(
        files::render_text(std::slice::from_ref(&d), &one),
        upl_syntax::diagnostic::render_text(std::slice::from_ref(&d), "p.upl", main)
    );
    assert_eq!(
        files::to_json(std::slice::from_ref(&d), &one),
        upl_syntax::diagnostic::to_json(std::slice::from_ref(&d), "p.upl", main)
    );
}
