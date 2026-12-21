//! Design-level oligos (`compiler/spec/upl.md` 21): the `per` clause parses, formats to its
//! canonical form and back, and its words stay ordinary names everywhere else.

use upl_syntax::ast::{DeclKind, PerLevel};

const SRC: &str = "protocol p
targets { sequence t = \"ACGTACGTACGTACGTACGT\" with per design }
table per(design: seq, row: seq, of: seq, target: seq) { design = [\"ACGT\", \"ACGT\", \"ACGT\", \"ACGT\"] }
site = windows(literal(), length: 10 nt)
part plain = \"AC\"
oligo   bridge per   design = repeat(\"ACGT\", 3) + join(for k in 1 .. 2: \"TT\" + plain)
oligo primer per target = per.row + per.of
oligo readout per row   of per = per.design from \"a source\"
oligo probe = rc(site) + per.target
emit probe
";

fn pers(src: &str) -> Vec<(String, Option<String>)> {
    let parsed = upl_syntax::parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Oligo(o) | DeclKind::Part(o) => {
                Some((o.name.name.clone(), o.per.as_ref().map(|p| p.text())))
            }
            _ => None,
        })
        .collect()
}

#[test]
fn the_per_clause_parses_and_its_words_are_not_reserved() {
    let found = pers(SRC);
    let per = |name: &str| found.iter().find(|(n, _)| n == name).unwrap().1.clone();
    assert_eq!(per("bridge").as_deref(), Some("per design"));
    assert_eq!(per("primer").as_deref(), Some("per target"));
    assert_eq!(per("readout").as_deref(), Some("per row of per"));
    assert_eq!(per("probe"), None);
    assert_eq!(per("plain"), None);
    let parsed = upl_syntax::parse(SRC);
    let row = parsed.file.decls.iter().find_map(|d| match &d.kind {
        DeclKind::Oligo(o) if o.name.name == "readout" => o.per.clone(),
        _ => None,
    });
    let per = row.unwrap();
    assert!(matches!(&per.level, PerLevel::Row(t) if t.name == "per"));
    assert_eq!(&SRC[per.span.start..per.span.end], "per row   of per");
}

#[test]
fn format_writes_the_clause_canonically_and_is_idempotent() {
    let formatted = upl_syntax::format(SRC).unwrap();
    for line in [
        "oligo bridge per design = repeat(\"ACGT\", 3) + join(for k in 1 .. 2: \"TT\" + plain)\n",
        "oligo primer per target = per.row + per.of\n",
        "oligo readout per row of per = per.design from \"a source\"\n",
        "oligo probe = rc(site) + per.target\n",
    ] {
        assert!(formatted.contains(line), "{line} not in:\n{formatted}");
    }
    assert_eq!(upl_syntax::format(&formatted).unwrap(), formatted);
    assert_eq!(pers(&formatted), pers(SRC));
}

#[test]
fn a_part_has_no_clause_and_a_wrong_level_is_a_syntax_error() {
    for (src, expected) in [
        ("part x per design = \"ACGT\"", "expected `=`"),
        (
            "oligo x per probe = \"ACGT\"",
            "`design`, `target` or `row of TABLE`",
        ),
        (
            "oligo x per row readout = \"ACGT\"",
            "`of TABLE` after `per row`",
        ),
        ("oligo x per row of = \"ACGT\"", "the name of a table"),
    ] {
        let source = format!(
            "protocol p\ntargets {{ sequence t = \"ACGTACGTAC\" }}\nsite = windows(literal(), length: 5 nt)\n{src}\noligo probe = rc(site)\nemit probe\n"
        );
        let parsed = upl_syntax::parse(&source);
        assert!(
            parsed
                .diagnostics
                .iter()
                .any(|d| d.is_error() && d.message.contains(expected)),
            "{src}: {:?}",
            parsed.diagnostics
        );
    }
}
