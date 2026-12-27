//! The syntax of `compiler/spec/upl.md` 22.6 and of `per:`: a list column of any length
//! (`T[]`) and its empty cell, `abs` / `min` / `max` in a measure expression, and that the
//! formatter prints all of it back.

use upl_syntax::ast::{DeclKind, Expr, ExprKind, ValueKind};
use upl_syntax::{format, parse};

fn codes(src: &str) -> Vec<&'static str> {
    parse(src).diagnostics.iter().map(|d| d.code).collect()
}

fn measure(body: &str) -> Expr {
    let parsed = parse(&format!("protocol p\n{body}\n"));
    assert!(
        parsed.diagnostics.is_empty(),
        "{body}: {:?}",
        parsed.diagnostics
    );
    parsed
        .file
        .decls
        .into_iter()
        .find_map(|d| match d.kind {
            DeclKind::Measure(m) => Some(m.body),
            _ => None,
        })
        .expect("a measure")
}

#[test]
fn a_column_type_may_leave_the_length_of_its_list_out() {
    let src = "protocol p\ntable t(at: nt[], n: int[3], w: float[], one: C) {\n  a = [[1, 2], [1, 2, 3], [], 5]\n  b = [[], [4, 5, 6], [0.5], 6]\n}\n";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let table = parsed
        .file
        .decls
        .iter()
        .find_map(|d| match &d.kind {
            DeclKind::Table(t) => Some(t),
            _ => None,
        })
        .unwrap();
    let open: Vec<(bool, Option<&str>)> = table
        .columns
        .iter()
        .map(|c| (c.ty.open, c.ty.count.as_ref().map(|n| n.text.as_str())))
        .collect();
    assert_eq!(
        open,
        [
            (true, None),
            (false, Some("3")),
            (true, None),
            (false, None)
        ]
    );
    // The canonical text is the text.
    assert_eq!(
        format(src).unwrap(),
        src.replacen("protocol p\n", "protocol p\n\n", 1)
    );
    // The tree of a file without `T[]` serialises as before: no new field.
    let json = serde_json::to_string(
        &parse("protocol p\ntable t(n: int[3]) {\n  a = [[1, 2, 3]]\n}\n").file,
    )
    .unwrap();
    assert!(!json.contains("\"open\""), "{json}");
    // A row still has a cell, and the brackets of a type hold a count or nothing.
    assert_eq!(
        codes("protocol p\ntable t(at: nt[]) {\n  a = []\n}\n"),
        ["E0023"]
    );
    assert_eq!(
        codes("protocol p\ntable t(at: nt[x]) {\n  a = [[1]]\n}\n"),
        ["E0010"]
    );
}

#[test]
fn abs_min_and_max_are_calls_whose_arguments_are_expressions() {
    for body in [
        "measure x = abs(a - b)",
        "measure x = min(a, b * 2, 3 nt)",
        "measure x = max(a - t.at, otherwise: 0 nt)",
        "measure x = a / max(1, count(a > 1, b > 2))",
        "measure x = min(abs(a - t.at), otherwise: 1_000_000 nt) - t.margin",
        "measure x = -min(a, b) + abs(-a)",
    ] {
        let tree = measure(body);
        let text = format(&format!("protocol p\n{body}\n")).unwrap();
        assert_eq!(text, format!("protocol p\n\n{body}\n"), "{body}");
        assert_eq!(format(&text).unwrap(), text);
        drop(tree);
    }
    // `count(` inside the arguments is the count of conditions, as at the top of an
    // expression.
    let ExprKind::Call(call) = measure("measure x = min(count(a > 1, b > 2), 1)").kind else {
        panic!()
    };
    assert_eq!(call.name.name, "min");
    let ValueKind::Expr(first) = &call.args.args[0].value.kind else {
        panic!()
    };
    assert!(matches!(&first.kind, ExprKind::Count(c) if c.len() == 2));
    // The three words are not reserved: a measurement, a part or a column may carry them.
    assert!(codes(
        "protocol p\nmeasure min = gc(site)\nmeasure abs = min + 1\npart max = rc(site)\n"
    )
    .is_empty());
    // Outside a measure expression the call is an ordinary one for the checker to refuse.
    assert!(codes("protocol p\npart x = min(site.a, site.b)\n").is_empty());
}

#[test]
fn per_is_an_argument_like_any_other() {
    let src = "protocol p\n\nselect {\n  take_best(1, by: score descending, per: junction)\n  take_evenly(2, per: class)\n}\n";
    assert!(codes(src).is_empty());
    assert_eq!(format(src).unwrap(), src);
    let src = "protocol p\n\nmeasure r = max_tandem_repeat(site, unit: 3 nt .. 4 nt)\n";
    assert!(codes(src).is_empty());
    assert_eq!(format(src).unwrap(), src);
}
