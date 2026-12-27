//! Measure expressions (`compiler/spec/upl.md` section 22): what the parser builds for
//! `+ - * /` and `count(...)`, what it rejects, that no text that parsed before is read
//! differently, and that the formatter prints an expression back.

use upl_syntax::ast::{BinOp, CondKind, DeclKind, Expr, ExprKind};
use upl_syntax::{format, parse};

/// The body of the first `measure` of `protocol p` followed by `body`.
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

fn codes(body: &str) -> Vec<&'static str> {
    parse(&format!("protocol p\n{body}\n"))
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect()
}

/// The tree in prefix form: `(/ w (+ 1 flags))`.
fn shape(e: &Expr) -> String {
    match &e.kind {
        ExprKind::Name(n) => n.clone(),
        ExprKind::Number(n) => n.text.clone(),
        ExprKind::Quantity(q) => format!("{}{}", q.number.text, q.unit.as_str()),
        ExprKind::Paren(inner) => shape(inner),
        ExprKind::Neg(inner) => format!("(neg {})", shape(inner)),
        ExprKind::Add { lhs, rhs } => format!("(+ {} {})", shape(lhs), shape(rhs)),
        ExprKind::Binary { op, lhs, rhs } => {
            format!("({} {} {})", op.as_str(), shape(lhs), shape(rhs))
        }
        ExprKind::Count(conds) => format!("(count {})", conds.len()),
        ExprKind::Call(c) => format!("{}()", c.name.name),
        other => panic!("{other:?}"),
    }
}

#[test]
fn products_bind_tighter_than_sums_and_both_are_left_associative() {
    let cases = [
        ("w / (1 + flags)", "(/ w (+ 1 flags))"),
        ("a + b * c", "(+ a (* b c))"),
        ("a * b + c", "(+ (* a b) c)"),
        ("a - b - c", "(- (- a b) c)"),
        ("a / b / c", "(/ (/ a b) c)"),
        ("a - b + c", "(+ (- a b) c)"),
        ("a / b * c", "(* (/ a b) c)"),
        ("-a * b", "(* (neg a) b)"),
        ("a - -b", "(- a (neg b))"),
        ("a * -2", "(* a (neg 2))"),
        ("-(a + b)", "(neg (+ a b))"),
        ("t + 2.5 C", "(+ t 2.5C)"),
        ("g * 100 - 50 %", "(- (* g 100) 50%)"),
        ("a+b*c-d/e", "(- (+ a (* b c)) (/ d e))"),
    ];
    for (text, tree) in cases {
        assert_eq!(
            shape(&measure(&format!("measure x = {text}"))),
            tree,
            "{text}"
        );
    }
}

#[test]
fn a_call_of_a_measurement_function_parses_as_it_did() {
    let parsed = parse("protocol p\nmeasure g = gc(site)\nmeasure d = nupack.dg(site, at: hyb)\n");
    assert!(parsed.diagnostics.is_empty());
    let calls: Vec<_> = parsed
        .file
        .decls
        .iter()
        .filter_map(|d| match &d.kind {
            DeclKind::Measure(m) => m.call(),
            _ => None,
        })
        .collect();
    assert_eq!(calls.len(), 2);
    assert_eq!(calls[0].name.name, "gc");
    assert_eq!(calls[1].plugin.as_ref().unwrap().name, "nupack");
    // An expression has no call.
    let parsed = parse("protocol p\nmeasure s = a / b\n");
    let DeclKind::Measure(m) = &parsed.file.decls[0].kind else {
        panic!()
    };
    assert!(m.call().is_none());
}

#[test]
fn count_takes_conditions_as_an_operand_of_a_measure_expression() {
    let e = measure("measure flags = count(g > 60 %, hp >= 4, t < 60 C or not ok, x in 1 .. 2)");
    let ExprKind::Count(conds) = &e.kind else {
        panic!("{e:?}")
    };
    assert_eq!(conds.len(), 4);
    assert!(matches!(conds[0].kind, CondKind::Compare { .. }));
    assert!(matches!(conds[2].kind, CondKind::Or { .. }));
    assert!(matches!(conds[3].kind, CondKind::In { .. }));
    assert_eq!(
        shape(&measure("measure s = w / (1 + count(a > 1, b))")),
        "(/ w (+ 1 (count 2)))"
    );
    // A parenthesised condition, and a comparison whose side is parenthesised.
    let e = measure("measure f = count((a > 1 or b > 2) and c < 3)");
    let ExprKind::Count(conds) = &e.kind else {
        panic!()
    };
    assert!(matches!(conds[0].kind, CondKind::And { .. }));
}

/// `count` is no keyword: everywhere but in the operand position of a `measure` expression
/// `count(...)` is the call it always was, and `count` a name.
#[test]
fn count_is_an_ordinary_identifier_everywhere_else() {
    // An argument of a call, also inside a `measure`: a call (a template of that name).
    let e = measure("measure g = gc(count(site))");
    let ExprKind::Call(gc) = &e.kind else {
        panic!()
    };
    let upl_syntax::ast::ValueKind::Expr(arg) = &gc.args.args[0].value.kind else {
        panic!()
    };
    assert!(matches!(&arg.kind, ExprKind::Call(c) if c.name.name == "count"));
    // In a `part`: a call.
    let parsed = parse("protocol p\npart x = count(site) + \"A\"\n");
    assert!(parsed.diagnostics.is_empty());
    let DeclKind::Part(p) = &parsed.file.decls[0].kind else {
        panic!()
    };
    let ExprKind::Add { lhs, .. } = &p.expr.kind else {
        panic!()
    };
    assert!(matches!(&lhs.kind, ExprKind::Call(c) if c.name.name == "count"));
    // A measurement, a parameter and the word of `relax` may be called `count`.
    for src in [
        "measure count = gc(site)\nmeasure twice = count * 2",
        "select { take_evenly(count: 5) }",
        "relax when count < 10 { level { require g >= 0.2 } }",
        "template count(s: seq) = s + s\npart x = count(site)",
    ] {
        assert_eq!(codes(src), Vec::<&str>::new(), "{src}");
    }
    assert_eq!(
        shape(&measure(
            "measure count = gc(site)\nmeasure twice = count * 2\n"
        )),
        "gc()"
    );
}

#[test]
fn syntax_errors() {
    // Nothing after `=`.
    assert_eq!(codes("measure x ="), ["E0010"]);
    assert_eq!(codes("measure x = \nrequire x > 1"), ["E0010"]);
    // A dangling operator.
    assert_eq!(codes("measure x = a +"), ["E0015"]);
    assert_eq!(codes("measure x = a * / b"), ["E0015"]);
    assert_eq!(codes("measure x = (a + b"), ["E0014"]);
    // `count` needs a condition and its parenthesis.
    assert_eq!(codes("measure x = count()"), ["E0015"]);
    assert_eq!(codes("measure x = count(a > 1"), ["E0014"]);
    // `//` is a comment, not a division.
    assert_eq!(codes("measure x = a // b\n"), Vec::<&str>::new());
    assert_eq!(shape(&measure("measure x = a // b\n")), "a");
    // The other operators of other languages are still no tokens.
    assert_eq!(codes("measure x = a % b")[0], "E0001");
    assert_eq!(codes("measure x = a ^ 2")[0], "E0001");
    // A chain longer than the limit is refused, not overflowed.
    let long = format!("measure x = a{}", " * a".repeat(400));
    assert_eq!(codes(&long), ["E0021"]);
    let deep = format!("measure x = {}a{}", "(".repeat(200), ")".repeat(200));
    assert_eq!(codes(&deep), ["E0021"]);
}

#[test]
fn binary_operators_parse_in_every_expression() {
    // The parser builds the tree everywhere; where it is allowed is the checker's rule
    // (`E0894`), so the message can say what the operator is for.
    let parsed = parse("protocol p\nrequire g <= 2 - 1\npart x = repeat(site, 2 * 2)\n");
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    let DeclKind::Require(r) = &parsed.file.decls[0].kind else {
        panic!()
    };
    let CondKind::Compare { rhs, .. } = &r.cond.kind else {
        panic!()
    };
    assert!(matches!(rhs.kind, ExprKind::Binary { op: BinOp::Sub, .. }));
}

#[test]
fn the_formatter_prints_an_expression_back() {
    let cases = [
        ("measure   s=w/(1+flags)", "measure s = w / (1 + flags)"),
        ("measure s = a+b*c - d/e", "measure s = a + b * c - d / e"),
        ("measure s = -a*( b - -2 )", "measure s = -a * (b - -2)"),
        ("measure s = ((a))+1", "measure s = ((a)) + 1"),
        ("measure s = t+2.5C", "measure s = t + 2.5 C"),
        (
            "measure f = count( g>60%,hp>=4 , not ok )",
            "measure f = count(g > 60 %, hp >= 4, not ok)",
        ),
        (
            "measure s = a / b from \"the paper\"",
            "measure s = a / b from \"the paper\"",
        ),
    ];
    for (src, canonical) in cases {
        let out = format(&format!("protocol p\n{src}\n")).unwrap();
        assert_eq!(out, format!("protocol p\n\n{canonical}\n"), "{src}");
        // Canonical text is a fixed point and parses to the same tree.
        assert_eq!(format(&out).unwrap(), out);
        assert_eq!(shape(&measure(src)), shape(&measure(canonical)), "{src}");
    }
}

#[test]
fn a_long_expression_breaks_at_its_sums_and_a_long_count_at_its_commas() {
    let src = "protocol p\nmeasure total = first_long_measurement_name * 0.25 + second_long_measurement_name * 0.25 - third_long_measurement_name / 4 + fourth_one\n";
    let out = format(src).unwrap();
    assert_eq!(
        out,
        "protocol p\n\nmeasure total = first_long_measurement_name * 0.25\n  + second_long_measurement_name * 0.25\n  - third_long_measurement_name / 4\n  + fourth_one\n"
    );
    assert_eq!(format(&out).unwrap(), out);
    let src = "protocol p\nmeasure flags = count(target_gc < 40 % or target_gc > 60 %, longest_run >= 4, arm_tm_gap > 5 C, hairpin < -3 kcal/mol)\n";
    let out = format(src).unwrap();
    assert_eq!(
        out,
        "protocol p\n\nmeasure flags = count(\n  target_gc < 40 % or target_gc > 60 %,\n  longest_run >= 4,\n  arm_tm_gap > 5 C,\n  hairpin < -3 kcal/mol\n)\n"
    );
    assert_eq!(format(&out).unwrap(), out);
    // Comments inside an expression are kept (hoisted above the declaration).
    let out = format("protocol p\nmeasure s = a // first\n  / b\n").unwrap();
    assert!(
        out.contains("// first") && out.contains("measure s = a / b"),
        "{out}"
    );
}

/// An expression where a sort key stands: the message says that a sort key is one name and
/// that the expression is named in a `measure` first, instead of a bare "expected `,`".
#[test]
fn an_expression_as_a_sort_key_gets_the_hint_to_name_it() {
    for (key, written, dir) in [
        (
            "weight / (1 + run) descending",
            "weight / (1 + run)",
            "descending",
        ),
        ("a - b ascending", "a - b", "ascending"),
        ("(score) descending", "(score)", "descending"),
    ] {
        let parsed = parse(&format!(
            "protocol p\nselect {{ take_best(2, by: {key}) }}\n"
        ));
        let found: Vec<_> = parsed.diagnostics.iter().collect();
        assert_eq!(found.len(), 1, "{key}: {found:?}");
        assert_eq!(found[0].code, "E0010");
        let expected = format!(
            "expected `,` or `)`, found keyword `{dir}`: a sort key is the name of one measurement followed by `ascending` or `descending`, and `{written}` is an expression. Name it in a `measure` first: `measure score = {written}`, then `score {dir}`"
        );
        assert_eq!(found[0].message, expected);
    }
    // A name with a direction is a sort key, as before.
    assert!(codes("select { take_best(2, by: score descending) }").is_empty());
}
