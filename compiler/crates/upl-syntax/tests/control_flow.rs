//! Conditionals and compile-time repetition (`compiler/spec/upl.md` section 19): what the
//! parser builds, what it rejects, and that the formatter prints it back.

use upl_syntax::ast::{CondKind, DeclKind, Expr, ExprKind};
use upl_syntax::{format, parse};

/// The expression of the first `part` or `oligo` of `protocol p` followed by `body`.
fn expr(body: &str) -> Expr {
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
            DeclKind::Part(s) | DeclKind::Oligo(s) => Some(s.expr),
            _ => None,
        })
        .expect("a part")
}

fn codes(body: &str) -> Vec<&'static str> {
    parse(&format!("protocol p\n{body}\n"))
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect()
}

#[test]
fn a_conditional_is_the_whole_expression() {
    // The `else` branch takes the rest: `b + c`, not `(if ...) + c`.
    let e = expr("part x = if index == 1 then a else b + c");
    let ExprKind::If {
        cond,
        then,
        otherwise,
    } = &e.kind
    else {
        panic!("not a conditional: {e:?}");
    };
    assert!(matches!(cond.kind, CondKind::Compare { .. }));
    assert!(matches!(&then.kind, ExprKind::Name(n) if n == "a"));
    assert!(matches!(otherwise.kind, ExprKind::Add { .. }));

    // In parentheses it is an operand.
    let e = expr("part x = a + (if index == 1 then b else c) + d");
    let ExprKind::Add { lhs, .. } = &e.kind else {
        panic!("not a sum: {e:?}");
    };
    let ExprKind::Add { rhs, .. } = &lhs.kind else {
        panic!("not a sum: {lhs:?}");
    };
    let ExprKind::Paren(inner) = &rhs.kind else {
        panic!("not parenthesised: {rhs:?}");
    };
    assert!(matches!(inner.kind, ExprKind::If { .. }));
}

#[test]
fn else_if_chains_nest_to_the_right() {
    let e = expr("part x = if index == 1 then a else if index == 2 then b else c");
    let ExprKind::If { otherwise, .. } = &e.kind else {
        panic!("not a conditional");
    };
    let ExprKind::If { otherwise, .. } = &otherwise.kind else {
        panic!("the else branch is not a conditional");
    };
    assert!(matches!(&otherwise.kind, ExprKind::Name(n) if n == "c"));
}

#[test]
fn conditions_have_the_grammar_of_require() {
    let e =
        expr("part x = if (t > 60 C or not g in 0.4 .. 0.6) and mod(index, 2) == 1 then a else b");
    let ExprKind::If { cond, .. } = &e.kind else {
        panic!("not a conditional");
    };
    assert!(matches!(cond.kind, CondKind::And { .. }));
}

#[test]
fn join_is_a_comprehension_only_before_for() {
    let e = expr("part x = join(for k in 1 .. 3: rc(cycle(t.readouts, index + k)))");
    let ExprKind::Join {
        var,
        low,
        high,
        body,
    } = &e.kind
    else {
        panic!("not a join: {e:?}");
    };
    assert_eq!(var.name, "k");
    assert!(matches!(low.kind, ExprKind::Number(_)));
    assert!(matches!(high.kind, ExprKind::Number(_)));
    assert!(matches!(body.kind, ExprKind::Call(_)));

    // The body may be a conditional or another comprehension; bounds are expressions.
    let e =
        expr("part x = join(for i in -1 .. n + 1: if i == 0 then a else join(for j in 1 .. 2: b))");
    assert!(matches!(e.kind, ExprKind::Join { .. }));

    // `join` and `repeat` are not reserved: without `for` they are calls and names.
    assert!(matches!(
        expr("part x = join(a, b)").kind,
        ExprKind::Call(_)
    ));
    assert!(matches!(
        expr("part x = repeat(a, 3)").kind,
        ExprKind::Call(_)
    ));
    assert!(matches!(
        expr("part join = a\npart y = join").kind,
        ExprKind::Name(_)
    ));
}

#[test]
fn syntax_errors() {
    // A conditional as an operand needs parentheses.
    assert_eq!(codes("part x = a + if index == 1 then b else c"), ["E0015"]);
    // Both branches are written.
    assert_eq!(codes("part x = if index == 1 then a"), ["E0010"]);
    assert_eq!(codes("part x = if index == n a else b"), ["E0010"]);
    // `for` needs a variable, a range and a body.
    assert_eq!(codes("part x = join(for in 1 .. 3: a)"), ["E0013"]);
    assert_eq!(codes("part x = join(for k in 1: a)"), ["E0019"]);
    assert_eq!(codes("part x = join(for k in 1 .. n a)"), ["E0010"]);
    assert_eq!(codes("part x = join(for k in 1 .. 3: a"), ["E0014"]);
    // The four words are reserved.
    for word in ["if", "then", "else", "for"] {
        assert_eq!(codes(&format!("part {word} = a")), ["E0013"], "{word}");
    }
    assert_eq!(codes("part x = for"), ["E0015"]);
}

const MESSY: &str = "protocol p
part a = if   index==1 then \"A\"   else \"C\"
part b = join( for k in 1..3 : rc( cycle(t.readouts , index+k) ) )
part c = repeat(\"AT\",3) + (if mod(index,2)==1 then a else b)
part d = if g > 0.5 and t >= 60 C then site[1 .. 20] else if index in 1 .. 3 then site.left_arm else rc(site.right_arm)
oligo long = \"ACGTACGTACGTACGTACGT\" + (if mod(index, 2) == 1 then rc(cycle(t.readouts, index + 1)) + binding + \"A\" + join(for k in 2 .. 3: rc(cycle(t.readouts, index + k))) else join(for k in 1 .. 2: rc(cycle(t.readouts, index + k))) + binding + \"A\" + rc(cycle(t.readouts, index + 3)))
part e = join(for first_readout_number in 1 .. 3: rc(cycle(t.readouts, index + first_readout_number)) + \"ACGTACGTACGT\")
";

const CANONICAL: &str = "protocol p

part a = if index == 1 then \"A\" else \"C\"
part b = join(for k in 1 .. 3: rc(cycle(t.readouts, index + k)))
part c = repeat(\"AT\", 3) + (if mod(index, 2) == 1 then a else b)
part d = if g > 0.5 and t >= 60 C
  then site[1 .. 20]
  else if index in 1 .. 3
  then site.left_arm
  else rc(site.right_arm)
part e = join(for first_readout_number in 1 .. 3:
  rc(cycle(t.readouts, index + first_readout_number)) + \"ACGTACGTACGT\"
)

oligo long = \"ACGTACGTACGTACGTACGT\"
  + (if mod(index, 2) == 1
    then rc(cycle(t.readouts, index + 1))
      + binding
      + \"A\"
      + join(for k in 2 .. 3: rc(cycle(t.readouts, index + k)))
    else join(for k in 1 .. 2: rc(cycle(t.readouts, index + k)))
      + binding
      + \"A\"
      + rc(cycle(t.readouts, index + 3)))
";

#[test]
fn the_formatter_prints_the_canonical_form() {
    let formatted = format(MESSY).unwrap();
    assert_eq!(formatted, CANONICAL);
    // Canonical text is a fixed point, and formatting does not change the tree.
    assert_eq!(format(&formatted).unwrap(), formatted);
    let strip = |src: &str| {
        let mut json = serde_json::to_value(parse(src).file).unwrap();
        fn drop_spans(v: &mut serde_json::Value) {
            match v {
                serde_json::Value::Object(m) => {
                    m.remove("span");
                    m.remove("trivia");
                    m.remove("blank_before");
                    m.values_mut().for_each(drop_spans);
                }
                serde_json::Value::Array(a) => a.iter_mut().for_each(drop_spans),
                _ => {}
            }
        }
        drop_spans(&mut json);
        json
    };
    let reordered = |src: &str| {
        // The formatter puts declarations in canonical order: compare them as a set.
        let json = strip(src);
        let mut decls: Vec<String> = json["decls"]
            .as_array()
            .unwrap()
            .iter()
            .map(|d| d.to_string())
            .collect();
        decls.sort();
        decls
    };
    assert_eq!(reordered(MESSY), reordered(&formatted));
}
