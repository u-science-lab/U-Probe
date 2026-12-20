//! Template declarations (`compiler/spec/upl.md` section 20): what the parser builds, the
//! contextual word `template`, and the canonical form.

use upl_syntax::ast::{DeclKind, ExprKind, PTypeKind, Template, TemplateScope, Unit};
use upl_syntax::{format, parse};

fn templates(src: &str) -> Vec<Template> {
    let parsed = parse(src);
    assert!(
        parsed.diagnostics.is_empty(),
        "{src}: {:?}",
        parsed.diagnostics
    );
    parsed
        .file
        .decls
        .into_iter()
        .filter_map(|d| match d.kind {
            DeclKind::Template(t) => Some(t),
            _ => None,
        })
        .collect()
}

fn codes(src: &str) -> Vec<&'static str> {
    parse(src).diagnostics.iter().map(|d| d.code).collect()
}

#[test]
fn a_template_is_a_name_typed_parameters_and_an_expression() {
    let src = "library l\ntemplate tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: \"TT\" + arm)\n";
    let found = templates(src);
    let [t] = &found[..] else {
        panic!("one template: {found:?}");
    };
    assert_eq!(t.name.name, "tailed");
    assert_eq!(&src[t.name.span.start..t.name.span.end], "tailed");
    let params: Vec<(&str, &PTypeKind)> = t
        .params
        .iter()
        .map(|p| (p.name.name.as_str(), &p.ty.kind))
        .collect();
    assert_eq!(
        params,
        [
            ("binding", &PTypeKind::Seq),
            ("arm", &PTypeKind::Seq),
            ("copies", &PTypeKind::Int)
        ]
    );
    assert!(t.params.iter().all(|p| p.default.is_none()));
    assert!(matches!(t.body.kind, ExprKind::Add { .. }));
    // As parsed, a template is visible in its file and its body calls templates of its file.
    assert_eq!(t.scope, TemplateScope::default());
}

#[test]
fn parameters_take_the_types_of_extern_signatures() {
    let found = templates(
        "protocol p\ntemplate t(s: seq, n: int, f: float, b: bool, len: nt, tm: C, c: nM, dg: kcal/mol) = s\ntemplate none() = \"ACGT\"\n",
    );
    let kinds: Vec<&PTypeKind> = found[0].params.iter().map(|p| &p.ty.kind).collect();
    assert_eq!(
        kinds,
        [
            &PTypeKind::Seq,
            &PTypeKind::Int,
            &PTypeKind::Float,
            &PTypeKind::Bool,
            &PTypeKind::Unit(Unit::Nt),
            &PTypeKind::Unit(Unit::Celsius),
            &PTypeKind::Unit(Unit::Nanomolar),
            &PTypeKind::Unit(Unit::KcalPerMol),
        ]
    );
    assert!(found[1].params.is_empty());
    // A conditional body reaches to the end of the declaration.
    let found = templates(
        "protocol p\ntemplate pick(s: seq, k: int) = if mod(k, 2) == 1 then s else rc(s)\npart x = pick(site, k: index)\n",
    );
    assert!(matches!(found[0].body.kind, ExprKind::If { .. }));
}

#[test]
fn template_is_an_ordinary_identifier_elsewhere() {
    // `template` starts a declaration only as `template NAME (`.
    let src = "protocol template \"named template\"
targets { sequence template = \"ACGTACGTACGTACGTACGTACGT\" with template B1 }
table template(template: seq) { B1 = [\"ACGT\"] }
site = windows(literal(), length: 20 nt)
part spacer = template.template
oligo probe = rc(site) + spacer
measure template_gc = gc(probe)
emit probe
";
    let parsed = parse(src);
    assert!(parsed.diagnostics.is_empty(), "{:?}", parsed.diagnostics);
    assert!(parsed
        .file
        .decls
        .iter()
        .all(|d| !matches!(d.kind, DeclKind::Template(_))));
    assert_eq!(format(src).unwrap(), format(&format(src).unwrap()).unwrap());
    // A template may itself be called `template`, and a parameter too.
    let found = templates("protocol p\ntemplate template(template: seq) = template\n");
    assert_eq!(found[0].name.name, "template");
}

#[test]
fn malformed_templates_are_syntax_errors() {
    // No `=`, no body, no type, a keyword as a name.
    assert_eq!(
        codes("protocol p\ntemplate t(s: seq) s\n"),
        ["E0010"],
        "missing `=`"
    );
    assert!(!codes("protocol p\ntemplate t(s: seq) =\npart x = site\n").is_empty());
    assert!(!codes("protocol p\ntemplate t(s) = s\n").is_empty());
    assert!(!codes("protocol p\ntemplate t(s: string) = s\n").is_empty());
    assert!(!codes("protocol p\ntemplate part(s: seq) = s\n").is_empty());
    // The declaration after a broken template is still parsed.
    let parsed = parse("protocol p\ntemplate t(s: seq) = \npart x = site\n");
    assert!(parsed
        .file
        .decls
        .iter()
        .any(|d| matches!(d.kind, DeclKind::Part(_))));
}

#[test]
fn the_canonical_form_round_trips() {
    // Short: one line. Too long: the body on its own line, one level deeper; the parameters
    // are broken only when the head alone does not fit.
    let cases = [
        (
            "library l\ntemplate   linked( a:seq ,b : seq )=a+\"TT\"+b\n",
            "library l\n\ntemplate linked(a: seq, b: seq) = a + \"TT\" + b\n",
        ),
        (
            "library l\ntemplate alternating(binding: seq, spacer: seq, arm: seq, unit: int) = if mod(unit, 2) == 1 then binding + spacer + arm else arm + spacer + binding\n",
            "library l\n\ntemplate alternating(binding: seq, spacer: seq, arm: seq, unit: int) =\n  if mod(unit, 2) == 1 then binding + spacer + arm else arm + spacer + binding\n",
        ),
        (
            "library l\ntemplate t(alpha_long_name: seq, beta_long_name: seq, gamma_long_name: seq, delta_long_name: seq, n: int) = alpha_long_name + repeat(beta_long_name, n) // why\n",
            "library l\n\ntemplate t(\n  alpha_long_name: seq,\n  beta_long_name: seq,\n  gamma_long_name: seq,\n  delta_long_name: seq,\n  n: int\n) =\n  alpha_long_name + repeat(beta_long_name, n) // why\n",
        ),
    ];
    for (src, canonical) in cases {
        let once = format(src).unwrap();
        assert_eq!(once, canonical, "{src}");
        assert_eq!(format(&once).unwrap(), once, "not idempotent: {src}");
        // The same tree, apart from spans and layout.
        let shape = |s: &str| {
            templates(s)
                .into_iter()
                .map(|t| format!("{:?}", strip(t)))
                .collect::<Vec<_>>()
        };
        assert_eq!(shape(src).len(), 1);
        assert_eq!(format(&shape_source(src)).unwrap(), once);
    }
}

/// The names and types of a template, without spans.
fn strip(t: Template) -> (String, Vec<(String, String)>) {
    (
        t.name.name,
        t.params
            .into_iter()
            .map(|p| (p.name.name, p.ty.text()))
            .collect(),
    )
}

/// The source re-wrapped: every space is a line break. The grammar is not line-sensitive.
fn shape_source(src: &str) -> String {
    let (code, comment) = match src.find("//") {
        Some(at) => src.split_at(at),
        None => (src, ""),
    };
    // Spaces inside string literals stay.
    let mut out = String::new();
    let mut in_string = false;
    for c in code.chars() {
        if c == '"' {
            in_string = !in_string;
        }
        out.push(if c == ' ' && !in_string { '\n' } else { c });
    }
    // A comment ends its line: keep it on the line of the last token.
    let out = out.trim_end().to_string();
    format!("{out} {comment}")
}

#[test]
fn templates_come_after_the_site_and_before_the_parts() {
    let src = "protocol p\npart x = t(site)\n// doubles\ntemplate t(s: seq) = s + s\nsite = windows(literal(), length: 20 nt)\n";
    assert_eq!(
        format(src).unwrap(),
        "protocol p\n\nsite = windows(literal(), length: 20 nt)\n\n// doubles\ntemplate t(s: seq) = s + s\n\npart x = t(site)\n"
    );
}
