//! Run-time diagnostics point at the declaration they are about (`compiler/spec/
//! diagnostics.md`, "Execution"), not at the start of the file.

use upl_exec::{run, Options};
use upl_syntax::Span;

const TARGET: &str = "ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCTAGGCTAACGGTCAGCTTGACCGTAGG";

/// The text a span covers.
fn text(src: &str, span: Span) -> &str {
    &src[span.start..span.end]
}

fn plan(src: &str) -> upl_plan::Plan {
    let analysis = upl_check::analyze(src);
    let protocol = analysis.protocol.unwrap_or_else(|| {
        panic!(
            "{:?}",
            analysis
                .diagnostics
                .iter()
                .map(|d| d.message.clone())
                .collect::<Vec<_>>()
        )
    });
    upl_plan::compile(&protocol, None).unwrap()
}

/// `E0751`: the reference cannot provide the index of an alignment measurement (here: no
/// registry is given). The error is at the measurement, not at line 1.
#[test]
fn a_missing_index_is_reported_at_the_measurement() {
    let src = format!(
        "protocol p\nreference offt\ntargets {{\n  sequence t = \"{TARGET}\"\n}}\n\
         site = windows(literal(), length: 20 nt)\noligo probe = rc(site)\n\
         measure g = gc(site)\nmeasure kmers = kmer_count(site, k: 18 nt)\n\
         require kmers <= 5\nemit probe\n"
    );
    let Err(errors) = run(&plan(&src), &Options::default()) else {
        panic!("the run has no index and must stop");
    };
    let error = errors.iter().find(|d| d.code == "E0751").expect("E0751");
    assert_ne!(error.span, Span::default());
    assert_eq!(
        text(&src, error.span),
        "measure kmers = kmer_count(site, k: 18 nt)"
    );
}

/// The plan knows where its declarations are, with and without the passes.
#[test]
fn the_plan_keeps_the_spans_of_its_declarations() {
    let src = format!(
        "protocol p\ntargets {{\n  sequence t = \"{TARGET}\"\n}}\n\
         site = windows(literal(), length: 20 nt)\noligo probe = rc(site)\n\
         measure g = gc(site)\nrequire g in 0.2 .. 0.8\nselect {{\n  spacing(2 nt)\n}}\nemit probe\n"
    );
    let plan = plan(&src);
    assert_eq!(text(&src, plan.spans.column("g")), "measure g = gc(site)");
    assert_eq!(
        text(&src, plan.spans.column("probe")),
        "oligo probe = rc(site)"
    );
    assert!(text(&src, plan.spans.step("spacing")).starts_with("spacing"));
    assert_eq!(plan.spans.reference, Span::default());
    assert_eq!(plan.spans.column("no_such_column"), Span::default());
}
