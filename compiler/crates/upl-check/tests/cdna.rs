//! First-strand cDNA targets (`upl.md` 18, decisions D98-D104): where `cdna` is legal, the
//! strand rules it inverts, and where the warning of a hybridised oligo of the target's own
//! strand (`W0023`) fires and where it stays silent.

use upl_syntax::diagnostic::render_text;

/// A padlock on a spliced source. `{experiment}`, `{arms}` and `{measures}` are filled in.
fn protocol(source: &str, experiment: &str, arms: &str, measures: &str) -> String {
    format!(
        r#"protocol p
reference hg38
targets {{
  gene GAPDH with code G
}}
table code(id: seq) {{
  G = ["TAGACGTAGTGAGCATGACT"]
}}
conditions hyb(temperature: 45 C, sodium: 75 mM, magnesium: 10 mM, probe: 10 nM)
{experiment}
site = windows({source}, length: 30 nt, parts: [down 15 nt, up 15 nt])
{arms}
oligo padlock = arm_5 + code.id + arm_3
{measures}
emit padlock
"#
    )
}

const SENSE: &str = "part arm_5 = site.up\npart arm_3 = site.down";
const ANTISENSE: &str = "part arm_5 = rc(site.down)\npart arm_3 = rc(site.up)";
const CDNA: &str = "experiment {\n  target cdna\n  hybridize padlock at hyb\n}";

fn codes(src: &str) -> Vec<&'static str> {
    upl_check::analyze(src)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect()
}

fn message(src: &str, code: &str) -> String {
    let a = upl_check::analyze(src);
    a.diagnostics
        .iter()
        .find(|d| d.code == code)
        .unwrap_or_else(|| panic!("no {code}:\n{}", render_text(&a.diagnostics, "p", src)))
        .message
        .clone()
}

fn clean(src: &str) {
    let a = upl_check::analyze(src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        render_text(&a.diagnostics, "p", src)
    );
    assert!(a.protocol.is_some());
}

#[test]
fn cdna_is_legal_on_spliced_sources_only() {
    for source in [
        "mrna(transcripts: mane)",
        "cds(transcripts: mane)",
        "utr(transcripts: mane)",
    ] {
        // No W0017: the source is the template of the cDNA.
        clean(&protocol(source, CDNA, SENSE, ""));
    }
    let genome =
        protocol("genome()", CDNA, SENSE, "").replace("gene GAPDH", "region \"chr1:1-5000\"");
    assert!(codes(&genome).contains(&"E0540"), "{:?}", codes(&genome));
    assert!(message(&genome, "E0540").contains("`genome()` windows are genomic DNA"));
    let literal = protocol("literal()", CDNA, SENSE, "")
        .replace("reference hg38\n", "")
        .replace(
            "gene GAPDH",
            "sequence s = \"ACGTACGTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGGCTAGCTAGGATCC\"",
        );
    assert_eq!(codes(&literal), ["E0540"], "{literal}");
    // Written in a call instead of the block: the same rule, at the word.
    let call = protocol(
        "genome()",
        "",
        SENSE,
        "measure dg = duplex_dg(arm_5, at: hyb, target: cdna)",
    )
    .replace("gene GAPDH", "region \"chr1:1-5000\"");
    assert!(codes(&call).contains(&"E0540"), "{:?}", codes(&call));
    // `target: cdna` in a call of a spliced-source protocol is accepted.
    clean(&protocol(
        "mrna(transcripts: mane)",
        "",
        SENSE,
        "measure dg = duplex_dg(arm_5, at: hyb, target: cdna)",
    ));
}

#[test]
fn target_dna_on_a_spliced_source_points_to_cdna() {
    let src = protocol(
        "mrna(transcripts: mane)",
        "experiment { target dna }",
        SENSE,
        "",
    );
    assert!(message(&src, "W0017").contains("write `target cdna`"));
    // Not the other way round.
    let src = protocol("genome()", "experiment { target rna }", SENSE, "")
        .replace("gene GAPDH", "region \"chr1:1-5000\"");
    assert!(!message(&src, "W0017").contains("cdna"));
}

#[test]
fn the_hybridised_oligo_pairs_with_its_target() {
    let mrna = "mrna(transcripts: mane)";
    let rna = "experiment { hybridize padlock at hyb }";
    let rna_stated = "experiment {\n  target rna\n  hybridize padlock at hyb\n}";
    let fires = |src: String| codes(&src).contains(&"W0023");
    // On RNA (stated, or from the source): sense arms cannot pair.
    assert!(fires(protocol(mrna, rna, SENSE, "")));
    assert!(fires(protocol(mrna, rna_stated, SENSE, "")));
    assert!(!fires(protocol(mrna, rna, ANTISENSE, "")));
    let said = message(&protocol(mrna, rna, SENSE, ""), "W0023");
    assert!(
        said.contains("rc(site)") && said.contains("target cdna"),
        "{said}"
    );
    // On cDNA: the inverse.
    assert!(!fires(protocol(mrna, CDNA, SENSE, "")));
    assert!(fires(protocol(mrna, CDNA, ANTISENSE, "")));
    let said = message(&protocol(mrna, CDNA, ANTISENSE, ""), "W0023");
    assert!(
        said.contains("first-strand cDNA") && said.contains("target rna"),
        "{said}"
    );

    // Silent whenever something is not known.
    // No `experiment` block, or one without `hybridize`.
    assert!(!fires(protocol(mrna, "", SENSE, "")));
    assert!(!fires(protocol(
        mrna,
        "experiment { target rna }",
        SENSE,
        ""
    )));
    // `hybridize probes`: every emitted oligo, none named (what `migrate` writes).
    assert!(!fires(protocol(
        mrna,
        "experiment { hybridize probes at hyb }",
        SENSE,
        ""
    )));
    assert!(!fires(protocol(
        mrna,
        "experiment {\n  target cdna\n  hybridize probes at hyb\n}",
        ANTISENSE,
        ""
    )));
    // Double-stranded DNA: either strand binds.
    assert!(!fires(protocol(
        mrna,
        "experiment {\n  target dna\n  hybridize padlock at hyb\n}",
        SENSE,
        ""
    )));
    let genome =
        protocol("genome()", rna, SENSE, "").replace("gene GAPDH", "region \"chr1:1-5000\"");
    assert!(!fires(genome));
    // A genome window is the + strand, whatever strand the RNA is read from: not judged,
    // also with `target rna` stated (the probe of a transcript on the - strand is `site`).
    let stated = "experiment {\n  target rna\n  hybridize padlock at hyb\n}";
    let genome =
        protocol("genome()", stated, SENSE, "").replace("gene GAPDH", "region \"chr1:1-5000\"");
    assert!(!fires(genome));
    let literal = protocol("literal()", stated, SENSE, "")
        .replace("reference hg38\n", "")
        .replace(
            "gene GAPDH",
            "sequence s = \"ACGTACGTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGGCTAGCTAGGATCC\"",
        );
    assert!(!fires(literal));
    // A literal source without a stated target says nothing about the strand.
    let literal = protocol("literal()", rna, SENSE, "")
        .replace("reference hg38\n", "")
        .replace(
            "gene GAPDH",
            "sequence s = \"ACGTACGTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGGCTAGCTAGGATCC\"",
        );
    assert!(!fires(literal));
    // Pieces of both orientations, or a piece under another function.
    let mixed = "part arm_5 = rc(site.down)\npart arm_3 = site.down";
    assert!(!fires(protocol(mrna, rna, mixed, "")));
    assert!(!fires(protocol(mrna, CDNA, mixed, "")));
    let reversed = "part arm_5 = reverse(site.up)\npart arm_3 = site.down";
    assert!(!fires(protocol(mrna, rna, reversed, "")));
    // An oligo without a piece of the site (a bridge, a readout).
    let none = protocol(
        mrna,
        "experiment { hybridize bridge at hyb }",
        ANTISENSE,
        "",
    )
    .replace(
        "emit padlock",
        "oligo bridge = rc(code.id)\nemit padlock, bridge",
    );
    assert!(!fires(none));
    // A part as the subject is judged like an oligo; a conditional by both branches.
    let part = protocol(mrna, "experiment { hybridize arm_5 at hyb }", SENSE, "");
    assert!(fires(part));
    let branches =
        "part arm_5 = if index > 1 then site.up else rc(site.down)\npart arm_3 = site.down";
    assert!(!fires(protocol(mrna, rna, branches, "")));
}

#[test]
fn thermodynamic_measurements_take_the_probe_side() {
    let mrna = "mrna(transcripts: mane)";
    // On cDNA the sense sequence is the probe: no W0018; the antisense one is warned.
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        "measure dg = duplex_dg(arm_5)\nmeasure on = bound_fraction(site)",
    ));
    let src = protocol(mrna, CDNA, SENSE, "measure dg = duplex_dg(rc(site.up))");
    assert_eq!(codes(&src), ["W0018"]);
    assert!(message(&src, "W0018").contains("a copy of the first-strand cDNA"));
    // An oligo of the protocol that binds the RNA says so in its call.
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        "part rt_primer = rc(site.down)\nmeasure dg = duplex_dg(rt_primer, target: rna)",
    ));
    // On RNA nothing changed.
    let src = protocol(
        mrna,
        "experiment { hybridize probes at hyb }",
        ANTISENSE,
        "measure dg = duplex_dg(site)",
    );
    assert_eq!(codes(&src), ["W0018"]);
    assert!(message(&src, "W0018").contains("sense sequence of the RNA target"));
}

#[test]
fn sequence_searches_keep_their_orientation() {
    let mrna = "mrna(transcripts: mane)";
    let search = |s: &str, strand: &str| {
        format!(
            "measure g = mapped_genes({s}, method: end_to_end, mismatches: 1, strand: {strand})"
        )
    };
    // The transcripts that hold the window are the ones whose cDNA the sense probe binds.
    clean(&protocol(mrna, CDNA, SENSE, &search("site", "sense")));
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        &search("rc(site)", "antisense"),
    ));
    assert_eq!(
        codes(&protocol(mrna, CDNA, SENSE, &search("site", "antisense"))),
        ["W0008"]
    );
    let src = protocol(mrna, CDNA, SENSE, &search("rc(site)", "sense"));
    assert_eq!(codes(&src), ["W0024"]);
    // `both` holds the right orientation too, and a sequence of both orientations is not judged.
    clean(&protocol(mrna, CDNA, SENSE, &search("rc(site)", "both")));
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        &search("rc(site.up) + site.down", "sense"),
    ));
    // Without `target cdna` the search is as before.
    clean(&protocol(mrna, "", ANTISENSE, &search("rc(site)", "sense")));
    clean(&protocol(
        mrna,
        "experiment { hybridize padlock at hyb }",
        ANTISENSE,
        &search("rc(site)", "sense"),
    ));
}

#[test]
fn subjects_from_the_reference_are_cdna() {
    let mrna = "mrna(transcripts: mane)";
    let on = "on: transcript(\"ENST00000229239\", of: GAPDH)";
    // The sense arm against the cDNA of a transcript.
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        &format!("measure m = subject_mismatches(arm_3, {on})"),
    ));
    let src = protocol(
        mrna,
        CDNA,
        SENSE,
        &format!("measure m = subject_mismatches(rc(site.up), {on})"),
    );
    assert_eq!(codes(&src), ["E0550"]);
    assert!(message(&src, "E0550").contains("first-strand cDNA"));
    // A given RNA is an RNA whatever the target: the sense arm is still its copy.
    let src = protocol(
        mrna,
        CDNA,
        SENSE,
        "measure m = subject_mismatches(arm_3, on: rna(\"ACGTACGTACGTACGT\"))",
    );
    assert_eq!(codes(&src), ["E0550"]);
    clean(&protocol(
        mrna,
        CDNA,
        SENSE,
        "measure m = subject_mismatches(arm_3, on: dna(\"ACGTACGTACGTACGT\"))",
    ));
    // `target: rna` in the call reads the transcript as RNA again.
    let src = protocol(
        mrna,
        CDNA,
        SENSE,
        &format!("measure m = subject_mismatches(arm_3, {on}, target: rna)"),
    );
    assert_eq!(codes(&src), ["E0550"]);
}

#[test]
fn the_formatter_keeps_the_block() {
    let src = protocol(
        "mrna(transcripts: mane)",
        CDNA,
        SENSE,
        "measure dg = duplex_dg(arm_5, target: cdna)",
    );
    let once = upl_syntax::format(&src).expect("formats");
    assert!(
        once.contains("experiment {\n  target cdna\n  hybridize padlock at hyb\n}\n"),
        "{once}"
    );
    assert!(once.contains("duplex_dg(arm_5, target: cdna)"), "{once}");
    assert_eq!(upl_syntax::format(&once).expect("formats"), once);
    assert_eq!(codes(&once), codes(&src));
}
