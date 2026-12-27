//! `hybridize` with several names (`upl.md` 18, D105) and the warning of a hybridised oligo
//! of the target's own strand when no oligo is named (`W0023`, D106).

use upl_check::explain;
use upl_syntax::diagnostic::render_text;

/// A split pair on a spliced source. `{experiment}`, `{parts}`, `{rest}` and `{emit}` are
/// filled in.
fn pair(source: &str, experiment: &str, parts: &str, rest: &str, emit: &str) -> String {
    format!(
        r#"protocol p
reference hg38
targets {{
  gene GAPDH with amp B1
}}
table amp(left: seq, right: seq) {{
  B1 = ["GAGGAGGGCAGCAAACGG", "GAAGAGTCTTCCTTTACG"]
}}
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 4 nM, formamide: 30 %)
{experiment}
site = windows({source}, length: 52 nt, parts: [left 25 nt, gap 2 nt, right 25 nt])
{parts}
oligo odd = amp.left + "AA" + odd_binding
oligo even = even_binding + "AA" + amp.right
{rest}
emit {emit}
"#
    )
}

const MRNA: &str = "mrna(transcripts: mane)";
const BOTH_RC: &str = "part odd_binding = rc(site.left)\npart even_binding = rc(site.right)";
const ODD_SENSE: &str = "part odd_binding = site.left\npart even_binding = rc(site.right)";
const EVEN_SENSE: &str = "part odd_binding = rc(site.left)\npart even_binding = site.right";
const BOTH_SENSE: &str = "part odd_binding = site.left\npart even_binding = site.right";

fn analysis(src: &str) -> upl_check::Analysis {
    upl_check::analyze(src)
}

fn codes(src: &str) -> Vec<&'static str> {
    analysis(src).diagnostics.iter().map(|d| d.code).collect()
}

/// The text under the primary span of every diagnostic with `code`.
fn spans(src: &str, code: &str) -> Vec<String> {
    analysis(src)
        .diagnostics
        .iter()
        .filter(|d| d.code == code)
        .map(|d| src[d.span.start..d.span.end].to_string())
        .collect()
}

fn messages(src: &str, code: &str) -> Vec<String> {
    analysis(src)
        .diagnostics
        .iter()
        .filter(|d| d.code == code)
        .map(|d| d.message.clone())
        .collect()
}

fn clean(src: &str) {
    let a = analysis(src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        render_text(&a.diagnostics, "p", src)
    );
    assert!(a.protocol.is_some());
}

const NAMED: &str = "experiment { hybridize odd, even at hyb }";

#[test]
fn each_named_oligo_is_judged() {
    clean(&pair(MRNA, NAMED, BOTH_RC, "", "odd, even"));
    // One half without its `rc`: that half, at its name in the line.
    let src = pair(MRNA, NAMED, ODD_SENSE, "", "odd, even");
    assert_eq!(codes(&src), ["W0023"]);
    assert_eq!(spans(&src, "W0023"), ["odd"]);
    let src = pair(MRNA, NAMED, EVEN_SENSE, "", "odd, even");
    assert_eq!(spans(&src, "W0023"), ["even"]);
    // Both: one warning each, in the order written.
    let src = pair(MRNA, NAMED, BOTH_SENSE, "", "odd, even");
    assert_eq!(spans(&src, "W0023"), ["odd", "even"]);
    // With one name only that one is judged, as before.
    let one = "experiment { hybridize odd at hyb }";
    let src = pair(MRNA, one, EVEN_SENSE, "", "odd, even");
    assert_eq!(codes(&src), [] as [&str; 0]);
    // On cDNA the rule is inverted for each name.
    let cdna = "experiment {\n  target cdna\n  hybridize odd, even at hyb\n}";
    clean(&pair(MRNA, cdna, BOTH_SENSE, "", "odd, even"));
    let src = pair(MRNA, cdna, ODD_SENSE, "", "odd, even");
    assert_eq!(spans(&src, "W0023"), ["even"]);
    // Parts are names too.
    let parts = "experiment { hybridize odd_binding, even_binding at hyb }";
    let src = pair(MRNA, parts, EVEN_SENSE, "", "odd, even");
    assert_eq!(spans(&src, "W0023"), ["even_binding"]);
}

#[test]
fn the_names_are_resolved_one_by_one() {
    // An unknown name and a name of the wrong kind are both reported.
    let src = pair(
        MRNA,
        "experiment { hybridize odd, evn, amp at hyb }",
        BOTH_RC,
        "",
        "odd, even",
    );
    let found = codes(&src);
    assert_eq!(found, ["E0300", "E0311"]);
    // A line that does not resolve is not replaced by the rule for a set without a name.
    let src = pair(
        MRNA,
        "experiment { hybridize odd, evn at hyb }",
        BOTH_SENSE,
        "",
        "odd, even",
    );
    assert_eq!(codes(&src), ["E0300"]);
    // A name twice, and `probes` next to a name.
    let src = pair(
        MRNA,
        "experiment { hybridize odd, even, odd at hyb }",
        BOTH_RC,
        "",
        "odd, even",
    );
    assert_eq!(codes(&src), ["E0541"]);
    assert!(messages(&src, "E0541")[0].contains("named twice"));
    let src = pair(
        MRNA,
        "experiment { hybridize probes, odd at hyb }",
        BOTH_RC,
        "",
        "odd, even",
    );
    assert_eq!(codes(&src), ["E0541"]);
    assert!(messages(&src, "E0541")[0].contains("written alone"));
    // A second `hybridize` line is still `E0530`: the names share one line and one
    // `conditions`.
    let src = pair(
        MRNA,
        "experiment { hybridize odd at hyb hybridize even at hyb }",
        BOTH_RC,
        "",
        "odd, even",
    );
    assert_eq!(codes(&src), ["E0530"]);
}

#[test]
fn the_syntax_is_a_comma_list_before_at() {
    for bad in [
        "experiment { hybridize odd even at hyb }",
        "experiment { hybridize odd, at hyb }",
        "experiment { hybridize [odd, even] at hyb }",
    ] {
        let src = pair(MRNA, bad, BOTH_RC, "", "odd, even");
        assert!(codes(&src).iter().any(|c| c.starts_with("E00")), "{bad}");
    }
    // The formatter writes the list on the line, and what it writes is stable.
    let src = pair(
        MRNA,
        "experiment { hybridize odd ,even at hyb }",
        BOTH_RC,
        "",
        "odd, even",
    );
    let once = upl_syntax::format(&src).expect("formats");
    assert!(
        once.contains("experiment {\n  hybridize odd, even at hyb\n}\n"),
        "{once}"
    );
    assert_eq!(upl_syntax::format(&once).expect("formats"), once);
    assert_eq!(codes(&once), codes(&src));
}

/// The arguments of the thermodynamic calls that the block supplies: `at:` is the one
/// `conditions` of the line whatever the number of names, `oligos:` of `dimer_limit` is
/// every name.
#[test]
fn the_block_supplies_the_same_arguments_for_several_names() {
    let rest = "measure hp = hairpin_dg(odd)\nmeasure on = bound_fraction(odd_binding)\n\
                select {\n  dimer_limit()\n}";
    let text = |experiment: &str| {
        let src = pair(MRNA, experiment, BOTH_RC, rest, "odd, even");
        let a = analysis(&src);
        assert!(
            a.diagnostics.is_empty(),
            "{}",
            render_text(&a.diagnostics, "p", &src)
        );
        explain::to_text(&a.protocol.expect("checks"))
    };
    let several = text(NAMED);
    assert!(
        several.contains("oligos: [odd, even]    [from experiment"),
        "{several}"
    );
    assert!(several.contains("at: hyb    [from experiment"), "{several}");
    // One name: what it was.
    let one = text("experiment { hybridize odd at hyb }");
    assert!(one.contains("oligos: [odd]    [from experiment"), "{one}");
    // `probes`: every emitted oligo; here the same list as naming both.
    let probes = text("experiment { hybridize probes at hyb }");
    assert_eq!(probes, several);
}

#[test]
fn explain_lists_the_names_of_a_cdna_protocol() {
    let cdna = "experiment {\n  target cdna\n  hybridize odd, even at hyb\n}";
    let src = pair(MRNA, cdna, BOTH_SENSE, "", "odd, even");
    let p = analysis(&src).protocol.expect("checks");
    assert!(
        explain::to_text(&p).contains("    hybridize: odd, even at hyb    [written]\n"),
        "{}",
        explain::to_text(&p)
    );
    let json = explain::to_json(&p);
    assert_eq!(
        json["experiment"]["hybridize"],
        serde_json::json!({ "subjects": ["odd", "even"], "at": "hyb" })
    );
    // One name keeps the key it had.
    let one = cdna.replace("odd, even", "odd");
    let p = analysis(&pair(MRNA, &one, BOTH_SENSE, "", "odd, even"))
        .protocol
        .expect("checks");
    assert_eq!(
        explain::to_json(&p)["experiment"]["hybridize"],
        serde_json::json!({ "subject": "odd", "at": "hyb" })
    );
}

/// One oligo built from the whole window.
fn single(source: &str, experiment: &str, probe: &str, rest: &str) -> String {
    pair(source, experiment, BOTH_RC, "", "probe")
        .replace(
            "oligo odd =",
            &format!("oligo probe = {probe}\n{rest}\noligo odd ="),
        )
        .replace("part odd_binding = rc(site.left)\n", "")
        .replace("part even_binding = rc(site.right)\n", "")
        .replace("oligo odd = amp.left + \"AA\" + odd_binding\n", "")
        .replace("oligo even = even_binding + \"AA\" + amp.right\n", "")
}

#[test]
fn without_a_name_a_set_of_copies_of_the_rna_is_warned() {
    let fires = |src: &str| codes(src).contains(&"W0023");
    // No block: the target type is inferred from the source, and the message says so.
    let src = single(MRNA, "", "site + amp.left", "");
    assert_eq!(codes(&src), ["W0023"]);
    assert_eq!(spans(&src, "W0023"), ["probe"]);
    let said = &messages(&src, "W0023")[0];
    assert!(
        said.contains("inferred from the site source `mrna()`")
            && said.contains("rc(site)")
            && said.contains("state `target cdna` in `experiment`"),
        "{said}"
    );
    clean(&single(MRNA, "", "rc(site) + amp.left", ""));
    // `hybridize probes`, a block with nothing but `target rna`, and the other spliced sources.
    let probes = "experiment { hybridize probes at hyb }";
    assert!(fires(&single(MRNA, probes, "site", "")));
    let stated = single(MRNA, "experiment { target rna }", "site", "");
    assert!(messages(&stated, "W0023")[0].contains("`experiment` states `target rna`"));
    assert!(fires(&single("cds(transcripts: mane)", "", "site", "")));
    assert!(fires(&single("utr(transcripts: mane)", "", "site", "")));
    // Through a part, a slice and a site part: still one piece in sense.
    assert!(fires(&single(
        MRNA,
        "",
        "binding",
        "part binding = site[1 .. 30]"
    )));
    assert!(fires(&single(MRNA, "", "site.left + amp.left", "")));
    // Both halves of a pair in sense: each is reported.
    let src = pair(MRNA, "", BOTH_SENSE, "", "odd, even");
    assert_eq!(spans(&src, "W0023"), ["odd", "even"]);
    // An emitted oligo without a piece of the site does not count either way.
    let src = pair(
        MRNA,
        "",
        BOTH_SENSE,
        "oligo bridge = rc(amp.left)",
        "odd, even, bridge",
    );
    assert_eq!(spans(&src, "W0023"), ["odd", "even"]);
}

#[test]
fn without_a_name_nothing_uncertain_is_warned() {
    let silent = |src: &str| {
        assert!(
            !codes(src).contains(&"W0023"),
            "{}",
            render_text(&analysis(src).diagnostics, "p", src)
        )
    };
    // A set with a reverse complement: a primer for the RNA next to an oligo for its cDNA.
    silent(&pair(MRNA, "", ODD_SENSE, "", "odd, even"));
    silent(&pair(MRNA, "", EVEN_SENSE, "", "odd, even"));
    // Two pieces of the site in one oligo: the arms of a padlock for cDNA.
    silent(&single(MRNA, "", "site.right + amp.left + site.left", ""));
    silent(&single(
        MRNA,
        "",
        "site[27 .. 52] + amp.left + site[1 .. 26]",
        "",
    ));
    silent(&single(
        MRNA,
        "experiment { hybridize probes at hyb }",
        "site.right + amp.left + site.left",
        "",
    ));
    // Pieces of both orientations, or a piece under another function.
    silent(&single(MRNA, "", "site.left + rc(site.right)", ""));
    silent(&single(MRNA, "", "reverse(site)", ""));
    // The target is not RNA, or not known to be the sense of the window.
    silent(&single(MRNA, "experiment { target cdna }", "site", ""));
    silent(&single(MRNA, "experiment { target dna }", "site", ""));
    let cdna = "experiment {\n  target cdna\n  hybridize probes at hyb\n}";
    silent(&single(MRNA, cdna, "rc(site)", ""));
    silent(&single("genome()", "", "site", "").replace("gene GAPDH", "region \"chr1:1-5000\""));
    silent(
        &single("literal()", "", "site", "")
            .replace("reference hg38\n", "")
            .replace(
                "gene GAPDH",
                "sequence s = \"ACGTACGTAGCTAGCTAGGATCGATCGATGCTAGCTAGCTAGGCTAGCTAGGATCCACGTACGT\"",
            ),
    );
    // A measurement that says cDNA or DNA in its call.
    silent(&single(
        MRNA,
        "",
        "site",
        "measure dg = duplex_dg(site, at: hyb, target: cdna)",
    ));
    silent(&single(
        MRNA,
        "",
        "site",
        "measure dg = duplex_dg(site, at: hyb, target: dna)",
    ));
    // A name in `hybridize`: only what is named is judged.
    let named = "experiment { hybridize even at hyb }";
    silent(&pair(MRNA, named, ODD_SENSE, "", "odd, even"));
}

/// Every `.upl` file under `dir`, with its path relative to `compiler/`.
fn upl_files(dir: &std::path::Path, out: &mut Vec<(String, String)>) {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    for entry in std::fs::read_dir(dir).unwrap().flatten() {
        let path = entry.path();
        if path.is_dir() {
            upl_files(&path, out);
        } else if path.extension().is_some_and(|e| e == "upl") {
            let label = path
                .strip_prefix(&root)
                .unwrap()
                .to_string_lossy()
                .replace('\\', "/");
            out.push((label, std::fs::read_to_string(&path).unwrap()));
        }
    }
}

fn bundled() -> Vec<(String, String)> {
    let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut out = Vec::new();
    for dir in ["examples", "skill", "stdlib"] {
        upl_files(&root.join(dir), &mut out);
    }
    out.sort();
    assert!(out.len() >= 30, "{} files", out.len());
    out
}

#[test]
fn no_bundled_protocol_is_warned() {
    for (label, src) in bundled() {
        assert!(!codes(&src).contains(&"W0023"), "{label}");
    }
}

/// The measure of what the warning sees (D106, D107): in every bundled example and skill
/// template, each `rc(site...)` is replaced by its argument, one at a time, and the file is
/// checked. The removals that stay unreported are listed, with the reason.
#[test]
fn a_missing_rc_in_a_bundled_protocol_is_reported() {
    // A `literal()` source: the window is a given sequence, not known to be the sense of
    // an RNA, so nothing is judged.
    const LITERAL: &[&str] = &[
        // The probe, and the measurement of its binding part.
        "examples/amplifier_complex.upl",
        "examples/amplifier_complex.upl",
        "examples/base_panel_keepout.upl",
        "examples/design_oligos.upl",
        "examples/encoding/orthogonal.upl",
        "examples/import_demo.upl",
        // The probe, and the two measurements of its binding part.
        "examples/lna_probes.upl",
        "examples/lna_probes.upl",
        "examples/lna_probes.upl",
        "examples/modified_probes.upl",
        "examples/soft_score.upl",
        // Two oligos, one removal each.
        "examples/stem_pairs.upl",
        "examples/stem_pairs.upl",
        "examples/template_demo.upl",
        // Two arms; the complex of the example reports the removal itself (`E0582`).
        "examples/three_way_junction.upl",
        "examples/three_way_junction.upl",
    ];
    // One arm of an oligo with two pieces of the site: the oligo then holds both
    // orientations and is not judged.
    const ONE_ARM_OF_TWO: &[&str] = &[
        "examples/double_hyb_rca.upl: circle_probe_part1",
        "examples/double_hyb_rca.upl: circle_probe_part3",
        "examples/isoform_padlock.upl: arm_5",
        "examples/isoform_padlock.upl: arm_3",
        "examples/junction_groups.upl: arm_5",
        "examples/junction_groups.upl: arm_3",
        "examples/mipseq.upl: padlock_arm_5",
        "examples/mipseq.upl: padlock_arm_3",
        "skill/u-probe-upl/templates/double_hyb_rca.upl: circle_probe_part1",
        "skill/u-probe-upl/templates/double_hyb_rca.upl: circle_probe_part3",
        "skill/u-probe-upl/templates/mipseq.upl: padlock_arm_5",
        "skill/u-probe-upl/templates/mipseq.upl: padlock_arm_3",
    ];
    let (mut removals, mut reported, mut missed) = (0, 0, Vec::new());
    for (label, src) in bundled() {
        let mut offset = 0;
        for line in src.split_inclusive('\n') {
            let start = offset;
            offset += line.len();
            let code = line.split("//").next().unwrap();
            let Some(at) = code.find("rc(site") else {
                continue;
            };
            assert_eq!(code.matches("rc(site").count(), 1, "{label}: {line}");
            let open = at + "rc".len();
            let mut depth = 0;
            let close = code[open..]
                .char_indices()
                .find_map(|(i, c)| {
                    depth += i32::from(c == '(') - i32::from(c == ')');
                    (depth == 0).then_some(open + i)
                })
                .unwrap();
            let mutated = format!(
                "{}{}{}{}{}",
                &src[..start],
                &code[..at],
                &code[open + 1..close],
                &line[close + 1..],
                &src[offset..]
            );
            removals += 1;
            let name = code.split_whitespace().nth(1).unwrap_or("");
            if codes(&mutated).contains(&"W0023") {
                reported += 1;
            } else if LITERAL.contains(&label.as_str()) {
                missed.push(label.clone());
            } else {
                missed.push(format!("{label}: {name}"));
            }
        }
    }
    let mut expected: Vec<String> = LITERAL
        .iter()
        .chain(ONE_ARM_OF_TWO)
        .map(|s| s.to_string())
        .collect();
    expected.sort();
    missed.sort();
    assert_eq!(missed, expected);
    assert_eq!((removals, reported), (54, 26));
}
