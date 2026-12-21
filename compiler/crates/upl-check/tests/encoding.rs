//! Codebooks, imaging plans and components in the language (`spec/encoding.md`, phase B): the
//! lowering to tables, a negative case for every encoding code, and determinism.

use upl_check::encoding::{codes, Assign};

const READOUTS: &str = r#"table ro(probe: readout) {
  r1 = ["ATCCTCCTTCAATACATCCC"]
  r2 = ["ACACTACCACCATTTCCTAT"]
  r3 = ["ACTCCACTACTACTCACTCT"]
  r4 = ["ACCCTCTAACTTCCATCACA"]
  r5 = ["ACCACAACCCATTCCTTTCA"]
  r6 = ["TTTCTACCACTAATCAACCC"]
} from "Moffitt 2016, SI Table S1"
"#;

/// Two literal targets, a 6-bit weight-2 code over six readouts, two colours.
fn base() -> String {
    format!(
        r#"protocol p
targets {{
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC"
  sequence b = "TTGACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC"
}}
{READOUTS}
codebook code(binary(bits: 6, weight: 2, distance: 2), readouts: ro) from "test"
imaging plan(rounds: 3, channels: ["Cy5", "Cy3"], map: sequential)
experiment {{
  image code with plan
}}
site = windows(literal(), length: 30 nt)
oligo probe = rc(site) + rc(code.readout(index))
emit probe
"#
    )
}

fn codes_of(src: &str) -> Vec<&'static str> {
    upl_check::analyze(src)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect()
}

fn expect(src: &str, code: &str) -> upl_check::Analysis {
    let a = upl_check::analyze(src);
    assert!(
        a.diagnostics.iter().any(|d| d.code == code),
        "expected {code}: {}",
        upl_syntax::diagnostic::render_text(&a.diagnostics, "test.upl", src)
    );
    a
}

#[test]
fn a_codebook_lowers_to_a_bound_table() {
    let src = base();
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        upl_syntax::diagnostic::render_text(&a.diagnostics, "t", &src)
    );
    let p = a.protocol.unwrap();
    // `ro` is read by the codebook only: it is not part of the design.
    assert_eq!(
        p.tables.iter().map(|t| t.name.as_str()).collect::<Vec<_>>(),
        ["code"]
    );
    let table = &p.tables[0];
    assert_eq!(table.columns[0].name, "readouts");
    assert_eq!(table.columns[0].count, Some(2));
    // Declaration order: a takes the first word (bits 1, 2), b the second (bits 1, 3).
    let cb = a.encoding.as_ref().unwrap().codebook.as_ref().unwrap();
    assert_eq!(cb.word_string(cb.targets[0].word), "110000");
    assert_eq!(cb.word_string(cb.targets[1].word), "101000");
    assert_eq!(cb.assign, Assign::Declaration);
    assert_eq!(cb.blanks.len(), cb.code.len() - 2);
    assert!(p.targets.iter().all(|t| t.bindings.len() == 1));
    let probe = p.sequences.iter().find(|s| s.name == "probe").unwrap();
    assert!(probe.index_dependent);
    // The imaging plan: two bits per round.
    let im = cb.imaging.as_ref().unwrap();
    assert_eq!(im.map.map[2], Some((2, 1)));
    assert_eq!(im.channels, ["Cy5", "Cy3"]);
}

#[test]
fn explain_and_format_of_the_new_syntax() {
    let src = base();
    let formatted = upl_syntax::format(&src).unwrap();
    assert!(formatted.contains(
        "codebook code(binary(bits: 6, weight: 2, distance: 2), readouts: ro) from \"test\""
    ));
    assert!(formatted.contains("image code with plan"));
    assert!(formatted.contains("table ro(probe: readout)"));
    assert_eq!(upl_syntax::format(&formatted).unwrap(), formatted);
    let with_amplify = src.replace(
        "  image code with plan\n",
        "  image code with plan\n  amplify ro\n",
    );
    let f = upl_syntax::format(&with_amplify).unwrap();
    assert!(f.contains("  amplify ro\n"), "{f}");
    let not_encoded = src.replace("  sequence b = \"TTG", "  sequence c = \"TTG");
    let n = not_encoded.replacen("TAGCATCGAC\"\n}", "TAGCATCGAC\" not encoded\n}", 1);
    let f = upl_syntax::format(&n).unwrap();
    assert!(f.contains("not encoded"), "{f}");
    // Explicit form keeps the encoding declarations and checks again.
    let explicit = upl_check::format_explicit(&src).unwrap();
    assert!(explicit.contains("codebook code("));
    assert!(upl_check::analyze(&explicit).diagnostics.is_empty());
}

#[test]
fn not_encoded_targets_take_no_word() {
    let src = base()
        .replace(
            "oligo probe = rc(site) + rc(code.readout(index))",
            "oligo probe = rc(site)",
        )
        .replacen("CATCGAC\"\n}", "CATCGAC\" not encoded\n}", 1);
    let a = upl_check::analyze(&src);
    let cb = a.encoding.as_ref().unwrap().codebook.clone().unwrap();
    assert_eq!(cb.targets.len(), 1);
    assert_eq!(cb.targets[0].name, "a");
}

#[test]
fn the_standard_library_imports_without_files() {
    let src = base()
        .replace(READOUTS, "")
        .replace(
            "protocol p\n",
            "protocol p\nimport merfish_moffitt2016 from \"std:encoding\"\n",
        )
        .replace("readouts: ro", "readouts: merfish_moffitt2016");
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        upl_syntax::diagnostic::render_text(&a.diagnostics, "t", &src)
    );
    let cb = a.encoding.as_ref().unwrap().codebook.clone().unwrap();
    assert_eq!(cb.readouts[0].name, "RS0015");
    assert_eq!(cb.readouts_table.as_deref(), Some("merfish_moffitt2016"));
    assert_eq!(a.imports.names[0].file, "std:encoding");
    assert_eq!(a.imports.files[0].sha256, upl_check::encoding::std_sha256());
    // The generated library is itself a valid library.
    let lib = upl_check::analyze(&upl_check::encoding::std_library());
    assert!(lib.library);
    assert!(
        !lib.has_errors(),
        "{:?}",
        lib.diagnostics
            .iter()
            .map(|d| &d.message)
            .collect::<Vec<_>>()
    );
}

#[test]
fn seeded_and_channels_deal_and_shuffle_deterministically() {
    let src = base().replace("readouts: ro)", "readouts: ro, assign: seeded(7))");
    let a = upl_check::analyze(&src).encoding.unwrap().codebook.unwrap();
    let b = upl_check::analyze(&src).encoding.unwrap().codebook.unwrap();
    assert_eq!(a, b);
    assert_eq!(a.assign, Assign::Seeded(7));
    // Two channels of a 3-bit weight-1 code over the six readouts, channel-major.
    let src = base()
        .replace(
            "binary(bits: 6, weight: 2, distance: 2), readouts: ro",
            "binary(bits: 3, weight: 1, distance: 2), readouts: ro, channels: 2",
        )
        .replace("map: sequential", "map: sequential, rounds: 3")
        .replace("imaging plan(rounds: 3, ", "imaging plan(");
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        upl_syntax::diagnostic::render_text(&a.diagnostics, "t", &src)
    );
    let cb = a.encoding.unwrap().codebook.unwrap();
    assert_eq!(
        cb.targets.iter().map(|t| t.channel).collect::<Vec<_>>(),
        [0, 1]
    );
    // Target b, in channel 2, reads readout 4 (the first slot of channel 2).
    assert_eq!(cb.global_slots(1, cb.targets[1].word), [3]);
    let im = cb.imaging.unwrap();
    assert_eq!(im.map.map[3], Some((1, 2)));
}

#[test]
fn balanced_assignment_is_applied_by_rebalance() {
    let src = base()
        .replace(
            "readouts: ro)",
            "readouts: ro, assign: balanced(cells))",
        )
        .replace(
            "site = windows",
            "sample cells(file: \"x.tsv\", ids: [\"gene\"], value: \"TPM\", min_value: 0)\nsite = windows",
        )
        .replace("map: sequential)", "map: sequential, max_spots: 50)");
    let mut a = upl_check::analyze(&src);
    // The sample named by `balanced` is used: no W0004.
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        upl_syntax::diagnostic::render_text(&a.diagnostics, "t", &src)
    );
    let mut cb = a.encoding.as_mut().unwrap().codebook.clone().unwrap();
    assert_eq!(
        cb.assign,
        Assign::Balanced {
            sample: "cells".into(),
            applied: false
        }
    );
    let found = cb.rebalance(&[1000.0, 1.0], a.protocol.as_mut());
    // The two targets share no bit after balancing, and the table follows the new words.
    let (wa, wb) = (cb.targets[0].word, cb.targets[1].word);
    assert!(cb.code.words[wa]
        .iter()
        .all(|s| !cb.code.words[wb].contains(s)));
    let p = a.protocol.unwrap();
    let row = &p.tables[0].rows[0];
    let first = cb.readouts[cb.code.words[wa][0] as usize].sequence.clone();
    assert_eq!(
        row.cells[0],
        upl_check::hir::Cell::List(vec![
            upl_check::hir::Cell::Seq(first),
            upl_check::hir::Cell::Seq(cb.readouts[cb.code.words[wa][1] as usize].sequence.clone()),
        ])
    );
    let codes: Vec<&str> = found.iter().map(|d| d.code).collect();
    assert_eq!(codes, [codes::LOAD, codes::DENSITY], "{found:?}");
    assert_eq!(cb.spots_per_round().unwrap().len(), 3);
    assert!(cb.objective.is_some());
}

#[test]
fn under_probed_targets() {
    let src = base().replace("readouts: ro)", "readouts: ro, min_probes: 3)");
    let cb = upl_check::analyze(&src).encoding.unwrap().codebook.unwrap();
    let probes = [("a".to_string(), 5usize), ("b".to_string(), 2)]
        .into_iter()
        .collect();
    assert_eq!(cb.under_probed(&probes), [("b".to_string(), 2, 3)]);
}

// ---------------------------------------------------------------------------------------------
// One negative case per code

struct Case {
    code: &'static str,
    src: fn() -> String,
}

fn hcr_table(from: &str) -> String {
    format!(
        r#"table amp(odd: hcr_initiator, spacer_odd: seq, spacer_even: seq, even: hcr_initiator) shared {{
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
  B2 = ["CCTCGTAAATCCTCATCA", "AA", "AA", "ATCATCCAGTAAACCGCC"]
}}{from}
"#
    )
}

fn hcr_protocol(oligo: &str, from: &str, plan: &str) -> String {
    format!(
        r#"protocol p
targets {{
  sequence a = "ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC" with amp B1
  sequence b = "TTGACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC" with amp B2
}}
{}
imaging three(rounds: 1, channels: ["488", "546"], map: {plan})
experiment {{
  image amp with three
}}
site = windows(literal(), length: 30 nt)
{oligo}
"#,
        hcr_table(from)
    )
}

fn generated(args: &str) -> String {
    base().replace(
        READOUTS,
        &format!("table ro = orthogonal({args}) as readout\n"),
    )
}

const CASES: &[Case] = &[
    Case {
        code: codes::ORTHO_ARG,
        src: || generated("oops: 2"),
    },
    Case {
        code: codes::ORTHO_TYPE,
        src: || generated("count: 6, length: 20"),
    },
    Case {
        code: codes::ORTHO_SPACE,
        src: || generated("count: 6, length: 1 nt, k: 1"),
    },
    Case {
        code: codes::ORTHO_ALPHABET,
        src: || generated("count: 6, length: 20 nt, alphabet: \"AN\""),
    },
    Case {
        code: codes::ORTHO_CYCLE,
        src: || generated("count: 6, length: 20 nt, avoid: [ro]"),
    },
    Case {
        code: codes::DISTANCE,
        src: || {
            base()
                .replace(
                    "codebook code(binary(bits: 6, weight: 2, distance: 2), readouts: ro)",
                    "table words(bits: int[6]) {\n  a = [[1,1,0,0,0,0]]\n  b = [[1,0,1,0,0,0]]\n} from \"test\"\ncodebook code(words: words, distance: 4, readouts: ro)",
                )
        },
    },
    Case {
        code: codes::CHANNEL_CONFLICT,
        src: || {
            hcr_protocol(
                "oligo probe = amp.odd + rc(site) + amp.even\nemit probe",
                " from \"test\"",
                "{B1: [1, 1], B2: [1, 1]}",
            )
        },
    },
    Case {
        code: codes::UNIMAGED,
        src: || {
            hcr_protocol(
                "oligo probe = amp.odd + rc(site) + amp.even\nemit probe",
                " from \"test\"",
                "{B1: [1, 1]}",
            )
        },
    },
    Case {
        code: codes::OUT_OF_PLAN,
        src: || base().replace("rounds: 3,", "rounds: 2,"),
    },
    Case {
        code: codes::NOT_ORTHOGONAL,
        src: || {
            base().replace(
                "r3 = [\"ACTCCACTACTACTCACTCT\"]",
                "r3 = [\"ACACTACCACCATTTCCTAT\"]",
            )
        },
    },
    Case {
        code: codes::PAIRING,
        src: || {
            hcr_protocol(
                "oligo probe = amp.odd + rc(site)\nemit probe",
                " from \"test\"",
                "{B1: [1, 1], B2: [1, 2]}",
            )
        },
    },
    Case {
        code: codes::PLACEHOLDER,
        src: || {
            // SABER is the library's placeholder since the HCR hairpins were transcribed.
            "protocol p\nimport saber from \"std:encoding\"\ntargets {\n  sequence a = \"ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC\" with saber TODO\n}\nexperiment {\n  amplify saber\n}\nsite = windows(literal(), length: 30 nt)\noligo probe = rc(site) + \"TTT\" + saber.primer\nemit probe\n".to_string()
        },
    },
    Case {
        code: codes::CODE,
        src: || {
            base().replace("binary(bits: 6, weight: 2, distance: 2)", "binary(bits: 4, weight: 2, distance: 4)")
            .replacen("}\ntable ro", "  sequence c = \"GGGACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC\"\n}\ntable ro", 1)
        },
    },
    Case {
        code: codes::READOUTS,
        src: || base().replace("rc(code.readout(index))", "rc(other.readout(index))"),
    },
    Case {
        code: codes::NO_SOURCE,
        src: || base().replace("} from \"Moffitt 2016, SI Table S1\"", "}"),
    },
    Case {
        code: codes::NOTICE,
        src: || {
            hcr_protocol(
                "oligo probe = amp.odd + rc(site) + amp.even\nemit probe",
                " from \"test\"",
                "{B1: [1, 1], B2: [1, 2]}",
            )
        },
    },
];

#[test]
fn every_static_code_has_a_case() {
    // W0851 and W0852 need a sample (balanced_assignment_is_applied_by_rebalance), W0853 a
    // design, W0610 and W0611 a reference: tested with `run`
    // (`uprobe-cli/tests/encoding_reference.rs`, `accept_reference_hits.rs`).
    let after_check = [
        codes::LOAD,
        codes::DENSITY,
        codes::UNDER_PROBED,
        codes::REFERENCE_HIT,
        codes::ACCEPTED_NO_HIT,
    ];
    for (code, title) in codes::ALL {
        assert!(!title.is_empty());
        assert!(
            after_check.contains(code) || CASES.iter().any(|c| c.code == *code),
            "no negative test for {code}"
        );
    }
    for case in CASES {
        let src = (case.src)();
        expect(&src, case.code);
    }
}

#[test]
fn every_encoding_code_is_documented() {
    let doc = std::fs::read_to_string(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../spec/diagnostics.md"),
    )
    .unwrap();
    for (code, _) in codes::ALL {
        assert!(
            doc.contains(&format!("| `{code}` |")),
            "{code} is not in diagnostics.md"
        );
        assert!(
            !upl_check::codes::ALL.iter().any(|(c, _)| c == code),
            "{code} is defined twice"
        );
    }
}

#[test]
fn more_negative_cases() {
    // A readouts table with fewer rows than slots.
    let src = base().replace("  r6 = [\"TTTCTACCACTAATCAACCC\"]\n", "");
    expect(&src, codes::READOUTS);
    // `code.readout` of a codebook without readouts.
    let src = base().replace(", readouts: ro)", ")");
    expect(&src, codes::READOUTS);
    // A code that cannot be built.
    let src = base().replace("bits: 6, weight: 2", "bits: 6, weight: 9");
    expect(&src, codes::CODE);
    // Words of unequal weight.
    let src = base().replace(
        "codebook code(binary(bits: 6, weight: 2, distance: 2), readouts: ro)",
        "table words(bits: int[6]) {\n  a = [[1,1,0,0,0,0]]\n  b = [[1,1,1,0,0,0]]\n} from \"test\"\ncodebook code(words: words, distance: 2, readouts: ro)",
    );
    expect(&src, codes::DISTANCE);
    // An HCR half whose hairpins the table declares but the experiment does not add.
    let src = "protocol p\nimport hcr from \"std:encoding\"\ntargets {\n  sequence a = \"ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC\" with hcr B1\n}\nsite = windows(literal(), length: 30 nt)\noligo probe_odd = hcr.odd + rc(site)\noligo probe_even = rc(site) + hcr.even\nemit probe_odd, probe_even\n";
    let a = expect(src, codes::PAIRING);
    assert!(a
        .diagnostics
        .iter()
        .any(|d| d.message.contains("amplify hcr")));
    // Imaging a name that is neither the codebook nor a table; a second image of it.
    expect(
        &base().replace("image code with plan", "image nothing with plan"),
        "E0300",
    );
    expect(
        &base().replace(
            "image code with plan",
            "image code with plan\n  image code with plan",
        ),
        "E0530",
    );
    // A codebook named as a table.
    expect(&base().replace("codebook code(", "codebook ro("), "E0100");
    // Two codebooks.
    let two = base().replace(
        "imaging plan",
        "codebook other(binary(bits: 6, weight: 2, distance: 2), readouts: ro) from \"t\"\nimaging plan",
    );
    assert!(
        codes_of(&two).contains(&"E0105") || codes_of(&two).iter().any(|c| c.starts_with("E00")),
        "{:?}",
        codes_of(&two)
    );
}

#[test]
fn syntax_errors_of_the_new_constructs() {
    let parse = |s: &str| upl_syntax::parse(s).diagnostics;
    let bad_column = base().replace("ro(probe: readout)", "ro(probe: readoutt)");
    assert!(!parse(&bad_column).is_empty());
    let bad_image = base().replace("image code with plan", "image code plan");
    assert!(!parse(&bad_image).is_empty());
    let bad_amplify = base().replace("image code with plan", "amplify");
    assert!(!parse(&bad_amplify).is_empty());
}

#[test]
fn generated_options_and_dependencies() {
    expect(&generated("count: 1, count: 2"), codes::ORTHO_ARG);
    expect(
        &generated("count: 6, length: 20 nt, gc: 40 .. 60"),
        codes::ORTHO_TYPE,
    );
    let a = expect(&generated("count: 6, length: 1 nt"), codes::ORTHO_SPACE);
    assert!(a
        .diagnostics
        .iter()
        .any(|d| d.message.contains("found 2 of 6")));
    let src=generated("preset: pcr, length: 12 nt, count: 6, alphabet: \"ACT\", gc: 0 .. 1, forbid: [\"AAA\"], avoid: [prior, lab], rc_free: false, seed: 4");
    let src=format!("{src}\ntable prior = orthogonal(preset: sequencing, count: 3) as readout\ntable lab(probe: seq) {{ r = [\"ACTACTACTACT\"] }}\n");
    let a = upl_check::analyze(&src);
    assert!(!a.has_errors(), "{:?}", a.diagnostics);
    let enc = a.encoding.unwrap();
    assert_eq!(enc.generated.len(), 2);
    let g = &enc.generated[1];
    assert_eq!(g.name, "ro");
    assert_eq!(g.arguments["length"], 12);
    assert!(!enc.auxiliary.is_empty());
    for row in g.tsv.lines().skip(1) {
        let s = row.split_once('\t').unwrap().1;
        assert_eq!(s.len(), 12);
        assert!(!s.contains('G') && !s.contains("AAA"));
        for w in s.as_bytes().windows(g.resolved_k) {
            let w = std::str::from_utf8(w).unwrap();
            assert!(!enc.generated[0].tsv.contains(w) && !"ACTACTACTACT".contains(w));
        }
    }
    expect(
        &src.replace("preset: sequencing", "avoid: [ro], preset: sequencing"),
        codes::ORTHO_CYCLE,
    );
}

#[test]
fn generated_readouts_still_obey_codebook_max_shared() {
    let src = include_str!("../../../examples/encoding/orthogonal.upl")
        .replace("readouts: extra", "readouts: extra, max_shared: 4 nt");
    expect(&src, codes::NOT_ORTHOGONAL);
}
