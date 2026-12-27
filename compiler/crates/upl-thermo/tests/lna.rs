//! LNA nucleotides in one strand of a DNA/DNA duplex (`thermo.md` 18): what is scored with
//! the parameters of Owczarzy et al. 2011, what is not and how it is flagged, that nothing
//! changes without a mask, and the paper's own predictions for its validation duplexes.

use upl_thermo::validation::{
    mae_rmse, owczarzy2011_lna, owczarzy2011_printed_sums, owczarzy2011_printed_tm, predict_lna,
    LnaRow,
};
use upl_thermo::{
    parse_lna, tm, Alignment, Conditions, DnaSet, Energy, Flags, LnaColumns, Model, SaltModel,
    Spec, TermKind, LNA_MISMATCH_SET, LNA_NN_SET,
};

fn sl98() -> Spec {
    Spec {
        dna: DnaSet::SantaLucia1998,
        ..Spec::dna()
    }
}

/// `top` 5'->3' over `bottom` 3'->5', both in `+` notation (gaps `-`).
fn eval_at(spec: Spec, cond: Conditions, top: &str, bottom: &str) -> Energy {
    let split = |s: &str| -> (String, Vec<bool>) {
        let mut plus = false;
        let (mut letters, mut mask) = (String::new(), vec![]);
        for c in s.chars() {
            if c == '+' {
                plus = true;
            } else {
                letters.push(c);
                mask.push(plus);
                plus = false;
            }
        }
        (letters, mask)
    };
    let ((t, tl), (b, bl)) = (split(top), split(bottom));
    let model = Model::new(spec);
    model
        .at(cond)
        .unwrap()
        .evaluate_lna(
            &Alignment::parse(&t, &b).unwrap(),
            &LnaColumns {
                top: tl,
                bottom: bl,
            },
        )
        .unwrap()
}

fn eval(spec: Spec, top: &str, bottom: &str) -> Energy {
    eval_at(spec, Conditions::default(), top, bottom)
}

const LNA_FLAGS: [Flags; 6] = [
    Flags::LNA_PAIR_STANDIN,
    Flags::LNA_TERMINAL_STANDIN,
    Flags::LNA_CONTEXT_AS_DNA,
    Flags::LNA_SALT_STANDIN,
    Flags::LNA_BASE_SET_DIFFERS,
    Flags::LNA_HYBRID_STANDIN,
];

/// The LNA flags of an energy, by name.
fn lna_flags(e: &Energy) -> Vec<&'static str> {
    e.flags
        .names()
        .into_iter()
        .filter(|n| n.starts_with("lna_"))
        .collect()
}

fn lna_terms(e: &Energy) -> Vec<&'static str> {
    e.terms
        .iter()
        .filter(|t| t.set == LNA_NN_SET || t.set == LNA_MISMATCH_SET)
        .map(|t| t.key)
        .collect()
}

#[test]
fn equation_15_through_the_engine() {
    // Owczarzy 2011 Eq. 15: dH of 5'-TA+C+AGG-3' with its complement is
    // 2.3 - 7.2 - 5.5 - 14.2 - 7.5 - 8.0 + 0.1 = -40.0 kcal/mol.
    let top = eval(sl98(), "TA+C+AGG", "ATGTCC");
    assert!((top.dh + 40.0).abs() < 0.05, "{}", top.dh);
    assert_eq!(lna_terms(&top), ["A+C/TG", "+C+A/GT", "+AG/TC"]);
    assert!(lna_flags(&top).is_empty(), "{:?}", top.flags.names());
    assert_eq!(
        top.terms
            .iter()
            .filter(|t| t.kind == TermKind::Stack)
            .count(),
        5
    );
    // The same duplex with the LNA strand below (read 3'->5'): the same doublets.
    let bottom = eval(sl98(), "CCTGTA", "GG+A+CAT");
    assert_eq!(lna_terms(&bottom), ["+AG/TC", "+C+A/GT", "A+C/TG"]);
    assert!((top.dh - bottom.dh).abs() < 1e-9 && (top.dg - bottom.dg).abs() < 1e-9);
    // The enthalpy is the paper's sum; the entropy differs only by the DNA terms, whose
    // entropy the model takes from dH and dG37.
    let (dh, ds) = owczarzy2011_printed_sums("TA+C+AGG");
    assert!((top.dh - dh).abs() < 1e-9);
    assert!((top.ds - ds).abs() < 0.2e-3, "{} {}", top.ds, ds);
    // On the default DNA set the increments are added to its stacks and the energy says so.
    let d04 = eval(Spec::dna(), "TA+C+AGG", "ATGTCC");
    assert_eq!(lna_flags(&d04), ["lna_base_set_differs"]);
    let plain98 = eval(sl98(), "TACAGG", "ATGTCC");
    let plain04 = eval(Spec::dna(), "TACAGG", "ATGTCC");
    // Free energies at 37 C: the same LNA effect on both sets, to the last digit kept.
    assert!(((d04.dg - plain04.dg) - (top.dg - plain98.dg)).abs() < 1e-9);
    assert!(top.dg < plain98.dg - 1.0);
}

#[test]
fn nothing_changes_without_lna() {
    // No mask, and a mask that marks nothing: the same energy, terms and flags, bit for bit,
    // for DNA/DNA and RNA/DNA, for given alignments and for the search.
    let mut seed = 11u64;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) as usize
    };
    let mut compared = 0;
    for spec in [Spec::dna(), sl98(), Spec::rna()] {
        let model = Model::new(spec);
        for cond in [
            Conditions::default(),
            Conditions {
                temperature_c: 47.0,
                monovalent_m: 0.3,
                magnesium_m: 0.002,
                formamide_pct: 20.0,
                ..Conditions::default()
            },
        ] {
            let eng = model.at(cond).unwrap();
            for _ in 0..60 {
                let (m, n) = (6 + next() % 14, 6 + next() % 14);
                let mut seq =
                    |k: usize| -> Vec<u8> { (0..k).map(|_| b"ACGT"[next() % 4]).collect() };
                let (t, p) = (seq(m), seq(n));
                let plain = eng.best_duplex(&t, &p).unwrap();
                let masked = eng
                    .best_duplex_lna(&t, &p, &vec![false; m], &vec![false; n])
                    .unwrap();
                let (Some(plain), Some(masked)) = (plain, masked) else {
                    continue;
                };
                assert_eq!(plain.alignment, masked.alignment);
                assert_eq!(plain.energy, masked.energy);
                assert_eq!(plain.energy.dg.to_bits(), masked.energy.dg.to_bits());
                assert_eq!(plain.target_span, masked.target_span);
                assert!(plain.lna.is_none() && !masked.lna.as_ref().unwrap().any());
                let cols = LnaColumns::along(&plain.alignment, &vec![false; m], &vec![false; n]);
                let again = eng.evaluate_lna(&plain.alignment, &cols.unwrap()).unwrap();
                assert_eq!(again, eng.evaluate(&plain.alignment).unwrap());
                assert!(LNA_FLAGS.iter().all(|f| !again.flags.contains(*f)));
                let perfect = Alignment::perfect(&p).unwrap();
                let a = eng.evaluate_dg(&perfect).unwrap();
                let b = eng
                    .evaluate_dg_lna(&perfect, &LnaColumns::perfect(&vec![false; n]))
                    .unwrap();
                assert_eq!(a, b);
                assert_eq!(
                    (a.dh.to_bits(), a.ds.to_bits()),
                    (b.dh.to_bits(), b.ds.to_bits())
                );
                compared += 1;
            }
        }
    }
    assert!(compared > 300, "{compared}");
}

#[test]
fn a_matched_stack_with_lna_in_one_strand_is_scored() {
    // An isolated LNA, two and three in a row, on either strand, away from the ends.
    for (top, bottom, keys) in [
        ("GAC+TGAC", "CTGACTG", vec!["C+T/GA", "+TG/AC"]),
        ("GAC+T+GAC", "CTGACTG", vec!["C+T/GA", "+T+G/AC", "+GA/CT"]),
        ("GACTGAC", "CT+GACTG", vec!["A+G/TC", "+GT/CA"]),
        (
            "GA+C+T+GAC",
            "CTGACTG",
            vec!["A+C/TG", "+C+T/GA", "+T+G/AC", "+GA/CT"],
        ),
    ] {
        let e = eval(sl98(), top, bottom);
        let mut found = lna_terms(&e);
        let mut want = keys.clone();
        found.sort();
        want.sort();
        assert_eq!(found, want, "{top}/{bottom}");
        assert!(lna_flags(&e).is_empty(), "{top}: {:?}", lna_flags(&e));
        assert!(e.terms.iter().all(|t| !t.stand_in));
        let plain = eval(sl98(), &top.replace('+', ""), &bottom.replace('+', ""));
        assert_eq!(e.terms.len(), plain.terms.len());
        assert!(e.dg < plain.dg, "{top}: LNA stabilises");
    }
    // LNAs on the two strands in different stacks: each stack has LNA in one strand.
    let e = eval(sl98(), "GA+CTGACGT", "CTGACTG+CA");
    assert_eq!(lna_terms(&e).len(), 4);
    assert!(lna_flags(&e).is_empty());
}

#[test]
fn a_mismatch_inside_three_lnas_is_scored() {
    // +A+C+T over TCA: the C.C mismatch the paper calls the least stable, 2.7 kcal/mol for
    // the two doublets (Table 3). Here inside a helix, on either strand.
    let e = eval(sl98(), "GCG+A+C+TGCG", "CGCTCACGC");
    assert_eq!(lna_terms(&e), ["G+A/CT", "+A+C/TC", "+C+T/CA", "+TG/AC"]);
    assert!(lna_flags(&e).is_empty(), "{:?}", lna_flags(&e));
    let pair: f64 = e
        .terms
        .iter()
        .filter(|t| t.set == LNA_MISMATCH_SET)
        .map(|t| {
            assert_eq!(t.kind, TermKind::MismatchStack);
            t.dg37
        })
        .sum();
    assert!((pair - 2.7).abs() < 0.1, "{pair}");
    let below = eval(sl98(), "CGCACTCGC", "GCG+T+C+AGCG");
    assert!((e.dg - below.dg).abs() < 1e-9 && (e.dh - below.dh).abs() < 1e-9);
    // The same mismatch with the LNAs not all three around it: DNA mismatch values.
    for top in ["GCG+A+CTGCG", "GCGA+C+TGCG", "GCGA+CTGCG", "GCG+AC+TGCG"] {
        let e = eval(sl98(), top, "CGCTCACGC");
        assert!(lna_flags(&e).contains(&"lna_context_as_dna"), "{top}");
        assert!(e.terms.iter().all(|t| t.set != LNA_MISMATCH_SET));
    }
    // Three LNAs around the mismatch and an LNA opposite: not the context of Table 3.
    let e = eval(sl98(), "GCG+A+C+TGCG", "CGCT+CACGC");
    assert!(e.terms.iter().all(|t| t.set != LNA_MISMATCH_SET));
    assert!(lna_flags(&e).contains(&"lna_context_as_dna"));
}

#[test]
fn every_context_without_a_parameter_is_dna_with_a_flag() {
    let dna =
        |top: &str, bottom: &str| eval(sl98(), &top.replace('+', ""), &bottom.replace('+', ""));
    // (top, bottom, the LNA flags, true when nothing of the energy differs from DNA)
    let cases: [(&str, &str, &[&str], bool); 13] = [
        // An LNA.LNA pair.
        ("GAC+TGAC", "CTG+ACTG", &["lna_pair_standin"], true),
        // LNAs on opposite strands in one stack.
        ("GAC+TGAC", "CTGA+CTG", &["lna_pair_standin"], false),
        // LNA in a terminal pair: the stack is scored, the initiation is the DNA one.
        ("+GACTGAC", "CTGACTG", &["lna_terminal_standin"], false),
        ("GACTGAC", "CTGACT+G", &["lna_terminal_standin"], false),
        // LNA next to a mismatch that is not inside three LNAs.
        ("GAC+TGAC", "CTGGCTG", &["lna_context_as_dna"], true),
        ("GA+CTGAC", "CTGGCTG", &["lna_context_as_dna"], false),
        ("GACTGAC", "CTG+GCTG", &["lna_context_as_dna"], true),
        // Tandem G.T next to an LNA.
        ("GA+CGTGAC", "CTGTGCTG", &["lna_context_as_dna"], false),
        // A bulge: the bulged base, or a pair that closes it.
        ("GAC+ATGAC", "CTG-ACTG", &["lna_context_as_dna"], true),
        ("GA+CATGAC", "CTG-ACTG", &["lna_context_as_dna"], false),
        // An internal loop.
        ("GAC+AATGAC", "CTGCCACTG", &["lna_context_as_dna"], true),
        // A dangling end, and an LNA further out (no term reads it).
        ("+AGACTGAC", "-CTGACTG", &["lna_context_as_dna"], true),
        ("+AAGACTGAC", "--CTGACTG", &[], true),
    ];
    for (top, bottom, flags, same) in cases {
        let e = eval(sl98(), top, bottom);
        assert_eq!(lna_flags(&e), flags, "{top}/{bottom}");
        let d = dna(top, bottom);
        assert_eq!(
            (e.dh, e.ds, e.dg) == (d.dh, d.ds, d.dg),
            same,
            "{top}/{bottom}"
        );
        // Whatever is not scored as LNA is the DNA term: the terms differ only where an LNA
        // doublet replaced a DNA stack.
        assert_eq!(e.terms.len(), d.terms.len(), "{top}/{bottom}");
        for (x, y) in e.terms.iter().zip(&d.terms) {
            assert!(x == y || x.set == LNA_NN_SET, "{top}/{bottom}: {x:?}");
        }
    }
    // LNA opposite RNA: the hybrid energy, flagged.
    let h = eval(Spec::rna(), "GACUGAC", "CTG+A+CTG");
    assert_eq!(lna_flags(&h), ["lna_hybrid_standin"]);
    let plain = eval(Spec::rna(), "GACUGAC", "CTGACTG");
    assert_eq!(
        (h.dh, h.ds, h.dg, &h.terms),
        (plain.dh, plain.ds, plain.dg, &plain.terms)
    );
    let end = eval(Spec::rna(), "GACUGAC", "+CTGACTG");
    assert_eq!(lna_flags(&end), ["lna_hybrid_standin"]);
}

#[test]
fn salt_and_base_set_flags() {
    let low = Conditions {
        monovalent_m: 0.3,
        ..Conditions::default()
    };
    let e = eval_at(sl98(), low, "GAC+TGAC", "CTGACTG");
    assert_eq!(lna_flags(&e), ["lna_salt_standin"]);
    let mg = Conditions {
        monovalent_m: 0.05,
        magnesium_m: 0.002,
        ..Conditions::default()
    };
    assert_eq!(
        lna_flags(&eval_at(Spec::dna(), mg, "GAC+TGAC", "CTGACTG")),
        ["lna_salt_standin", "lna_base_set_differs"]
    );
    // No LNA parameter used: no salt or base-set flag, whatever the mask.
    let e = eval_at(Spec::dna(), low, "GAC+TGAC", "CTG+ACTG");
    assert_eq!(lna_flags(&e), ["lna_pair_standin"]);
    assert_eq!(
        Spec::dna().lna_set_ids(),
        [LNA_NN_SET, LNA_MISMATCH_SET, "dna_nn_santalucia1998"]
    );
    assert!(!Spec::dna().set_ids().contains(&LNA_NN_SET));
    assert!(sl98().lna_on_reference_set() && !Spec::dna().lna_on_reference_set());
}

#[test]
fn a_strand_and_its_lna_copy_are_two_molecules() {
    // A palindrome pairs with itself: symmetry term, Tm with ct. With LNA on one strand of
    // the duplex the two strands differ; with the same LNAs on both it is symmetric again.
    let plain = eval(sl98(), "GACGTC", "CTGCAG");
    assert!(plain.self_complementary);
    let one = eval(sl98(), "GA+CGTC", "CTGCAG");
    assert!(!one.self_complementary);
    assert!(one.terms.iter().all(|t| t.kind != TermKind::Symmetry));
    let both = eval(sl98(), "GA+CGTC", "CTG+CAG");
    assert!(both.self_complementary);
}

#[test]
fn masks_must_fit() {
    let model = Model::new(Spec::dna());
    let eng = model.at(Conditions::default()).unwrap();
    let aln = Alignment::parse("ACG-T", "TGCAA").unwrap();
    let cols = |top: &[bool], bottom: &[bool]| LnaColumns {
        top: top.to_vec(),
        bottom: bottom.to_vec(),
    };
    assert!(eng
        .evaluate_lna(&aln, &cols(&[false; 4], &[false; 5]))
        .is_err());
    let in_gap = cols(&[false, false, false, true, false], &[false; 5]);
    assert!(eng.evaluate_lna(&aln, &in_gap).is_err());
    assert!(eng
        .best_duplex_lna(b"ACGT", b"ACGT", &[false; 3], &[false; 4])
        .is_err());
}

#[test]
fn the_search_uses_the_lna_terms() {
    // A probe with LNAs against a target that holds its site: the duplex found is the
    // perfect one, scored like the given alignment, and more stable than without LNA.
    let model = Model::new(sl98());
    let eng = model.at(Conditions::default()).unwrap();
    let (probe, mask) = parse_lna("ACGT+T+G+CAGGTACC").unwrap();
    let mut target = b"TTTT".to_vec();
    target.extend(upl_thermo::revcomp(&probe).unwrap());
    target.extend(b"AAA");
    let none = vec![false; target.len()];
    let d = eng
        .best_duplex_lna(&target, &probe, &none, &mask)
        .unwrap()
        .unwrap();
    assert_eq!(d.probe_span, (0, probe.len()));
    let cols = d.lna.clone().unwrap();
    assert_eq!(cols.bottom.iter().filter(|&&l| l).count(), 3);
    assert_eq!(eng.evaluate_lna(&d.alignment, &cols).unwrap(), d.energy);
    assert_eq!(lna_terms(&d.energy).len(), 4);
    let plain = eng.best_duplex(&target, &probe).unwrap().unwrap();
    assert!(d.energy.dg < plain.energy.dg - 2.0);
    // The recall envelope is computed for the DNA probe (thermo.md 18.6): it bounds the
    // DNA-scored energy, not the LNA-scored one.
    let env = eng.envelope(&probe, -5.0, None).unwrap();
    assert!(env.dg_min <= plain.energy.dg);
    assert!(d.energy.dg < env.dg_min, "{} {}", d.energy.dg, env.dg_min);
}

/// The rows of one panel, or `None` (with a line on stderr) when the cache is not there.
fn panel(name: &str) -> Option<Vec<LnaRow>> {
    let Some(rows) = owczarzy2011_lna() else {
        eprintln!(
            "skipped: no bi200904e.tsv in the melting cache. Run python3 \
             crates/upl-thermo/tests/data/melting/fetch.py from compiler/."
        );
        return None;
    };
    Some(rows.into_iter().filter(|r| r.panel == name).collect())
}

/// What separates the entropy of the engine on SantaLucia 1998 from the paper's sum, in
/// kcal/(mol K): the model takes the entropy of a DNA parameter from its dH and dG37
/// (`thermo.md` 2), the paper from the printed dS. Summed over the two initiations and every
/// doublet of the strand (an LNA doublet is the DNA stack plus an increment).
fn dna_entropy_convention(strand: &str) -> f64 {
    let (seq, _) = parse_lna(strand).unwrap();
    let set = upl_thermo::params::db()
        .set("dna_nn_santalucia1998")
        .unwrap();
    let shift = |key: &str| -> f64 {
        let v = set.values.iter().find(|v| v.key == key).unwrap();
        let (dh, dg, ds) = (v.dh().unwrap(), v.dg37().unwrap(), v.get("dS").unwrap());
        (dh - dg) / upl_thermo::T37 - ds * 1e-3
    };
    let comp = |b: u8| match b {
        b'A' => 'T',
        b'C' => 'G',
        b'G' => 'C',
        _ => 'A',
    };
    let mut sum = 0.0;
    for end in [seq[0], seq[seq.len() - 1]] {
        sum += shift(if end == b'A' || end == b'T' {
            "init_AT"
        } else {
            "init_GC"
        });
    }
    for w in seq.windows(2) {
        let (x, y) = (w[0], w[1]);
        let key = format!("{}{}/{}{}", x as char, y as char, comp(x), comp(y));
        let rotated = format!("{}{}/{}{}", comp(y), comp(x), y as char, x as char);
        let key = if set.values.iter().any(|v| v.key == key) {
            key
        } else {
            rotated
        };
        sum += shift(&key);
    }
    sum
}

/// Max |a - b|.
fn max_abs(d: &[f64]) -> f64 {
    d.iter().fold(0.0, |m, x| m.max(x.abs()))
}

#[test]
fn owczarzy2011_table_s2_predictions() {
    let Some(rows) = panel("LNA-S2") else { return };
    assert_eq!(rows.len(), 53);
    // 1. The transcription: the printed tables, summed as the paper sums them, give the
    //    Tm the paper prints, within 0.15 C.
    let printed: Vec<f64> = rows
        .iter()
        .map(|r| owczarzy2011_printed_tm(r) - r.paper_tm_c)
        .collect();
    assert!(max_abs(&printed) <= 0.15, "{}", max_abs(&printed));
    // 2. The engine on SantaLucia 1998: the same enthalpy; the entropy of the DNA terms
    //    comes from dH and dG37 (thermo.md 2), which moves Tm by a few tenths of a degree.
    let model = Model::new(sl98());
    let mut engine = vec![];
    let mut measured = vec![];
    for r in &rows {
        let e = predict_lna(&model, r);
        assert!(lna_flags(&e).is_empty(), "{}: {:?}", r.id, lna_flags(&e));
        let (dh, ds) = owczarzy2011_printed_sums(&r.strand);
        assert!((e.dh - dh).abs() < 1e-9, "{}", r.id);
        // ... and by nothing else (1e-5 kcal/(mol K) is about 0.02 C).
        let rest = e.ds - ds - dna_entropy_convention(&r.strand);
        assert!(rest.abs() < 1e-5, "{}: {rest}", r.id);
        let t = tm(&e, r.ct_m);
        engine.push(t - r.paper_tm_c);
        measured.push(t - r.tm_c);
    }
    assert!(max_abs(&engine) <= 0.6, "{}", max_abs(&engine));
    // 3. Against the measurements. The paper: average error 2.1 C, 1.5 C for VAL-01..33.
    let paper: Vec<f64> = rows.iter().map(|r| r.paper_tm_c - r.tm_c).collect();
    let (mae_paper, _) = mae_rmse(&paper);
    let (mae, rmse) = mae_rmse(&measured);
    let (mae_low, _) = mae_rmse(&measured[..33]);
    assert!((mae_paper - 2.1).abs() < 0.05, "{mae_paper}");
    assert!((mae - 2.1).abs() < 0.15, "{mae}");
    // 4. The default DNA set, and no LNA parameters at all (the strand scored as DNA).
    let d04 = Model::new(Spec::dna());
    let mut default = vec![];
    let mut as_dna = vec![];
    for r in &rows {
        let e = predict_lna(&d04, r);
        assert_eq!(lna_flags(&e), ["lna_base_set_differs"]);
        default.push(tm(&e, r.ct_m) - r.tm_c);
        let (seq, _) = parse_lna(&r.strand).unwrap();
        let plain = d04
            .at(Conditions::default())
            .unwrap()
            .evaluate(&Alignment::perfect(&seq).unwrap())
            .unwrap();
        as_dna.push(tm(&plain, r.ct_m) - r.tm_c);
    }
    let (mae_default, _) = mae_rmse(&default);
    let (mae_dna, _) = mae_rmse(&as_dna);
    assert!(
        mae_default < 2.3 && mae_dna > 3.0 * mae_default,
        "{mae_default} {mae_dna}"
    );
    eprintln!(
        "Owczarzy 2011 Table S2, n = {}: printed tables vs printed Tm max |dev| {:.3} C; \
         engine (SantaLucia 1998) vs printed Tm max |dev| {:.3} C; Tm MAE vs measured: paper \
         {mae_paper:.3}, engine SantaLucia 1998 {mae:.3} (RMSE {rmse:.3}; VAL-01..33 \
         {mae_low:.3}), engine default set {mae_default:.3}, scored as DNA {mae_dna:.3} C",
        rows.len(),
        max_abs(&printed),
        max_abs(&engine),
    );
}

#[test]
fn owczarzy2011_table_s4_predictions() {
    // One strand 89-100 % LNA, LNAs in the terminal pairs, 115-300 mM Na+: the paper scores
    // them with Table 2, the DNA initiation and Owczarzy 2004 Eq. 22.
    let Some(rows) = panel("LNA-S4") else { return };
    assert_eq!(rows.len(), 11);
    let printed: Vec<f64> = rows
        .iter()
        .map(|r| owczarzy2011_printed_tm(r) - r.paper_tm_c)
        .collect();
    assert!(max_abs(&printed) <= 0.15, "{}", max_abs(&printed));
    let model = Model::new(Spec {
        salt: SaltModel::Owczarzy,
        ..sl98()
    });
    let mut engine = vec![];
    let mut measured = vec![];
    for r in &rows {
        let e = predict_lna(&model, r);
        // What the paper assumes is what the flags say.
        assert_eq!(
            lna_flags(&e),
            ["lna_terminal_standin", "lna_salt_standin"],
            "{}",
            r.id
        );
        // At 37 C the salt term is dH d(1/Tm): without it, the paper's sums and the
        // entropy convention of the DNA terms.
        let (dh, ds) = owczarzy2011_printed_sums(&r.strand);
        assert!((e.dh - dh).abs() < 1e-9, "{}", r.id);
        let salt: f64 = e
            .terms
            .iter()
            .filter(|t| t.kind == TermKind::Salt)
            .map(|t| -t.dg37 / upl_thermo::T37)
            .sum();
        let rest = e.ds - salt - ds - dna_entropy_convention(&r.strand);
        assert!(rest.abs() < 1e-5, "{}: {rest}", r.id);
        let t = tm(&e, r.ct_m);
        engine.push(t - r.paper_tm_c);
        measured.push(t - r.tm_c);
    }
    assert!(max_abs(&engine) <= 0.6, "{}", max_abs(&engine));
    let paper: Vec<f64> = rows.iter().map(|r| r.paper_tm_c - r.tm_c).collect();
    let (mae_paper, _) = mae_rmse(&paper);
    let (mae, rmse) = mae_rmse(&measured);
    assert!((mae_paper - 2.7).abs() < 0.05, "{mae_paper}");
    assert!((mae - 2.7).abs() < 0.3, "{mae}");
    eprintln!(
        "Owczarzy 2011 Table S4, n = {}: printed tables vs printed Tm max |dev| {:.3} C; \
         engine (SantaLucia 1998, Owczarzy salt) vs printed Tm max |dev| {:.3} C; Tm MAE vs \
         measured: paper {mae_paper:.3}, engine {mae:.3} (RMSE {rmse:.3}) C",
        rows.len(),
        max_abs(&printed),
        max_abs(&engine),
    );
}
