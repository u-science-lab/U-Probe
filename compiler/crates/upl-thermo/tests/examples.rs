//! The papers' worked examples, recomputed by the energy engine from whole duplexes (not by
//! summing listed terms as the data checks do): the engine must find the same decomposition.

// Published energies such as -6.28 kcal/mol, not 2 pi.
#![allow(clippy::approx_constant)]

use upl_thermo::{
    tm, Alignment, Bulge1, Conditions, DnaSet, Flags, HybridSet, Model, Spec, Target, TermKind,
};

fn dna(set: DnaSet) -> Model {
    Model::new(Spec {
        dna: set,
        ..Spec::dna()
    })
}

fn hybrid(set: HybridSet) -> Model {
    Model::new(Spec {
        hybrid: set,
        ..Spec::rna()
    })
}

fn at(na: f64) -> Conditions {
    Conditions {
        monovalent_m: na,
        ..Conditions::default()
    }
}

fn dg(m: &Model, top: &str, bottom: &str, na: f64) -> f64 {
    let e = m
        .at(at(na))
        .unwrap()
        .evaluate(&Alignment::parse(top, bottom).unwrap())
        .unwrap();
    e.dg
}

fn close(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y} (tolerance {tol})");
}

#[test]
fn santalucia_1998_and_2004_figure_1() {
    // CGTTGA/GCAACT, dG37 -5.35 in both formats (SantaLucia 1998 Fig. 1; SH2004 Eq. 1).
    close(
        dg(&dna(DnaSet::SantaLucia1998), "CGTTGA", "GCAACT", 1.0),
        -5.35,
        1e-9,
    );
    close(
        dg(&dna(DnaSet::SantaLuciaHicks2004), "CGTTGA", "GCAACT", 1.0),
        -5.35,
        1e-9,
    );
    // SH2004 after Eq. 5: at 0.115 M Na+, -4.12 (entropy form of the salt term: -4.116).
    close(
        dg(&dna(DnaSet::SantaLuciaHicks2004), "CGTTGA", "GCAACT", 0.115),
        -4.12,
        0.005,
    );
}

#[test]
fn single_mismatches() {
    let m98 = dna(DnaSet::SantaLucia1998);
    // SH2004 Eq. 6 (2004 format, T.G).
    close(
        dg(
            &dna(DnaSet::SantaLuciaHicks2004),
            "GGACTGACG",
            "CCTGGCTGC",
            1.0,
        ),
        -8.32,
        1e-9,
    );
    // Allawi 1997 Table 3 (G.T), 1998a Table 2 (G.A), 1998b (A.C), 1998c (C.T); Peyret 1999
    // Table 1 (A.A): predicted dG37 with the 1998 Watson-Crick set.
    for (top, bottom, want) in [
        ("CGTGTCTCC", "GCACGGAGG", -8.03),
        ("GGACTCTCG", "CCTGGGAGC", -7.61),
        ("GGACACTCG", "CCTGGGAGC", -7.86),
        ("GGACGCTCG", "CCTGAGAGC", -7.51),
        ("CGTCCGTCC", "GCAGACAGG", -5.99),
        ("GGACCCTCG", "CCTGTGAGC", -5.77),
        ("CATGTTACTAC", "GTACACTGATG", -6.28),
        ("CATGAAGCTAC", "GTACTACGATG", -7.62),
    ] {
        close(dg(&m98, top, bottom, 1.0), want, 1e-9);
    }
    // Peyret 1999 GGAGGCTCC (G.G, self-complementary): -8.67 with symmetry 0.43; the paper
    // prints -8.70 (symmetry 0.4 of Allawi 1997).
    let e = m98
        .at(at(1.0))
        .unwrap()
        .evaluate(&Alignment::parse("GGAGGCTCC", "CCTCGGAGG").unwrap())
        .unwrap();
    assert!(e.self_complementary);
    close(e.dg, -8.67, 1e-9);
}

#[test]
fn rna_dna_examples() {
    // Sugimoto 1995: r(CUUACGCU)/d(AGCGTAAG) -6.0; Table 2 rAGCCG -5.2 (dH -40.8).
    let s = hybrid(HybridSet::Sugimoto1995);
    close(dg(&s, "CUUACGCU", "GAATGCGA", 1.0), -6.0, 0.05);
    let e = s
        .at(at(1.0))
        .unwrap()
        .evaluate(&Alignment::parse("AGCCG", "TCGGC").unwrap())
        .unwrap();
    close(e.dg, -5.2, 0.05);
    close(e.dh, -40.8, 0.05);
    assert!(e.flags.is_empty(), "{:?}", e.flags.names());
    // Banerjee 2020 (100 mM NaCl): Table 1 duplexes 1, 10, 14a, 30.
    let b = hybrid(HybridSet::Banerjee2020);
    for (rna, want) in [
        ("GGUCGC", -6.5),
        ("AGGAUGACCG", -11.2),
        ("AAUCUGGCCA", -9.1),
        ("UCACGUAGUCGUAU", -12.6),
    ] {
        let dna: String = rna
            .chars()
            .map(|c| match c {
                'A' => 'T',
                'U' => 'A',
                'G' => 'C',
                _ => 'G',
            })
            .collect();
        let e = b
            .at(at(0.1))
            .unwrap()
            .evaluate(&Alignment::parse(rna, &dna).unwrap())
            .unwrap();
        close(e.dg, want, 0.05);
        // At its reference salt the set needs no stand-in.
        assert!(e.flags.is_empty(), "{:?}", e.flags.names());
    }
    // Away from 100 mM the DNA salt equation stands in.
    let e = b
        .at(at(0.39))
        .unwrap()
        .evaluate(&Alignment::parse("GGUCGC", "CCAGCG").unwrap())
        .unwrap();
    assert!(e.flags.contains(Flags::HYBRID_SALT_STANDIN));
}

#[test]
fn watkins_mismatch_and_stand_in() {
    let s = hybrid(HybridSet::Sugimoto1995);
    let eng = s.at(at(1.0)).unwrap();
    // rG.dG (measured): CG/GG + GA/GT = +0.64 replaces the two Watson-Crick stacks.
    let mm = eng
        .evaluate(&Alignment::parse("AACGAUU", "TTGGTAA").unwrap())
        .unwrap();
    let mm_sum: f64 = mm
        .terms
        .iter()
        .filter(|t| t.kind == TermKind::MismatchStack)
        .map(|t| t.dg37)
        .sum();
    close(mm_sum, 0.64, 1e-9);
    assert!(mm.flags.is_empty(), "{:?}", mm.flags.names());
    // rG.dT is not measured: DNA G.T stands in, flagged.
    let st = eng
        .evaluate(&Alignment::parse("AACGAUU", "TTGTTAA").unwrap())
        .unwrap();
    assert!(st.flags.contains(Flags::HYBRID_MISMATCH_STANDIN));
    assert!(st
        .terms
        .iter()
        .any(|t| t.stand_in && t.set == "dna_mismatch_gt_allawi1997"));
}

#[test]
fn bulges() {
    // Tanaka 2004 Eq. 2: a G[A]T bulge replaces the GT/CA stack by +1.50 (1998 stacks).
    let m = Model::new(Spec {
        dna: DnaSet::SantaLucia1998,
        ..Spec::dna()
    });
    let core = dg(&m, "CATCCGAGTTTACAGC", "GTAGGCTCAAATGTCG", 1.0);
    let bulged = dg(&m, "CATCCGAGATTTACAGC", "GTAGGCTC-AAATGTCG", 1.0);
    close(bulged - core, 1.50 - (-1.44), 1e-9);
    // The same bulge on the bottom strand (rotated duplex) is the same parameter.
    let rot = dg(&m, "GCTGTAAA-CTCGGATG", "CGACATTTAGAGCCTAC", 1.0);
    close(rot, bulged, 1e-9);
    // SantaLucia & Hicks 2004 Eq. 13 (CAT/AG, single A bulge): bulge of 1 + intervening CT/GA
    // + closing AT = +3.22, i.e. +4.5 over the core duplex.
    let lr = Model::new(Spec {
        bulge1: Bulge1::LoopRule,
        ..Spec::dna()
    });
    let core = dg(&lr, "GGCTGG", "CCGACC", 1.0);
    let bulged = dg(&lr, "GGCATGG", "CCG-ACC", 1.0);
    close(bulged - core, 4.0 + 0.5, 1e-9);
}

#[test]
fn tm_and_formamide() {
    // SH2004 Eq. 3 example is in the data checks; here: Tm falls with formamide and rises
    // with salt, and the self-complementary form uses x = 1.
    let m = Model::new(Spec::dna());
    let aln = Alignment::perfect(b"ACGTTGCAGGTACCATGGCA").unwrap();
    let base = m.at(at(0.39)).unwrap().evaluate(&aln).unwrap();
    let fa = m
        .at(Conditions {
            formamide_pct: 30.0,
            ..at(0.39)
        })
        .unwrap()
        .evaluate(&aln)
        .unwrap();
    assert!(fa.flags.contains(Flags::FORMAMIDE_LINEAR));
    close(fa.dg - base.dg, 0.173 * 30.0, 1e-9);
    assert!(tm(&fa, 1e-6) < tm(&base, 1e-6));
    let low = m.at(at(0.05)).unwrap().evaluate(&aln).unwrap();
    assert!(tm(&low, 1e-6) < tm(&base, 1e-6));
    // dG at Tm (two different strands, CT/4) is RT ln(CT/4).
    let t = tm(&base, 1e-6);
    let e = m
        .at(Conditions {
            temperature_c: t,
            ..at(0.39)
        })
        .unwrap()
        .evaluate(&aln)
        .unwrap();
    close(
        e.dg,
        upl_thermo::R * (t + 273.15) * (1e-6f64 / 4.0).ln(),
        1e-9,
    );
}

#[test]
fn ends_and_flags() {
    let m = Model::new(Spec::dna());
    let eng = m.at(at(1.0)).unwrap();
    // A 5' dangling A on the top strand next to C-G: Bommarito AC/.G = -0.96.
    let plain = eng
        .evaluate(&Alignment::parse("CGTTGA", "GCAACT").unwrap())
        .unwrap();
    let dangle = eng
        .evaluate(&Alignment::parse("ACGTTGA", "-GCAACT").unwrap())
        .unwrap();
    close(dangle.dg - plain.dg, -0.96, 1e-9);
    // Both overhangs: terminal mismatch as two dangles, flagged.
    let tmm = eng
        .evaluate(&Alignment::parse("ACGTTGA", "AGCAACT").unwrap())
        .unwrap();
    assert!(tmm.flags.contains(Flags::TERMINAL_MISMATCH_STANDIN));
    // A mismatch next to the terminal pair is flagged.
    let pen = eng
        .evaluate(&Alignment::parse("CGTTGA", "GAAACT").unwrap())
        .unwrap();
    assert!(pen.flags.contains(Flags::PENULTIMATE_MISMATCH));
    assert!(!plain.flags.contains(Flags::PENULTIMATE_MISMATCH));
    // Every term has a source.
    let d = upl_thermo::params::db();
    for t in &tmm.terms {
        assert!(d.provenance(t.set, t.key).is_some(), "{}:{}", t.set, t.key);
    }
    assert_eq!(m.spec.target, Target::Dna);
}

#[test]
fn hairpin_cgcaag() {
    // SH2004 text after Eq. 9: CGCAAG = hairpin of 4 (+3.5) + tetraloop bonus (-1.6) +
    // terminal mismatch (-1.23, unpublished) = +0.67. The closing pair C-G faces the first
    // mismatch G.A; the stand-in is the sum of the two dangles (CG/G. -0.01 + AG/.C -0.58 =
    // -0.59), so the engine gives +1.31: 0.64 kcal/mol less stable than the published total.
    let m = Model::new(Spec::dna());
    let e = m
        .at(at(1.0))
        .unwrap()
        .eval_structure(b"CGCAAG", "(....)")
        .unwrap();
    close(e.dg, 1.31, 1e-9);
    assert!(e.flags.contains(Flags::TERMINAL_MISMATCH_STANDIN));
    close(e.dg - 0.67, 0.64, 1e-9);
}

#[test]
fn dna_salt_tracks_magnesium_at_each_buffer() {
    use upl_thermo::SaltModel::{Owczarzy, SantaLucia1998};
    let probe = b"ACGTTGCAGTCCATGGCATC";
    let alignment = Alignment::perfect(probe).unwrap();
    let model = Model::new(Spec::dna());
    for (mg, salt) in [(0.0, SantaLucia1998), (0.002, Owczarzy)] {
        let c = Conditions {
            magnesium_m: mg,
            dntp_m: 0.0006,
            ..at(0.05)
        };
        let engine = model.at(c).unwrap();
        let reference = Model::new(Spec {
            salt,
            ..Spec::dna()
        });
        let actual = engine.evaluate(&alignment).unwrap();
        let expected = reference.at(c).unwrap().evaluate(&alignment).unwrap();
        assert_eq!(actual.dg, expected.dg);
        assert!(!actual.flags.contains(Flags::MAGNESIUM_IGNORED));
        assert_eq!(engine.envelope(probe, -5.0, None).unwrap().exact, mg == 0.0);
        assert_eq!(Spec::rna().duplex_salt(mg), SantaLucia1998);
    }
}

#[test]
fn solution_formamide_is_opt_in_and_traced() {
    use upl_thermo::FormamideModel;
    for mut spec in [Spec::dna(), Spec::rna()] {
        assert_eq!(spec.formamide, FormamideModel::YilmazM3);
        spec.formamide = FormamideModel::SolutionTm;
        assert!(spec.set_ids().contains(&"formamide_solution_tm"));
        assert!(!spec.set_ids().contains(&"formamide_yilmaz2012"));
        let model = Model::new(spec);
        let engine = model
            .at(Conditions {
                formamide_pct: 20.,
                ..Conditions::default()
            })
            .unwrap();
        let a = Alignment::perfect(b"ACGTACTGATCG").unwrap();
        let e = engine.evaluate(&a).unwrap();
        assert!((e.dg_formamide - 20. * 0.287232).abs() < 1e-10);
        assert_eq!(e.dg_formamide, engine.formamide_dg());
        assert!(e
            .terms
            .iter()
            .any(|t| t.kind == TermKind::Formamide && t.set == "formamide_solution_tm"));
    }
}
