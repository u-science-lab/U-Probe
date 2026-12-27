//! Multi-strand complexes (`compiler/spec/upl.md` section 23) in the checker: what a
//! `complex` resolves to (strands, helices, derived junctions), which level its measurements
//! are at, and what each diagnostic says.

use upl_check::hir::Protocol;

const HEAD: &str = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGATTACGGCA\"
  sequence b = \"TTGACCGTAGCATCGGATACCTGAAGCTTGCATGCCTGCATTGACCGTAG\"
}
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
conditions amp(temperature: 22 C, sodium: 975 mM, probe: 50 nM)
experiment {
  target rna
  hybridize probes at hyb
}
site = windows(literal(), parts: [up 12 nt, down 12 nt])
part arm_5 = rc(site.up)
part arm_3 = rc(site.down)
part stem = \"TTCCCGCTTG\"
part dock_5 = \"CTCAACCTT\"
part dock_3 = \"CAACCTACA\"
oligo probe_5 = dock_5 + rc(stem) + arm_5
oligo probe_3 = arm_3 + stem + dock_3
oligo amplifier per design = \"TTT\" + rc(dock_3) + rc(dock_5) + \"TTT\"
";

const TAIL: &str = "select {
  spacing(2 nt)
  take_evenly(2)
}
emit probe_5, probe_3
";

const TWJ: &str = "complex twj(strands: [target, probe_5, probe_3, amplifier],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem),
            pair(dock_5, rc(dock_5)), pair(dock_3, rc(dock_3))],
  junction: 0 kcal/mol from \"assumed, not measured\")
";

fn checked(body: &str) -> upl_check::Analysis {
    upl_check::analyze(&format!("{HEAD}{body}{TAIL}"))
}

fn protocol(body: &str) -> Protocol {
    let a = checked(body);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    a.protocol.unwrap()
}

fn codes(body: &str) -> Vec<&'static str> {
    checked(body).diagnostics.iter().map(|d| d.code).collect()
}

/// The messages of the diagnostics with `code`.
fn messages(body: &str, code: &str) -> Vec<String> {
    checked(body)
        .diagnostics
        .iter()
        .filter(|d| d.code == code)
        .map(|d| d.message.clone())
        .collect()
}

/// The one error of a body, by code, and nothing else but the warning of a complex.
fn only(body: &str, code: &str) -> String {
    let a = checked(body);
    let errors: Vec<_> = a
        .diagnostics
        .iter()
        .filter(|d| !matches!(d.code, "W0035" | "W0036" | "W0038"))
        .collect();
    let all: Vec<String> = errors
        .iter()
        .map(|d| format!("{}: {}", d.code, d.message))
        .collect();
    assert_eq!(errors.len(), 1, "{all:#?}");
    assert_eq!(errors[0].code, code, "{}", errors[0].message);
    assert!(a.protocol.is_none());
    errors[0].message.clone()
}

#[test]
fn a_three_way_junction_with_its_amplifier_resolves() {
    let p = protocol(&format!(
        "{TWJ}measure whole = complex_fraction(twj, at: amp)
measure leak = complex_fraction(twj, without: target, at: amp)
measure dg = complex_dg(twj)
require whole >= 50 %
"
    ));
    assert_eq!(p.complexes.len(), 1);
    let c = &p.complexes[0];
    let strands: Vec<&str> = c.strands.iter().map(|s| s.name.as_str()).collect();
    assert_eq!(strands, ["target", "probe_5", "probe_3", "amplifier"]);
    assert!(c.has_target());
    assert_eq!(c.target, Some("rna"));
    assert_eq!(c.junction, 0.0);
    assert_eq!(c.junction_text, "0 kcal/mol");
    assert_eq!(c.junction_from, ["assumed, not measured"]);
    assert!(!c.index_dependent);
    // Each helix: its two strands, and the side it is scored with (never the target).
    let sides: Vec<(&str, &str, String)> = c
        .helices
        .iter()
        .map(|h| {
            (
                c.strands[h.a.strand].name.as_str(),
                c.strands[h.b.strand].name.as_str(),
                h.scored_expr().text(),
            )
        })
        .collect();
    assert_eq!(
        sides,
        [
            ("probe_5", "target", "arm_5".to_string()),
            ("probe_3", "target", "arm_3".to_string()),
            ("probe_5", "probe_3", "rc(stem)".to_string()),
            ("probe_5", "amplifier", "dock_5".to_string()),
            ("probe_3", "amplifier", "dock_3".to_string()),
        ]
    );
    // Two three-way junctions: the arms and the stem at the nick of the target, and the
    // stem and the two docking helices at its far end.
    let junctions: Vec<(Vec<usize>, bool)> = c
        .junctions
        .iter()
        .map(|j| (j.helices.clone(), j.closed))
        .collect();
    assert_eq!(junctions, [(vec![0, 1, 2], true), (vec![2, 3, 4], true)]);
    assert_eq!(c.junctions[0].describe(), "3-way junction");
    assert_eq!(
        c.text(),
        "complex twj(strands: [target, probe_5, probe_3, amplifier], helices: \
         [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem), \
         pair(dock_5, rc(dock_5)), pair(dock_3, rc(dock_3))], junction: 0 kcal/mol from \
         \"assumed, not measured\")"
    );

    // The measurements: of candidates (the complex reads the site), with the conditions of
    // the call or of the experiment block, and the sequences the executor needs.
    let m = |name: &str| p.measures.iter().find(|m| m.name == name).unwrap();
    assert_eq!(m("whole").call.text(), "complex_fraction(twj, at: amp)");
    assert_eq!(
        m("leak").call.text(),
        "complex_fraction(twj, without: target, at: amp)"
    );
    assert_eq!(m("dg").call.text(), "complex_dg(twj, at: hyb)");
    assert!(m("dg").call.arg("at").unwrap().defaulted);
    for name in ["whole", "leak", "dg"] {
        let m = m(name);
        assert_eq!(m.of, None);
        assert!(!m.index_dependent);
        assert_eq!(m.call.arg("strands").unwrap().value.list().len(), 4);
        assert_eq!(m.call.arg("helices").unwrap().value.list().len(), 5);
        // It reads what the complex reads.
        let read: Vec<&str> = m.reads.iter().map(|d| p.decl_name(*d)).collect();
        for part in ["probe_5", "probe_3", "amplifier", "stem", "arm_5"] {
            assert!(read.contains(&part), "{name} reads {read:?}");
        }
    }
}

#[test]
fn every_complex_measurement_warns_that_it_is_uncalibrated() {
    let body = format!(
        "{TWJ}measure whole = complex_fraction(twj, at: amp)
measure dg = complex_dg(twj)
require whole >= 50 % and dg <= 0 kcal/mol
"
    );
    assert_eq!(codes(&body), ["W0035", "W0035"]);
    let found = messages(&body, "W0035");
    assert!(found[0]
        .starts_with("`complex_fraction` of `twj` is computed from the declared helices alone"));
    assert!(found[0].contains("the junction energy you supplied (0 kcal/mol)"));
    assert!(found[0].contains("not calibrated"));
    assert!(found[0].contains("not as a yield"));
    // The value is not that of one helix, and the warning says so and why.
    assert!(
        found[0].ends_with(
            "It is not comparable with `bound_fraction` of a single helix: the hairpin of \
             each whole strand it recruits, an initiation per strand and the junction term \
             enter here"
        ),
        "{}",
        found[0]
    );
    assert!(found[1].starts_with("`complex_dg` of `twj`"));
}

#[test]
fn the_warning_of_identical_sites_does_not_speak_of_a_junction_or_without() {
    let body = format!(
        "{AMP}{AMP3}measure occ = complex_occupancy(ampx, at: mix)
measure whole = complex_fraction(ampx, at: mix)
"
    );
    let found = messages(&body, "W0035");
    assert_eq!(found.len(), 2);
    assert!(
        found[0].starts_with(
            "`complex_occupancy` of `ampx` is computed from the one declared helix alone, as \
             3 independent sites"
        ),
        "{}",
        found[0]
    );
    for m in &found {
        assert!(m.contains("no junction energy enters"), "{m}");
        assert!(m.contains("not calibrated"), "{m}");
        assert!(!m.contains("you supplied"), "{m}");
        assert!(!m.contains("without:"), "{m}");
        assert!(
            m.ends_with(
                "It is not comparable with `bound_fraction` of the paired part alone: the \
                 hairpin of the whole binding strand enters here, and both strands are finite"
            ),
            "{m}"
        );
    }
}

#[test]
fn w0026_of_a_complex_names_the_measurement_and_every_modified_strand() {
    let body = format!(
        "{AMP}{AMP3}modify primary(internal: [nucleotide(\"LNA\", at: every(4))])
modify secondary(internal: [nucleotide(\"LNA\", at: every(4))])
measure occ = complex_occupancy(ampx, at: mix)
measure whole = complex_fraction(ampx, at: mix)
"
    );
    let a = checked(&body);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let found: Vec<_> = a.diagnostics.iter().filter(|d| d.code == "W0026").collect();
    // One per measurement, each at its measurement and with its name: no two alike.
    assert_eq!(found.len(), 2, "{found:#?}");
    assert_ne!(found[0].message, found[1].message);
    assert_ne!(found[0].span, found[1].span);
    assert_eq!(
        found[0].message,
        "`complex_occupancy` of `ampx` (measure `occ`) scores every strand as unmodified DNA, \
         but `primary` carries `nucleotide(\"LNA\")` and `secondary` carries \
         `nucleotide(\"LNA\")`, which changes the stability of a duplex: the value is not that \
         of the modified complex, and no correction is applied"
    );
    assert!(
        found[1]
            .message
            .starts_with("`complex_fraction` of `ampx` (measure `whole`)"),
        "{}",
        found[1].message
    );
}

#[test]
fn a_complex_nothing_measures_is_reported() {
    let found = messages(TWJ, "W0036");
    assert_eq!(found.len(), 1);
    assert!(found[0].starts_with("complex `twj` is read by no measurement"));
}

#[test]
fn an_index_dependent_part_makes_the_measurement_index_dependent() {
    let body = "part jfs = cycle(stems.jfs, index)
oligo left = rc(jfs) + arm_5
oligo right = arm_3 + jfs
complex core(strands: [target, left, right],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(jfs), jfs)],
  junction: 1 kcal/mol from \"assumed\")
measure whole = complex_fraction(core)
";
    let tail = "select {\n  spacing(2 nt)\n}\nemit probe_5, probe_3, left, right\n";
    let head = HEAD
        .replace("GATTACGGCA\"", "GATTACGGCA\" with stems A")
        .replace("TTGACCGTAG\"", "TTGACCGTAG\" with stems B")
        .replace(
            "conditions hyb",
            "table stems(jfs: seq[3]) {
  A = [[\"TTCCCGCTTG\", \"CGCGCGGATC\", \"CGCTTGTCGG\"]]
  B = [[\"CACGTCGATC\", \"AGAGGGATGT\", \"TCTTGCCCGG\"]]
}
conditions hyb",
        );
    let head = head.as_str();
    let a = upl_check::analyze(&format!("{head}{body}{tail}"));
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let p = a.protocol.unwrap();
    assert!(p.complexes[0].index_dependent);
    let whole = p.measures.iter().find(|m| m.name == "whole").unwrap();
    assert!(whole.index_dependent);
    // The existing rule: a `require` cannot read it.
    let a = upl_check::analyze(&format!("{head}{body}require whole >= 50 %\n{tail}"));
    let errors: Vec<_> = a.diagnostics.iter().filter(|d| d.code == "E0506").collect();
    assert_eq!(errors.len(), 1, "{:#?}", a.diagnostics);
    assert!(errors[0]
        .message
        .contains("`whole` depends on `index`, which exists only after selection"));
}

#[test]
fn a_complex_of_design_level_oligos_is_measured_at_their_level() {
    let body =
        "oligo bridge per design = \"ACGTTGCAAGGCTTAACGGA\" + \"TTT\" + \"GGATCGATTTGCAGGCAT\"
oligo left_arm per design = rc(\"ACGTTGCAAGGCTTAACGGA\")
oligo right_arm per design = rc(\"GGATCGATTTGCAGGCAT\")
complex splint(strands: [bridge, left_arm, right_arm],
  helices: [pair(\"ACGTTGCAAGGCTTAACGGA\", left_arm), pair(\"GGATCGATTTGCAGGCAT\", right_arm)],
  junction: 0 kcal/mol from \"no junction is derived\")
measure held = complex_fraction(splint, at: amp)
measure half = complex_fraction(splint, without: right_arm, at: amp)
require held >= 0 %
";
    let a = checked(body);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let p = a.protocol.unwrap();
    let c = &p.complexes[0];
    assert!(!c.has_target());
    assert_eq!(c.target, None);
    // The two helices are 3 nt apart on the bridge: no junction.
    assert!(c.junctions.is_empty());
    for name in ["held", "half"] {
        let m = p.measures.iter().find(|m| m.name == name).unwrap();
        assert_eq!(m.of.map(|i| p.sequences[i].name.as_str()), Some("bridge"));
    }
    // A design-level requirement.
    assert!(p.requires.iter().any(|r| r.design.is_some()));
}

#[test]
fn two_helices_that_abut_on_one_strand_are_a_nick() {
    let body = "oligo left = arm_5
oligo right = arm_3
complex nicked(strands: [target, left, right],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down)],
  junction: -1 kcal/mol from \"assumed\")
measure both = complex_fraction(nicked)
";
    let tail = "select {\n  spacing(2 nt)\n}\nemit probe_5, probe_3, left, right\n";
    let a = upl_check::analyze(&format!("{HEAD}{body}{tail}"));
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let p = a.protocol.unwrap();
    let c = &p.complexes[0];
    assert_eq!(c.junctions.len(), 1);
    assert_eq!(c.junctions[0].helices, [0, 1]);
    assert!(!c.junctions[0].closed);
    assert_eq!(
        c.junctions[0].describe(),
        "two helices stacked across a nick"
    );
    assert_eq!(c.junction, -1.0);
}

#[test]
fn on_first_strand_cdna_the_target_is_the_reverse_complement_of_the_window() {
    let src = "protocol p
reference hg38
targets { gene GAPDH }
conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 50 nM)
experiment {
  target cdna
  hybridize probes at hyb
}
site = windows(mrna(), parts: [up 12 nt, down 12 nt])
part stem = \"TTCCCGCTTG\"
oligo left = site.up + stem
oligo right = rc(stem) + site.down
complex core(strands: [target, left, right],
  helices: [pair(site.up, rc(site.up)), pair(site.down, rc(site.down)), pair(stem, rc(stem))],
  junction: 0 kcal/mol from \"assumed\")
measure whole = complex_fraction(core)
select {
  spacing(2 nt)
}
emit left, right
";
    let a = upl_check::analyze(src);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let p = a.protocol.unwrap();
    let c = &p.complexes[0];
    assert_eq!(c.target, Some("cdna"));
    // `rc(site.up)` is a part of the cDNA, `site.up` of the probe.
    assert_eq!(c.strands[c.helices[0].a.strand].name, "left");
    assert_eq!(c.strands[c.helices[0].b.strand].name, "target");
    assert_eq!(c.helices[0].scored_expr().text(), "site.up");
    assert_eq!(c.junctions.len(), 1);
    assert!(c.junctions[0].closed);
    // On the RNA itself those pairs are not parts of the strands as written.
    let rna = src.replace("target cdna", "target rna");
    let a = upl_check::analyze(&rna);
    assert!(
        a.diagnostics.iter().any(|d| d.code == "E0581"),
        "{:#?}",
        a.diagnostics
    );
}

// ------------------------------------------------------------------------------------------
// Diagnostics.

#[test]
fn e0580_the_strand_list() {
    let measure = "measure x = complex_fraction(c)\n";
    let complex = |strands: &str| {
        format!(
            "complex c(strands: [{strands}], helices: [pair(rc(stem), stem)], \
             junction: 0 kcal/mol from \"assumed\")\n{measure}"
        )
    };
    let m = only(&complex("probe_5"), "E0580");
    assert!(
        m.starts_with("complex `c` lists 1 strand; a complex has at least two"),
        "{m}"
    );
    let m = only(&complex("probe_5, probe_3, probe_5"), "E0580");
    assert!(m.starts_with("strand `probe_5` is listed twice"), "{m}");
    let m = only(&complex("probe_5, target, probe_3"), "E0580");
    assert!(m.starts_with("`target` is listed first"), "{m}");
    let m = only(&complex("probe_5, stem"), "E0580");
    assert!(
        m.starts_with("a strand is an oligo or `target`, but `stem` is a part"),
        "{m}"
    );
    assert!(m.contains("declare it with `oligo`"), "{m}");
    let m = only(&complex("probe_5, hyb"), "E0580");
    assert!(m.contains("`hyb` is"), "{m}");
    let m = only(&complex("site, probe_5, probe_3"), "E0580");
    assert!(
        m.starts_with("the target strand is written `target`"),
        "{m}"
    );
    let m = only(&complex("probe_5, rc(probe_3)"), "E0580");
    assert!(
        m.starts_with("a strand is the name of an oligo, or `target`; an expression"),
        "{m}"
    );
    // An unknown name is the unknown name it is anywhere.
    let m = only(&complex("probe_5, probe_33"), "E0300");
    assert!(
        m.contains("unknown oligo `probe_33`; did you mean `probe_3`?"),
        "{m}"
    );
}

#[test]
fn e0580_more_strands_than_can_be_enumerated() {
    let mut body = String::new();
    let mut names = Vec::new();
    let mut helices = Vec::new();
    for k in 0..8 {
        let unit = [
            "ACGTTGCA", "GGCTTAAC", "CGATTTGC", "TTGACCGT", "AGCATCGG", "ATACCTGA", "AGCTTGCA",
            "TGCCTGCA", "TTGACCAA", "CCGGTTAA",
        ];
        body.push_str(&format!("part u{k} = \"{}\"\n", unit[k]));
    }
    for k in 0..9 {
        names.push(format!("s{k}"));
    }
    for k in 0..9 {
        let expr = if k == 0 {
            "u0".to_string()
        } else if k == 8 {
            format!("rc(u{})", k - 1)
        } else {
            format!("rc(u{}) + u{k}", k - 1)
        };
        body.push_str(&format!("oligo s{k} per design = {expr}\n"));
        if k > 0 {
            helices.push(format!("pair(u{}, rc(u{}))", k - 1, k - 1));
        }
    }
    body.push_str(&format!(
        "complex chain(strands: [{}], helices: [{}], junction: 0 kcal/mol from \"assumed\")\n\
         measure x = complex_dg(chain)\n",
        names.join(", "),
        helices.join(", ")
    ));
    let m = only(&body, "E0580");
    assert!(
        m.starts_with("complex `chain` lists 9 strands; at most 8 are supported"),
        "{m}"
    );
}

#[test]
fn e0581_an_operand_that_is_no_part_of_one_strand() {
    let complex = |helices: &str| {
        format!(
            "complex c(strands: [target, probe_5, probe_3], helices: [{helices}], \
             junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_fraction(c)\n"
        )
    };
    // A part of no listed strand.
    let m = only(
        &complex("pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(dock_5), dock_5)"),
        "E0581",
    );
    assert!(
        m.starts_with(
            "`rc(dock_5)` is not a part of a strand of `c`: written out it is \"AAGGTTGAG\""
        ),
        "{m}"
    );
    assert!(
        m.contains("`probe_5` = \"CTCAACCTT\" + \"CAAGCGGGAA\" + rc(site.up)"),
        "{m}"
    );
    // The whole site is two parts of the target; a slice of a part is a part of nothing.
    let found = messages(
        &complex(
            "pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem)[1 .. 4], stem[7 .. 10])",
        ),
        "E0581",
    );
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found[0].contains("no listed strand holds that as a contiguous piece"));
    assert!(found[0].ends_with("not sequences that happen to occur in them"));
    // A part that two strands hold (or one strand twice): which copy pairs is not said.
    let body = "oligo twice = stem + \"TT\" + stem
oligo other = rc(stem)
complex c(strands: [twice, other], helices: [pair(stem, rc(stem))],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c, at: amp)
";
    let tail = "select {\n  spacing(2 nt)\n}\nemit probe_5, probe_3, twice, other\n";
    let a = upl_check::analyze(&format!("{HEAD}{body}{tail}"));
    let errors: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
    assert_eq!(errors.len(), 1, "{:#?}", a.diagnostics);
    assert_eq!(errors[0].code, "E0581");
    assert!(
        errors[0].message.starts_with(
            "`stem` occurs 2 times in the strands of `c` (`twice` at piece 1, `twice` at piece 3)"
        ),
        "{}",
        errors[0].message
    );
}

#[test]
fn e0582_two_parts_that_are_not_complements_by_construction() {
    let found = messages(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.down), pair(arm_3, site.up), pair(rc(stem), stem)],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c)
",
        "E0582",
    );
    assert_eq!(found.len(), 2, "{found:?}");
    let m = &found[0];
    assert!(
        m.starts_with(
            "`arm_5` and `site.down` are not reverse complements by construction: the first \
             is rc(site.up), the reverse complement of the second is rc(site.down)"
        ),
        "{m}"
    );
    // The same orientation twice is no helix either.
    let body = "oligo copy per design = stem + \"TT\"
oligo other per design = \"AA\" + stem
complex c(strands: [copy, other], helices: [pair(stem + \"TT\", \"AA\" + stem)],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_dg(c, at: amp)
";
    let m = only(body, "E0582");
    assert!(
        m.contains("are not reverse complements by construction"),
        "{m}"
    );
}

#[test]
fn e0583_a_helix_within_one_strand_or_a_part_in_two_helices() {
    let body = "oligo hairpin per design = stem + \"TTTT\" + rc(stem)
oligo other per design = rc(stem) + \"AA\"
complex c(strands: [hairpin, other], helices: [pair(stem + \"TTTT\", \"AAAA\" + rc(stem))],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_dg(c, at: amp)
";
    // `"AAAA" + rc(stem)` is no part; the helix inside the hairpin is.
    assert!(codes(body).contains(&"E0581"));
    let body = "oligo hairpin per design = stem + \"TTTT\" + \"CAAGCGGGAA\"
oligo other per design = \"AA\"
complex c(strands: [hairpin, other], helices: [pair(stem, \"CAAGCGGGAA\")],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_dg(c, at: amp)
";
    let m = only(body, "E0583");
    assert!(
        m.starts_with("both parts of this `pair` are on strand `hairpin`: a helix within one strand is a hairpin"),
        "{m}"
    );
    let found = messages(
        "oligo third per design = rc(arm_5_fixed) + \"TT\"
part arm_5_fixed = \"ACGTTGCAAGGC\"
oligo first per design = arm_5_fixed
oligo second per design = \"AA\" + rc(arm_5_fixed)
complex c(strands: [first, second, third],
  helices: [pair(arm_5_fixed, \"GCCTTGCAACGT\"), pair(\"ACGTTGCAAGGC\", rc(arm_5_fixed))],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_dg(c, at: amp)
",
        "E0581",
    );
    // The complement occurs on two strands: the pair cannot say which one.
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found[0].contains("occurs 2 times"), "{found:?}");
    let m = only(
        "part pa = \"ACGTTGCAAGGC\"
part pb = \"GGATCGATTTGC\"
oligo first per design = pa + pb
oligo second per design = rc(pb) + rc(pa)
complex c(strands: [first, second],
  helices: [pair(pa, rc(pa)), pair(pa + pb, rc(pb) + rc(pa))],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_dg(c, at: amp)
",
        "E0583",
    );
    assert!(
        m.starts_with("this `pair` uses a part that `pair(pa, rc(pa))` already pairs"),
        "{m}"
    );
}

#[test]
fn e0584_helices_that_do_not_hold_the_strands_together() {
    let m = only(
        "complex c(strands: [target, probe_5, probe_3, amplifier],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c)
",
        "E0584",
    );
    assert!(
        m.starts_with(
            "the helices of `c` do not connect its strands: [target, probe_5, probe_3] and \
             [amplifier] have no helix between them"
        ),
        "{m}"
    );
    let m = only(
        "complex c(strands: [target, probe_5, probe_3], helices: [],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c)
",
        "E0584",
    );
    assert!(m.starts_with("complex `c` declares no helix"), "{m}");
    // Without a strand the rest falls apart: the answer is 0 by declaration.
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down)],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c, without: target)
",
        "E0584",
    );
    assert!(
        m.starts_with(
            "without `target` the helices of `c` do not connect what is left: [probe_5] and \
             [probe_3] have no helix between them"
        ),
        "{m}"
    );
}

#[test]
fn e0585_the_junction_energy_is_required_with_its_source() {
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)])
measure x = complex_fraction(c)
",
        "E0585",
    );
    assert!(m.starts_with("complex `c` has no `junction:`"), "{m}");
    assert!(m.contains("it has no default"), "{m}");
    assert!(
        m.contains("junction: 0 kcal/mol from \"assumed, not measured\""),
        "{m}"
    );
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: -2.5 kcal/mol)
measure x = complex_fraction(c)
",
        "E0585",
    );
    assert!(
        m.starts_with("the junction energy of complex `c` has no source"),
        "{m}"
    );
    assert!(
        m.contains("junction: -2.5 kcal/mol from \"assumed, not measured\""),
        "{m}"
    );
    // A `from` on the declaration is not the source of the number.
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 1 kcal/mol) from \"a paper\"
measure x = complex_fraction(c)
",
        "E0585",
    );
    assert!(m.contains("has no source"), "{m}");
    // The value is an energy.
    let wrong = codes(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 3 from \"assumed\")
measure x = complex_fraction(c)
",
    );
    assert_eq!(wrong, ["E0203"]);
}

#[test]
fn e0586_without_names_a_strand_of_the_complex() {
    let m = only(
        &format!("{TWJ}measure x = complex_fraction(twj, without: stem)\n"),
        "E0586",
    );
    assert_eq!(
        m,
        "`without:` names a strand of the complex, but `stem` is not one of `twj`; its strands \
         are `target`, `probe_5`, `probe_3`, `amplifier`"
    );
}

#[test]
fn the_complex_and_its_arguments_by_name() {
    // No such complex.
    let m = only(
        &format!("{TWJ}measure x = complex_fraction(tjw)\n"),
        "E0300",
    );
    assert!(m.contains("unknown complex `tjw`"), "{m}");
    assert!(m.contains("`twj`"), "{m}");
    let m = only("measure x = complex_fraction(twj)\n", "E0300");
    assert!(m.contains("the protocol declares none"), "{m}");
    // A name used twice.
    let found = codes(&format!(
        "{TWJ}part twj = \"ACGT\"\nmeasure x = complex_fraction(twj)\n"
    ));
    assert!(found.contains(&"E0100"), "{found:?}");
    let found = codes(&format!("{TWJ}{TWJ}measure x = complex_fraction(twj)\n"));
    assert!(found.contains(&"E0100"), "{found:?}");
    // Arguments of the declaration.
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [pair(arm_5, site.up), pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 0 kcal/mol from \"assumed\", stoichiometry: 2)
measure x = complex_fraction(c)
",
        "E0302",
    );
    assert!(
        m.contains("unknown argument `stoichiometry` of `complex`"),
        "{m}"
    );
    let m = only(
        "complex c(strands: [target, probe_5, probe_3],
  helices: [arm_5, pair(arm_3, site.down), pair(rc(stem), stem)],
  junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c)
",
        "E0200",
    );
    assert!(
        m.starts_with("a helix is written `pair(PART, PART)`"),
        "{m}"
    );
    let found = codes(
        "complex c(helices: [pair(rc(stem), stem)], junction: 0 kcal/mol from \"assumed\")
measure x = complex_fraction(c)
",
    );
    assert_eq!(found, ["E0201"]);
    // Conditions: from the call or the experiment block, with what the function reads.
    let no_probe = "conditions bare(temperature: 37 C, sodium: 300 mM)\n";
    let found = codes(&format!(
        "{no_probe}{TWJ}measure x = complex_fraction(twj, at: bare)\nmeasure y = complex_dg(twj, at: bare)\n"
    ));
    assert_eq!(found, ["W0035", "E0501", "W0035"], "{found:?}");
}

#[test]
fn the_target_as_a_strand_needs_its_type() {
    let src = format!("{HEAD}{TWJ}measure x = complex_fraction(twj, at: amp)\n{TAIL}")
        .replace("  target rna\n", "");
    let a = upl_check::analyze(&src);
    let errors: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
    assert_eq!(errors.len(), 1, "{:#?}", a.diagnostics);
    assert_eq!(errors[0].code, "E0531");
    assert!(errors[0]
        .message
        .starts_with("complex `twj` has the target as a strand and needs its type"));
}

#[test]
fn explain_shows_the_complex_with_its_derived_junctions() {
    let p = protocol(&format!(
        "{TWJ}measure whole = complex_fraction(twj, at: amp)\nrequire whole >= 50 %\n"
    ));
    let text = upl_check::explain::to_text(&p);
    for line in [
        "complex twj    [4 strands; 5 helices; 2 junction(s) derived]",
        "    strands: target, probe_5, probe_3, amplifier    [written; anchor target; target rna]",
        "    helix h2: pair(rc(stem), stem)    [written; probe_5 - probe_3; DNA/DNA; reverse complements by construction]",
        "    helix h0: pair(arm_5, site.up)    [written; probe_5 - target; RNA/DNA; reverse complements by construction]",
        "    junction: h0 h1 h2    [derived: 3-way junction; the helix ends meet with 0 nt between them]",
        "    junction: h2 h3 h4    [derived: 3-way junction; the helix ends meet with 0 nt between them]",
        "    junction energy: 0 kcal/mol    [written; user-supplied, once per junction whose helices are all formed; not a parameter of the compiler]",
        "      from \"assumed, not measured\"",
        "measure whole = complex_fraction    [float]",
        "    (complex): twj    [written; enumeration]",
    ] {
        assert!(text.contains(&format!("{line}\n")), "{line}\nnot in:\n{text}");
    }
    // The sequences the checker adds for the executor are not arguments anyone wrote.
    assert!(!text.contains("    strands: [site"), "{text}");
    let json = upl_check::explain::to_json(&p);
    let c = &json["complexes"][0];
    assert_eq!(c["name"], "twj");
    assert_eq!(c["anchor"], "target");
    assert_eq!(c["junctions"][1]["helices"], serde_json::json!([2, 3, 4]));
    assert_eq!(c["junctions"][1]["kind"], "3-way junction");
    assert_eq!(c["junction"]["from"][0], "assumed, not measured");
    assert_eq!(c["helices"][0]["parameters"], "RNA/DNA");
    // A protocol without a complex has no such key.
    let plain = protocol("measure g = gc(site)\nrequire g <= 90 %\n");
    assert!(upl_check::explain::to_json(&plain)
        .get("complexes")
        .is_none());
}

// Copies of a strand, a concentration per strand and later steps (`upl.md` 23.5).

/// A primary with three arms two bases apart, the secondary that binds one, and conditions
/// that give each a concentration.
const AMP: &str = "part arm = \"CTCAACCTTCAACCTACA\"
oligo primary per design = \"GG\" + arm + \"TT\" + arm + \"TT\" + arm
oligo secondary per design = rc(arm) + \"AA\"
conditions mix(temperature: 22 C, sodium: 975 mM, strands: {primary: 1 uM, secondary: 3 uM})
conditions later(temperature: 37 C, sodium: 300 mM)
";

const AMP3: &str = "complex ampx(strands: [primary, secondary * 3], helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from \"independent sites\")
";

fn sites_model(p: &Protocol, measure: &str) -> bool {
    let m = p.measures.iter().find(|m| m.name == measure).unwrap();
    m.call.word(upl_check::hir::COMPLEX_MODEL) == Some(upl_check::hir::COMPLEX_MODEL_SITES)
}

#[test]
fn copies_of_a_strand_are_identical_sites_of_the_other() {
    let body = format!(
        "{AMP}{AMP3}measure occ = complex_occupancy(ampx, at: mix)
measure whole = complex_fraction(ampx, at: mix, then: [amp, later], dilution: 20)
"
    );
    let p = protocol(&body);
    let c = &p.complexes[0];
    assert_eq!(c.copies(), 3);
    assert_eq!(c.strands[0].copies, 1);
    assert_eq!(c.strands[1].copies, 3);
    assert!(c.is_sites());
    // `primary` is "GG" + arm + "TT" + arm + "TT" + arm: the arm is pieces 2, 4 and 6.
    assert_eq!(c.sites, [(1, 2), (3, 4), (5, 6)]);
    assert!(!c.sites_abut());
    assert!(c.junctions.is_empty());
    assert_eq!(c.helices.len(), 1);
    assert_eq!(
        c.text(),
        "complex ampx(strands: [primary, secondary * 3], helices: [pair(arm, rc(arm))], \
         junction: 0 kcal/mol from \"independent sites\")"
    );
    assert!(sites_model(&p, "occ") && sites_model(&p, "whole"));
    // The added argument is not part of the call as written.
    let whole = p.measures.iter().find(|m| m.name == "whole").unwrap();
    assert_eq!(
        whole.call.text(),
        "complex_fraction(ampx, at: mix, then: [amp, later], dilution: 20)"
    );
    // Each measurement: uncalibrated (W0035), and an equilibrium of independent sites.
    let warned = codes(&body);
    assert_eq!(warned.iter().filter(|c| **c == "W0035").count(), 2);
    assert_eq!(warned.iter().filter(|c| **c == "W0038").count(), 2);
    let said = messages(&body, "W0038");
    assert!(
        said[0].starts_with(
            "`complex_occupancy` of `ampx` is the equilibrium of 3 identical independent \
             sites with both strands at their stated totals. Kinetic stability"
        ),
        "{}",
        said[0]
    );
    assert!(
        said[1].contains(
            "Each `then:` step is the equilibrium at the totals divided by `dilution:`, and \
             the value is the lowest of the steps: with the free strand washed away the \
             equilibrium is the complex fallen apart"
        ),
        "{}",
        said[1]
    );
    for m in &said {
        assert!(
            m.ends_with(
                "Kinetic stability (rates, lifetimes), modified nucleotides (a strand is \
                 scored as DNA) and a strand that bridges two sites or two carriers are not \
                 modelled"
            ),
            "{m}"
        );
    }
    let explained = upl_check::explain::to_text(&p);
    assert!(
        explained.contains("    strands: primary, secondary * 3    [written; anchor primary]"),
        "{explained}"
    );
    assert!(
        explained.contains("    sites: 3 on primary    [derived: the paired part stands at pieces 2, 4, 6 of the strand"),
        "{explained}"
    );
}

#[test]
fn one_helix_between_two_oligos_is_one_site_when_a_strand_has_its_own_concentration() {
    const ONE: &str = "oligo carrier per design = \"GG\" + stem
oligo binder per design = rc(stem) + \"AA\"
oligo other per design = \"ACGTTGCA\"
conditions own(temperature: 22 C, sodium: 975 mM, probe: 50 nM, strands: {binder: 1 uM})
conditions elsewhere(temperature: 22 C, sodium: 975 mM, probe: 50 nM, strands: {other: 1 uM})
complex one(strands: [carrier, binder], helices: [pair(stem, rc(stem))],
  junction: 0 kcal/mol from \"none\")
";
    // At conditions whose `strands:` names one of its strands, and with `then:`, the
    // evaluation is that of identical sites; at conditions that name none, and at plain
    // conditions, it is what it was.
    let body = format!(
        "{ONE}measure own_c = complex_fraction(one, at: own)
measure other_c = complex_fraction(one, at: elsewhere)
measure plain_c = complex_fraction(one, at: amp)
measure then_c = complex_fraction(one, at: amp, then: [hyb])
measure occ_c = complex_occupancy(one, at: amp)
measure dg_c = complex_dg(one, at: own)
"
    );
    let p = protocol(&body);
    assert_eq!(p.complexes[0].copies(), 1);
    assert!(p.complexes[0].sites.is_empty());
    assert!(sites_model(&p, "own_c"));
    assert!(!sites_model(&p, "other_c"));
    assert!(!sites_model(&p, "plain_c"));
    assert!(sites_model(&p, "then_c"));
    assert!(sites_model(&p, "occ_c"));
    assert!(!sites_model(&p, "dg_c"));
    let warned = codes(&body);
    assert_eq!(warned.iter().filter(|c| **c == "W0035").count(), 6);
    assert_eq!(warned.iter().filter(|c| **c == "W0038").count(), 3);
    assert!(messages(&body, "W0038")[0].contains("1 identical independent site with"));
}

#[test]
fn e0587_copies_that_cannot_be_used() {
    for (strands, said) in [
        (
            "[primary, secondary * 1]",
            "`NAME * n` is n copies of a strand, with n at least 2; one copy is the name alone",
        ),
        (
            "[primary, secondary * 2.5]",
            "copies of a strand are written `NAME * n`: the name of an oligo and a whole \
             number, e.g. `secondary * 4`",
        ),
        (
            "[primary, 3 * secondary]",
            "copies of a strand are written `NAME * n`",
        ),
        (
            "[primary * 3, secondary]",
            "the first strand is the one the fractions are fractions of and takes no copies: \
             list the strand that carries the 3 sites first and `primary * 3` after it",
        ),
    ] {
        let m = only(
            &format!(
                "{AMP}{}measure x = complex_occupancy(ampx, at: mix)\n",
                AMP3.replace("[primary, secondary * 3]", strands)
            ),
            "E0587",
        );
        assert!(m.starts_with(said), "{strands}: {m}");
    }
    let m = only(
        "complex cx(strands: [target * 2, probe_5], helices: [pair(arm_5, site.up)],
  junction: 0 kcal/mol from \"x\")
measure x = complex_fraction(cx)
",
        "E0587",
    );
    assert!(m.starts_with("`target` takes no copies"), "{m}");
    // No single free energy of n independent sites.
    let m = only(
        &format!("{AMP}{AMP3}measure x = complex_dg(ampx, at: amp)\n"),
        "E0587",
    );
    assert!(
        m.starts_with(
            "`complex_dg` is not defined for `ampx`, which has `secondary * 3`: the complex \
             is 3 independent sites and has no single free energy. One site is `duplex_dg` \
             of the paired part"
        ),
        "{m}"
    );
}

#[test]
fn e0588_the_paired_part_once_per_copy() {
    // Three arms on the primary, four copies said.
    let m = only(
        &format!(
            "{AMP}{}measure x = complex_occupancy(ampx, at: mix)\n",
            AMP3.replace("secondary * 3", "secondary * 4")
        ),
        "E0588",
    );
    assert!(
        m.starts_with(
            "`arm` occurs 3 times on `primary`, and `secondary * 4` says 4 copies: every \
             copy binds a site of its own, so the paired part stands exactly 4 times on the \
             other strand. The strands: `primary` = \"GG\" + \"CTCAACCTTCAACCTACA\" + \"TT\" + "
        ),
        "{m}"
    );
    // One arm, two copies.
    let m = only(
        "part arm = \"CTCAACCTTCAACCTACA\"
oligo primary per design = \"GG\" + arm
oligo secondary per design = rc(arm) + \"AA\"
complex ampx(strands: [primary, secondary * 2], helices: [pair(arm, rc(arm))],
  junction: 0 kcal/mol from \"x\")
measure x = complex_occupancy(ampx, at: amp)
",
        "E0588",
    );
    assert!(m.starts_with("`arm` occurs 1 time on `primary`"), "{m}");
    // The copied strand holds the part twice: which one binds is not said (the rule that
    // was there).
    let m = only(
        &format!(
            "{}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n",
            AMP.replace("rc(arm) + \"AA\"", "rc(arm) + \"AA\" + rc(arm)")
        ),
        "E0581",
    );
    assert!(m.contains("occurs 2 times in the strands of `ampx`"), "{m}");
}

#[test]
fn e0589_only_one_helix_between_two_oligos_is_identical_sites() {
    // Copies next to other helices.
    let m = only(
        "oligo third per design = rc(dock_5)
complex cx(strands: [probe_5, probe_3 * 2, third],
  helices: [pair(rc(stem), stem), pair(dock_5, rc(dock_5))],
  junction: 0 kcal/mol from \"x\")
measure x = complex_fraction(cx, at: amp)
",
        "E0589",
    );
    assert!(
        m.starts_with(
            "complex `cx` has `probe_3 * 2` and 3 strands, 2 helices: copies are modelled as \
             identical independent sites, which is one helix between two oligos, repeated"
        ),
        "{m}"
    );
    // Two copied strands: each is named with its own count.
    let m = only(
        "oligo third per design = rc(dock_5)
complex cx(strands: [probe_5, probe_3 * 2, third * 8],
  helices: [pair(rc(stem), stem), pair(dock_5, rc(dock_5))],
  junction: 0 kcal/mol from \"x\")
measure x = complex_fraction(cx, at: amp)
",
        "E0589",
    );
    assert!(
        m.starts_with(
            "complex `cx` has `probe_3 * 2` and `third * 8` and 3 strands, 2 helices: copies \
             are modelled as identical independent sites, which is one helix between two \
             oligos, repeated (as `probe_3 * 2`: 2 sites on one strand, one `probe_3` on each)"
        ),
        "{m}"
    );
    assert!(!m.contains("probe_3 * 8"), "{m}");
    // The occupancy of a site, later steps, and a strand with its own concentration, on a
    // complex of more strands.
    for (measure, said) in [
        (
            "measure x = complex_occupancy(twj, at: amp)",
            "`complex_occupancy` is the occupancy of one site, and that is defined for one \
             helix between two oligos (identical independent sites); `twj` has 4 strands and \
             5 helices, and the target, which has no concentration in this model, is one of \
             them.",
        ),
        (
            "measure x = complex_fraction(twj, at: amp, then: [hyb], dilution: 10)",
            "`then:` and `dilution:` follow a complex of identical sites, and that is defined \
             for one helix between two oligos",
        ),
        (
            "conditions own(temperature: 22 C, sodium: 975 mM, probe: 50 nM, strands: {amplifier: 1 uM})
measure x = complex_fraction(twj, at: own)",
            "conditions `own` give `amplifier` a concentration of its own (`strands:`), and a \
             complex with one is evaluated with both strands finite, and that is defined for \
             one helix between two oligos",
        ),
    ] {
        let m = only(&format!("{TWJ}{measure}\n"), "E0589");
        assert!(m.starts_with(said), "{measure}: {m}");
        assert!(
            m.ends_with(
                "measure it at conditions whose `strands:` names none of its strands, without \
                 `then:`"
            ),
            "{m}"
        );
    }
    // The target and one probe: one helix, but the target has no concentration.
    let m = only(
        "complex cx(strands: [target, probe_5], helices: [pair(arm_5, site.up)],
  junction: 0 kcal/mol from \"x\")
measure x = complex_occupancy(cx, at: amp)
",
        "E0589",
    );
    assert!(
        m.contains("`cx` has 2 strands and 1 helices, and the target"),
        "{m}"
    );

    // Sites that touch: with a junction energy a site would depend on its neighbour.
    let touching = AMP.replace(
        "\"GG\" + arm + \"TT\" + arm + \"TT\" + arm",
        "\"GG\" + arm + arm + arm",
    );
    let m = only(
        &format!(
            "{touching}{}measure x = complex_occupancy(ampx, at: mix)\n",
            AMP3.replace("0 kcal/mol", "-1 kcal/mol")
        ),
        "E0589",
    );
    assert!(
        m.starts_with(
            "the sites of `ampx` stand next to each other on `primary` with no base between \
             them, so two bound copies stack across a nick, and `junction: -1 kcal/mol` \
             would make a site depend on its neighbour"
        ),
        "{m}"
    );
    // With 0 kcal/mol they are taken as independent, and `explain` says that they touch.
    let p = protocol(&format!(
        "{touching}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n"
    ));
    assert!(p.complexes[0].sites_abut());
    assert!(upl_check::explain::to_text(&p)
        .contains("adjacent sites touch, and no stacking between bound neighbours is counted"));
    // Sites apart: the junction energy is not used, whatever it is.
    let p = protocol(&format!(
        "{AMP}{}measure x = complex_occupancy(ampx, at: mix)\n",
        AMP3.replace("0 kcal/mol", "-1 kcal/mol")
    ));
    assert!(p.complexes[0].junctions.is_empty());
}

#[test]
fn e0590_strands_of_conditions_are_oligos() {
    for (entry, said) in [
        (
            "arm: 1 uM",
            "a key of `strands` is the name of an oligo (a strand that has a concentration), \
             but `arm` is a part",
        ),
        ("nothing: 1 uM", "unknown oligo `nothing`"),
        (
            "target: 1 uM",
            "a key of `strands` is the name of an oligo; the target has no concentration in \
             this model",
        ),
        (
            "hyb: 1 uM",
            "a key of `strands` is the name of an oligo (a strand that has a concentration), \
             but `hyb` is",
        ),
    ] {
        let m = only(
            &format!(
                "{}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n",
                AMP.replace("secondary: 3 uM", &format!("secondary: 3 uM, {entry}"))
            ),
            "E0590",
        );
        assert!(m.starts_with(said), "{entry}: {m}");
    }
    // The rules of every map and of every concentration hold.
    let with = |entry: &str| {
        codes(&format!(
            "{}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n",
            AMP.replace("secondary: 3 uM", entry)
        ))
    };
    assert!(
        with("primary: 2 uM").contains(&"E0110"),
        "{:?}",
        with("primary: 2 uM")
    );
    assert!(
        with("secondary: 0 uM").contains(&"E0207"),
        "{:?}",
        with("secondary: 0 uM")
    );
    assert!(
        with("secondary: 3 nt").contains(&"E0204"),
        "{:?}",
        with("secondary: 3 nt")
    );
}

#[test]
fn e0591_later_steps_and_the_dilution_before_them() {
    let with = |measure: &str| format!("{AMP}{AMP3}measure x = {measure}\n");
    let m = only(
        &with("complex_occupancy(ampx, at: mix, dilution: 20)"),
        "E0591",
    );
    assert!(
        m.starts_with(
            "`dilution:` is the dilution before the steps of `then:`, and there is no `then:`"
        ),
        "{m}"
    );
    let m = only(&with("complex_occupancy(ampx, at: mix, then: [])"), "E0591");
    assert!(m.starts_with("`then:` lists the later steps"), "{m}");
    // A dilution is a factor of at least 1, and a step is a `conditions` declaration.
    let below = codes(&with(
        "complex_occupancy(ampx, at: mix, then: [later], dilution: 0.5)",
    ));
    assert!(below.contains(&"E0207"), "{below:?}");
    let not_conditions = codes(&with("complex_occupancy(ampx, at: mix, then: [primary])"));
    assert!(
        not_conditions.iter().any(|c| c.starts_with('E')),
        "{not_conditions:?}"
    );
}

#[test]
fn every_strand_has_a_concentration_and_every_step_its_conditions() {
    // No entry for `secondary` and no `probe` to stand in for it.
    let m = only(
        &format!(
            "{}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n",
            AMP.replace(", secondary: 3 uM", "")
        ),
        "E0501",
    );
    assert!(
        m.starts_with(
            "`complex_occupancy` needs a concentration for `secondary`: conditions `mix` \
             have no entry for it in `strands:` and no `probe`"
        ),
        "{m}"
    );
    // With `probe`, the strand without an entry is at `probe`.
    let p = protocol(&format!(
        "{}{AMP3}measure x = complex_occupancy(ampx, at: mix)\n",
        AMP.replace(", secondary: 3 uM})", "}, probe: 3 uM)")
    ));
    assert!(sites_model(&p, "x"));
    // A step declares temperature and salt; it needs no `probe`.
    let m = only(
        &format!(
            "{}{AMP3}measure x = complex_occupancy(ampx, at: mix, then: [later])\n",
            AMP.replace(
                "later(temperature: 37 C, sodium: 300 mM)",
                "later(temperature: 37 C)"
            )
        ),
        "E0501",
    );
    assert!(
        m.starts_with(
            "`complex_occupancy` reads `sodium` of every step of `then:`, which conditions \
             `later` do not declare"
        ),
        "{m}"
    );
    // The evaluation of one concentration at conditions whose `strands:` names no strand
    // of the complex still reads `probe`.
    let m = only(
        &format!(
            "{AMP}oligo anti per design = rc(stem)
oligo sense per design = stem + \"AA\"
complex cx(strands: [sense, anti], helices: [pair(stem, rc(stem))], junction: 0 kcal/mol from \"x\")
measure x = complex_fraction(cx, at: mix)
"
        ),
        "E0501",
    );
    assert!(
        m.starts_with(
            "`complex_fraction` reads `probe`, which conditions `mix` do not declare: their \
             `strands:` names no strand of `cx`"
        ),
        "{m}"
    );
}
