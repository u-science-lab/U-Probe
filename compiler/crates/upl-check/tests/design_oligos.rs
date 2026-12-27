//! Design-level oligos (`compiler/spec/upl.md` 21) in the checker: levels, the measurements
//! and requirements that belong to them, the parts only they read, and what stays as it was.

use upl_check::hir::{Per, Protocol};

const HEAD: &str = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\" with readout R1
  sequence b = \"TTGACCGTAGCATCGGATACCTGAAGCTTGCATGCCTGCA\" with readout R2
}
table readout(arm: seq, min_gc: float) {
  R1 = [\"ACACTACCACCATTTCCTAT\", 0.3]
  R2 = [\"AAACACACACTAAACCACCC\", 0.3]
  R3 = [\"ATCCTCCTTCAATACATCCC\", 0.3]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM)
site = windows(literal(), length: 25 nt)
template tailed(binding: seq, arm: seq, copies: int) = binding + join(for k in 1 .. copies: \"TT\" + arm)
";

const BODY: &str = "part spacer = \"TT\"
part arm_rc = rc(readout.arm)
oligo readout_probe per row of readout = readout.arm
oligo bridge per design = tailed(repeat(\"ACGT\", 3), \"GGA\", copies: 2) + spacer
oligo primer per target = \"AA\" + arm_rc
oligo probe = rc(site) + spacer + rc(readout_probe)
modify readout_probe(three_prime: fluorophore(\"Cy5\"))
measure target_gc = gc(site)
measure readout_gc = gc(readout_probe)
measure bridge_hairpin = hairpin_dg(bridge, at: hyb)
measure probe_bridge = dimer_dg(probe, with: bridge, at: hyb)
require target_gc in 0.2 .. 0.8
require readout_gc >= readout.min_gc
require bridge_hairpin >= -3 kcal/mol
emit probe
";

fn checked(body: &str) -> upl_check::Analysis {
    upl_check::analyze(&format!("{HEAD}{body}"))
}

fn protocol(body: &str) -> Protocol {
    let a = checked(body);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    a.protocol.unwrap()
}

fn codes(body: &str) -> Vec<&'static str> {
    checked(body).diagnostics.iter().map(|d| d.code).collect()
}

fn errors(body: &str) -> Vec<&'static str> {
    let mut found = codes(body);
    found.retain(|c| c.starts_with('E'));
    found
}

#[test]
fn levels_measurements_and_requirements_are_resolved() {
    assert!(codes(BODY).is_empty(), "{:?}", codes(BODY));
    let p = protocol(BODY);
    let seq = |name: &str| p.sequences.iter().find(|s| s.name == name).unwrap();
    let table = p.tables.iter().position(|t| t.name == "readout").unwrap();
    assert_eq!(seq("readout_probe").per, Some(Per::Row(table)));
    assert_eq!(seq("bridge").per, Some(Per::Design));
    assert_eq!(seq("primer").per, Some(Per::Target));
    assert_eq!(seq("probe").per, None);
    // `spacer` is read by the probe too: a column. `arm_rc` only by `primer`.
    assert!(!seq("spacer").design_only);
    assert!(seq("arm_rc").design_only);
    // Templates, `join` and `repeat` are expanded: the length is static.
    assert_eq!(seq("bridge").len.map(|l| (l.min, l.max)), Some((24, 24)));
    let measure = |name: &str| p.measures.iter().find(|m| m.name == name).unwrap();
    let of = |name: &str| measure(name).of.map(|i| p.sequences[i].name.as_str());
    assert_eq!(of("readout_gc"), Some("readout_probe"));
    assert_eq!(of("bridge_hairpin"), Some("bridge"));
    // A measurement that also reads a candidate is the candidate's.
    assert_eq!(of("probe_bridge"), None);
    assert_eq!(of("target_gc"), None);
    let levels: Vec<Option<Per>> = p.requires.iter().map(|r| r.design).collect();
    assert_eq!(levels, [None, Some(Per::Row(table)), Some(Per::Design)]);
    // Not emitted, and no `E0104` for it.
    let emitted: Vec<&str> = p
        .emit
        .iter()
        .map(|i| p.sequences[*i].name.as_str())
        .collect();
    assert_eq!(emitted, ["probe"]);
    // The default summary lists the measurements of candidates only.
    let columns = p.summary.arg("columns").unwrap().value.text();
    assert_eq!(columns, "[target_gc, probe_bridge]");
}

#[test]
fn explain_names_the_level() {
    let json = upl_check::explain::to_json(&protocol(BODY));
    let text = json.to_string();
    assert!(text.contains("\"per\":\"per row of readout\""), "{text}");
    assert!(text.contains("\"per\":\"per design\""));
    assert!(text.contains("\"design_only\":true"));
}

#[test]
fn site_and_index_inside_are_static_errors() {
    assert_eq!(
        errors("oligo x per design = rc(site)\noligo probe = rc(site)\nemit probe\n"),
        ["E0562"]
    );
    assert_eq!(
        errors(
            "oligo x per target = cycle([\"A\", \"C\"], index)\noligo probe = rc(site)\nemit probe\n"
        )
        .iter()
        .filter(|c| **c == "E0563")
        .count(),
        1
    );
    // Through a part: at the name of the part, with the place of `site` as a label.
    let a = checked(
        "part binding = rc(site)\noligo x per row of readout = readout.arm + binding\noligo probe = binding\nemit probe\n",
    );
    let d = a.diagnostics.iter().find(|d| d.code == "E0562").unwrap();
    assert_eq!(d.labels.len(), 1);
    assert!(d.labels[0].message.contains("`site` is read here"));
}

#[test]
fn a_row_oligo_reads_a_table_no_target_binds() {
    let body = "table channel(dye_arm: seq) {\n  red = [\"ACGTACGTACGTACGTACGT\"]\n  far = [\"TTGACCGTAGCATCGGATAC\"]\n}\n\
        oligo detection per row of channel = channel.dye_arm\noligo probe = rc(site)\nemit probe\n";
    // `readout` is unused here: its own warning, nothing about `channel`.
    let found = codes(body);
    assert!(!found.contains(&"E0407"), "{found:?}");
    assert!(found.iter().all(|c| c.starts_with('W')), "{found:?}");
    // The same column read by a candidate needs the binding, as before.
    let found = codes(
        "table channel(dye_arm: seq) {\n  red = [\"ACGTACGTACGTACGTACGT\"]\n}\noligo probe = rc(site) + channel.dye_arm\nemit probe\n",
    );
    assert!(found.contains(&"E0407"), "{found:?}");
}

#[test]
fn a_protocol_without_design_level_oligos_is_unchanged() {
    let p = protocol(
        "part spacer = \"TT\"\noligo probe = rc(site) + spacer + readout.arm\nmeasure target_gc = gc(site)\nmeasure arm_gc = gc(readout.arm)\nrequire target_gc in 0.2 .. 0.8 and arm_gc >= readout.min_gc\nemit probe\n",
    );
    assert!(p
        .sequences
        .iter()
        .all(|s| s.per.is_none() && !s.design_only));
    assert!(p.measures.iter().all(|m| m.of.is_none()));
    assert!(p.requires.iter().all(|r| r.design.is_none()));
}

#[test]
fn a_modification_name_from_a_table_follows_the_level() {
    let head = "table channel(strand: seq, dye: text) {\n  red = [\"ACGTACGTACGTACGTACGT\", \"Atto647N\"]\n}\n\
        table colour(dye: text) {\n  R1 = [\"Cy5\"]\n  R2 = [\"Cy3\"]\n}\n\
        oligo detection per row of channel = channel.strand\n\
        oligo bridge per design = \"ACGTACGTACGTTTGGATTGGATT\"\n\
        oligo primer per target = \"AAGG\" + rc(readout.arm)\n\
        oligo probe = rc(site)\nemit probe\n";
    // Per row of a table no target binds: its own `text` column. Per target: a bound table.
    let ok = format!(
        "{head}modify detection(five_prime: fluorophore(channel.dye), three_prime: blocker(\"ddC\"))\n\
         modify primer(five_prime: label(\"biotin\"), internal: [nucleotide(\"LNA\", at: every(4))])\n"
    );
    assert_eq!(errors(&ok), [] as [&str; 0]);
    // For the design there is no row; per row, only the oligo's own table.
    for modify in [
        "modify bridge(five_prime: fluorophore(channel.dye))",
        "modify detection(five_prime: fluorophore(colour.dye))",
    ] {
        let a = checked(&format!("{head}{modify}\n"));
        let found: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
        assert_eq!(found.len(), 1, "{modify}: {found:#?}");
        assert_eq!(found[0].code, "E0564");
        assert!(found[0].message.starts_with("the `modify` of oligo `"));
    }
    // An emitted oligo still needs the binding.
    assert_eq!(
        errors(&format!(
            "{head}modify probe(five_prime: fluorophore(channel.dye))\n"
        )),
        ["E0407"]
    );
}

fn messages(body: &str, code: &str) -> Vec<(String, String)> {
    let src = format!("{HEAD}{body}");
    let a = upl_check::analyze(&src);
    a.diagnostics
        .iter()
        .filter(|d| d.code == code)
        .map(|d| (d.message.clone(), src[d.span.start..d.span.end].to_string()))
        .collect()
}

#[test]
fn an_ambiguity_code_in_a_design_level_oligo_is_reported() {
    // The second table is ordered from as the probe table is: the rule of `W0022` and its
    // exemption for a literal of `N` only are those of an emitted oligo.
    let body = BODY.replace("+ spacer\n", "+ spacer + \"ACRYT\" + \"NNNN\"\n");
    let found = messages(&body, "W0022");
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        found[0]
            .0
            .starts_with("the design-level oligo `bridge` carries `R`, `Y` from this literal"),
        "{}",
        found[0].0
    );
    assert_eq!(found[0].1, "\"ACRYT\"");
    // Through a part that only a design-level oligo reads.
    let body = BODY.replace("part arm_rc = rc(readout.arm)", "part arm_rc = \"AW\"");
    let found = messages(&body, "W0022");
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(found[0].0.contains("design-level oligo `primer`"));
    // A design-level oligo that an emitted oligo reads is reported once, at the emitted one.
    let body = BODY.replace("= readout.arm\n", "= readout.arm + \"S\"\n");
    let found = messages(&body, "W0022");
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(found[0].0.contains("the emitted oligo `probe`"));
}

#[test]
fn a_design_level_oligo_as_a_subject_says_what_is_missing() {
    let body = format!("{BODY}measure on_bridge = subject_dg(probe, on: dna(bridge), at: hyb)\n");
    let found = messages(&body, "E0551");
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        found[0]
            .0
            .contains("a design-level oligo cannot be a subject in this version"),
        "{}",
        found[0].0
    );
    assert!(!found[0].0.contains("depends on the candidate"));
    assert_eq!(found[0].1, "bridge");
}

#[test]
fn the_sequence_only_thermodynamic_measurements_are_all_allowed() {
    let body = format!(
        "{BODY}measure a = tm(bridge, at: hyb)\n\
         measure b = fold(bridge, at: hyb)\n\
         measure c = rna_dna_dg37(bridge)\n\
         measure d = duplex_dg(bridge, at: hyb, target: dna)\n\
         measure e = bound_fraction(bridge, at: hyb, target: dna)\n\
         measure f = dimer_dg(bridge, at: hyb)\n"
    );
    assert_eq!(errors(&body), [] as [&str; 0]);
    let p = protocol(&body);
    let e = p.measures.iter().find(|m| m.name == "e").unwrap();
    assert_eq!(e.of.map(|i| p.sequences[i].name.as_str()), Some("bridge"));
    // The message of the others names the allowed set and gives no reason that does not
    // hold for the call.
    let body = format!("{BODY}measure s = subject_dg(bridge, on: dna(readout.arm), at: hyb)\n");
    let found = messages(&body, "E0566");
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        found[0].0.ends_with(
            "the functions that read only sequences and conditions: gc, base_fraction, \
             length, max_homopolymer, max_tandem_repeat, max_window_count, tm, fold, \
             rna_dna_dg37, self_match, matches, hairpin_dg, dimer_dg, duplex_dg, \
             bound_fraction, cross_dg, cross_bound, complex_fraction, complex_dg, \
             complex_occupancy"
        ),
        "{}",
        found[0].0
    );
    assert!(!found[0].0.contains("needs a window"));
}

#[test]
fn a_modify_is_not_carried_into_an_oligo_that_concatenates_its_oligo() {
    // `probe` reads `rc(readout_probe)`: the complement is not the modified oligo.
    assert!(messages(BODY, "W0033").is_empty());
    // An emitted oligo and a design-level one, directly and through a part.
    let body = BODY
        .replace(
            "oligo primer per target = \"AA\" + arm_rc",
            "part tail = bridge + \"AA\"\noligo primer per target = tail + arm_rc",
        )
        .replace("rc(readout_probe)\n", "readout_probe\n")
        + "modify bridge(five_prime: label(\"biotin\"))\n";
    let found = messages(&body, "W0033");
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(
        found[0].0.starts_with(
            "`primer` concatenates the oligo `bridge`, which has a `modify`, and has none itself"
        ),
        "{}",
        found[0].0
    );
    assert_eq!(found[0].1, "tail");
    assert!(found[1]
        .0
        .starts_with("`probe` concatenates the oligo `readout_probe`"));
    assert_eq!(found[1].1, "readout_probe");
    // With a `modify` of its own the oligo is taken as written.
    let own = format!(
        "{body}modify probe(five_prime: phosphate)\nmodify primer(five_prime: phosphate)\n"
    );
    assert!(messages(&own, "W0033").is_empty());
    assert_eq!(errors(&own), [] as [&str; 0]);
}
