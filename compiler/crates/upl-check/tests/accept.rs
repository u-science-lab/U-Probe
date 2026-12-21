//! `accept reference_hits "reason"` (`compiler/spec/upl.md` 21.8) in the checker: where the
//! clause may stand, the reason it needs, what the resolved protocol and `explain` carry,
//! and that nothing else about the protocol changes.

use upl_check::hir::Acceptance;

const HEAD: &str = "protocol p
reference hg38
targets {
  gene GAPDH with readout R1
  gene ACTB with readout R2
}
";

const TABLE: &str = "table readout(arm: seq) {
  R1 = [\"ACACTACCACCATTTCCTAT\"]
  R2 = [\"AAACACACACTAAACCACCC\"]
}";

const TAIL: &str = "site = windows(mrna(), length: 25 nt)
oligo readout_probe per row of readout = readout.arm
oligo probe = rc(site) + rc(readout_probe)
measure target_gc = gc(site)
require target_gc in 0.2 .. 0.8
emit probe
";

fn source(table_clause: &str, anchor_clause: &str) -> String {
    format!(
        "{HEAD}{TABLE}{table_clause}\noligo anchor per design = repeat(\"T\", 30){anchor_clause}\n{TAIL}"
    )
}

fn codes(src: &str) -> Vec<&'static str> {
    upl_check::analyze(src)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect()
}

fn acceptance(declaration: &'static str, name: &str, reason: &str) -> Acceptance {
    Acceptance {
        declaration,
        name: name.into(),
        reason: reason.into(),
    }
}

#[test]
fn the_protocol_carries_the_clauses_in_declaration_order() {
    let src = source(
        " accept reference_hits \"published readouts\" from \"a paper\"",
        " accept reference_hits \"binds poly(A) by design\"",
    );
    let a = upl_check::analyze(&src);
    assert!(a.diagnostics.is_empty(), "{:#?}", a.diagnostics);
    assert_eq!(
        a.protocol.unwrap().accepted_reference_hits,
        [
            acceptance("table", "readout", "published readouts"),
            acceptance("oligo", "anchor", "binds poly(A) by design"),
        ]
    );
    let plain = upl_check::analyze(&source("", ""));
    assert!(plain.diagnostics.is_empty(), "{:#?}", plain.diagnostics);
    assert!(plain.protocol.unwrap().accepted_reference_hits.is_empty());
}

#[test]
fn the_clause_changes_nothing_else_of_the_protocol() {
    let with = upl_check::analyze(&source(
        " accept reference_hits \"published readouts\"",
        " accept reference_hits \"binds poly(A) by design\"",
    ))
    .protocol
    .unwrap();
    let without = upl_check::analyze(&source("", "")).protocol.unwrap();
    // Spans move with the text; what the plan is lowered from does not.
    assert_eq!(with.tables.len(), without.tables.len());
    for (a, b) in with.sequences.iter().zip(&without.sequences) {
        assert_eq!(
            (&a.name, a.per, a.len, a.expr.text()),
            (&b.name, b.per, b.len, b.expr.text())
        );
    }
    for (a, b) in with.tables.iter().zip(&without.tables) {
        assert_eq!((&a.name, &a.rows, &a.from), (&b.name, &b.rows, &b.from));
    }
}

#[test]
fn a_reason_is_required() {
    for reason in ["", " ", "\\\\"] {
        let empty = reason.trim().is_empty();
        let found = codes(&source("", &format!(" accept reference_hits \"{reason}\"")));
        assert_eq!(
            found,
            if empty { vec!["E0570"] } else { vec![] },
            "{reason:?}"
        );
        let found = codes(&source(&format!(" accept reference_hits \"{reason}\""), ""));
        assert_eq!(
            found,
            if empty { vec!["E0570"] } else { vec![] },
            "{reason:?}"
        );
    }
    let src = source("", " accept reference_hits \"\"");
    let a = upl_check::analyze(&src);
    let d = &a.diagnostics[0];
    assert_eq!(&src[d.span.start..d.span.end], "\"\"");
    assert_eq!(
        d.message,
        "`accept reference_hits` on oligo `anchor` needs a reason: say in the string why this sequence may share runs with the reference (\"binds poly(A) by design\")"
    );
    assert!(a.protocol.is_none());
}

#[test]
fn the_clause_stands_where_the_reference_check_reads() {
    let accept = " accept reference_hits \"why\"";
    // An oligo built per candidate, a part, a table without a sequence column.
    let probe = source("", "").replace(
        "oligo probe = rc(site) + rc(readout_probe)",
        &format!("oligo probe = rc(site) + rc(readout_probe){accept}"),
    );
    let part = source("", "").replace(
        "oligo probe = rc(site)",
        &format!("part linker = \"TT\"{accept}\noligo probe = linker + rc(site)"),
    );
    let table = format!(
        "{}table limits(min_gc: float) {{ a = [0.3] }}{accept}\n",
        source("", "")
    );
    for (src, what) in [
        (&probe, "oligo `probe` is built per candidate"),
        (&part, "part `linker` is a part"),
        (&table, "table `limits` has no sequence column"),
    ] {
        let a = upl_check::analyze(src);
        let found: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
        assert_eq!(found.len(), 1, "{:#?}", a.diagnostics);
        assert_eq!(found[0].code, "E0571");
        assert!(found[0].message.starts_with(what), "{}", found[0].message);
        assert_eq!(
            &src[found[0].span.start..found[0].span.end],
            accept.trim_start()
        );
    }
    // Every design level takes it; so do a component table and a generated one.
    for level in ["per design", "per target", "per row of readout"] {
        let src = source("", "").replace(
            "oligo readout_probe per row of readout = readout.arm",
            &format!("oligo readout_probe per row of readout = readout.arm\noligo extra {level} = \"ACGTACGTAC\" + readout.arm{accept}"),
        );
        let found: Vec<_> = codes(&src)
            .into_iter()
            .filter(|c| c.starts_with('E') && *c != "E0564")
            .collect();
        assert!(found.is_empty(), "{level}: {found:?}");
    }
}

/// A codebook consumes its readouts table: the table is no table of the resolved protocol,
/// and its clause is kept.
#[test]
fn the_readouts_table_of_a_codebook_keeps_its_clause() {
    let src = "protocol enc
reference offt
targets {
  gene UNIQ1
}
table myreadouts(probe: readout) {
  \"R1\" = [\"ATACACGTCAGCACGAAACT\"]
  \"R2\" = [\"CATTTTGGTACATGGTCTGG\"]
  \"R3\" = [\"TGTTGGCCCAGTGTGAATCG\"]
  \"R4\" = [\"GATGCATACGCCTTTACTTG\"]
} accept reference_hits \"R2 is planted\" from \"test\"
codebook code(binary(bits: 4, weight: 2, distance: 2), readouts: myreadouts) from \"test\"
site = windows(mrna(transcripts: all), length: 30 nt, step: 10 nt)
oligo probe = rc(code.readout(index)) + rc(site)
emit probe
";
    let a = upl_check::analyze(src);
    assert!(!a.has_errors(), "{:#?}", a.diagnostics);
    let p = a.protocol.unwrap();
    assert!(p.tables.iter().all(|t| t.name != "myreadouts"));
    assert_eq!(
        p.accepted_reference_hits,
        [acceptance("table", "myreadouts", "R2 is planted")]
    );
    let enc = a.encoding.unwrap();
    assert_eq!(enc.auxiliary.len(), enc.auxiliary_tables.len());
    assert!(enc.auxiliary_tables.iter().all(|t| t == "myreadouts"));
    // An empty reason is refused there too.
    let empty = src.replace("\"R2 is planted\"", "\"\"");
    assert!(codes(&empty).contains(&"E0570"));
}

#[test]
fn explain_shows_the_clause() {
    let src = source(
        " accept reference_hits \"published readouts\"",
        " accept reference_hits \"binds \\\"poly(A)\\\" by design\"",
    );
    let p = upl_check::analyze(&src).protocol.unwrap();
    let json = upl_check::explain::to_json(&p);
    let items = json["declarations"].as_array().unwrap();
    let item = |name: &str| items.iter().find(|i| i["name"] == name).unwrap();
    assert_eq!(
        item("readout")["accept_reference_hits"],
        "published readouts"
    );
    assert_eq!(
        item("anchor")["accept_reference_hits"],
        "binds \"poly(A)\" by design"
    );
    assert!(item("readout_probe").get("accept_reference_hits").is_none());
    let text = upl_check::explain::to_text(&p);
    assert!(
        text.contains("rows    [reference hits accepted: \"published readouts\"]"),
        "{text}"
    );
    assert!(
        text.contains("design-level: built once per design; reference hits accepted: \"binds \\\"poly(A)\\\" by design\"]"),
        "{text}"
    );
    // Without the clause the key is absent: the output of `explain` is as it was.
    let plain = upl_check::analyze(&source("", "")).protocol.unwrap();
    assert!(!upl_check::explain::to_json(&plain)
        .to_string()
        .contains("accept"));
    assert!(!upl_check::explain::to_text(&plain).contains("accepted"));
}

#[test]
fn accept_and_reference_hits_stay_names() {
    let src = format!(
        "{HEAD}{TABLE}
table accept(reference_hits: seq) {{ a = [\"ACGTACGTAC\"] }}
part reference_hits = \"TT\"
oligo anchor per design = reference_hits + reference_hits accept reference_hits \"both names are read\"
{}",
        TAIL.replace(
            "oligo probe = rc(site) + rc(readout_probe)",
            "oligo probe = rc(site) + reference_hits + rc(readout_probe)"
        )
    );
    let a = upl_check::analyze(&src);
    let errors: Vec<_> = a.diagnostics.iter().filter(|d| d.is_error()).collect();
    assert!(errors.is_empty(), "{errors:#?}");
    assert_eq!(
        a.protocol.unwrap().accepted_reference_hits,
        [acceptance("oligo", "anchor", "both names are read")]
    );
}
