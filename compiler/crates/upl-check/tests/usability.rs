//! Table rows shared by several targets or bound by none (`W0013`, `W0014`), and
//! requirements decided by the range of a measurement (`E0219`, `W0015`).

use upl_check::analyze;

const HEAD: &str = "protocol p
targets {
  sequence MIR21 = \"TAGCTTATCAGACTGATGTTGACTGTTGAATCTCATGG\" with readout MIR21
  sequence LET7A = \"TGAGGTAGTAGGTTGTATAGTTTTAGGGTCACACCCAC\" with readout ROW2
}
";
const BODY: &str = "conditions hyb(sodium: 300 mM, probe: 2 nM)
site = windows(literal(), length: 22 nt)
oligo probe = readout.site30 + rc(site)
measure g = gc(site)
measure n = length(site)
measure t = tm(site, at: hyb)
measure run = max_homopolymer(site)
measure d = spread(g, g)
emit probe
";
const TABLE: &str = "table readout(site30: seq, copies: int) {
  MIR21 = [\"ATCCTCCTTCAATACATCCCACACTACCAC\", 1]
  ROW2 = [\"TTCCTCCTTCAATACATCCCACACTACCAC\", 2]
}
";

/// `(code, message)` of every diagnostic.
fn codes(src: &str) -> Vec<(String, String)> {
    analyze(src)
        .diagnostics
        .iter()
        .map(|d| (d.code.to_string(), d.message.clone()))
        .collect()
}

fn with(requirements: &str) -> Vec<(String, String)> {
    let all = codes(&format!("{HEAD}{TABLE}{BODY}{requirements}"));
    // `t`, `run`, `n` and `d` are unused in most cases: not the subject here.
    all.into_iter().filter(|(c, _)| c != "W0001").collect()
}

fn only(found: &[(String, String)], code: &str) -> String {
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].0, code, "{found:?}");
    found[0].1.clone()
}

#[test]
fn clean_protocol_has_no_finding() {
    assert_eq!(with("require g in 40 % .. 60 %\n"), vec![]);
}

#[test]
fn row_with_emitted_sequence_bound_by_two_targets() {
    let src = format!("{HEAD}{TABLE}{BODY}").replace("with readout ROW2", "with readout MIR21");
    let analysis = analyze(&src);
    let shared: Vec<_> = analysis
        .diagnostics
        .iter()
        .filter(|d| d.code == "W0013")
        .collect();
    assert_eq!(shared.len(), 1);
    let d = shared[0];
    assert!(!d.is_error());
    for word in [
        "`MIR21` and `LET7A`",
        "row `MIR21`",
        "`readout`",
        "column `site30`",
        "shared",
    ] {
        assert!(d.message.contains(word), "{}", d.message);
    }
    // At the second binding, with a label at the first.
    assert_eq!(&src[d.span.start..d.span.end], "with readout MIR21");
    assert!(d.span.start > src.find("LET7A").unwrap());
    assert_eq!(d.labels.len(), 1);
    assert!(analysis.protocol.is_some());
    // The row that is left over is reported as well.
    assert!(analysis.diagnostics.iter().any(|d| d.code == "W0014"));
}

#[test]
fn shared_marker_silences_the_warning() {
    let src = format!("{HEAD}{TABLE}{BODY}")
        .replace("with readout ROW2", "with readout MIR21")
        .replace("copies: int) {", "copies: int) shared {");
    let found = codes(&src);
    assert!(found.iter().all(|(c, _)| c != "W0013"), "{found:?}");
}

#[test]
fn sharing_only_number_columns_is_not_reported() {
    // The oligo reads no `seq` column of the table; the count is read by a requirement.
    let src = format!("{HEAD}{TABLE}{BODY}require run <= readout.copies\n")
        .replace("with readout ROW2", "with readout MIR21")
        .replace("readout.site30 + rc(site)", "rc(site)");
    let found = codes(&src);
    assert!(found.iter().all(|(c, _)| c != "W0013"), "{found:?}");
    assert!(found.iter().all(|(c, _)| !c.starts_with('E')), "{found:?}");
}

#[test]
fn row_that_no_target_binds() {
    let table = TABLE.replace("}\n", "  SPARE = [\"ATCC\", 3]\n}\n");
    let src = format!("{HEAD}{table}{BODY}");
    let analysis = analyze(&src);
    let unused: Vec<_> = analysis
        .diagnostics
        .iter()
        .filter(|d| d.code == "W0014")
        .collect();
    assert_eq!(unused.len(), 1);
    assert!(unused[0].message.contains("row `SPARE` of table `readout`"));
    assert_eq!(&src[unused[0].span.start..unused[0].span.end], "SPARE");
}

#[test]
fn table_that_nothing_reads_has_one_warning_not_one_per_row() {
    let src = format!("{HEAD}{TABLE}{BODY}")
        .replace(" with readout MIR21", "")
        .replace(" with readout ROW2", "")
        .replace("readout.site30 + rc(site)", "rc(site)");
    let found: Vec<String> = codes(&src).into_iter().map(|(c, _)| c).collect();
    assert!(found.contains(&"W0003".to_string()), "{found:?}");
    assert!(!found.contains(&"W0014".to_string()), "{found:?}");
}

#[test]
fn fraction_compared_with_percent_numbers_without_unit() {
    let m = only(&with("require g in 40 .. 60\n"), "E0219");
    assert!(m.contains("no candidate can pass `g in 40 .. 60`"), "{m}");
    assert!(
        m.contains("`40 %` or `0.4`") && m.contains("`60 %` or `0.6`"),
        "{m}"
    );
    let m = only(&with("require g >= 40\n"), "E0219");
    assert!(m.contains("`40 %` or `0.4`"), "{m}");
    let m = only(&with("require 40 <= g\n"), "E0219");
    assert!(m.contains("`g` is a fraction"), "{m}");
    assert!(
        analyze(&format!("{HEAD}{TABLE}{BODY}require g in 40 .. 60\n"))
            .protocol
            .is_none()
    );
}

#[test]
fn percent_and_fraction_bounds_are_the_same_value() {
    assert_eq!(with("require g in 40 % .. 60 %\n"), vec![]);
    assert_eq!(with("require g in 0.40 .. 0.60\n"), vec![]);
    assert_eq!(with("require g >= 40 % and g <= 0.6\n"), vec![]);
}

#[test]
fn bound_that_every_value_satisfies() {
    let m = only(&with("require g <= 60\n"), "W0015");
    assert!(
        m.contains("holds for every candidate") && m.contains("`60 %` or `0.6`"),
        "{m}"
    );
    let m = only(&with("require g in 0.4 .. 60\n"), "W0015");
    assert!(m.contains("the upper bound"), "{m}");
    only(&with("require g in 0 .. 100\n"), "W0015");
    only(&with("require run >= 0\n"), "W0015");
    only(&with("require d >= 0\n"), "W0015");
}

#[test]
fn counts_lengths_and_temperatures() {
    only(&with("require run < 0\n"), "E0219");
    only(&with("require n < 1 nt\n"), "E0219");
    only(&with("require t >= 300 C\n"), "E0219");
    only(&with("require d < 0\n"), "E0219");
    only(&with("require d > 1\n"), "E0219");
    // Satisfiable bounds, also at the edge of the range.
    for ok in [
        "require run <= 0\n",
        "require run >= 1\n",
        "require g < 1\n require g > 0\n",
        "require n >= 22 nt\n",
        "require n >= 1 nt\n",
        "require t in 60 C .. 75 C\n",
        "require t >= -20 C\n",
        "require d <= 5 %\n",
    ] {
        let found = with(ok);
        assert!(
            found.iter().all(|(c, _)| c != "E0219" && c != "W0015"),
            "{ok}: {found:?}"
        );
    }
}

/// A source says where a bound comes from; it does not change what the bound is.
#[test]
fn cited_requirement_is_judged_like_an_uncited_one() {
    for (requirement, code) in [
        ("require g in 40 .. 60", "E0219"),
        ("require g >= 40", "E0219"),
        ("require t >= 370 C", "E0219"),
        ("require run < 0", "E0219"),
        ("require g <= 60", "W0015"),
        ("require g in 0.4 .. 60", "W0015"),
        ("require run >= 0", "W0015"),
    ] {
        let plain = only(&with(&format!("{requirement}\n")), code);
        let cited = only(&with(&format!("{requirement} from \"a source\"\n")), code);
        assert_eq!(plain, cited, "{requirement}");
        let twice = format!("{requirement} from \"a source\" from \"another\"\n");
        assert_eq!(only(&with(&twice), code), plain, "{requirement}");
    }
    // An impossible bound is an error with a source as without: no protocol.
    let cited = format!("{HEAD}{TABLE}{BODY}require g in 40 .. 60 from \"a source\"\n");
    assert!(analyze(&cited).protocol.is_none());
    // A satisfiable bound stays silent, cited or not.
    assert_eq!(
        with("require g in 40 % .. 60 % from \"a source\"\n"),
        vec![]
    );
    assert_eq!(with("require t >= 37 C from \"a source\"\n"), vec![]);
}

#[test]
fn alternatives_are_not_judged() {
    let found = with("require g >= 40 or run <= 3\nrequire not g >= 40\n");
    assert_eq!(found, vec![]);
}

#[test]
fn percent_bound_is_the_fraction_in_the_resolved_protocol() {
    use upl_check::hir::Cond;
    let bounds = |requirement: &str| {
        let a = analyze(&format!("{HEAD}{TABLE}{BODY}{requirement}"));
        let p = a.protocol.expect("checks");
        match &p.requires[0].cond {
            Cond::In(_, lo, hi) => (lo.constant().unwrap(), hi.constant().unwrap()),
            other => panic!("{other:?}"),
        }
    };
    assert_eq!(bounds("require g in 40 % .. 60 %\n"), (0.4, 0.6));
    assert_eq!(
        bounds("require g in 40 % .. 60 %\n"),
        bounds("require g in 0.40 .. 0.60\n")
    );
}

// ---------------------------------------------------------------------------------------------
// Messages that say what is accepted, and the lints of emitted oligos and of `mapped_genes`.

/// A protocol of transcript targets with a modification, a subject table and a search.
const ISOFORMS: &str = "protocol q
reference hg38
targets {
  transcript A = \"ENST00000335181\" of PKM with row A
  transcript B = \"ENST00000319622\" of PKM with row B
}
table row(avoid: seq[2], flank: nt) {
  A = [[\"TAGCAGCACATAATGGTTTGTG\", \"TAGCAGCACAGAAATATTGGC\"], 10]
  B = [[\"TAGCAGCACATAATGGTTTGTG\", \"TAGCAGCACAGAAATATTGGC\"], 12]
}
site = windows(mrna(), length: 20 nt)
oligo binding = rc(site)
modify binding(five_prime: phosphate)
measure near = subject_mismatches(binding, on: rna(row.avoid))
measure across = junction_overhang(site, absent_from: sibling_targets())
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
require near >= 3
require across >= 5 nt
require genes <= 1
emit binding
";

fn isoforms(from: &str, to: &str) -> Vec<(String, String)> {
    assert!(ISOFORMS.contains(from), "{from}");
    codes(&ISOFORMS.replacen(from, to, 1))
}

#[test]
fn the_isoform_protocol_is_clean() {
    assert_eq!(codes(ISOFORMS), vec![]);
}

#[test]
fn a_list_element_as_a_subject_gets_its_own_reason() {
    let m = only(&isoforms("rna(row.avoid)", "rna(row.avoid[2])"), "E0551");
    assert!(m.contains("found `row.avoid[2]`"), "{m}");
    assert!(
        m.contains("one element of a list column cannot be named"),
        "{m}"
    );
    assert!(!m.contains("never depends on the candidate"), "{m}");
    // A piece of the site does depend on the candidate.
    let found = isoforms("rna(row.avoid)", "rna(rc(site))");
    let m = &found.iter().find(|(c, _)| c == "E0551").unwrap().1;
    assert!(
        m.contains("a subject never depends on the candidate"),
        "{m}"
    );
}

#[test]
fn a_misplaced_constructor_is_told_where_it_belongs() {
    let m = only(
        &isoforms("absent_from: sibling_targets()", "absent_from: target(B)"),
        "E0310",
    );
    assert!(
        m.contains("`absent_from` takes `sibling_targets(...)`, `sibling_transcripts(...)`, `transcript(...)`"),
        "{m}"
    );
    assert!(
        m.contains("`target(...)` is not one of them: it is a value of `on`"),
        "{m}"
    );
    assert!(!m.contains("argument constructor"), "{m}");
    // `five_prime` takes words and one call: both are listed, and the call's own place.
    let m = only(
        &isoforms("five_prime: phosphate", "five_prime: disulfide(after: 3)"),
        "E0310",
    );
    assert!(
        m.contains("`five_prime` takes one of `phosphate`, `hydroxyl` or `fluorophore(...)`"),
        "{m}"
    );
    assert!(
        m.contains("`disulfide(...)` is not one of them: it is a value of `internal`"),
        "{m}"
    );
    // A function of another kind keeps its description.
    let m = only(
        &isoforms("five_prime: phosphate", "five_prime: rc(\"A\")"),
        "E0310",
    );
    assert!(m.contains("`rc` is a sequence function"), "{m}");
}

#[test]
fn an_unknown_word_lists_the_calls_the_argument_takes() {
    let m = only(
        &isoforms("five_prime: phosphate", "five_prime: acrydite"),
        "E0303",
    );
    assert!(
        m.contains("expected one of `phosphate`, `hydroxyl`, `fluorophore(...)`"),
        "{m}"
    );
    let m = only(
        &isoforms("five_prime: phosphate", "five_prime: phosphat"),
        "E0303",
    );
    assert!(m.contains("did you mean `phosphate`?"), "{m}");
}

#[test]
fn a_column_as_a_part_length_is_explained_like_a_column_as_length() {
    let parts = isoforms("length: 20 nt", "parts: [flank_up row.flank, core 20 nt]");
    let m = only(&parts, "E0411");
    assert!(
        m.contains("the length of part `flank_up` cannot be read from a table column"),
        "{m}"
    );
    assert!(m.contains("`row.flank` is a per-target value"), "{m}");
    let src = ISOFORMS.replacen(
        "length: 20 nt",
        "parts: [flank_up row.flank, core 20 nt]",
        1,
    );
    let d = &analyze(&src).diagnostics[0];
    assert_eq!(&src[d.span.start..d.span.end], "row.flank");
    // The same column as `length:`.
    let length = isoforms("length: 20 nt", "length: row.flank");
    assert!(
        length
            .iter()
            .any(|(c, m)| c == "E0411" && m.contains("`row.flank` is a per-target value")),
        "{length:?}"
    );
}

#[test]
fn an_ambiguity_code_in_an_emitted_literal_is_reported() {
    // Directly, and through a part; the span is the literal.
    for (from, to) in [
        (
            "oligo binding = rc(site)",
            "oligo binding = rc(site) + \"ACGNT\"",
        ),
        (
            "oligo binding = rc(site)",
            "part tail = \"TTRTT\"\noligo binding = rc(site) + tail",
        ),
    ] {
        let src = ISOFORMS.replacen(from, to, 1);
        let analysis = analyze(&src);
        let found: Vec<_> = analysis.diagnostics.iter().collect();
        assert_eq!(found.len(), 1, "{found:?}");
        let d = found[0];
        assert_eq!(d.code, "W0022");
        assert!(!d.is_error());
        assert!(
            d.message.contains("the emitted oligo `binding` carries `"),
            "{}",
            d.message
        );
        let at = &src[d.span.start..d.span.end];
        assert!(at == "\"ACGNT\"" || at == "\"TTRTT\"", "{at}");
        assert!(analysis.protocol.is_some());
    }
    // Placeholders and spacers of `N` only are the convention of the examples: no report.
    for to in [
        "oligo binding = \"NNNNNNNNNNNNNNNNNNNN\" + rc(site) + \"N\"",
        "oligo binding = rc(site) + repeat(\"N\", 3)",
    ] {
        assert_eq!(isoforms("oligo binding = rc(site)", to), vec![], "{to}");
    }
    // A literal that no emitted oligo carries is not judged.
    let unread = isoforms(
        "oligo binding = rc(site)",
        "part other = \"ACGNT\"\noligo binding = rc(site)",
    );
    assert!(unread.iter().all(|(c, _)| c != "W0022"), "{unread:?}");
}

#[test]
fn mapped_genes_counts_the_own_gene() {
    // The site of a transcript target is on its own transcript: the count is never 0.
    for never in [
        "require genes <= 0",
        "require genes < 1",
        "require genes == 0",
    ] {
        let m = only(&isoforms("require genes <= 1", never), "E0219");
        assert!(m.contains("no candidate can pass"), "{m}");
        assert!(
            m.contains("a count of 1 or more (the target's own gene is counted)"),
            "{m}"
        );
    }
    let m = only(
        &isoforms("require genes <= 1", "require genes >= 1"),
        "W0015",
    );
    assert!(m.contains("holds for every candidate"), "{m}");
    assert_eq!(isoforms("require genes <= 1", "require genes <= 2"), vec![]);

    // Where the own site is not certain to be found the range starts at 0.
    let zero = |edits: &[(&str, &str)]| {
        let mut src = ISOFORMS.replacen("require genes <= 1", "require genes <= 0", 1);
        for (from, to) in edits {
            assert!(src.contains(from), "{from}");
            src = src.replacen(from, to, 1);
        }
        let found = codes(&src);
        assert!(
            found.iter().all(|(c, _)| c != "E0219"),
            "{edits:?}: {found:?}"
        );
    };
    zero(&[("strand: sense)", "strand: antisense)")]);
    zero(&[(
        "mapped_genes(site, method: end_to_end, mismatches: 2",
        "mapped_genes(site, method: local",
    )]);
    zero(&[("mapped_genes(site,", "mapped_genes(binding,")]);
    zero(&[(
        "mapped_genes(site,",
        "mapped_genes(site[1 .. 10] + site[12 .. 20],",
    )]);
    // A gene target on the merged exon model, and a gene target on one transcript.
    let genes = [
        (
            "transcript A = \"ENST00000335181\" of PKM with row A",
            "gene PKM with row A",
        ),
        (
            "transcript B = \"ENST00000319622\" of PKM with row B",
            "gene GAPDH with row B",
        ),
        (
            "absent_from: sibling_targets()",
            "absent_from: sibling_transcripts()",
        ),
    ];
    let mut merged = genes.to_vec();
    merged.push(("mrna()", "mrna(transcripts: all)"));
    zero(&merged);
    let mut src = ISOFORMS.replacen("require genes <= 1", "require genes <= 0", 1);
    for (from, to) in genes.iter().chain(&[("mrna()", "mrna(transcripts: mane)")]) {
        src = src.replacen(from, to, 1);
    }
    let found = codes(&src);
    assert!(found.iter().any(|(c, _)| c == "E0219"), "{found:?}");
    // A sequence target has no gene of its own in general.
    let literal = with("measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)\nrequire genes <= 0\n");
    assert!(literal.iter().all(|(c, _)| c != "E0219"), "{literal:?}");
}

#[test]
fn an_unbound_row_with_a_source_is_reported_too() {
    // `from` is provenance; only the rows of an imported library are exempt (`upl.md` 5).
    let table = TABLE.replace(
        "}\n",
        "  SPARE = [\"ATCC\", 3] from \"order 7\"\n} from \"lab\"\n",
    );
    let found = codes(&format!("{HEAD}{table}{BODY}"));
    assert!(
        found
            .iter()
            .any(|(c, m)| c == "W0014" && m.contains("row `SPARE`")),
        "{found:?}"
    );
}
