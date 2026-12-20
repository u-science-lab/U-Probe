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
