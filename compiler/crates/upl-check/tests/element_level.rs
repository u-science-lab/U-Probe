//! The element level, `cross_dg` / `cross_bound`, `distinct` and `orthogonal(...) as seq`
//! (`compiler/spec/upl.md` 21.9) in the checker: what is resolved, where the bound on the
//! units of a target comes from, and what each diagnostic says.

use upl_check::hir::{ExprKind, Per, Protocol, Type};

const HEAD: &str = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACGGATTACGGCA\" with stems A
  sequence b = \"TTGACCGTAGCATCGGATACCTGAAGCTTGCATGCCTGCATTGACCGTAG\" with stems B
}
table stems(jfs: seq[3], limit: kcal/mol, units: int) {
  A = [[\"TTCCCGCTTG\", \"CGCGCGGATC\", \"CGCTTGTCGG\"], -8, 3]
  B = [[\"CACGTCGATC\", \"AGAGGGATGT\", \"TCTTGCCCGG\"], -8, 2]
}
table pool = orthogonal(count: 5, length: 10 nt, k: 5, seed: 1) as seq
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM, formamide: 20 %)
site = windows(literal(), length: 25 nt)
";

const BODY: &str = "oligo stem per element of stems.jfs = stems.jfs
oligo tag per element of pool.seq = \"TT\" + pool.seq
measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)
measure stem_bound = cross_bound(stem, with: rc(stem), at: hyb)
measure tag_cross = cross_dg(tag, with: tag, at: hyb)
require stem_cross >= stems.limit and stem_bound <= 5 %
part jfs = distinct(stems.jfs, index)
part mark = distinct(pool.seq, index)
oligo probe = rc(site) + jfs + mark
select {
  spacing(2 nt)
  take_evenly(2)
}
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

/// (message, text under the primary span) of every diagnostic with `code`.
fn messages(body: &str, code: &str) -> Vec<(String, String)> {
    let src = format!("{HEAD}{body}");
    upl_check::analyze(&src)
        .diagnostics
        .iter()
        .filter(|d| d.code == code)
        .map(|d| (d.message.clone(), src[d.span.start..d.span.end].to_string()))
        .collect()
}

#[test]
fn levels_types_and_the_generated_column_are_resolved() {
    assert_eq!(codes(BODY), [] as [&str; 0]);
    let p = protocol(BODY);
    let table = |name: &str| p.tables.iter().position(|t| t.name == name).unwrap();
    let seq = |name: &str| p.sequences.iter().find(|s| s.name == name).unwrap();
    let (stems, pool) = (table("stems"), table("pool"));
    // `as seq`: one plain `seq` column named `seq`, rows R1..R5, no component type.
    assert_eq!(p.tables[pool].columns.len(), 1);
    assert_eq!(p.tables[pool].columns[0].name, "seq");
    assert_eq!(
        p.tables[pool].columns[0].base,
        upl_syntax::ast::BaseType::Seq
    );
    assert_eq!(p.tables[pool].columns[0].count, None);
    let rows: Vec<&str> = p.tables[pool]
        .rows
        .iter()
        .map(|r| r.name.as_str())
        .collect();
    assert_eq!(rows, ["R1", "R2", "R3", "R4", "R5"]);
    assert_eq!(seq("stem").per, Some(Per::Element(stems, 0)));
    assert_eq!(seq("tag").per, Some(Per::Element(pool, 0)));
    // In the oligo's own expression the column is one element: a sequence, 10 nt.
    assert_eq!(seq("stem").expr.ty, Type::Seq);
    assert_eq!(seq("stem").len.map(|l| (l.min, l.max)), Some((10, 10)));
    assert_eq!(seq("tag").len.map(|l| (l.min, l.max)), Some((12, 12)));
    // `distinct` reads the list of the row, or the whole column of a table no target binds.
    let list_of = |name: &str| {
        let ExprKind::Call(call) = &seq(name).expr.kind else {
            panic!("{name} is not a call");
        };
        assert_eq!(call.name, "distinct");
        call.arg("list").unwrap().value.ty.clone()
    };
    assert_eq!(list_of("jfs"), Type::List(Box::new(Type::Seq), Some(3)));
    assert_eq!(list_of("mark"), Type::List(Box::new(Type::Seq), Some(5)));
    assert!(seq("jfs").index_dependent && seq("mark").index_dependent);
    assert!(seq("probe").index_dependent);
    // The measurements and the requirement belong to the level of their oligo.
    let measure = |name: &str| p.measures.iter().find(|m| m.name == name).unwrap();
    let of = |name: &str| measure(name).of.map(|i| p.sequences[i].name.as_str());
    assert_eq!(of("stem_cross"), Some("stem"));
    assert_eq!(of("stem_bound"), Some("stem"));
    assert_eq!(of("tag_cross"), Some("tag"));
    assert_eq!(measure("stem_cross").ty.to_string(), "energy");
    assert_eq!(measure("stem_bound").ty, Type::Float);
    assert_eq!(p.requires[0].design, Some(Per::Element(stems, 0)));
    // `at:` comes from the `experiment` block like that of `dimer_dg`.
    let with_block = BODY.replace(", at: hyb)", ")")
        + "experiment {\n  target rna\n  hybridize probe at hyb\n}\n";
    assert_eq!(codes(&with_block), [] as [&str; 0]);
}

#[test]
fn explain_names_the_level_and_the_calls() {
    let p = protocol(BODY);
    let text = upl_check::explain::to_text(&p);
    for line in [
        "oligo stem = stems.jfs    [length 10 nt; design-level: built once per element of stems.jfs]",
        "part jfs = distinct(stems.jfs, index)    [length 10 nt; index-dependent: built after selection]",
        "part mark = distinct(pool.seq, index)    [length 10 nt; index-dependent: built after selection]",
        "measure stem_cross = cross_dg    [energy]",
    ] {
        assert!(text.contains(line), "{line}\n{text}");
    }
    let json = upl_check::explain::to_json(&p);
    let stem = json["declarations"]
        .as_array()
        .unwrap()
        .iter()
        .find(|d| d["name"] == "stem")
        .unwrap();
    assert_eq!(stem["per"], "per element of stems.jfs");
}

#[test]
fn the_bound_on_the_units_comes_from_the_take_steps() {
    // Three per target where the lists hold three; five design-wide need 2 + 2.
    assert_eq!(codes(BODY), [] as [&str; 0]);
    // A count per target, from a map or from a column of the bound row.
    let per_target = BODY.replace("take_evenly(2)", "take_evenly(per_target: {a: 3, b: 2})");
    assert_eq!(codes(&per_target), [] as [&str; 0]);
    let column = BODY.replace("take_evenly(2)", "take_evenly(stems.units)");
    assert_eq!(codes(&column), [] as [&str; 0]);
    // The smallest count of several steps.
    let several = BODY.replace(
        "take_evenly(2)",
        "take_evenly(40)\n  take_best(2, by: site_gc descending)",
    ) + "measure site_gc = gc(site)\n";
    assert_eq!(codes(&several), [] as [&str; 0]);

    // No step with a count: nothing bounds the units.
    let found = messages(&BODY.replace("  take_evenly(2)\n", ""), "E0576");
    assert_eq!(found.len(), 2, "{found:?}");
    assert_eq!(found[0].1, "stems.jfs");
    assert_eq!(found[1].1, "pool.seq");
    assert!(
        found[0]
            .0
            .contains("nothing in `select` bounds the units of target `a`")
            && found[0]
                .0
                .ends_with("add `take_evenly(N)` or `take_best(N, by: ...)` to `select`"),
        "{}",
        found[0].0
    );
    assert!(
        found[1].0.contains("target `a` (and 1 more)"),
        "{}",
        found[1].0
    );
    // A map that leaves a target out bounds only the others.
    let partial = BODY.replace("take_evenly(2)", "take_evenly(per_target: {a: 2})");
    let found = messages(&partial, "E0576");
    assert!(found[0].0.contains("target `b`"), "{}", found[0].0);
    // Without `select` every candidate is kept.
    let none = BODY.replace("select {\n  spacing(2 nt)\n  take_evenly(2)\n}\n", "");
    assert_eq!(messages(&none, "E0576").len(), 2);

    // More units than the list of the row, or than the column.
    let found = messages(&BODY.replace("take_evenly(2)", "take_evenly(4)"), "E0577");
    assert_eq!(found.len(), 2, "{found:?}");
    assert_eq!(
        found[0].0,
        "`stems.jfs` in row `A` holds 3 sequence(s), but target `a` may keep 4 units and no \
         two of its units share one; lengthen the list or lower the count in `select`"
    );
    assert_eq!(
        found[1].0,
        "column `pool.seq` holds 5 sequence(s), but the 2 target(s) of the design may keep 8 \
         units between them and no two units of the design share one; lengthen the table or \
         lower the counts in `select`"
    );
    // Three and three: enough per target, too many for the design.
    let found = messages(&BODY.replace("take_evenly(2)", "take_evenly(3)"), "E0577");
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].1, "pool.seq");
}

#[test]
fn a_list_that_holds_a_sequence_twice_is_not_distinct() {
    let src = format!("{HEAD}{BODY}").replace("\"CGCTTGTCGG\"]", "\"TTCCCGCTTG\"]");
    let a = upl_check::analyze(&src);
    let found: Vec<&upl_syntax::Diagnostic> =
        a.diagnostics.iter().filter(|d| d.is_error()).collect();
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].code, "E0578");
    assert_eq!(
        found[0].message,
        "`distinct` gives every unit a different sequence, but `stems.jfs` in row `A` holds \
         `TTCCCGCTTG` twice (elements 1 and 3)"
    );
    // `cycle` promises nothing of the kind.
    let cycled = src.replace("distinct(stems.jfs, index)", "cycle(stems.jfs, index)");
    assert!(!upl_check::analyze(&cycled).has_errors());
}

#[test]
fn distinct_takes_a_list_of_sequences_and_index() {
    for (call, at, says) in [
        (
            "distinct(stems.jfs, index + 1)",
            "index + 1",
            "the second argument of `distinct` is `index`",
        ),
        (
            "distinct(stems.jfs, 2)",
            "2",
            "the second argument of `distinct` is `index`",
        ),
        (
            "distinct(stems.units, index)",
            "stems.units",
            "found an int",
        ),
        (
            "distinct(hyb, index)",
            "hyb",
            "`distinct` draws from a list of sequences",
        ),
    ] {
        let body = BODY.replace("distinct(stems.jfs, index)", call);
        let found = messages(&body, "E0575");
        assert_eq!(found.len(), 1, "{call}: {found:?}");
        assert_eq!(found[0].1, at, "{call}");
        assert!(found[0].0.contains(says), "{call}: {}", found[0].0);
    }
    // A `seq` column of a table the targets bind is one sequence per target.
    let src = format!("{HEAD}{BODY}")
        .replace(
            "table stems(jfs: seq[3],",
            "table stems(one: seq, jfs: seq[3],",
        )
        .replace("A = [[", "A = [\"ACGTACGT\", [")
        .replace("B = [[", "B = [\"ACGTACGA\", [")
        .replace(
            "part mark = distinct(pool.seq, index)",
            "part mark = distinct(stems.one, index)",
        );
    let a = upl_check::analyze(&src);
    let found: Vec<_> = a.diagnostics.iter().filter(|d| d.code == "E0575").collect();
    assert_eq!(found.len(), 1, "{:#?}", a.diagnostics);
    assert!(
        found[0]
            .message
            .ends_with("`stems.one` is one sequence per target (the row its target binds): there is nothing to draw from"),
        "{}",
        found[0].message
    );
    // In a design-level oligo there is no unit number at all.
    let body = format!("{BODY}oligo each per design = distinct(pool.seq, index)\n");
    assert!(codes(&body).contains(&"E0563"), "{:?}", codes(&body));
    // A table only some targets bind is still check 15.
    let src = format!("{HEAD}{BODY}").replace(" with stems B", "");
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.iter().any(|d| d.code == "E0407"),
        "{:#?}",
        a.diagnostics
    );
    assert!(!a
        .diagnostics
        .iter()
        .any(|d| d.code == "E0576" && d.message.contains("stems.jfs")));
}

#[test]
fn an_element_is_chosen_only_at_its_own_level() {
    // A candidate, an oligo per target and an oligo per row have no element of their own.
    let found = messages(
        &format!("{BODY}part x = stem + \"A\"\noligo other = x\n")
            .replace("emit probe", "emit probe, other"),
        "E0573",
    );
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].1, "stem");
    assert!(
        found[0].0.ends_with(
            "draw one per unit with `distinct(stems.jfs, index)` or `cycle(stems.jfs, index)`"
        ),
        "{}",
        found[0].0
    );
    let found = messages(
        &format!("{BODY}measure probe_stem = dimer_dg(probe, with: stem, at: hyb)\n"),
        "E0573",
    );
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(found[0]
        .0
        .starts_with("a measurement of a candidate reads `stem`"));
    for (level, built) in [
        ("per target", "once per target"),
        ("per row of stems", "once per row of `stems`"),
        ("per design", "once for the design"),
        ("per element of pool.seq", "once per element of `pool.seq`"),
    ] {
        let found = messages(
            &format!("{BODY}oligo other {level} = stem + \"A\"\n"),
            "E0564",
        );
        assert_eq!(found.len(), 1, "{level}: {found:?}");
        assert_eq!(
            found[0].0,
            format!(
                "oligo `other` is built {built} and cannot read `stem`, which is built once \
                 per element of `stems.jfs`"
            )
        );
    }
    // What an element level may read: a constant of the design, another oligo of its own
    // level, a part, and the other columns of the row of its element.
    let body = format!(
        "{BODY}oligo uni per design = \"ACGT\"\npart spacer = \"TT\"\n\
         oligo longer per element of stems.jfs = uni + spacer + stem\n\
         measure longer_gc = gc(longer)\nrequire longer_gc >= 0.1\n"
    );
    assert_eq!(codes(&body), [] as [&str; 0]);
    let p = protocol(&body);
    assert!(
        p.sequences
            .iter()
            .find(|s| s.name == "spacer")
            .unwrap()
            .design_only
    );
    // The column is the element in the oligo's own expression only.
    let through_part = format!("{BODY}part first = stems.jfs[1]\noligo other per element of stems.jfs = stems.jfs + first\n");
    let found = messages(&through_part, "E0573");
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].1, "first");
    let in_measure = format!("{BODY}measure both = gc(stem + stems.jfs[1])\n");
    let found = messages(&in_measure, "E0573");
    assert_eq!(found.len(), 1, "{found:?}");
    assert_eq!(found[0].1, "stems.jfs");
    // Not emitted, not a step's argument: the rules of every design-level oligo.
    assert!(codes(&BODY.replace("emit probe", "emit probe, stem")).contains(&"E0565"));
    assert!(codes(&format!("{BODY}summary(columns: [stem_cross])\n")).contains(&"E0569"));
}

#[test]
fn per_element_names_a_sequence_column() {
    for (clause, at, says) in [
        (
            "per element of stems.limit",
            "limit",
            "`stems.limit` is a `kcal/mol` column",
        ),
        (
            "per element of stems.units",
            "units",
            "`stems.units` is a `int` column",
        ),
        (
            "per element of hyb.temperature",
            "hyb",
            "`hyb` is a `conditions` declaration",
        ),
    ] {
        let body = format!("{BODY}oligo other {clause} = \"ACGTACGT\"\n");
        let found = messages(&body, "E0572");
        assert_eq!(found.len(), 1, "{clause}: {found:?}");
        assert_eq!(found[0].1, at);
        assert!(found[0].0.contains(says), "{}", found[0].0);
        // Reported once: no second diagnostic about the level it was given instead.
        assert_eq!(codes(&body), ["E0572"], "{clause}");
    }
    let body = format!("{BODY}oligo other per element of stems.jf = \"ACGTACGT\"\n");
    assert_eq!(codes(&body), ["E0307"]);
    let body = format!("{BODY}oligo other per element of stemz.jfs = \"ACGTACGT\"\n");
    assert_eq!(codes(&body), ["E0300"]);
    // An element oligo that does not read its column is the same sequence everywhere.
    let body = format!("{BODY}oligo other per element of stems.jfs = \"ACGTACGT\"\n");
    assert_eq!(codes(&body), ["W0031"]);
}

#[test]
fn cross_measurements_are_design_level_and_need_a_second_instance() {
    for (measure, function) in [
        (
            "measure x = cross_dg(jfs, with: rc(jfs), at: hyb)",
            "cross_dg",
        ),
        (
            "measure x = cross_bound(site, with: rc(site), at: hyb)",
            "cross_bound",
        ),
        (
            "measure x = cross_dg(stem, with: rc(site), at: hyb)",
            "cross_dg",
        ),
    ] {
        let found = messages(&format!("{BODY}{measure}\n"), "E0574");
        assert_eq!(found.len(), 1, "{measure}: {found:?}");
        assert_eq!(found[0].1, function);
        assert!(
            found[0].0.contains("`x` is a measurement of a candidate")
                && found[0]
                    .0
                    .ends_with("use `dimer_dg(a, with: b)` for one pair"),
            "{}",
            found[0].0
        );
    }
    // `with:` is required and takes no `target:`: the duplex is DNA/DNA.
    assert!(codes(&format!("{BODY}measure x = cross_dg(stem, at: hyb)\n")).contains(&"E0201"));
    let body = format!("{BODY}measure x = cross_dg(stem, with: stem, at: hyb, target: rna)\n");
    assert!(
        codes(&body)
            .iter()
            .any(|c| *c != "W0034" && c.starts_with('E')),
        "{:?}",
        codes(&body)
    );
    // The range is that of `dimer_dg` and of a fraction.
    assert!(codes(&format!("{BODY}require stem_cross >= 1 kcal/mol\n")).contains(&"E0219"));
    assert!(codes(&format!("{BODY}require stem_bound >= 5\n")).contains(&"E0219"));

    // One instance: the design; one target; one row; one element.
    let single = "protocol p
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\" with one only
}
table one(s: seq) {
  only = [\"TTCCCGCTTG\"]
}
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 50 nM)
site = windows(literal(), length: 25 nt)
oligo probe = rc(site)
emit probe
";
    for (level, built) in [
        ("per design = \"TTCCCGCTTG\"", "once for the design"),
        ("per target = one.s", "once per target"),
        ("per row of one = one.s", "once per row of `one`"),
        (
            "per element of one.s = one.s",
            "once per element of `one.s`",
        ),
    ] {
        let src = format!(
            "{single}oligo stem {level}\nmeasure x = cross_dg(stem, with: rc(stem), at: hyb)\n"
        );
        let a = upl_check::analyze(&src);
        // (`per design` reads no column of the table: that is `W0003`, as ever.)
        let found: Vec<_> = a.diagnostics.iter().filter(|d| d.code != "W0003").collect();
        assert_eq!(found.len(), 1, "{level}: {found:#?}");
        assert_eq!(found[0].code, "W0034");
        assert!(!found[0].is_error());
        assert_eq!(&src[found[0].span.start..found[0].span.end], "cross_dg");
        assert_eq!(
            found[0].message,
            format!(
                "`x` is measured on oligos built {built}, and that level has a single \
                 instance: there is no other instance, the value is undefined and a \
                 `require` on it fails"
            )
        );
    }
    // Two rows: no warning, on a row level as on an element level.
    let two = single.replace(
        "only = [\"TTCCCGCTTG\"]",
        "only = [\"TTCCCGCTTG\"]\n  more = [\"CGCGCGGATC\"]",
    );
    let src = format!("{two}oligo stem per row of one = one.s\nmeasure x = cross_dg(stem, with: rc(stem), at: hyb)\n");
    assert!(upl_check::analyze(&src).diagnostics.is_empty());
}

#[test]
fn the_rows_of_an_element_table_are_all_used() {
    // `stems` is bound by the targets and read per element: a row no target binds is used.
    let src = format!("{HEAD}{BODY}").replace(
        "  B = [[\"CACGTCGATC\"",
        "  C = [[\"ACACTACCAC\", \"CATTTCCTAT\", \"AAACACACAC\"], -8, 1]\n  B = [[\"CACGTCGATC\"",
    );
    let a = upl_check::analyze(&src);
    assert_eq!(a.diagnostics.len(), 0, "{:#?}", a.diagnostics);
    // Without the element oligo the row is reported as before.
    let without = src
        .replace("oligo stem per element of stems.jfs = stems.jfs\n", "")
        .replace(
            "measure stem_cross = cross_dg(stem, with: rc(stem), at: hyb)\n",
            "",
        )
        .replace(
            "measure stem_bound = cross_bound(stem, with: rc(stem), at: hyb)\n",
            "",
        )
        .replace(
            "require stem_cross >= stems.limit and stem_bound <= 5 %\n",
            "",
        );
    let codes: Vec<&str> = upl_check::analyze(&without)
        .diagnostics
        .iter()
        .map(|d| d.code)
        .collect();
    assert_eq!(codes, ["W0014"]);
}
