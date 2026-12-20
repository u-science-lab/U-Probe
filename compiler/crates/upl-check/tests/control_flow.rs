//! Conditionals and compile-time repetition (`compiler/spec/upl.md` section 19): types, static
//! lengths, index-dependence, dependencies, and the expansion of `join`. The error codes are
//! in `negative.rs`.

use upl_check::hir::{DeclRef, Item, Len, Protocol, Sequence};

/// A protocol with 20-nt windows in two 10-nt parts, a table with a list of four 4-nt tags and
/// an int column, a float and a temperature measurement, and the given declarations.
fn source(body: &str) -> String {
    format!(
        "protocol t
targets {{
  sequence one = \"ACGTTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGC\" with code a
  sequence two = \"TTGCAGTCCATGGCATCGATCGGATCCGTACGATGCTAGCACG\" with code b
}}
table code(tags: seq[4], short: seq, long: seq, n: int) shared {{
  a = [[\"ACGT\", \"CCGT\", \"GGTT\", \"TTAA\"], \"AC\", \"ACGTAC\", 1]
  b = [[\"TGCA\", \"TTTT\", \"CCCC\", \"GGGG\"], \"GT\", \"GTACGT\", 2]
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM)
site = windows(literal(), length: 20 nt, parts: [left 10 nt, right 10 nt])
measure g = gc(site)
measure t = tm(site, at: hyb)
measure hairpin = matches(site, \"GGGG\")
{body}
emit probe
"
    )
}

fn checked(body: &str) -> Protocol {
    let a = upl_check::analyze(&source(body));
    let errors: Vec<String> = a
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| format!("{} {}", d.code, d.message))
        .collect();
    assert!(errors.is_empty(), "{body}: {errors:?}");
    a.protocol.expect("checked")
}

fn seq<'a>(p: &'a Protocol, name: &str) -> &'a Sequence {
    p.sequences
        .iter()
        .find(|s| s.name == name)
        .unwrap_or_else(|| panic!("no sequence `{name}`"))
}

fn len(p: &Protocol, name: &str) -> (u64, u64) {
    let Len { min, max } = seq(p, name).len.expect("a length");
    (min, max)
}

fn codes(body: &str) -> Vec<&'static str> {
    upl_check::analyze(&source(body))
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .map(|d| d.code)
        .collect()
}

#[test]
fn a_conditional_has_the_length_range_of_its_branches() {
    let p = checked(
        "part a = if index == 1 then site.left else site
part b = if mod(index, 2) == 1 then code.short else code.long
part c = if index <= code.n then site.left + \"AC\" else site.right + \"ACGT\"
oligo probe = a + b + c",
    );
    assert_eq!(len(&p, "a"), (10, 20));
    // Table cells carry the range over all rows: 2 nt and 6 nt.
    assert_eq!(len(&p, "b"), (2, 6));
    assert_eq!(len(&p, "c"), (12, 14));
    assert_eq!(len(&p, "probe"), (24, 40));
    for name in ["a", "b", "c", "probe"] {
        assert!(seq(&p, name).index_dependent, "{name}");
    }
}

#[test]
fn a_constant_condition_decides_the_length() {
    let p = checked(
        "part a = if 1 == 2 then site.left else site
part b = if mod(7, 4) == 3 and not 2 in 3 .. 5 then \"ACG\" else site
part c = if 1 == 1 then \"A\" else cycle(code.tags, index)
oligo probe = a + b + c",
    );
    assert_eq!(len(&p, "a"), (20, 20));
    assert_eq!(len(&p, "b"), (3, 3));
    assert_eq!(len(&p, "c"), (1, 1));
    // Index-dependence is syntactic: the branch never taken still counts.
    assert!(!seq(&p, "a").index_dependent);
    assert!(seq(&p, "c").index_dependent);
}

#[test]
fn int_conditionals_and_mod_choose_inside_sequence_functions() {
    let p = checked(
        "part tag = cycle(code.tags, if mod(index, 2) == 1 then 1 else code.n + 2)
part other = cycle(code.tags, mod(index + 1, 4) + 1)
oligo probe = rc(site) + tag + other",
    );
    assert_eq!(len(&p, "tag"), (4, 4));
    assert!(seq(&p, "tag").index_dependent);
    assert_eq!(
        seq(&p, "tag").expr.text(),
        "cycle(code.tags, if mod(index, 2) == 1 then 1 else code.n + 2)"
    );
    // A conditional over compile-time ints is a constant: allowed where an int constant is.
    let p = checked(
        "oligo probe = rc(site) + code.tags[if 1 == 1 then 2 else 3]
select { take_evenly(if mod(5, 2) == 1 then 3 else 4) }",
    );
    assert_eq!(len(&p, "probe"), (24, 24));
}

#[test]
fn a_condition_on_a_measurement_is_a_dependency() {
    let p = checked(
        "part arm = if t > 60 C and g in 0.4 .. 0.6 or hairpin then rc(site)[1 .. 15] else rc(site)
measure arm_gc = gc(arm)
require arm_gc <= 0.7
oligo probe = arm",
    );
    assert_eq!(len(&p, "arm"), (15, 20));
    let arm = seq(&p, "arm");
    assert!(!arm.index_dependent);
    let read: Vec<&str> = arm
        .reads
        .iter()
        .filter_map(|d| match d {
            DeclRef::Measure(i) => Some(p.measures[*i].name.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(read, ["t", "g", "hairpin"]);
    // Dependency order: the measurements, the part, the measurement of the part.
    let at = |name: &str| {
        p.order
            .iter()
            .position(|item| match item {
                Item::Decl(DeclRef::Measure(i)) => p.measures[*i].name == name,
                Item::Decl(DeclRef::Sequence(i)) => p.sequences[*i].name == name,
                _ => false,
            })
            .unwrap_or_else(|| panic!("`{name}` is not ordered"))
    };
    assert!(at("t") < at("arm") && at("g") < at("arm") && at("hairpin") < at("arm"));
    assert!(at("arm") < at("arm_gc"));

    // Units and types are those of `require`.
    assert_eq!(
        codes("oligo probe = if t > 60 then site else rc(site)"),
        ["E0203"]
    );
    assert_eq!(
        codes("oligo probe = if g > 60 C then site else rc(site)"),
        ["E0205"]
    );
    // A measurement compared with a per-target column, as in `require`.
    checked("oligo probe = if g > 0.5 or hairpin then site else rc(site)");
}

#[test]
fn repeat_multiplies_the_length() {
    let p = checked(
        "part pad = repeat(\"AT\", 3)
part arms = repeat(site.left + \"A\", 2)
part tags = repeat(cycle(code.tags, index), 3)
part named = repeat(n: 2, s: code.short)
oligo probe = pad + arms + tags + named",
    );
    assert_eq!(len(&p, "pad"), (6, 6));
    assert_eq!(len(&p, "arms"), (22, 22));
    assert_eq!(len(&p, "tags"), (12, 12));
    assert_eq!(len(&p, "named"), (4, 4));
    assert!(seq(&p, "tags").index_dependent && !seq(&p, "pad").index_dependent);
}

#[test]
fn join_is_the_concatenation_written_out() {
    let joined = checked(
        "part tags = join(for k in 1 .. 3: rc(cycle(code.tags, index + k)))
part fixed = join(for k in 2 .. 3: code.tags[k] + \"A\")
part tiles = join(for k in 0 .. 1: site[k + 1 .. k + 10])
part grid = join(for i in 1 .. 2: join(for j in 1 .. 2: if i == j then \"A\" else \"CC\"))
part down = join(for k in -1 .. 1: cycle(code.tags, k))
oligo probe = tags + fixed + tiles + grid + down",
    );
    let written = checked(
        "part tags = rc(cycle(code.tags, index + 1)) + rc(cycle(code.tags, index + 2)) + rc(cycle(code.tags, index + 3))
part fixed = code.tags[2] + \"A\" + (code.tags[3] + \"A\")
part tiles = site[1 .. 10] + site[2 .. 11]
part grid = (if 1 == 1 then \"A\" else \"CC\") + (if 1 == 2 then \"A\" else \"CC\") + ((if 2 == 1 then \"A\" else \"CC\") + (if 2 == 2 then \"A\" else \"CC\"))
part down = cycle(code.tags, -1) + cycle(code.tags, 0) + cycle(code.tags, 1)
oligo probe = tags + fixed + tiles + grid + down",
    );
    for name in ["tags", "fixed", "tiles", "grid", "down", "probe"] {
        let (a, b) = (seq(&joined, name), seq(&written, name));
        // The same expression up to the grouping of `+`, which the text does not show.
        assert_eq!(
            a.expr.text().replace(['(', ')'], ""),
            b.expr.text().replace(['(', ')'], ""),
            "{name}"
        );
        assert_eq!(a.len, b.len, "{name}");
        assert_eq!(a.index_dependent, b.index_dependent, "{name}");
    }
    assert_eq!(len(&joined, "tags"), (12, 12));
    assert_eq!(len(&joined, "tiles"), (20, 20));
    // Constant conditions give exact lengths: "A", "CC", "CC", "A".
    assert_eq!(len(&joined, "grid"), (6, 6));
}

#[test]
fn the_body_of_join_is_checked_for_every_value_and_reported_once() {
    // A problem of the body itself: once, not once per copy.
    assert_eq!(
        codes("oligo probe = join(for k in 1 .. 3: rc(nope) + cycle(code.tags, k))"),
        ["E0300"]
    );
    // A problem of some values (the list has four elements, the window 20 bases): reported
    // for the first of them.
    assert_eq!(
        codes("oligo probe = join(for k in 3 .. 6: code.tags[k])"),
        ["E0404"]
    );
    assert_eq!(
        codes("oligo probe = join(for k in 1 .. 3: site[k .. k + 18])"),
        ["E0402"]
    );
    // Positions computed from the loop variable are still 1-based.
    assert_eq!(
        codes("oligo probe = join(for k in 0 .. 1: site[k .. 5])"),
        ["E0403"]
    );
    // Outside `join` a slice position stays a literal or a column.
    assert_eq!(codes("oligo probe = site[1 + 1 .. 5]"), ["E0403"]);
}

#[test]
fn the_limit_counts_nested_copies() {
    checked("oligo probe = join(for i in 1 .. 32: repeat(site.left, 32))");
    assert_eq!(
        codes("oligo probe = join(for i in 1 .. 33: repeat(site.left, 32))"),
        ["E0874"]
    );
    assert_eq!(
        codes("oligo probe = repeat(join(for i in 1 .. 33: site.left), 32)"),
        ["E0874"]
    );
    checked("oligo probe = repeat(site.left, 1024)");
    assert_eq!(codes("oligo probe = repeat(site.left, 1025)"), ["E0874"]);
}
