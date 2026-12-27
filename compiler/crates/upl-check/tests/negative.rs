//! Negative tests: every diagnostic code of the checker, each with its code, primary span and,
//! where one exists, its fix. A case is the valid protocol below with a few text edits.

use upl_syntax::diagnostic::render_text;

const BASE: &str = r#"protocol p
reference hg38
targets {
  gene GAPDH with amp B1
  gene ACTB with amp B2
}
table amp(init: seq, n: int, readouts: seq[2]) {
  B1 = ["GAGGAGGG", 1, ["ACGT", "CCGT"]]
  B2 = ["CCTCGTAA", 2, ["GGTT", "TTAA"]]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2 nM, formamide: 10 %)
sample hela(file: "quant.tsv", ids: ["gene"], value: "TPM", min_value: 1)
site = windows(mrna(transcripts: mane), length: 52 nt, parts: [left 25 nt, gap 2 nt, right 25 nt])
part left_binding = rc(site.left)
part right_binding = rc(site.right)
oligo probe_a = amp.init + "AA" + left_binding
oligo probe_b = right_binding + cycle(amp.readouts, index)
modify probe_a(five_prime: phosphate, internal: [phosphorothioate(after: 3)])
measure gc_left = gc(site.left)
measure tm_left = tm(left_binding, at: hyb)
measure tm_right = tm(right_binding, at: hyb)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense, binding: [site.left, site.right], expression: hela)
measure sites = mapped_sites(site)
measure homopolymer = matches(site, "A{5}|T{5}")
require genes <= 1
require tm_left >= 37 C and tm_right >= 37 C
require gc_left in 0.4 .. 0.6
require not homopolymer
select {
  spacing(2 nt)
  take_evenly(20)
  order(genes ascending)
}
emit probe_a, probe_b
summary(columns: [gc_left, tm_left, tm_right, genes, sites])
"#;

/// Edits `(from, to)`: the first occurrence of `from` is replaced; an empty `from` appends.
type Edits = &'static [(&'static str, &'static str)];

struct Case {
    code: &'static str,
    edits: Edits,
    /// The source text under the primary span.
    at: &'static str,
    fix: Option<&'static str>,
}

const fn c(code: &'static str, edits: Edits, at: &'static str) -> Case {
    Case {
        code,
        edits,
        at,
        fix: None,
    }
}

const fn f(code: &'static str, edits: Edits, at: &'static str, fix: &'static str) -> Case {
    Case {
        code,
        edits,
        at,
        fix: Some(fix),
    }
}

const BINDING: &str = "binding: [site.left, site.right]";
const TABLE_B1: &str = r#"B1 = ["GAGGAGGG", 1, ["ACGT", "CCGT"]]"#;

/// A table with two list columns of any length (`upl.md` 22.6): the header and the rows.
const LISTS: (&str, &str) = ("readouts: seq[2])", "readouts: seq[2], at: nt[], to: nt[])");
const LIST_B1: (&str, &str) = (
    "[\"ACGT\", \"CCGT\"]]",
    "[\"ACGT\", \"CCGT\"], [10, 20], [15, 25]]",
);
const LIST_B2: (&str, &str) = ("[\"GGTT\", \"TTAA\"]]", "[\"GGTT\", \"TTAA\"], [], []]");

const CASES: &[Case] = &[
    // Conditionals and compile-time repetition (`upl.md` section 19).
    c("E0870", &[("", "part x = if index == 1 then site.left else 3")], "3"),
    c("E0870", &[("", "part x = cycle(amp.readouts, if index == 1 then 1 else site.left)")], "site.left"),
    c("E0871", &[("", "part x = if index > gc_left then site.left else site.right")], "gc_left"),
    c("E0871", &[("", "part x = if gc_left > index then site.left else site.right")], "index"),
    c("E0871", &[("", "part x = if site.left == site.right then site.left else site.right")], "site.left"),
    c("E0871", &[("", "part x = if gc_left then site.left else site.right")], "gc_left"),
    c(
        "E0872",
        &[("", "measure tag_gc = gc(probe_b)\npart x = if tag_gc > 0.5 then site.left else site.right")],
        "tag_gc",
    ),
    c("E0873", &[("", "part x = repeat(site.left, amp.n)")], "amp.n"),
    c("E0873", &[("", "part x = cycle(amp.readouts, mod(index, amp.n))")], "amp.n"),
    c("E0873", &[("", "part x = join(for k in 1 .. amp.n: site.left)")], "amp.n"),
    c("E0873", &[("", "part x = join(for k in 1 .. 2.5: site.left)")], "2.5"),
    c("E0874", &[("", "part x = repeat(site.left, 2000)")], "2000"),
    c("E0874", &[("", "part x = join(for k in 1 .. 2000: site.left)")], "1 .. 2000"),
    c("E0874", &[("", "part x = join(for k in 1 .. 64: repeat(site.left, 32))")], "32"),
    c("E0875", &[("", "part x = join(for genes in 1 .. 2: site.left)")], "genes"),
    c("E0875", &[("", "part x = join(for index in 1 .. 2: site.left)")], "index"),
    c(
        "E0875",
        &[("", "part x = join(for k in 1 .. 2: join(for k in 1 .. 2: site.left))")],
        "k",
    ),
    c("E0876", &[("take_evenly(20)", "take_evenly(if amp.n == 1 then 20 else 10)")], "if amp.n == 1 then 20 else 10"),
    c("E0876", &[("require genes <= 1", "require genes <= mod(amp.n, 2)")], "mod(amp.n, 2)"),
    // The rules that conditionals and repetition share with the rest of the language.
    c("E0208", &[("", "part x = join(for k in 3 .. 1: site.left)")], "3 .. 1"),
    c("E0207", &[("", "part x = repeat(site.left, 0)")], "0"),
    c("E0207", &[("", "part x = cycle(amp.readouts, mod(index, 0))")], "0"),
    c("E0200", &[("", "part x = join(for k in 1 .. 2: k)")], "k"),
    c(
        "E0300",
        &[("", "part x = join(for round in 1 .. 2: site.left) + cycle(amp.readouts, round)")],
        "round",
    ),
    c("E0103", &[("", "measure own = gc(x)\npart x = if own > 0.5 then site.left else site.right")], "x"),
    c("E0402", &[("", "part x = (if index == 1 then site.left else \"ACGT\")[1 .. 5]")], "5"),
    // Templates (`upl.md` section 20).
    c("E0877", &[("", "template rc(s: seq) = s + s")], "rc"),
    c("E0878", &[("", "template t(s: seq, at: conditions) = s")], "conditions"),
    c("E0878", &[("", "template t(s: seq, n: int = 2) = repeat(s, n)")], "2"),
    c("E0878", &[("", "template t(s: seq, s: seq) = s")], "s"),
    c("E0878", &[("", "template t(index: int, s: seq) = repeat(s, index)")], "index"),
    c("E0879", &[("", "template t(s: seq) = s + site.left")], "site.left"),
    c("E0879", &[("", "template t(s: seq) = s + site")], "site"),
    c("E0879", &[("", "template t(s: seq) = cycle(amp.readouts, index) + s")], "amp.readouts"),
    c("E0879", &[("", "template t(s: seq) = repeat(s, index)")], "index"),
    c("E0879", &[("", "template t(s: seq) = s + left_binding")], "left_binding"),
    c("E0880", &[("", "template t(s: seq, n: int) = s")], "n"),
    c("E0881", &[("", "template t(s: seq) = s + t(s)")], "t"),
    c(
        "E0881",
        &[("", "template t(s: seq) = u(s)\ntemplate u(s: seq) = \"A\" + t(s)")],
        "t",
    ),
    // Sixteen templates may call one another in a chain, not seventeen.
    c(
        "E0882",
        &[("", "template t1(s: seq) = s\ntemplate t2(s: seq) = t1(s)\ntemplate t3(s: seq) = t2(s)\ntemplate t4(s: seq) = t3(s)\ntemplate t5(s: seq) = t4(s)\ntemplate t6(s: seq) = t5(s)\ntemplate t7(s: seq) = t6(s)\ntemplate t8(s: seq) = t7(s)\ntemplate t9(s: seq) = t8(s)\ntemplate t10(s: seq) = t9(s)\ntemplate t11(s: seq) = t10(s)\ntemplate t12(s: seq) = t11(s)\ntemplate t13(s: seq) = t12(s)\ntemplate t14(s: seq) = t13(s)\ntemplate t15(s: seq) = t14(s)\ntemplate t16(s: seq) = t15(s)\ntemplate t17(s: seq) = t16(s)")],
        "t16",
    ),
    c("E0883", &[("", "template t(x: float) = x")], "x"),
    c("E0884", &[("", "template t(s: seq) = s\npart x = t")], "t"),
    c("W0020", &[("", "template t(s: seq) = s")], "t"),
    // Measure expressions (`upl.md` section 22).
    c("E0890", &[("", "measure bad = homopolymer + 1")], "homopolymer"),
    c("E0890", &[("", "measure bad = gc(site) + 1")], "gc(site)"),
    c("E0890", &[("", "measure bad = gc_left * amp.init")], "amp.init"),
    c("E0890", &[("", "measure bad = site.left + gc_left")], "site.left"),
    c("E0890", &[("", "measure bad = (if genes > 1 then 1 else 0) + gc_left")], "if genes > 1 then 1 else 0"),
    c("E0891", &[("", "measure bad = tm_left + gc_left")], "tm_left + gc_left"),
    c("E0891", &[("", "measure bad = tm_left - 5")], "tm_left - 5"),
    c("E0891", &[("", "measure bad = tm_left * tm_right")], "tm_left * tm_right"),
    c("E0891", &[("", "measure bad = 1 / tm_left")], "1 / tm_left"),
    c("E0891", &[("", "measure bad = tm_left / tm_right")], "tm_left / tm_right"),
    c("E0892", &[("", "measure bad = gc_left / 0")], "0"),
    c("E0892", &[("", "measure bad = gc_left / 0 %")], "0 %"),
    c("E0892", &[("", "measure bad = gc_left / (2 - 2)")], "(2 - 2)"),
    c("E0893", &[("", "measure bad = 1 + 2")], "1 + 2"),
    c("E0893", &[("", "measure bad = 60 C")], "60 C"),
    c("E0894", &[("require genes <= 1", "require genes <= 2 - 1")], "2 - 1"),
    c("E0894", &[("", "part x = repeat(site.left, 2 * 2)")], "2 * 2"),
    c("E0895", &[("", "measure w = lookup(site.gap, {\"AT\": 1.0, \"AN\": 0.5}, otherwise: 0)")], "\"AN\""),
    c("E0895", &[("", "measure w = lookup(site.gap, {\"AT\": 1.0, \"A\": 0.5}, otherwise: 0)")], "{\"AT\": 1.0, \"A\": 0.5}"),
    c("E0895", &[("", "measure w = lookup(site.left, {\"AT\": 1.0}, otherwise: 0)")], "site.left"),
    c("E0895", &[("", "measure w = lookup(site.gap, {}, otherwise: 0)")], "{}"),
    // Table columns, `abs`, `min`, `max` (`upl.md` 22.6).
    c("E0896", &[LISTS, LIST_B1, LIST_B2, ("", "measure pos = end(site)\nmeasure bad = pos - amp.at")], "amp.at"),
    c("E0896", &[("", "measure bad = min(tm_left)")], "min(tm_left)"),
    c(
        "E0896",
        &[LISTS, LIST_B1, LIST_B2, ("", "measure pos = end(site)\nmeasure bad = min(max(pos - amp.at), otherwise: 0 nt)")],
        "max(pos - amp.at)",
    ),
    c(
        "E0897",
        &[
            LISTS,
            LIST_B1,
            ("[\"GGTT\", \"TTAA\"]]", "[\"GGTT\", \"TTAA\"], [], [5]]"),
            ("", "measure pos = end(site)\nmeasure bad = min(max(amp.at - pos, pos - amp.to), otherwise: 0 nt)"),
        ],
        "amp.to",
    ),
    c("E0898", &[("", "measure bad = abs(gc_left, tm_left)")], "abs(gc_left, tm_left)"),
    c("E0898", &[("", "measure bad = max()")], "max()"),
    c("E0898", &[("", "measure bad = min(gc_left, 1, otherwise: 0)")], "otherwise: 0"),
    c("E0898", &[("", "measure bad = min(gc_left, 1, default: 0)")], "default"),
    c("E0899", &[("readouts: seq[2])", "readouts: seq[2], tags: seq[])"), (TABLE_B1, "B1 = [\"GAGGAGGG\", 1, [\"ACGT\", \"CCGT\"], []]"), ("[\"GGTT\", \"TTAA\"]]", "[\"GGTT\", \"TTAA\"], []]")], "seq[]"),
    c("E0899", &[LISTS, LIST_B1, LIST_B2, ("spacing(2 nt)", "spacing(amp.at)")], "amp.at"),
    c("W0045", &[LISTS, LIST_B1, LIST_B2, ("", "measure pos = end(site)\nmeasure near = min(abs(pos - amp.at))\nrequire near >= 5 nt")], "amp.at"),
    c("E0891", &[("", "measure bad = min(tm_left, gc_left)")], "gc_left"),
    c("E0891", &[LISTS, LIST_B1, LIST_B2, ("", "measure pos = end(site)\nmeasure bad = min(abs(pos - amp.at), otherwise: 5)")], "5"),
    c("E0211", &[("[\"ACGT\", \"CCGT\"]]", "[]]")], "[]"),
    // Groups of a select step (`upl.md` section 10, check 77) and tandem repeats.
    c("E0507", &[("take_evenly(20)", "take_evenly(20, per: gc_left)")], "gc_left"),
    c("E0507", &[("take_evenly(20)", "take_evenly(20, per: tm_left)")], "tm_left"),
    c("E0302", &[("take_evenly(20)", "take_uniform(20, by: {gc_left: 1}, seed: 1, per: genes)")], "per"),
    c("E0207", &[("", "measure r = max_tandem_repeat(site, unit: 1 nt)\nrequire r < 3")], "1 nt"),
    c("E0219", &[("", "measure r = max_tandem_repeat(site, unit: 3 nt .. 4 nt)\nrequire r < 0")], "r < 0"),
    // The rules a measure expression shares with the rest of the language.
    c("E0110", &[("", "measure w = lookup(site.gap, {\"AT\": 1.0, \"AT\": 0.5}, otherwise: 0)")], "\"AT\""),
    c("E0201", &[("", "measure w = lookup(site.gap, {\"AT\": 1.0})")], "lookup"),
    c("E0204", &[("", "measure bad = count(tm_left > 2 nt)")], "2 nt"),
    c("E0214", &[("", "measure bad = count(gc_left)")], "gc_left"),
    c("E0103", &[("", "measure a = b + 1\nmeasure b = a + 1")], "a"),
    c("E0300", &[("", "measure bad = nothing + 1")], "nothing"),
    c("W0015", &[("", "measure flags = count(genes > 1, gc_left > 0.6)\nrequire flags <= 3")], "flags <= 3"),
    c("E0219", &[("", "measure flags = count(genes > 1, gc_left > 0.6)\nrequire flags >= 3")], "flags >= 3"),
    // A problem of the body with the arguments of one call: reported at the call.
    c(
        "E0402",
        &[("", "template t(s: seq) = s[1 .. 30]\npart x = t(site.left)")],
        "t(site.left)",
    ),
    c(
        "E0873",
        &[("", "template t(s: seq, n: int) = repeat(s, n)\npart x = t(site.left, n: amp.n)")],
        "t(site.left, n: amp.n)",
    ),
    c(
        "E0871",
        &[("", "template t(s: seq, m: float) = if m > 0.5 then s else rc(s)\npart x = t(site.left, m: 0.7)")],
        "t(site.left, m: 0.7)",
    ),
    c(
        "E0874",
        &[("", "template t(s: seq) = s + s\npart x = t(repeat(site.left, 600))")],
        "repeat(site.left, 600)",
    ),
    c(
        "E0874",
        &[("", "template t(s: seq, n: int) = join(for k in 1 .. n: s)\npart x = t(site.left, n: 2000)")],
        "t(site.left, n: 2000)",
    ),
    c(
        "E0875",
        &[("", "template t(s: seq) = join(for s in 1 .. 2: \"A\")")],
        "s",
    ),
    // The arguments of a call, as for a built-in function.
    c("E0100", &[("", "template probe_a(s: seq) = s")], "probe_a"),
    c("E0100", &[("", "template t(s: seq) = s\npart t = site.left")], "t"),
    c("E0101", &[("", "template index(s: seq) = s")], "index"),
    c("E0102", &[("", "template t(s: seq) = s\npart x = t(site.left, s: site.right)")], "s: site.right"),
    c("E0200", &[("", "template t(s: seq, n: int) = repeat(s, n)\npart x = t(site.left, n: site.right)")], "site.right"),
    c("E0200", &[("", "template t(s: seq) = s\npart x = t(3)")], "3"),
    c("E0200", &[("", "template t(s: seq, m: float) = if m > 0.5 then s else rc(s)\npart x = t(site.left, m: tm_left)")], "tm_left"),
    c("E0201", &[("", "template t(s: seq, n: int) = repeat(s, n)\npart x = t(site.left)")], "t"),
    c("E0202", &[("", "template t(s: seq, n: int) = repeat(s, n)\npart x = t(site.left, 2)")], "2"),
    c("E0302", &[("", "template t(s: seq) = s\npart x = t(site.left, copies: 2)")], "copies"),
    f("E0301", &[("", "template tailed(s: seq) = s\npart x = tailled(site.left)")], "tailled", "tailed"),
    f("E0205", &[("", "template t(s: seq, n: int) = repeat(s, n)\npart x = t(site.left, n: 2 nt)")], "2 nt", "2"),
    // Duplicates, cycles, emit and modify.
    c("E0100", &[("", "part gc_left = site.left")], "gc_left"),
    c("E0101", &[("", "part index = site.left")], "index"),
    c("E0102", &[("spacing(2 nt)", "spacing(2 nt, gap: 3 nt)")], "gap"),
    c("E0102", &[("sodium: 390 mM,", "sodium: 390 mM, sodium: 1 M,")], "sodium"),
    c(
        "E0103",
        &[("rc(site.left)\n", "rc(site.left) + right_binding\n"), ("rc(site.right)\n", "rc(site.right) + left_binding\n")],
        "left_binding",
    ),
    c("E0103", &[("", "measure loop = spread(loop, tm_left)")], "loop"),
    c("E0104", &[("emit probe_a, probe_b", "emit probe_a")], "probe_b"),
    c("E0105", &[("emit probe_a, probe_b", "emit probe_a, probe_b, left_binding")], "left_binding"),
    c("E0105", &[("emit probe_a, probe_b", "emit probe_a, probe_b, genes")], "genes"),
    c("E0106", &[("", "modify left_binding(five_prime: phosphate)")], "left_binding"),
    c("E0107", &[("gene ACTB", "gene GAPDH")], "GAPDH"),
    c("E0108", &[("B2 = [", "B1 = [")], "B1"),
    // The same transcript twice, also when one id has no version (two versions are two ids).
    c(
        "E0115",
        &[
            ("gene GAPDH with amp B1", "gene GAPDH with amp B1 transcript a = \"ENST1.4\" of ACTB with amp B1"),
            ("gene ACTB with amp B2", "gene ACTB with amp B2 transcript b = \"ENST1\" of ACTB with amp B2"),
        ],
        "\"ENST1\"",
    ),
    c("E0109", &[("n: int", "init: int")], "init"),
    c("E0110", &[("take_evenly(20)", "take_evenly(per_target: {GAPDH: 3, GAPDH: 4})")], "GAPDH"),
    c("E0111", &[("with amp B1", "with amp B1 with amp B2")], "with amp B2"),
    c("E0112", &[("", "modify probe_a(three_prime: hydroxyl)")], "probe_a"),
    c("E0113", &[("emit probe_a, probe_b", "emit probe_a, probe_b, probe_a")], "probe_a"),
    c("E0114", &[("gap 2 nt", "left 2 nt")], "left 2 nt"),
    // Types and units.
    c("E0200", &[("mismatches: 2", "mismatches: \"two\"")], "\"two\""),
    c("E0200", &[("strand: sense", "strand: [sense]")], "[sense]"),
    c("E0200", &[("take_evenly(20)", "take_evenly(2.5)")], "2.5"),
    c("E0200", &[("at: hyb", "at: 37 C")], "37 C"),
    c("E0200", &[("gc(site.left)", "gc(amp.readouts)")], "amp.readouts"),
    c("E0200", &[("rc(site.left)", "rc(site.left[3])")], "site.left[3]"),
    c("E0201", &[(", strand: sense", "")], "mapped_genes"),
    c("E0512", &[("spacing(2 nt)", "spacing()")], "spacing"),
    c("E0201", &[("min_value: 1", "level: genes")], "hela"),
    c("E0202", &[("spacing(2 nt)", "spacing(2 nt, 3 nt)")], "3 nt"),
    f("E0203", &[("tm_left >= 37 C", "tm_left >= 37")], "37", " C"),
    f("E0203", &[("length: 52 nt", "length: 52")], "52", " nt"),
    c("E0203", &[("sodium: 390 mM", "sodium: 390")], "390"),
    f("E0203", &[("spacing(2 nt)", "spacing(2)")], "2", " nt"),
    c("E0204", &[("sodium: 390 mM", "sodium: 390 nt")], "390 nt"),
    c("E0204", &[("tm_left >= 37 C", "tm_left >= 37 nt")], "37 nt"),
    c("E0204", &[("length: 52 nt", "length: 52 %")], "52 %"),
    c("E0204", &[("gap 2 nt", "gap 2 C")], "2 C"),
    f("E0205", &[("mismatches: 2", "mismatches: 2 nt")], "2 nt", "2"),
    f("E0205", &[("genes <= 1", "genes <= 1 nt")], "1 nt", "1"),
    c("E0206", &[("genes <= 1", "genes <= tm_left")], "tm_left"),
    c("E0206", &[("not homopolymer", "homopolymer == 1")], "1"),
    c("E0207", &[("mismatches: 2", "mismatches: 5")], "5"),
    c("E0207", &[("formamide: 10 %", "formamide: 110 %")], "110 %"),
    c("E0207", &[("temperature: 37 C", "temperature: 137 C")], "137 C"),
    c("E0207", &[("spacing(2 nt)", "spacing(-2 nt)")], "-2 nt"),
    c("E0207", &[("sodium: 390 mM", "sodium: 0 mM")], "0 mM"),
    c("E0208", &[("0.4 .. 0.6", "0.6 .. 0.4")], "0.6 .. 0.4"),
    c("E0208", &[("length: 52 nt", "length: 60 nt .. 52 nt")], "60 nt .. 52 nt"),
    c("E0208", &[("gap 2 nt", "gap 3 nt .. 2 nt")], "gap 3 nt .. 2 nt"),
    c("E0209", &[(TABLE_B1, r#"B1 = ["GAGGAGGG", 1]"#)], r#"B1 = ["GAGGAGGG", 1]"#),
    c("E0210", &[("\"GAGGAGGG\", 1,", "\"GAGGAGGG\", 1.5,")], "1.5"),
    c("E0210", &[("\"GAGGAGGG\", 1,", "7, 1,")], "7"),
    c("E0210", &[("[\"ACGT\", \"CCGT\"]", "\"ACGT\"")], "\"ACGT\""),
    c("E0211", &[("[\"ACGT\", \"CCGT\"]", "[\"ACGT\"]")], "[\"ACGT\"]"),
    f("E0212", &[("\"GAGGAGGG\"", "\"GAGGAGGU\"")], "U", "\"GAGGAGGT\""),
    f("E0212", &[("\"AA\"", "\"aa\"")], "a", "\"AA\""),
    c("E0212", &[("\"AA\"", "\"A-A\"")], "-"),
    c("E0213", &[("part left_binding = rc(site.left)", "part left_binding = amp.n")], "amp.n"),
    c("E0214", &[("require not homopolymer", "require gc_left")], "gc_left"),
    c("E0215", &[("amp.init + \"AA\"", "amp.init + amp.n")], "amp.n"),
    c("E0215", &[("rc(site.left)", "-site.left")], "site.left"),
    c("E0216", &[("seq[2]", "seq[0]")], "0"),
    c("E0216", &[("mismatches: 2", "mismatches: 99999999999999999999")], "99999999999999999999"),
    c("E0217", &[("", "measure hp = max_homopolymer(site, bases: \"AX\")")], "\"AX\""),
    c("E0218", &[("gene ACTB", "region \"chr1:500-100\"")], "\"chr1:500-100\""),
    c("E0218", &[("gene ACTB", "region \"chr1\"")], "\"chr1\""),
    // Names.
    f("E0300", &[("require genes <= 1", "require gens <= 1")], "gens", "genes"),
    f("E0300", &[("at: hyb", "at: hybb")], "hybb", "hyb"),
    c("E0300", &[("emit probe_a, probe_b", "emit probe_a, probe_b, probe_c")], "probe_c"),
    f("E0301", &[("gc(site.left)", "gcc(site.left)")], "gcc", "gc"),
    f("E0301", &[("spacing(2 nt)", "spacings(2 nt)")], "spacings", "spacing"),
    c("E0301", &[("rc(site.left)", "revcomp(site.left)")], "revcomp"),
    f("E0301", &[("windows(", "window(")], "window", "windows"),
    f("E0302", &[("mismatches: 2", "mismatch: 2")], "mismatch", "mismatches"),
    f("E0303", &[("strand: sense", "strand: sens")], "sens", "sense"),
    c("E0303", &[("transcripts: mane", "transcripts: main")], "main"),
    f("E0304", &[("take_evenly(20)", "take_evenly(per_target: {GAPDHH: 3})")], "GAPDHH", "GAPDH"),
    f("E0305", &[("with amp B1", "with amps B1")], "amps", "amp"),
    c("E0306", &[("with amp B1", "with amp B3")], "B3"),
    f("E0307", &[("amp.init +", "amp.initt +")], "initt", "init"),
    f("E0308", &[("gc(site.left)", "gc(site.lefty)")], "lefty", "left"),
    c("E0309", &[("require genes <= 1", "require gc(site) <= 1")], "gc"),
    c("E0309", &[("+ left_binding", "+ gc(site)")], "gc"),
    c("E0310", &[("= gc(site.left)", "= rc(site.left)")], "rc"),
    c("E0310", &[("spacing(2 nt)", "rc(site)")], "rc"),
    c("E0310", &[("mrna(transcripts: mane)", "copies()")], "copies"),
    c("E0311", &[("require genes <= 1", "require left_binding <= 1")], "left_binding"),
    c("E0311", &[("at: hyb", "at: hela")], "hela"),
    c("E0311", &[("with amp B1", "with hyb B1")], "hyb"),
    c("E0312", &[("require genes <= 1", "require genes.off_targets <= 1")], "off_targets"),
    // Sequences and lengths.
    c("E0400", &[("length: 52 nt", "length: 50 nt")], "50 nt"),
    c("E0401", &[("length: 52 nt, ", ""), ("gap 2 nt", "gap 1 nt .. 2 nt")], "windows"),
    c("E0401", &[(", length: 52 nt, parts: [left 25 nt, gap 2 nt, right 25 nt]", "")], "windows"),
    c("E0402", &[("rc(site.left)", "rc(site.left[1 .. 30])")], "30"),
    c("E0402", &[("rc(site.left)", "rc(site.left[-30 .. -1])")], "-30"),
    c("E0403", &[("rc(site.left)", "rc(site.left[5 .. 2])")], "5 .. 2"),
    c("E0403", &[("rc(site.left)", "rc(site.left[0 .. 3])")], "0"),
    c("E0403", &[("rc(site.left)", "rc(site.left[-2 .. 3])")], "-2 .. 3"),
    c("E0404", &[("cycle(amp.readouts, index)", "amp.readouts[3]")], "3"),
    f(
        "E0405",
        &[("cycle(amp.readouts, index)", "amp.readouts[index + 1]")],
        "amp.readouts[index + 1]",
        "cycle(amp.readouts, index + 1)",
    ),
    c("E0406", &[(BINDING, "binding: [site.left]")], "[site.left]"),
    c("E0406", &[(BINDING, "binding: [site.left + site.right, site.gap]")], "site.left + site.right"),
    c("E0406", &[(BINDING, "binding: [site.left, left_binding]")], "left_binding"),
    c("E0407", &[("gene ACTB with amp B2", "gene ACTB")], "amp.init"),
    c(
        "E0408",
        &[("[phosphorothioate(after: 3)]", "[phosphorothioate(after: 3), disulfide(after: 3)]")],
        "disulfide(after: 3)",
    ),
    c("E0409", &[("after: 3", "after: 35")], "35"),
    c(
        "E0410",
        &[
            ("take_evenly(20)", "cross_hybridization(oligos: [probe_a], allow: [within_unit(probe_a, extra)])"),
            ("", "part extra = rc(site.gap)"),
        ],
        "extra",
    ),
    // Consistency.
    c("E0500", &[("gene ACTB with amp B2", "region \"chr1:1-100\" with amp B2")], "region \"chr1:1-100\" with amp B2"),
    c("E0500", &[("mrna(transcripts: mane)", "literal()")], "gene GAPDH with amp B1"),
    c("E0501", &[("probe: 2 nM, ", "")], "hyb"),
    c("E0501", &[("temperature: 37 C, ", ""), ("", "measure f = fold(site, at: hyb) require f <= 1 kcal/mol")], "hyb"),
    c("E0502", &[("mismatches: 2, ", "")], "end_to_end"),
    c("E0502", &[("method: end_to_end", "method: local")], "2"),
    c("E0503", &[("mapped_genes(site,", "mapped_genes(site.left,")], "site.left"),
    c("E0503", &[("method: end_to_end, mismatches: 2", "method: local")], "[site.left, site.right]"),
    c("E0504", &[(BINDING, "max_gap: 5 nt")], "5 nt"),
    c("E0505", &[("mrna(transcripts: mane)", "genome(mask: \"m.bed\")")], "\"m.bed\""),
    c("E0506", &[("", "measure gc_b = gc(probe_b) require gc_b <= 0.5")], "gc_b"),
    c("E0506", &[("take_evenly(20)", "cross_hybridization(oligos: [probe_a, probe_b])")], "probe_b"),
    c("E0507", &[("take_evenly(20)", "pool_limit(sites, max_per_gene: 2)")], "sites"),
    c("E0507", &[("order(genes ascending)", "order(homopolymer ascending)")], "homopolymer"),
    c("E0508", &[("take_evenly(20)", "avoid_clusters(sites, on_target: {GAPDH: [\"chr1:1-5\"]})")], "avoid_clusters"),
    c("E0509", &[("spacing(2 nt)", "isoform_coverage()")], "isoform_coverage"),
    c("E0510", &[("\"A{5}|T{5}\"", "\"[AT]{5}\"")], "["),
    // At the end of the pattern the span is empty, in front of the closing quote.
    c("E0510", &[("\"A{5}|T{5}\"", "\"A{5}|\"")], ""),
    c("E0511", &[("\"A{5}|T{5}\"", "\"A{5,2}\"")], "{5,2}"),
    c("E0512", &[("take_evenly(20)", "take_evenly()")], "take_evenly"),
    c("E0512", &[("take_evenly(20)", "take_uniform(5, by: {gc_left: 0}, seed: 1)")], "{gc_left: 0}"),
    c(
        "E0513",
        &[("min_value: 1", "min_value: 1, level: transcripts"), ("ids: [\"gene\"]", "ids: [\"gene\", \"tx\"]")],
        "[\"gene\", \"tx\"]",
    ),
    c("E0514", &[("", "measure d = spread(tm_left) require d <= 1 C")], "spread"),
    c("E0514", &[("", "measure d = spread(tm_left, gc_left) require d <= 1 C")], "gc_left"),
    c("E0515", &[("", "measure s = start(left_binding) require s <= 9 nt")], "left_binding"),
    c("E0516", &[("gc(site.left)", "gc(cycle(amp.readouts, index))")], "index"),
    c("E0516", &[("take_evenly(20)", "take_evenly(index)")], "index"),
    // `reference` is optional only when nothing reads the reference (check 31).
    c("E0517", &[("reference hg38\n", "")], "p"),
    // Per-target parameters: number columns of a table.
    c("E0411", &[("length: 52 nt", "length: 52 nt, step: amp.n")], "amp.n"),
    c("E0412", &[("mismatches: 2", "mismatches: amp.n")], "amp.n"),
    c("E0412", &[("require genes <= 1", "require amp.n <= genes")], "amp.n"),
    c(
        "E0207",
        &[(r#"B1 = ["GAGGAGGG", 1,"#, r#"B1 = ["GAGGAGGG", 0,"#), ("take_evenly(20)", "take_evenly(amp.n)")],
        "amp.n",
    ),
    c(
        "E0402",
        &[(r#"B2 = ["CCTCGTAA", 2,"#, r#"B2 = ["CCTCGTAA", 9,"#), ("amp.init + \"AA\"", "amp.init[1 .. amp.n] + \"AA\"")],
        "amp.n",
    ),
    c(
        "E0403",
        &[(r#"B1 = ["GAGGAGGG", 1,"#, r#"B1 = ["GAGGAGGG", 0,"#), ("amp.init + \"AA\"", "amp.init[1 .. amp.n] + \"AA\"")],
        "amp.n",
    ),
    c("E0403", &[("amp.init + \"AA\"", "amp.init[amp.n .. 1] + \"AA\"")], "amp.n .. 1"),
    c("E0512", &[("take_evenly(20)", "avoid_clusters([], on_target: {})")], "[]"),
    // `spacing` takes a gap or an overlap: neither, or both, is an error.
    c("E0512", &[("take_evenly(20)", "spacing(prefer: gc_left)")], "spacing"),
    c("E0512", &[("take_evenly(20)", "spacing(2 nt, overlap: 3 nt)")], "3 nt"),
    c("E0207", &[("take_evenly(20)", "spacing(overlap: -3 nt)")], "-3 nt"),
    c("E0507", &[("take_evenly(20)", "avoid_clusters([sites, genes], on_target: {})")], "genes"),
    // Extern declarations.
    c("E0700", &[("", "extern lab { measure f(s: seq) -> float } extern lab { measure g(s: seq) -> float }")], "lab"),
    c("E0701", &[("", "extern lab { measure f(s: seq) -> float step f(seed: int) }")], "f"),
    c("E0702", &[("", "extern lab { measure f(s: seq, s: seq) -> float }")], "s"),
    c("E0702", &[("", "extern lab { measure f(s: seq, on_error: int) -> float }")], "on_error"),
    c("E0703", &[("", "extern lab { measure f(s: seq, m: measure) -> float }")], "measure"),
    c("E0703", &[("", "extern lab { step g(s: seq, seed: int) }")], "seq"),
    c("E0703", &[("", "extern lab { measure f(n: int) -> float }")], "f"),
    c("E0703", &[("", "extern lab { measure f(s: seq, mode: fast | fast) -> float }")], "fast"),
    c("E0704", &[("", "extern lab { measure f(s: seq = site) -> float }")], "site"),
    c("E0704", &[("", "extern lab { measure f(s: seq, n: int = rc(site)) -> float }")], "rc(site)"),
    f("E0205", &[("", "extern lab { measure f(s: seq, n: int = 2 nt) -> float }")], "2 nt", "2"),
    c("E0204", &[("", "extern lab { measure f(s: seq, w: nt = 2 C) -> float }")], "2 C"),
    c("E0303", &[("", "extern lab { measure f(s: seq, mode: fast | exact = slow) -> float }")], "slow"),
    c("E0705", &[("", "extern lab { measure f(s: seq) -> float per_target }")], "per_target"),
    c("E0705", &[("", "extern lab { step g(seed: int) heavy }")], "heavy"),
    c("E0705", &[("", "extern lab { measure f(s: seq) -> float reference reference }")], "reference"),
    // External calls.
    f("E0710", &[("", "extern labs { measure f(s: seq) -> float } measure x = lab.f(site)")], "lab", "labs"),
    c("E0710", &[("", "measure x = lab.f(site)")], "lab"),
    f("E0711", &[("", "extern lab { measure score(s: seq) -> float } measure x = lab.scor(site)")], "scor", "score"),
    c("E0712", &[("", "extern lab { step g(seed: int) } measure x = lab.g(site)")], "g"),
    c("E0712", &[("", "extern lab { measure f(s: seq) -> float }"), ("take_evenly(20)", "lab.f(site)")], "f"),
    c("E0712", &[("", "extern lab { step g(seed: int) } part q = lab.g(seed: 1)")], "g"),
    c("E0309", &[("", "extern lab { measure f(s: seq) -> float } part q = lab.f(site)")], "f"),
    c(
        "E0713",
        &[("reference hg38\n", ""), ("", "extern lab { measure f(s: seq) -> float reference } measure x = lab.f(site)")],
        "f",
    ),
    c("E0201", &[("", "extern lab { measure f(s: seq, w: nt) -> float } measure x = lab.f(site)")], "f"),
    c("E0204", &[("", "extern lab { measure f(s: seq, w: nt) -> float } measure x = lab.f(site, w: 2 C)")], "2 C"),
    f("E0203", &[("", "extern lab { measure f(s: seq, w: nt) -> float } measure x = lab.f(site, w: 2)")], "2", " nt"),
    f("E0303", &[("", "extern lab { measure f(s: seq, mode: fast | exact) -> float } measure x = lab.f(site, mode: fas)")], "fas", "fast"),
    c("E0303", &[("", "extern lab { measure f(s: seq) -> float } measure x = lab.f(site, on_error: ignore)")], "ignore"),
    f("E0302", &[("", "extern lab { measure f(s: seq, window: nt) -> float } measure x = lab.f(site, windw: 2 nt)")], "windw", "window"),
    c("E0202", &[("", "extern lab { measure f(s: seq, w: nt) -> float } measure x = lab.f(site, 2 nt)")], "2 nt"),
    c("E0311", &[("", "extern lab { step g(by: measure) }"), ("take_evenly(20)", "lab.g(by: hyb)")], "hyb"),
    c("E0506", &[("", "extern lab { step g(by: measure) } measure late = gc(probe_b)"), ("take_evenly(20)", "lab.g(by: late)")], "late"),
    c(
        "E0501",
        &[("", "extern lab { measure f(s: seq, at: conditions) -> C } conditions cold(sodium: 1 M, probe: 1 nM) measure x = lab.f(site, at: cold)")],
        "cold",
    ),
    c("E0204", &[("", "extern lab { measure f(s: seq) -> kcal/mol } measure x = lab.f(site) require x <= tm_left")], "tm_left"),
    // Warnings.
    c("W0001", &[("", "measure extra = gc(site)")], "extra"),
    c("W0001", &[(", sites]", "]")], "sites"),
    c("W0002", &[("", "part extra = rc(site.gap)")], "extra"),
    c("W0003", &[("", "table t2(a: int) { r = [1] }")], "t2"),
    c("W0004", &[(", expression: hela", "")], "hela"),
    c("W0005", &[("order(genes ascending)", "order(genes descending)")], "genes descending"),
    c("W0006", &[("take_evenly(20)", "pool_limit(genes, max_per_gene: 1)")], "genes"),
    c(
        "W0007",
        &[("", "measure g2 = mapped_genes(site.left[1 .. 20], method: local, strand: sense) require g2 <= 1")],
        "site.left[1 .. 20]",
    ),
    f("W0008", &[("strand: sense", "strand: both")], "both", "sense"),
    f("W0009", &[("sodium: 390 mM", "sodium: 390 nM")], "390 nM", "390 mM"),
    c("W0009", &[("probe: 2 nM", "probe: 2 M")], "2 M"),
    c("W0010", &[("", "extern lab { measure f(s: seq) -> float }")], "lab"),
    // `relax` (upl.md 16).
    c("E0520", &[("", "relax when count < 20 { level { } }")], "level { }"),
    c("E0521", &[("", "relax when count < 0 { level { require genes <= 2 } }")], "0"),
    c(
        "E0522",
        &[("", "relax when count < 20 { level { require not homopolymer } }")],
        "require not homopolymer",
    ),
    c(
        "E0523",
        &[("", "relax when count < 20 { level { require tm_left >= 30 C } }")],
        "require tm_left >= 30 C",
    ),
    c(
        "E0524",
        &[("", "relax when count < 20 { level { require gc_left in 0.45 .. 0.7 } }")],
        "require gc_left in 0.45 .. 0.7",
    ),
    c(
        "E0525",
        &[("", "relax when count < 20 { level { require genes <= amp.n } }")],
        "require genes <= amp.n",
    ),
    c(
        "E0526",
        &[("", "relax when count < 20 { level { take_evenly(10) } }")],
        "take_evenly(10)",
    ),
    c(
        "E0527",
        &[
            ("order(genes ascending)", "take_uniform(10, by: {tm_left: 1}, seed: 1)"),
            ("", "relax when count < 20 { level { require genes <= 2 } }"),
        ],
        "relax",
    ),
    c(
        "W0012",
        &[("", "relax when count < 20 { level { require genes <= 1 } }")],
        "level { require genes <= 1 }",
    ),
    c(
        "E0219",
        &[("gc_left in 0.4 .. 0.6", "gc_left in 40 .. 60")],
        "gc_left in 40 .. 60",
    ),
    c("E0219", &[("genes <= 1", "genes < 0")], "genes < 0"),
    c("W0013", &[("with amp B2", "with amp B1")], "with amp B1"),
    c("W0014", &[("with amp B2", "with amp B1")], "B2"),
    c("W0015", &[("genes <= 1", "genes >= 0")], "genes >= 0"),
    c("W0015", &[("0.4 .. 0.6", "0.4 .. 60")], "60"),
    c("W0022", &[("\"AA\"", "\"ARA\"")], "\"ARA\""),
    c(
        "W0033",
        &[
            ("emit probe_a, probe_b", "emit probe_a, probe_b, both"),
            ("", "oligo both = probe_a + probe_b"),
        ],
        "probe_a",
    ),
    c("E0411", &[("left 25 nt", "left amp.n")], "amp.n"),
    // An inline reference names its files; its arguments are named paths, `fasta` required.
    c(
        "W0016",
        &[("reference hg38\n", "reference hg38(fasta: \"hg38.fa\", gtf: \"hg38.gtf\")\n")],
        "reference hg38(fasta: \"hg38.fa\", gtf: \"hg38.gtf\")",
    ),
    f(
        "E0302",
        &[("reference hg38\n", "reference hg38(fasta: \"a.fa\", gff: \"a.gtf\")\n")],
        "gff",
        "gtf",
    ),
    c(
        "E0201",
        &[("reference hg38\n", "reference hg38(gtf: \"a.gtf\")\n")],
        "(gtf: \"a.gtf\")",
    ),
    // `min_intron` is a setting, not a file: a whole number of nt, 1 or more.
    c(
        "E0200",
        &[("reference hg38\n", "reference hg38(min_intron: 0 nt)\n")],
        "0 nt",
    ),
    c(
        "E0200",
        &[("reference hg38\n", "reference hg38(min_intron: 20)\n")],
        "20",
    ),
    c(
        "E0200",
        &[("reference hg38\n", "reference hg38(min_intron: 2.5 nt)\n")],
        "2.5 nt",
    ),
    f(
        "E0302",
        &[("reference hg38\n", "reference hg38(min_introns: 20 nt)\n")],
        "min_introns",
        "min_intron",
    ),
    c(
        "E0200",
        &[("reference hg38\n", "reference hg38(fasta: 3)\n")],
        "3",
    ),
    c(
        "E0102",
        &[("reference hg38\n", "reference hg38(fasta: \"a.fa\", fasta: \"b.fa\")\n")],
        "fasta",
    ),
    c(
        "E0202",
        &[("reference hg38\n", "reference hg38(\"a.fa\")\n")],
        "\"a.fa\"",
    ),
    // Thermodynamic measurements and the `experiment` block (thermo.md 11).
    c(
        "E0530",
        &[(
            "",
            "experiment { hybridize probe_a at hyb hybridize probe_b at hyb }",
        )],
        "hybridize probe_b at hyb",
    ),
    c("E0530", &[("", "experiment { wash at hyb }")], "wash at hyb"),
    c(
        "E0541",
        &[("", "experiment { hybridize probe_a, probe_b, probe_a at hyb }")],
        "probe_a",
    ),
    c(
        "E0541",
        &[("", "experiment { hybridize probe_a, probes at hyb }")],
        "probes",
    ),
    c(
        "E0531",
        &[
            ("mrna(transcripts: mane)", "literal()"),
            ("", "measure dg = duplex_dg(left_binding, at: hyb)"),
        ],
        "duplex_dg",
    ),
    c(
        "E0532",
        &[("", "measure hp = hairpin_dg(probe_a, at: hyb, target: rna)")],
        "target: rna",
    ),
    c(
        "E0201",
        &[("", "measure hp = hairpin_dg(probe_a)")],
        "hairpin_dg",
    ),
    c(
        "E0533",
        &[(
            "",
            "measure ol = offtarget_load(left_binding, at: hyb, target: rna, scope: genome, \
             expression: hela)",
        )],
        "hela",
    ),
    c(
        "E0535",
        &[(
            "",
            "measure ol = offtarget_load(left_binding, at: hyb, target: rna, seed: one_mismatch, \
             seed_floor: 10 nt)",
        )],
        "10 nt",
    ),
    c(
        "E0534",
        &[
            ("", "measure ol = offtarget_load(left_binding, at: hyb, target: rna)"),
            ("take_evenly(20)", "offtarget_pool(ol, min_value: 1.5)\n  take_evenly(20)"),
        ],
        "1.5",
    ),
    c(
        "E0507",
        &[("take_evenly(20)", "offtarget_pool(genes)\n  take_evenly(20)")],
        "genes",
    ),
    c(
        "E0531",
        &[
            ("mrna(transcripts: mane)", "literal()"),
            ("", "measure ol = specificity(left_binding, at: hyb, expression: hela)"),
        ],
        "specificity",
    ),
    c(
        "W0018",
        &[("", "measure od = offtarget_dg(site.left, at: hyb)")],
        "site.left",
    ),
    // `search: budgeted` of local alignment (native-local.md 6).
    c(
        "E0528",
        &[("mismatches: 2, strand: sense", "mismatches: 2, search: budgeted, strand: sense")],
        "budgeted",
    ),
    c(
        "W0019",
        &[("mapped_sites(site)", "mapped_sites(site, search: budgeted)")],
        "budgeted",
    ),
    c("E0536", &[("", "experiment { salt_model nope }")], "nope"),
    // `transcripts:` chooses for gene targets; a protocol of transcript targets has none.
    c(
        "E0537",
        &[
            ("gene GAPDH with amp B1", "transcript a = \"ENST1\" of GAPDH with amp B1"),
            ("gene ACTB with amp B2", "transcript b = \"ENST2\" of ACTB with amp B2"),
        ],
        "mane",
    ),
    c("E0539", &[("gene ACTB with amp B2", "transcript b = \"ENST 2\" of ACTB with amp B2")], "\"ENST 2\""),
    c("E0539", &[("gene ACTB with amp B2", "transcript b = \"\" of ACTB with amp B2")], "\"\""),
    // Positions relative to exon-exon junctions (`upl.md` 9.2).
    c("E0545", &[("", "measure jd = junction_distance(left_binding)")], "left_binding"),
    c("E0545", &[("", "measure jo = junction_overhang(site.left + site.gap)")], "site.left + site.gap"),
    c(
        "E0546",
        &[("mrna(transcripts: mane)", "utr(transcripts: mane)"), ("", "measure jd = junction_distance(site.left)")],
        "junction_distance",
    ),
    c(
        "E0546",
        &[
            ("  gene ACTB with amp B2\n", "  sequence lit = \"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\" with amp B2\n"),
            ("", "measure jo = junction_overhang(site)"),
        ],
        "junction_overhang",
    ),
    c(
        "E0547",
        &[("mrna(transcripts: mane)", "mrna()"), ("", "measure jd = junction_distance(site.left)")],
        "junction_distance",
    ),
    c(
        "E0547",
        &[("mrna(transcripts: mane)", "cds(transcripts: all)"), ("", "measure jo = junction_overhang(site)")],
        "junction_overhang",
    ),
    c(
        "E0552",
        &[("", "measure jd = junction_distance(site.left, absent_from: sibling_targets())")],
        "sibling_targets()",
    ),
    c("E0552", &[("", "measure jd = junction_distance(site.left, absent_from: [])")], "[]"),
    c(
        "E0553",
        &[("", "measure jd = junction_distance(site.left, absent_from: transcript(\"ENST 9\", of: GAPDH))")],
        "\"ENST 9\"",
    ),
    c("E0200", &[("", "measure jd = junction_distance(site.left, absent_from: mane)")], "mane"),
    c(
        "E0310",
        &[("", "measure jd = junction_distance(site.left, absent_from: target(ACTB))")],
        "target",
    ),
    c(
        "E0219",
        &[("", "measure jd = junction_distance(site.left)\nrequire jd < 0 nt")],
        "jd < 0 nt",
    ),
    // Measurements against named subjects (`upl.md` 9.1).
    f(
        "E0550",
        &[("", "measure sb = subject_mismatches(site.left, on: rna(\"ACGTACGTAC\"))")],
        "site.left",
        "rc(site.left)",
    ),
    f(
        "E0550",
        &[("", "measure sb = subject_bound(site, on: target(ACTB), at: hyb)")],
        "site",
        "rc(site)",
    ),
    c(
        "E0551",
        &[("", "measure sb = subject_mismatches(left_binding, on: dna(rc(site)))")],
        "rc(site)",
    ),
    c(
        "E0551",
        &[("", "measure sb = subject_mismatches(left_binding, on: dna(amp.n))")],
        "amp.n",
    ),
    c(
        "E0552",
        &[("", "measure sb = subject_mismatches(left_binding, on: sibling_targets())")],
        "sibling_targets()",
    ),
    c(
        "E0552",
        &[
            ("  gene ACTB with amp B2\n", ""),
            ("", "measure sb = subject_mismatches(left_binding, on: target(GAPDH))"),
        ],
        "target(GAPDH)",
    ),
    c(
        "E0553",
        &[(
            "",
            "measure sb = subject_mismatches(left_binding, on: transcript(\"ENST 9\", of: GAPDH))",
        )],
        "\"ENST 9\"",
    ),
    // Design-level oligos (`upl.md` 21).
    c(
        "E0562",
        &[("", "oligo uni per design = \"ACGT\" + rc(site.left)")],
        "site.left",
    ),
    c(
        "E0562",
        &[("", "oligo uni per target = \"ACGT\" + left_binding")],
        "left_binding",
    ),
    c(
        "E0563",
        &[("", "oligo uni per target = cycle(amp.readouts, index)")],
        "index",
    ),
    c(
        "E0564",
        &[("", "oligo uni per design = amp.init + \"ACGT\"")],
        "amp.init",
    ),
    c(
        "E0564",
        &[(
            "",
            "oligo arm per target = amp.init\noligo uni per design = arm + \"ACGT\"",
        )],
        "arm",
    ),
    c(
        "E0565",
        &[
            ("", "oligo uni per design = \"ACGTACGT\""),
            ("emit probe_a, probe_b", "emit probe_a, probe_b, uni"),
        ],
        "uni",
    ),
    c(
        "E0566",
        &[(
            "",
            "oligo uni per design = \"ACGTACGTACGTACGTACGTACGTACGT\"\nmeasure uni_sites = mapped_sites(uni)",
        )],
        "mapped_sites",
    ),
    c(
        "E0567",
        &[(
            "",
            "oligo uni per design = \"ACGTACGT\"\nmeasure uni_gc = gc(uni)\nrequire uni_gc >= 0.4 and gc_left >= 0.4",
        )],
        "require uni_gc >= 0.4 and gc_left >= 0.4",
    ),
    c(
        "E0567",
        &[(
            "",
            "oligo uni per design = \"ACGTACGT\"\noligo arm per target = amp.init\nmeasure uni_gc = gc(uni)\nmeasure arm_gc = gc(arm)\nrequire uni_gc >= 0.4 and arm_gc >= 0.4",
        )],
        "require uni_gc >= 0.4 and arm_gc >= 0.4",
    ),
    c(
        "E0569",
        &[
            ("", "oligo uni per design = \"ACGTACGT\"\nmeasure uni_gc = gc(uni)"),
            ("order(genes ascending)", "order(uni_gc ascending)"),
        ],
        "uni_gc ascending",
    ),
    c(
        "E0569",
        &[
            ("", "oligo uni per design = \"ACGTACGT\"\nmeasure uni_gc = gc(uni)"),
            ("columns: [gc_left,", "columns: [uni_gc, gc_left,"),
        ],
        "uni_gc",
    ),
    // `accept reference_hits` (`upl.md` 21.8, check 59).
    c(
        "E0570",
        &[(
            "",
            "oligo uni per design = \"ACGTACGT\" accept reference_hits \"\"",
        )],
        "\"\"",
    ),
    c(
        "E0570",
        &[(
            "ACGT\", \"CCGT\"]]\n  B2 = [\"CCTCGTAA\", 2, [\"GGTT\", \"TTAA\"]]\n}",
            "ACGT\", \"CCGT\"]]\n  B2 = [\"CCTCGTAA\", 2, [\"GGTT\", \"TTAA\"]]\n} accept reference_hits \"  \"",
        )],
        "\"  \"",
    ),
    c(
        "E0571",
        &[(
            "oligo probe_a = amp.init + \"AA\" + left_binding",
            "oligo probe_a = amp.init + \"AA\" + left_binding accept reference_hits \"why\"",
        )],
        "accept reference_hits \"why\"",
    ),
    c(
        "E0571",
        &[(
            "part left_binding = rc(site.left)",
            "part left_binding = rc(site.left) accept reference_hits \"why\"",
        )],
        "accept reference_hits \"why\"",
    ),
    c(
        "E0571",
        &[(
            "",
            "table plain(n: int) { r = [1] } accept reference_hits \"why\"",
        )],
        "accept reference_hits \"why\"",
    ),
    f(
        "W0031",
        &[("", "oligo uni per row of amp = \"ACGTACGT\"")],
        "per row of amp",
        "per design",
    ),
    // The element level, `cross_dg` / `cross_bound` and `distinct` (`upl.md` 21.9).
    c(
        "E0572",
        &[("", "oligo each per element of amp.n = \"ACGTACGT\"")],
        "n",
    ),
    c(
        "E0572",
        &[("", "oligo each per element of hyb.temperature = \"ACGTACGT\"")],
        "hyb",
    ),
    c(
        "E0573",
        &[(
            "",
            "oligo each per element of amp.readouts = amp.readouts\npart x = each + \"A\"",
        )],
        "each",
    ),
    c(
        "E0573",
        &[(
            "",
            "part first = amp.readouts[1]\noligo each per element of amp.readouts = amp.readouts + first",
        )],
        "first",
    ),
    c(
        "E0573",
        &[(
            "",
            "oligo each per element of amp.readouts = amp.readouts\nmeasure x = gc(each + amp.readouts[1])",
        )],
        "amp.readouts",
    ),
    c(
        "E0574",
        &[("", "measure x = cross_dg(left_binding, with: right_binding, at: hyb)")],
        "cross_dg",
    ),
    c(
        "E0574",
        &[("", "measure x = cross_bound(amp.init, with: rc(amp.init), at: hyb)")],
        "cross_bound",
    ),
    c(
        "E0575",
        &[("", "part x = distinct(amp.readouts, index + 1)")],
        "index + 1",
    ),
    c(
        "E0575",
        &[("", "part x = distinct(amp.init, index)")],
        "amp.init",
    ),
    c(
        "E0576",
        &[
            ("  take_evenly(20)\n", ""),
            ("", "part x = distinct(amp.readouts, index)"),
        ],
        "amp.readouts",
    ),
    c(
        "E0577",
        &[("", "part x = distinct(amp.readouts, index)")],
        "amp.readouts",
    ),
    c(
        "E0577",
        &[(
            "",
            "table pool(s: seq) {\n  P1 = [\"ACGTACGT\"]\n  P2 = [\"CCGTACGT\"]\n}\npart x = distinct(pool.s, index)",
        )],
        "pool.s",
    ),
    c(
        "E0578",
        &[
            (r#"["ACGT", "CCGT"]"#, r#"["ACGT", "ACGT"]"#),
            ("take_evenly(20)", "take_evenly(2)"),
            ("", "part x = distinct(amp.readouts, index)"),
        ],
        "amp.readouts",
    ),
    // Multi-strand complexes (`upl.md` 23); `tests/complex.rs` has every form of each.
    c(
        "E0580",
        &[(
            "",
            "complex cx(strands: [probe_a], helices: [], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "[probe_a]",
    ),
    c(
        "E0581",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, \"ACGT\")], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "\"ACGT\"",
    ),
    c(
        "E0582",
        &[(
            "",
            "oligo anti = rc(amp.init) + \"GG\"\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, \"GG\")], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "pair(amp.init, \"GG\")",
    ),
    c(
        "E0583",
        &[(
            "",
            "oligo fold_back = amp.init + \"TTTT\" + rc(amp.init)\noligo anti = \"CC\"\ncomplex cx(strands: [fold_back, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "pair(amp.init, rc(amp.init))",
    ),
    c(
        "E0584",
        &[(
            "",
            "oligo anti = rc(amp.init)\noligo far = \"CC\"\ncomplex cx(strands: [probe_a, anti, far], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "cx",
    ),
    c(
        "E0585",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol)\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "junction: 0 kcal/mol",
    ),
    c(
        "E0586",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_fraction(cx, without: probe_b, at: hyb)",
        )],
        "probe_b",
    ),
    c(
        "W0035",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_dg(cx, at: hyb)",
        )],
        "complex_dg",
    ),
    // Copies, a concentration per strand and later steps (`upl.md` 23.5).
    c(
        "E0587",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti * 1], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_occupancy(cx, at: hyb)",
        )],
        "anti * 1",
    ),
    c(
        "E0588",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti * 2], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_occupancy(cx, at: hyb)",
        )],
        "amp.init",
    ),
    c(
        "E0589",
        &[(
            "",
            "oligo far = \"CC\"\noligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti * 2, far], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_fraction(cx, at: hyb)",
        )],
        "cx",
    ),
    c(
        "E0590",
        &[(
            "probe: 2 nM, formamide: 10 %)",
            "probe: 2 nM, formamide: 10 %, strands: {left_binding: 1 uM})",
        )],
        "left_binding",
    ),
    c(
        "E0591",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_occupancy(cx, at: hyb, dilution: 20)",
        )],
        "20",
    ),
    c(
        "W0038",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")\nmeasure x = complex_occupancy(cx, at: hyb)",
        )],
        "complex_occupancy",
    ),
    c(
        "W0036",
        &[(
            "",
            "oligo anti = rc(amp.init)\ncomplex cx(strands: [probe_a, anti], helices: [pair(amp.init, rc(amp.init))], junction: 0 kcal/mol from \"assumed\")",
        )],
        "cx",
    ),
    c(
        "W0034",
        &[(
            "",
            "oligo uni per design = \"ACGTACGT\"\nmeasure x = cross_dg(uni, with: rc(uni), at: hyb)",
        )],
        "cross_dg",
    ),
    f(
        "E0300",
        &[("", "oligo uni per row of amps = \"ACGTACGT\"")],
        "amps",
        "amp",
    ),
    c(
        "E0200",
        &[("", "measure sb = subject_mismatches(left_binding, on: \"ACGTACGT\")")],
        "\"ACGTACGT\"",
    ),
    c(
        "E0201",
        &[("", "measure sb = subject_mismatches(left_binding)")],
        "subject_mismatches",
    ),
    c(
        "E0304",
        &[("", "measure sb = subject_mismatches(left_binding, on: target(MYC))")],
        "MYC",
    ),
    c(
        "E0531",
        &[
            ("mrna(transcripts: mane)", "literal()"),
            ("", "measure sb = subject_mismatches(left_binding, on: target(ACTB))"),
        ],
        "target(ACTB)",
    ),
    // A transcript target is tiled over a transcript: it needs a gene source.
    c(
        "E0500",
        &[
            ("gene ACTB with amp B2", "transcript b = \"ENST2\" of ACTB with amp B2"),
            ("mrna(transcripts: mane)", "genome()"),
        ],
        "transcript b = \"ENST2\" of ACTB with amp B2",
    ),
    // Two targets with one name, whatever their kinds.
    c("E0107", &[("gene ACTB with amp B2", "transcript GAPDH = \"ENST2\" of GAPDH with amp B2")], "GAPDH"),
    c("W0017", &[("", "experiment { target dna }")], "dna"),
    c(
        "W0018",
        &[("", "measure dg = duplex_dg(site.left, at: hyb)")],
        "site.left",
    ),
    // First-strand cDNA targets (`upl.md` 18): the bound molecule is the reverse complement
    // of the window, so every strand rule is inverted, and the source must be spliced RNA.
    c(
        "E0540",
        &[("mrna(transcripts: mane)", "genome()"), ("", "experiment { target cdna }")],
        "cdna",
    ),
    c(
        "E0540",
        &[
            ("mrna(transcripts: mane)", "genome()"),
            ("", "measure dg = duplex_dg(left_binding, at: hyb, target: cdna)"),
        ],
        "cdna",
    ),
    c(
        "W0018",
        &[("", "experiment { target cdna }\nmeasure dg = duplex_dg(left_binding, at: hyb)")],
        "left_binding",
    ),
    c(
        "W0023",
        &[("", "oligo sense_probe = amp.init + site.left\nexperiment { hybridize sense_probe at hyb }")],
        "sense_probe",
    ),
    c(
        "W0023",
        &[("", "experiment {\n  target cdna\n  hybridize probe_a at hyb\n}")],
        "probe_a",
    ),
    f(
        "W0024",
        &[(
            "",
            "experiment { target cdna }\nmeasure g2 = mapped_genes(left_binding, method: end_to_end, mismatches: 1, strand: sense)",
        )],
        "sense",
        "antisense",
    ),
    f(
        "E0550",
        &[(
            "",
            "measure sb = subject_bound(rc(site.left), on: target(ACTB), at: hyb, target: cdna)",
        )],
        "rc(site.left)",
        "site.left",
    ),
    // Modifications (`upl.md` 7.1, check 16). `probe_a` is `amp.init` (8 nt), "AA" and
    // `left_binding` (25 nt): 35 nt.
    c("E0408", &[(PS, "[nucleotide(\"LNA\", at: 5), fluorophore(\"Cy3\", at: 5)]")], "fluorophore(\"Cy3\", at: 5)"),
    c("E0408", &[(PS, "[nucleotide(\"LNA\", at: [5, 9, 5])]")], "5"),
    // Rules are written out where they are static: the fourth base of the part is base 14.
    c(
        "E0408",
        &[(PS, "[nucleotide(\"LNA\", at: every(4, start: 4), of: left_binding), label(\"biotin\", at: 14)]")],
        "label(\"biotin\", at: 14)",
    ),
    c(
        "E0408",
        &[(PS, "[phosphorothioate(after: every(1), of: left_binding), spacer(\"C3\", after: 2, of: left_binding)]")],
        "spacer(\"C3\", after: 2, of: left_binding)",
    ),
    c("E0409", &[(PS, "[fluorophore(\"Cy3\", at: 36)]")], "36"),
    c("E0409", &[(PS, "[fluorophore(\"Cy3\", at: 26, of: left_binding)]")], "26"),
    c("E0409", &[(PS, "[phosphorothioate(after: 25, of: left_binding)]")], "25"),
    c("E0409", &[(PS, "[nucleotide(\"LNA\", at: every(4, start: 40))]")], "40"),
    c("E0554", &[(PS, "[phosphorothioate(after: 3, of: right_binding)]")], "right_binding"),
    // Inside `rc` the place of a part is not that of a `+` operand.
    c(
        "E0554",
        &[
            (PS, "[fluorophore(\"Cy3\", at: 1, of: inner)]"),
            ("rc(site.left)", "rc(inner)"),
            ("", "part inner = site.left"),
        ],
        "inner",
    ),
    c(
        "E0555",
        &[(PS, "[spacer(\"C3\", after: boundary(left_binding, head))]"), HEAD.0, HEAD.1],
        "boundary(left_binding, head)",
    ),
    c(
        "E0555",
        &[(PS, "[spacer(\"C3\", after: boundary(head, right_binding))]"), HEAD.0, HEAD.1],
        "boundary(head, right_binding)",
    ),
    c(
        "E0556",
        &[(PS, "[fluorophore(\"Cy3\", at: each(\"T\"), of: head)]"), HEAD.0, HEAD.1],
        "each(\"T\")",
    ),
    c("E0556", &[(PS, "[fluorophore(\"Cy3\", at: [])]")], "[]"),
    c(
        "E0557",
        &[(PS, "[nucleotide(\"LNA\", at: every(4), of: left_binding), fluorophore(\"Cy3\", at: each(\"T\"), of: left_binding)]")],
        "fluorophore(\"Cy3\", at: each(\"T\"), of: left_binding)",
    ),
    // A literal position against a part behind an operand of variable length.
    c(
        "E0557",
        &[
            (PS, "[nucleotide(\"LNA\", at: 4), fluorophore(\"Cy3\", at: 1, of: left_binding)]"),
            ("amp.init + \"AA\"", "site.gap[1 .. amp.n] + \"AA\""),
        ],
        "fluorophore(\"Cy3\", at: 1, of: left_binding)",
    ),
    c("E0558", &[("", "table dyes(d: text) { x = [\"Cy3\"] }\npart q = dyes.d")], "dyes.d"),
    c("E0558", &[("", "table dyes(d: text[2]) { x = [[\"Cy3\", \"Cy5\"]] }")], "text[2]"),
    // A kind in a place that does not take it is answered with the place that does.
    c("E0310", &[("five_prime: phosphate", "five_prime: blocker(\"inverted dT\")")], "blocker"),
    c("E0310", &[("five_prime: phosphate", "five_prime: nucleotide(\"LNA\", at: 1)")], "nucleotide"),
    c("E0310", &[(PS, "[anchor(\"acrydite\")]")], "anchor"),
    c("E0559", &[("five_prime: phosphate", "five_prime: fluorophore(\"Cy3\", at: 1)")], "1"),
    c("E0559", &[(PS, "[fluorophore(\"Cy3\")]")], "fluorophore(\"Cy3\")"),
    c("E0559", &[(PS, "[fluorophore(\"Cy3\", at: boundary(left_binding, left_binding))]")], "boundary(left_binding, left_binding)"),
    c("E0559", &[(PS, "[phosphorothioate(after: each(\"T\"))]")], "each(\"T\")"),
    c(
        "E0559",
        &[(PS, "[spacer(\"C3\", after: boundary(head, left_binding), of: head)]"), HEAD.0, HEAD.1],
        "head",
    ),
    c("E0560", &[("five_prime: phosphate", "five_prime: fluorophore(\"\")")], "\"\""),
    c("E0560", &[("five_prime: phosphate", "five_prime: fluorophore(\"Cy3 \")")], "\"Cy3 \""),
    c(
        "E0560",
        &[
            ("five_prime: phosphate", "five_prime: fluorophore(dyes.d)"),
            ("with amp B1", "with amp B1 with dyes x"),
            ("with amp B2", "with amp B2 with dyes y"),
            ("", "table dyes(d: text) { x = [\"Cy3\"]  y = [\" Cy5\"] }"),
        ],
        "dyes.d",
    ),
    // The measured part carries the modified nucleotide; `tm_right` is not reported.
    c("W0026", &[(PS, "[nucleotide(\"LNA\", at: every(4), of: left_binding)]")], "left_binding"),
    c(
        "W0026",
        &[(PS, "[spacer(\"C3\", after: 20)]"), ("", "measure whole = hairpin_dg(probe_a, at: hyb)")],
        "probe_a",
    ),
    // The part is a piece of two oligos, with LNA in one: scored as DNA.
    c(
        "W0040",
        &[
            (PS, "[nucleotide(\"LNA\", at: every(4), of: left_binding)]"),
            ("emit probe_a, probe_b", "emit probe_a, probe_b, helper"),
            ("", "oligo helper = \"TT\" + left_binding"),
            ("", "measure own_dimer = dimer_dg(left_binding, at: hyb)"),
        ],
        "left_binding",
    ),
];

/// The `internal:` list of the base protocol's `modify`.
const PS: &str = "[phosphorothioate(after: 3)]";
/// `probe_a` with its literal as a named part: `amp.init + head + left_binding`.
const HEAD: ((&str, &str), (&str, &str)) = (
    ("\"AA\" + left_binding", "head + left_binding"),
    ("", "part head = \"AA\""),
);

fn apply(edits: Edits) -> String {
    let mut src = BASE.to_string();
    for (from, to) in edits {
        if from.is_empty() {
            src.push_str(to);
            src.push('\n');
        } else {
            assert!(src.contains(from), "the base protocol has no `{from}`");
            src = src.replacen(from, to, 1);
        }
    }
    src
}

#[test]
fn base_protocol_is_clean() {
    let a = upl_check::analyze(BASE);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        render_text(&a.diagnostics, "base", BASE)
    );
    assert!(a.protocol.is_some());
}

#[test]
fn every_case_reports_its_code_at_its_span() {
    assert!(CASES.len() >= 60);
    let mut failures = Vec::new();
    for case in CASES {
        let src = apply(case.edits);
        let a = upl_check::analyze(&src);
        let hit = a
            .diagnostics
            .iter()
            .find(|d| d.code == case.code && src.get(d.span.start..d.span.end) == Some(case.at));
        let Some(d) = hit else {
            failures.push(format!(
                "{} {:?}: no {} at `{}`; got:\n{}",
                case.code,
                case.edits,
                case.code,
                case.at,
                render_text(&a.diagnostics, "case", &src)
            ));
            continue;
        };
        assert_eq!(d.code.starts_with('W'), !d.is_error(), "{}", case.code);
        if d.is_error() {
            assert!(
                a.protocol.is_none(),
                "{}: no protocol with errors",
                case.code
            );
        } else if !a.has_errors() {
            assert!(
                a.protocol.is_some(),
                "{}: warnings keep the protocol",
                case.code
            );
        }
        let fix = d.fix.as_ref().map(|f| f.replacement.as_str());
        if fix != case.fix {
            failures.push(format!(
                "{} {:?}: fix {fix:?}, expected {:?}",
                case.code, case.edits, case.fix
            ));
        }
        // A fix must repair what it was reported for.
        if let Some(f) = &d.fix {
            let mut fixed = src.clone();
            fixed.replace_range(f.span.start..f.span.end, &f.replacement);
            let again = upl_check::analyze(&fixed);
            if again.diagnostics.iter().any(|x| x.code == case.code) {
                failures.push(format!(
                    "{} {:?}: the fix does not remove the diagnostic",
                    case.code, case.edits
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// Codes only the rules of U-Probe YAML give (`check_dialect`): tested below.
const DIALECT_ONLY: &[&str] = &["W0011"];

/// Codes that need the directory of the protocol file: reported by `upl-front` when it reads
/// the file, tested in `upl-front/tests/sample_file.rs`; or the lowered plan (`E0538`,
/// `W0021`: `upl-front/tests/isoform_oligos.rs`).
const FILE_ONLY: &[&str] = &["E0518", "E0519", "E0538", "W0021"];

/// Codes of the design-level oligos that are not the checker's to report: `E0568` is a
/// requirement an instance fails (`upl-exec`, `tests/design.rs` there), `W0032` the note of
/// `uprobe-upl audit` and `conditions` (`uprobe-cli/tests/design_oligos.rs`).
/// `E0579` is `distinct` past the end of its list in a run (`upl-exec`, `tests/distinct.rs`
/// there): the checker reports the same rule from the counts of `select` (`E0576`, `E0577`).
/// `W0037` is the note of `uprobe-upl conditions` on a protocol with complex measurements
/// (`uprobe-cli/tests/complex.rs`), `W0039` its note on conditions with `strands:`
/// (`uprobe-cli/tests/complex_sites.rs`).
const RUN_ONLY: &[&str] = &["E0568", "W0032", "E0579", "W0037", "W0039"];

#[test]
fn every_code_has_a_case() {
    for (code, _) in upl_check::codes::ALL {
        assert!(
            DIALECT_ONLY.contains(code)
                || FILE_ONLY.contains(code)
                || RUN_ONLY.contains(code)
                || CASES.iter().any(|c| c.code == *code),
            "no negative test for {code}"
        );
    }
}

/// What U-Probe accepts and UPL does not is accepted, with U-Probe's meaning, only under
/// the rules of U-Probe YAML: a `positions` range from each end, a difference of
/// measurements of different types (warning `W0011`), an index-dependent measurement read
/// before selection (evaluated under provisional numbering).
#[test]
fn yaml_dialect_accepts_what_u_probe_accepts() {
    let src = "protocol p
targets { sequence a = \"ACGTACGTAGCTAGCTAGGATCGATCGTAGCTAGCTAGCATCGATCGACTAGCTAGCATCGAC\" with encoding a }
table encoding(readouts: seq[2]) { a = [[\"ACGTAC\", \"TTGCAA\"]] }
conditions hyb(sodium: 50 mM, dntp: 0.6 mM, probe: 50 nM)
site = windows(literal(), length: 30 nt, step: 2 nt)
part tag = cycle(encoding.readouts, index + 1)
oligo probe = rc(site) + tag
measure mid = base_fraction(site, bases: \"C\", positions: 5 .. -5)
measure t = tm(site, at: hyb)
measure g = gc(site)
measure d = spread(t, g)
measure tag_gc = gc(tag)
require tag_gc <= 1.0
emit probe";
    let upl = upl_check::analyze(src);
    let codes = |a: &upl_check::Analysis| -> Vec<&'static str> {
        a.diagnostics
            .iter()
            .filter(|d| ["E0208", "E0514", "E0506", "W0011"].contains(&d.code))
            .map(|d| d.code)
            .collect()
    };
    assert_eq!(
        codes(&upl),
        ["E0208", "E0514", "E0506"],
        "{:?}",
        upl.diagnostics
    );
    let yaml = upl_check::analyze_dialect(src, true);
    assert_eq!(codes(&yaml), ["W0011"], "{:?}", yaml.diagnostics);
    assert!(yaml.protocol.is_some(), "{:?}", yaml.diagnostics);
}

#[test]
fn diagnostics_carry_declaration_labels() {
    let src = apply(&[("require genes <= 1", "require left_binding <= 1")]);
    let a = upl_check::analyze(&src);
    let d = a.diagnostics.iter().find(|d| d.code == "E0311").unwrap();
    let label = &d.labels[0];
    assert_eq!(&src[label.span.start..label.span.end], "left_binding");
    assert!(label.span.start < d.span.start);

    let src = apply(&[("probe: 2 nM, ", "")]);
    let a = upl_check::analyze(&src);
    let d = a.diagnostics.iter().find(|d| d.code == "E0501").unwrap();
    assert!(src[d.labels[0].span.start..].starts_with("conditions hyb("));
    assert!(d.message.contains("`probe`"), "{}", d.message);
}

#[test]
fn syntax_errors_stop_the_checker() {
    let a = upl_check::analyze("protocol p reference hg38 targets { gene }");
    assert!(a.has_errors() && a.protocol.is_none());
    assert!(a.diagnostics.iter().all(|d| d.code < "E0100"));
    // Structure errors are reported together with the checker's.
    let a = upl_check::analyze("protocol p reference hg38 targets { gene A } oligo o = \"ACGU\"");
    let codes: Vec<&str> = a.diagnostics.iter().map(|d| d.code).collect();
    assert!(
        codes.contains(&"E0030") && codes.contains(&"E0212"),
        "{codes:?}"
    );
}

/// Prints the rows of the code tables of `spec/diagnostics.md` (meaning, example message of the
/// first case, fix): `cargo test -p upl-check --test negative -- --ignored --nocapture`.
#[test]
#[ignore = "documentation helper"]
fn print_code_table() {
    for (code, title) in upl_check::codes::ALL {
        let case = CASES.iter().find(|c| c.code == *code).unwrap();
        let src = apply(case.edits);
        let a = upl_check::analyze(&src);
        let d = a.diagnostics.iter().find(|d| d.code == *code).unwrap();
        let fix = d
            .fix
            .as_ref()
            .map_or(String::new(), |f| format!("`{}`", f.replacement.trim()));
        let message = d.message.replace('|', "\\|");
        println!("| `{code}` | {title} | {message} | {fix} |");
    }
}

const LITERAL_ONLY: &str = r#"protocol p
targets {
  sequence reporter = "ACGTTGCAACGTACGTTGCAACGTACGTTGCAACGTACGT"
}
site = windows(literal(), length: 20 nt)
oligo probe = rc(site)
measure g = gc(site)
require g in 0.2 .. 0.8
emit probe
"#;

/// Check 31: `reference` may be left out exactly when every target is a `sequence`, the source
/// is `literal()` and no measurement or step reads the reference.
#[test]
fn reference_is_optional_for_literal_protocols_only() {
    let a = upl_check::analyze(LITERAL_ONLY);
    assert!(!a.has_errors(), "{:?}", a.diagnostics);
    let p = a.protocol.expect("checked");
    assert!(p.reference.is_none());
    // With a declaration the same protocol still checks, and keeps the name.
    let with = LITERAL_ONLY.replace("protocol p\n", "protocol p\nreference hg38\n");
    let a = upl_check::analyze(&with);
    assert_eq!(a.protocol.unwrap().reference.unwrap().name, "hg38");

    // Each thing that reads the reference is named, with a label at its place.
    let cases: &[(&str, &str, &str)] = &[
        (
            "sequence reporter = \"ACGTTGCAACGTACGTTGCAACGTACGTTGCAACGTACGT\"",
            "sequence reporter = \"ACGTTGCAACGTACGTTGCAACGTACGTTGCAACGTACGT\"\n  gene GAPDH",
            "the `gene` target `GAPDH` is looked up in the annotation",
        ),
        (
            "literal()",
            "mrna()",
            "the source `mrna` takes its windows from the reference",
        ),
        (
            "measure g = gc(site)",
            "measure g = gc(site)\nmeasure k = kmer_count(site)\nrequire k <= 3",
            "the measurement `k` (`kmer_count`) searches the reference",
        ),
    ];
    for (from, to, expect) in cases {
        let src = LITERAL_ONLY.replacen(from, to, 1);
        let a = upl_check::analyze(&src);
        let d = a
            .diagnostics
            .iter()
            .find(|d| d.code == "E0517")
            .unwrap_or_else(|| panic!("no E0517 for `{to}`: {:?}", a.diagnostics));
        assert!(d.message.contains(expect), "{}", d.message);
        assert!(d.labels.iter().any(|l| l.message.contains(expect)));
        assert!(a.protocol.is_none());
    }
}

/// A `relax` block that only loosens checks cleanly; each level is cumulative.
#[test]
fn relax_levels_are_checked_cumulatively() {
    let src = format!(
        "{BASE}relax when count < amp.n {{
  level {{ require gc_left in 0.35 .. 0.65 }}
  level {{
    require gc_left in 0.3 .. 0.65
    require genes <= 2
    spacing(1 nt)
  }}
}}\n"
    );
    let a = upl_check::analyze(&src);
    assert!(
        a.diagnostics.is_empty(),
        "{}",
        render_text(&a.diagnostics, "p.upl", &src)
    );
    let relax = a.protocol.unwrap().relax.unwrap();
    assert_eq!(relax.threshold, vec![1, 2]);
    assert_eq!(relax.levels.len(), 2);
    assert_eq!(
        relax.levels[1].changes[0].was,
        "require gc_left in 0.35 .. 0.65"
    );
    assert!(relax.levels[1].protocol.relax.is_none());
    // Level 2 may not go back behind level 1.
    let tighter = src.replace("0.3 .. 0.65", "0.4 .. 0.65");
    let a = upl_check::analyze(&tighter);
    assert!(a.diagnostics.iter().any(|d| d.code == "E0524"));
    // Two blocks, more than eight levels.
    let twice = format!("{src}relax when count < 2 {{ level {{ require genes <= 3 }} }}\n");
    assert!(upl_check::analyze(&twice).has_errors());
    let many = format!(
        "{BASE}relax when count < 2 {{ {} }}\n",
        (2..=10)
            .map(|n| format!("level {{ require genes <= {n} }}"))
            .collect::<String>()
    );
    assert!(upl_check::analyze(&many)
        .diagnostics
        .iter()
        .any(|d| d.code == "E0520"));
}
