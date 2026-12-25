//! Multi-strand complexes on the command line (`compiler/spec/upl.md` section 23): the
//! example checks, is canonical and runs; a complex of two strands and one helix is the
//! two-strand measurement, digit for digit; the optimiser changes no value; the lock holds
//! the approximations and verifies; `audit` computes the same values, `conditions` says that
//! it does not sweep them; and the plan of every protocol that was there before is the plan
//! it was.

use serde_json::Value;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .unwrap()
}

fn examples() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples")
}

fn scratch(test: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-complex-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn json(p: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// The rows of a tab-separated table, by column name.
fn table(p: &Path) -> Vec<HashMap<String, String>> {
    let content = std::fs::read_to_string(p).unwrap();
    let mut lines = content.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(h, v)| (h.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

fn number(row: &HashMap<String, String>, column: &str) -> f64 {
    row[column].parse().unwrap()
}

const COMPLEX_COLUMNS: [&str; 6] = [
    "closed",
    "pair_alone",
    "assembled",
    "leak",
    "leak_strained",
    "docked_dg",
];

#[test]
fn the_example_checks_is_canonical_and_runs() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let out = run(&["check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(text(&out.stdout).contains("three_way_junction.upl: ok, 6 warning(s)\n"));
    // One warning per complex measurement, and nothing else.
    let err = text(&out.stderr);
    assert_eq!(err.matches("warning[").count(), 6, "{err}");
    assert_eq!(err.matches("warning[W0035]").count(), 6, "{err}");
    let out = run(&["fmt", "--check", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));

    let dir = scratch("example");
    let out = run(&["run", &demo, "-o", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(
        text(&out.stderr).contains("ok: 6 probes designed for all 2 target(s)."),
        "{}",
        text(&out.stderr)
    );
    let rows = table(&dir.join("three_way_junction_probes.tsv"));
    assert_eq!(rows.len(), 6);
    for row in &rows {
        for column in ["closed", "pair_alone", "assembled", "leak", "leak_strained"] {
            let v = number(row, column);
            assert!((0.0..=1.0).contains(&v), "{column} = {v}");
        }
        // The requirement of the protocol.
        assert!(number(row, "closed") >= 0.9);
        // The stem alone holds the pair far less than the target does.
        assert!(number(row, "pair_alone") < number(row, "closed"));
        // Without the target the complex is less of what is there than with it, and a
        // junction that costs 3 kcal/mol makes it less again.
        assert!(number(row, "leak") < number(row, "assembled"));
        assert!(number(row, "leak_strained") < number(row, "leak"));
        assert!(number(row, "docked_dg") < -50.0);
    }
    // The amplifier is a design-level oligo: its own table.
    let design = table(&dir.join("three_way_junction_design_oligos.tsv"));
    assert_eq!(design.len(), 1);
    assert_eq!(design[0]["oligo"], "amplifier");
    assert_eq!(design[0]["sequence"], "TTTTGTAGGTTGAAGGTTGAGTTT");
}

#[test]
fn the_lock_holds_the_approximations_and_verifies() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let dir = scratch("lock");
    assert!(run(&["run", &demo, "-o", &path(&dir)]).status.success());
    let lock = json(&dir.join("three_way_junction.lock.json"));
    let thermo = lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .find(|b| b["parameters"].get("complex").is_some())
        .expect("a back end with the complex model");
    let model = thermo["parameters"]["complex"].as_str().unwrap();
    assert!(
        model.starts_with("partition function over the declared assembly states"),
        "{model}"
    );
    assert!(model.ends_with("uncalibrated"), "{model}");
    let flags = |measure: &str| -> Vec<String> {
        thermo["flags_used"][measure]["flags"]
            .as_array()
            .unwrap()
            .iter()
            .map(|f| f.as_str().unwrap().to_string())
            .collect()
    };
    for measure in COMPLEX_COLUMNS {
        let found = flags(measure);
        for flag in [
            "complex_declared_helices",
            "complex_junction_declared",
            "complex_helix_ends_blunt",
            "formamide_linear",
        ] {
            assert!(found.iter().any(|f| f == flag), "{measure}: {found:?}");
        }
        // A fraction reads the one probe concentration; a free energy does not.
        assert_eq!(
            found.iter().any(|f| f == "complex_one_concentration"),
            measure != "docked_dg",
            "{measure}: {found:?}"
        );
    }
    assert_eq!(thermo["flags_used"]["docked_dg"]["function"], "complex_dg");
    // The plan in the lock holds the complexes the measurements read.
    let out = run(&["plan", &demo, "--json"]);
    let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
    assert_eq!(lock["plan"]["sha256"], plan["sha256"]);
    let complexes = plan["complexes"].as_array().unwrap();
    let names: Vec<&str> = complexes
        .iter()
        .map(|c| c["name"].as_str().unwrap())
        .collect();
    assert_eq!(names, ["junction", "docked", "docked_strained"]);
    assert_eq!(complexes[2]["junction"], 3.0);
    assert_eq!(
        complexes[2]["junction_from"][0],
        "sensitivity case, not measured"
    );
    assert_eq!(complexes[1]["junctions"].as_array().unwrap().len(), 2);

    let out = run(&["lock", "verify", &path(&dir)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let before = std::fs::read_to_string(dir.join("three_way_junction_probes.tsv")).unwrap();
    let out = run(&["run", &demo, "-o", &path(&dir), "--locked"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert_eq!(
        std::fs::read_to_string(dir.join("three_way_junction_probes.tsv")).unwrap(),
        before
    );

    // Another junction energy is another plan: a locked run refuses it.
    let changed = std::fs::read_to_string(examples().join("three_way_junction.upl"))
        .unwrap()
        .replace("junction: 3 kcal/mol", "junction: 2 kcal/mol");
    let file = dir.join("three_way_junction.upl");
    std::fs::write(&file, changed).unwrap();
    let out = run(&["run", &path(&file), "-o", &path(&dir), "--locked"]);
    assert!(!out.status.success());
}

#[test]
fn the_optimiser_changes_no_value() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let (a, b) = (scratch("opt"), scratch("no-opt"));
    assert!(run(&["run", &demo, "-o", &path(&a)]).status.success());
    assert!(run(&["run", &demo, "-o", &path(&b), "--no-opt"])
        .status
        .success());
    for file in [
        "three_way_junction_probes.tsv",
        "three_way_junction_design_oligos.tsv",
    ] {
        assert_eq!(
            std::fs::read_to_string(a.join(file)).unwrap(),
            std::fs::read_to_string(b.join(file)).unwrap(),
            "{file}"
        );
    }
}

const TWO: &str = "protocol two
targets {
  sequence a = \"CTTGTCGCGGCTGATGAATTTGAAGCAGTGGCCGGGAGTGTGTGCTCAGGAGTTCGTCCCATGACACGATAGAGAGAGAACATCCTGTTGGGCTTAATG\"
}
conditions hyb(temperature: 47 C, sodium: 300 mM, probe: 5 nM, formamide: 30 %)
experiment {
  target TARGET
  hybridize probes at hyb
}
site = windows(literal(), length: 18 nt)
part tail = \"ACGTTGCAAGGCTTAACG\"
oligo probe = rc(site)
oligo long = \"GGGCC\" + rc(site) + \"TTTGGCCC\" + tail
oligo anti per design = \"TT\" + rc(tail)
complex duplex(strands: [target, probe], helices: [pair(rc(site), site)], junction: 2 kcal/mol from \"no junction is derived\")
complex inner(strands: [target, long], helices: [pair(rc(site), site)], junction: 2 kcal/mol from \"no junction is derived\")
complex tailed(strands: [long, anti], helices: [pair(tail, rc(tail))], junction: 2 kcal/mol from \"no junction is derived\")
measure c_frac = complex_fraction(duplex)
measure b_frac = bound_fraction(probe, target: TARGET)
measure c_dg = complex_dg(duplex)
measure b_dg = duplex_dg(probe, target: TARGET)
measure i_frac = complex_fraction(inner)
measure i_dg = complex_dg(inner)
measure t_dg = complex_dg(tailed)
measure t_ref = duplex_dg(tail, target: dna)
select {
  spacing(3 nt)
}
emit probe, long
";

/// Two strands and one helix: the value of `bound_fraction` and of `duplex_dg`, to the last
/// digit that is written, on an RNA and on a DNA target.
#[test]
fn two_strands_and_one_helix_are_the_two_strand_measurement() {
    for target in ["rna", "dna"] {
        let dir = scratch(&format!("two-{target}"));
        let file = dir.join("two.upl");
        std::fs::write(&file, TWO.replace("TARGET", target)).unwrap();
        let out = run(&["run", &path(&file), "-o", &path(&dir.join("out"))]);
        assert!(out.status.success(), "{}", text(&out.stderr));
        let rows = table(&dir.join("out/two_probes.tsv"));
        assert_eq!(rows.len(), 4);
        let mut distinct = std::collections::BTreeSet::new();
        for row in &rows {
            assert_eq!(row["c_frac"], row["b_frac"], "{target}");
            assert_eq!(row["c_dg"], row["b_dg"], "{target}");
            // The helix is the declared part, whatever else the strand carries; the strand's
            // own hairpin lowers the fraction, not the free energy.
            assert_eq!(row["i_dg"], row["b_dg"], "{target}");
            assert!(number(row, "i_frac") < number(row, "c_frac"));
            // Between two probes the helix is DNA/DNA on either target.
            assert_eq!(row["t_dg"], row["t_ref"], "{target}");
            distinct.insert(row["c_frac"].clone());
        }
        // The comparison is of values that differ from row to row and are not saturated.
        assert_eq!(distinct.len(), 4);
        assert!(rows.iter().any(|r| {
            let v = number(r, "c_frac");
            v > 0.01 && v < 0.99
        }));
    }
}

const INDEXED: &str = "protocol indexed
targets {
  sequence a = \"CTTGTCGCGGCTGATGAATTTGAAGCAGTGGCCGGGAGTGTGTGCTCAGGAGTTCGTCCCATGACACGATAGAGAGAGAACATCCTGTTGGGCTTAATG\" with stems A
}
table stems(jfs: seq[3]) {
  A = [[\"TTCCCGCTTG\", \"CGCGCGGATC\", \"AT\"]]
}
conditions hyb(temperature: 37 C, sodium: 300 mM, probe: 50 nM)
experiment {
  target rna
  hybridize probes at hyb
}
site = windows(literal(), parts: [up 14 nt, down 14 nt])
part jfs = cycle(stems.jfs, index)
oligo left = rc(jfs) + rc(site.up)
oligo right = rc(site.down) + jfs
complex core(
  strands: [target, left, right],
  helices: [pair(rc(site.up), site.up), pair(rc(site.down), site.down), pair(rc(jfs), jfs)],
  junction: 0 kcal/mol from \"assumed, not measured\"
)
measure whole = complex_fraction(core)
measure alone = complex_fraction(core, without: target)
select {
  spacing(4 nt)
  take_evenly(3)
}
emit left, right
";

/// A complex that reads an index-dependent part is measured after selection, on the stem
/// each unit got, with or without the optimiser.
#[test]
fn an_index_dependent_complex_is_measured_in_finalize() {
    let dir = scratch("indexed");
    let file = dir.join("indexed.upl");
    std::fs::write(&file, INDEXED).unwrap();
    let out = run(&["plan", &path(&file)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan = text(&out.stdout);
    assert!(plan.contains("thermo/complex (finalize)"), "{plan}");
    let (a, b) = (dir.join("a"), dir.join("b"));
    let out = run(&["run", &path(&file), "-o", &path(&a)]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    assert!(run(&["run", &path(&file), "-o", &path(&b), "--no-opt"])
        .status
        .success());
    assert_eq!(
        std::fs::read_to_string(a.join("indexed_probes.tsv")).unwrap(),
        std::fs::read_to_string(b.join("indexed_probes.tsv")).unwrap()
    );
    let rows = table(&a.join("indexed_probes.tsv"));
    assert_eq!(rows.len(), 3);
    let stems: Vec<&str> = rows.iter().map(|r| r["jfs"].as_str()).collect();
    assert_eq!(stems, ["TTCCCGCTTG", "CGCGCGGATC", "AT"]);
    // A two-base stem holds the pair without the target far less than a ten-base one.
    let alone: Vec<f64> = rows.iter().map(|r| number(r, "alone")).collect();
    assert!(
        alone[2] < alone[0] * 1e-3 && alone[2] < alone[1] * 1e-3,
        "{alone:?}"
    );
    // A requirement cannot read it: the unit does not exist before selection.
    let strict = dir.join("strict.upl");
    std::fs::write(
        &strict,
        INDEXED.replace("select {", "require whole >= 50 %\nselect {"),
    )
    .unwrap();
    let out = run(&["check", &path(&strict)]);
    assert_eq!(out.status.code(), Some(1));
    assert!(
        text(&out.stderr).contains("error[E0506]"),
        "{}",
        text(&out.stderr)
    );
}

#[test]
fn audit_computes_the_values_of_the_run_and_conditions_does_not_sweep_them() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let dir = scratch("audit");
    assert!(run(&["run", &demo, "-o", &path(&dir.join("out"))])
        .status
        .success());
    let probes = path(&dir.join("out/three_way_junction_probes.tsv"));
    let out = run(&["audit", &probes, "-p", &demo, "-o", &path(&dir.join("aud"))]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let ran = table(&dir.join("out/three_way_junction_probes.tsv"));
    let audited = table(&dir.join("aud/three_way_junction_audit_probes.tsv"));
    assert_eq!(ran.len(), audited.len());
    for (a, b) in ran.iter().zip(&audited) {
        for column in COMPLEX_COLUMNS {
            assert_eq!(a[column], b[column], "{column}");
        }
    }

    let out = run(&[
        "conditions",
        &probes,
        "--protocol",
        &demo,
        "-o",
        &path(&dir.join("cond")),
    ]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let err = text(&out.stderr) + &text(&out.stdout);
    assert!(
        err.contains(
            "warning[W0037]: `conditions` does not sweep the complex measurements of the \
             protocol (closed, pair_alone, assembled, leak, leak_strained, docked_dg)"
        ),
        "{err}"
    );
    // A protocol without a complex draws no such note.
    let plain = path(&examples().join("stem_pairs.upl"));
    let out = run(&[
        "conditions",
        &probes,
        "--protocol",
        &plain,
        "-o",
        &path(&dir.join("c2")),
    ]);
    assert!(!(text(&out.stderr) + &text(&out.stdout)).contains("W0037"));
}

#[test]
fn explain_and_plan_show_the_complex() {
    let demo = path(&examples().join("three_way_junction.upl"));
    let out = run(&["explain", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let explained = text(&out.stdout);
    for line in [
        "complex docked    [4 strands; 5 helices; 2 junction(s) derived]",
        "    junction: h0 h1 h2    [derived: 3-way junction; the helix ends meet with 0 nt between them]",
        "    junction energy: 3 kcal/mol    [written; user-supplied, once per junction whose helices are all formed; not a parameter of the compiler]",
        "      from \"sensitivity case, not measured\"",
    ] {
        assert!(explained.contains(line), "{line}\nnot in:\n{explained}");
    }
    let out = run(&["plan", &demo]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let plan = text(&out.stdout);
    assert!(
        plan.contains(
            "complexes (declared assembly states; junction energy supplied, uncalibrated)"
        ),
        "{plan}"
    );
    assert!(plan.contains("thermo/complex"), "{plan}");
}

/// The plan of every bundled protocol that was there before complexes existed, as the
/// compiler gave it before them: nothing of this feature is in a plan that does not use it.
#[test]
fn the_plan_hashes_of_earlier_protocols_did_not_move() {
    for (file, sha256) in [
        (
            "accepted_hits.upl",
            "3888b5cd9d91a0e9e6d59283219a0a7f6e6a7a130d90e9279923622ebe4d5d57",
        ),
        (
            "design_oligos.upl",
            "a876aa8968f63cc25660aaed6640202b53ecab70d96c3a17a0f0a70d2d9b0884",
        ),
        (
            "double_hyb_rca.upl",
            "2c02833cc1eb97642c1e7587ddd2f0e54e2ed597d1d366400d80fd6d79a2b798",
        ),
        (
            "extern_demo.upl",
            "ee4d807f997301c09306393c08ebf2f0ca5fa0f45238719f19e07136654036cd",
        ),
        (
            "hcr_multiplex.upl",
            "b05fce5bb271647c2d99fc96241b6803490064a3aa416de598f82a75796ad0e1",
        ),
        (
            "hcr_v3.upl",
            "a0143c0a99c2b50f05d2d8c0048e90c21b3a08dc720b5de4bd7d7c21dc01615d",
        ),
        (
            "import_demo.upl",
            "2174a25e351ab7a8fa434c3b848e2252de7863c5f39c8c98659f724747ecbcf2",
        ),
        (
            "isoform_padlock_cdna.upl",
            "ffea4cb4680332e31fd51dc555a0397115df498582e5bdb0b69b83156ee6d79c",
        ),
        (
            "isoform_padlock.upl",
            "e37cf48cc56d6516923f8cb729d61381e43f03bcff410e6de401a49fcda6eb9f",
        ),
        (
            "isoform_specific.upl",
            "672348eaeef3c86d917aedb7cc84d5d9548771308ae6b1018e1fa09a670f2d42",
        ),
        (
            "merfish_alternating.upl",
            "6c8615b530ef13c24368e46253a7defd55c2d2d90502e94785fb00cf4c93db2d",
        ),
        (
            "merfish.upl",
            "e4b452ad532cae7e707de4f7327237782f0708aeed62cc78b910c1d70da9fcde",
        ),
        (
            "mipseq.upl",
            "404bbb2811c9085667f668202ef333d85548be95b4212024faed8b428c9aca0f",
        ),
        (
            "modified_probes.upl",
            "16549109ad6b0d01a51140fc5eb6f73c9a012ecdfa1a729e46c4a38aa7be66ca",
        ),
        (
            "oligopaint.upl",
            "190d07538c3c1f116c68f14056d7a31df524a1e955fcd537311565253cb27ca3",
        ),
        (
            "padlock_iss.upl",
            "86c756115b509636dbacf5f5eea7715bb9d74298f3fc87937349eeee9abd43fc",
        ),
        (
            "seqfish_plus_codebook.upl",
            "a66894bf30cc45af88c82c9fb72f64552bc6fe05613f3551f34e5f33bec90f70",
        ),
        (
            "seqfish_plus.upl",
            "7588b0d9d592dc36b16b799a1a84f126fec0fa528e61be193d541b72d1c54a9d",
        ),
        (
            "smfish_stellaris.upl",
            "1eae65f7a763decac839627dedb0cf59a4478a1582c5a01033b3af6903f0d195",
        ),
        (
            "soft_score.upl",
            "e2d15c6b90587f7546ab6aab43307f2f8fee7d593083707273da2b56ef6f247f",
        ),
        (
            "starmap.upl",
            "7cf986a4739398be0c86fe631fed758eb16466f94c14abfdd6cae8eb321e0c8a",
        ),
        (
            "stem_pairs.upl",
            "45b25eadce8f8b190780cf1e2abcc154bc034d29426417d64551b82ad01e1814",
        ),
        (
            "template_demo.upl",
            "52b45d1a5f007b074ff1a4c5cc6cd2a2634f4fce3bf5d128e55de81235d5f092",
        ),
        (
            "encoding/orthogonal.upl",
            "29a95e932314217d79d286ab5500998feffe480c2f87b5df27670d76e91839ec",
        ),
        (
            "relax/relax_panel.upl",
            "794e2f91517fdc6dd32ee60d209742f3ce18fd99336be3a1a46f96cd53ae7bda",
        ),
    ] {
        let out = run(&["plan", &path(&examples().join(file)), "--json"]);
        assert!(out.status.success(), "{file}: {}", text(&out.stderr));
        let plan: Value = serde_json::from_str(&text(&out.stdout)).unwrap();
        assert_eq!(plan["sha256"], sha256, "{file}");
    }
}
