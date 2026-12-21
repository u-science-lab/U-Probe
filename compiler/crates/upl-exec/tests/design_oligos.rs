//! Design-level oligos (`compiler/spec/upl.md` 21) end to end on literal targets: each
//! level, the second table, measurements, a requirement an instance fails, the lock.

use upl_exec::{run, Options, Outcome, Status};

const HEAD: &str = "protocol reagents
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
part spacer = \"TT\"
oligo probe = rc(site) + spacer + rc(readout_probe)
measure target_gc = gc(site)
require target_gc in 0.2 .. 0.8
select { spacing(2 nt) }
emit probe
";

const DESIGN: &str = "oligo readout_probe per row of readout = readout.arm
oligo bridge per design = tailed(repeat(\"ACGT\", 3), if 2 > 1 then \"GGA\" else \"CCC\", copies: 2) + spacer
oligo primer per target = \"AA\" + rc(readout_probe)
modify readout_probe(three_prime: fluorophore(\"Cy5\"))
measure readout_gc = gc(readout_probe)
measure readout_len = length(readout_probe)
measure bridge_hairpin = hairpin_dg(bridge, at: hyb)
measure bridge_readout = dimer_dg(bridge, at: hyb)
measure primer_tm = tm(primer, at: hyb)
require readout_gc >= readout.min_gc
require bridge_hairpin >= -3 kcal/mol
";

fn outcome(src: &str) -> Outcome {
    let a = upl_check::analyze(src);
    let protocol = a
        .protocol
        .unwrap_or_else(|| panic!("errors: {:#?}", a.diagnostics));
    let plan = upl_plan::compile(&protocol, None).unwrap();
    run(&plan, &Options::default()).unwrap()
}

fn rows(tsv: &str) -> Vec<Vec<&str>> {
    tsv.lines().map(|l| l.split('\t').collect()).collect()
}

#[test]
fn each_level_is_built_once_and_written_to_the_second_table() {
    let out = outcome(&format!("{HEAD}{DESIGN}"));
    assert_eq!(out.status, Status::Ok);
    assert_eq!(out.design_name(), "reagents_design_oligos.tsv");
    let design = out.design.as_ref().unwrap();
    let table = rows(&design.tsv);
    assert_eq!(
        table[0],
        [
            "oligo",
            "level",
            "table",
            "row",
            "targets",
            "sequence",
            "length",
            "modification",
            "bridge_hairpin",
            "bridge_readout",
            "primer_tm",
            "readout_gc",
            "readout_len"
        ]
    );
    let head: Vec<Vec<&str>> = table[1..].iter().map(|r| r[..8].to_vec()).collect();
    let cy5 = "three_prime: fluorophore(\"Cy5\")";
    assert_eq!(
        head,
        [
            // Template, `repeat`, `join` and a constant `if`, once for the design.
            vec![
                "bridge",
                "design",
                "",
                "",
                "",
                "ACGTACGTACGTTTGGATTGGATT",
                "24",
                ""
            ],
            // Per target: the row the target binds.
            vec![
                "primer",
                "target",
                "",
                "",
                "a",
                "AAATAGGAAATGGTGGTAGTGT",
                "22",
                ""
            ],
            vec![
                "primer",
                "target",
                "",
                "",
                "b",
                "AAGGGTGGTTTAGTGTGTGTTT",
                "22",
                ""
            ],
            // Per row: every row, R3 included although no target binds it.
            vec![
                "readout_probe",
                "row",
                "readout",
                "R1",
                "a",
                "ACACTACCACCATTTCCTAT",
                "20",
                cy5
            ],
            vec![
                "readout_probe",
                "row",
                "readout",
                "R2",
                "b",
                "AAACACACACTAAACCACCC",
                "20",
                cy5
            ],
            vec![
                "readout_probe",
                "row",
                "readout",
                "R3",
                "",
                "ATCCTCCTTCAATACATCCC",
                "20",
                cy5
            ],
        ]
    );
    // A measurement sits on the rows of its oligo.
    assert!(table[1][8].parse::<f64>().unwrap() <= 0.0);
    assert!(table[2][10].parse::<f64>().unwrap() > 0.0);
    assert_eq!(table[2][8], "");
    assert_eq!(&table[4][11..], ["0.4", "20"]);
    assert_eq!(&table[5][11..], ["0.45", "20"]);
    assert_eq!(&table[1][11..], ["", ""]);
    // The probe table: the probe carries the complement of its target's readout probe; no
    // column of a design-level oligo or of its measurements.
    let probes = rows(out.tsv.as_ref().unwrap());
    assert_eq!(
        probes[0],
        [
            "target",
            "site",
            "start",
            "end",
            "index",
            "probe",
            "spacer",
            "target_gc"
        ]
    );
    assert!(probes[1][5].ends_with("TTATAGGAAATGGTGGTAGTGT"));
    // Summary and lock.
    let d = &out.summary["design_oligos"];
    assert_eq!(d["file"], "reagents_design_oligos.tsv");
    assert_eq!(d["rows"], 6);
    assert_eq!(d["oligos"][2]["name"], "readout_probe");
    assert_eq!(d["oligos"][2]["table"], "readout");
    assert_eq!(d["oligos"][2]["instances"], 3);
    assert_eq!(d["requirements"].as_array().unwrap().len(), 2);
    assert!(d["requirements"]
        .as_array()
        .unwrap()
        .iter()
        .all(|r| r["failed"] == 0));
    assert_eq!(
        out.summary["output_files"]["design_oligos"],
        "reagents_design_oligos.tsv"
    );
    assert_eq!(out.lock["design_oligos"]["rows"], 6);
    assert_eq!(
        out.lock["design_oligos"]["sha256"],
        upl_exec::sha256_hex(design.tsv.as_bytes())
    );
    let backends: Vec<String> = out.lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .map(|b| format!("{}:{}", b["backend"].as_str().unwrap(), b["measures"]))
        .collect();
    assert!(
        backends.iter().any(|b| b.contains("bridge_hairpin")),
        "{backends:?}"
    );
}

#[test]
fn the_files_are_written_and_a_changed_oligo_changes_the_lock() {
    let dir = std::env::temp_dir().join(format!("upl-exec-design-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let out = outcome(&format!("{HEAD}{DESIGN}"));
    out.write(&dir).unwrap();
    let written = std::fs::read_to_string(dir.join("reagents_design_oligos.tsv")).unwrap();
    assert_eq!(written, out.design.as_ref().unwrap().tsv);
    // Another readout sequence in a row no target binds: the probe table is the same, the
    // design-level table and its hash are not.
    let changed = format!("{HEAD}{DESIGN}").replace("ATCCTCCTTCAATACATCCC", "ATCCTCCTTCAATACATCCG");
    let other = outcome(&changed);
    assert_eq!(other.tsv, out.tsv);
    assert_ne!(
        other.lock["design_oligos"]["sha256"],
        out.lock["design_oligos"]["sha256"]
    );
    // A run that fails removes the table of the earlier run.
    let failing = outcome(&format!("{HEAD}{DESIGN}").replace(
        "\"ATCCTCCTTCAATACATCCC\", 0.3",
        "\"ATCCTCCTTCAATACATCCC\", 0.9",
    ));
    failing.write(&dir).unwrap();
    assert!(!dir.join("reagents_design_oligos.tsv").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn an_instance_that_fails_a_requirement_stops_the_run() {
    let src = format!("{HEAD}{DESIGN}").replace(
        "\"ATCCTCCTTCAATACATCCC\", 0.3",
        "\"ATCCTCCTTCAATACATCCC\", 0.9",
    );
    let out = outcome(&src);
    assert_eq!(out.status, Status::Error);
    assert!(out.tsv.is_none());
    assert!(out.design.is_none());
    assert!(out.lock.get("design_oligos").is_none());
    let errors: Vec<_> = out.notes.iter().filter(|d| d.is_error()).collect();
    assert_eq!(errors.len(), 1);
    assert_eq!(errors[0].code, "E0568");
    // At the `require`, naming the instance and the value.
    assert_eq!(
        &src[errors[0].span.start..errors[0].span.end],
        "require readout_gc >= readout.min_gc"
    );
    assert!(
        errors[0]
            .message
            .contains("1 of 3 instance(s) built `per row of readout` (R3: readout_gc = 0.45)"),
        "{}",
        errors[0].message
    );
    assert!(out.summary["message"]
        .as_str()
        .unwrap()
        .contains("design-level oligos"));
}

#[test]
fn nothing_changes_without_design_level_oligos() {
    let plain = HEAD.replace("rc(readout_probe)", "rc(readout.arm)");
    let out = outcome(&plain);
    assert_eq!(out.status, Status::Ok);
    assert!(out.design.is_none() && !out.design_declared);
    assert!(out.lock.get("design_oligos").is_none());
    assert!(out.summary.get("design_oligos").is_none());
    assert!(out.summary["output_files"].get("design_oligos").is_none());
    // The probes are the ones of the protocol that reads the design-level oligo.
    let with = outcome(&format!("{HEAD}{DESIGN}"));
    assert_eq!(with.tsv, out.tsv);
    let dir = std::env::temp_dir().join(format!("upl-exec-design-plain-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let written = out.write(&dir).unwrap();
    assert_eq!(written.len(), 3);
    assert!(!dir.join("reagents_design_oligos.tsv").exists());
    let _ = std::fs::remove_dir_all(&dir);
}
