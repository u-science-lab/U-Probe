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
            "modifications",
            "bridge_hairpin",
            "bridge_readout",
            "primer_tm",
            "readout_gc",
            "readout_len"
        ]
    );
    let head: Vec<Vec<&str>> = table[1..].iter().map(|r| r[..8].to_vec()).collect();
    let cy5 = "[{\"probe\": \"readout_probe\", \"type\": \"fluorophore\", \"position\": \"3prime\", \"name\": \"Cy5\"}]";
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

const DYES: &str = "protocol dyes
targets {
  sequence a = \"ATGGCGTTCAGGCTAAGCTTGGACTCAGGATCCGATTACG\" with readout R1
  sequence b = \"TTGACCGTAGCATCGGATACCTGAAGCTTGCATGCCTGCA\" with readout R2
}
table readout(arm: seq, dye: text) {
  R1 = [\"ACACTACCACCATTTCCTAT\", \"Cy5\"]
  R2 = [\"AAACACACACTAAACCACCC\", \"Alexa750\"]
  R3 = [\"ATCCTCCTTCAATACATCCC\", \"Cy3\"]
}
table channel(strand: seq, dye: text) {
  red = [\"ACGTACGTACGTACGTACGT\", \"Atto647N\"]
  green = [\"TTGACCGTAGCATCGGATAC\", \"Atto488\"]
}
site = windows(literal(), length: 25 nt)
part linker = \"TT\"
part tail = \"ACGTACGTACGTTTGGATTGGATT\"
oligo readout_probe per row of readout = rc(readout.arm) + linker
oligo detection per row of channel = channel.strand
oligo bridge per design = linker + tail
oligo primer per target = \"AAGG\" + rc(readout.arm)
oligo probe = rc(site) + linker + readout.arm
modify readout_probe(three_prime: fluorophore(readout.dye), internal: [phosphorothioate(after: 1), nucleotide(\"LNA\", at: each(\"T\"), of: linker)])
modify detection(five_prime: fluorophore(channel.dye))
modify bridge(five_prime: anchor(\"acrydite\"), three_prime: blocker(\"ddC\"), internal: [spacer(\"C3\", after: boundary(linker, tail))])
modify primer(five_prime: label(readout.dye), internal: [quencher(\"BHQ1\", at: 3)])
modify probe(five_prime: fluorophore(readout.dye))
select { spacing(2 nt) }
emit probe
";

#[test]
fn modifications_follow_the_level_of_the_oligo() {
    let out = outcome(DYES);
    assert_eq!(out.status, Status::Ok, "{:#?}", out.notes);
    let design = out.design.as_ref().unwrap();
    let table = rows(&design.tsv);
    assert_eq!(table[0][7], "modifications");
    let cell = |oligo: &str, instance: &str| -> &str {
        table[1..]
            .iter()
            .find(|r| r[0] == oligo && (r[3] == instance || r[4] == instance))
            .unwrap_or_else(|| panic!("{oligo} {instance}"))[7]
    };
    let end = |oligo: &str, kind: &str, position: &str, name: &str| {
        format!(
            "{{\"probe\": \"{oligo}\", \"type\": \"{kind}\", \"position\": \"{position}\", \"name\": \"{name}\"}}"
        )
    };
    // One labelled oligo per colour: the dye of each row, a row no target binds included,
    // and of a table no target binds at all.
    for (row, dye) in [("R1", "Cy5"), ("R2", "Alexa750"), ("R3", "Cy3")] {
        assert_eq!(
            cell("readout_probe", row),
            format!(
                "[{{\"probe\": \"readout_probe\", \"type\": \"phosphorothioate\", \"position\": \"internal\", \"after_base\": 1}}, \
                 {{\"probe\": \"readout_probe\", \"type\": \"nucleotide\", \"position\": \"internal\", \"name\": \"LNA\", \"at_base\": 21}}, \
                 {{\"probe\": \"readout_probe\", \"type\": \"nucleotide\", \"position\": \"internal\", \"name\": \"LNA\", \"at_base\": 22}}, {}]",
                end("readout_probe", "fluorophore", "3prime", dye)
            )
        );
    }
    assert_eq!(
        cell("detection", "red"),
        format!(
            "[{}]",
            end("detection", "fluorophore", "5prime", "Atto647N")
        )
    );
    assert_eq!(
        cell("detection", "green"),
        format!("[{}]", end("detection", "fluorophore", "5prime", "Atto488"))
    );
    // Per target: the row the target binds.
    for (target, dye) in [("a", "Cy5"), ("b", "Alexa750")] {
        assert_eq!(
            cell("primer", target),
            format!(
                "[{}, {{\"probe\": \"primer\", \"type\": \"quencher\", \"position\": \"internal\", \"name\": \"BHQ1\", \"at_base\": 3}}]",
                end("primer", "label", "5prime", dye)
            )
        );
    }
    // Per design: constants, and a boundary of its parts.
    assert_eq!(
        cell("bridge", ""),
        format!(
            "[{}, {{\"probe\": \"bridge\", \"type\": \"spacer\", \"position\": \"internal\", \"name\": \"C3\", \"after_base\": 2}}, {}]",
            end("bridge", "anchor", "5prime", "acrydite"),
            end("bridge", "blocker", "3prime", "ddC")
        )
    );
    // The same cell format as `OLIGO.modifications` of the probe table.
    let probes = rows(out.tsv.as_ref().unwrap());
    let column = probes[0]
        .iter()
        .position(|c| *c == "probe.modifications")
        .unwrap();
    assert_eq!(
        probes[1][column],
        format!("[{}]", end("probe", "fluorophore", "5prime", "Cy5"))
    );
    // The summary: the entries as declared, per oligo.
    let oligos = out.summary["design_oligos"]["oligos"].as_array().unwrap();
    let readout = oligos
        .iter()
        .find(|o| o["name"] == "readout_probe")
        .unwrap();
    let last = readout["modifications"].as_array().unwrap().last().unwrap();
    assert_eq!(last["name_from"], "readout.dye");
    assert_eq!(last["units"], 3);
    // The modifications of the candidates are reported as before, without the others.
    let emitted = out.summary["modifications"].as_object().unwrap();
    assert_eq!(emitted.keys().collect::<Vec<_>>(), ["probe"]);
    // A changed dye of a row no target binds changes the second table and its hash only.
    let other = outcome(&DYES.replace("\"Cy3\"", "\"Cy3B\""));
    assert_eq!(other.tsv, out.tsv);
    assert_ne!(
        other.lock["design_oligos"]["sha256"],
        out.lock["design_oligos"]["sha256"]
    );
}
