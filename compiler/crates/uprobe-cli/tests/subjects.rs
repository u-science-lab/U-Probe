//! Measurements of a probe against named subjects (`compiler/spec/upl.md` 9.1):
//! `subject_mismatches`, `subject_dg`, `subject_bound` with each kind of subject, on literal
//! sequences and on the synthetic reference `offt` (`upl-exec/tests/refs/offt`: ISO1 has the
//! transcripts ISO1-201, three exons of 300, 200 and 400 nt, and ISO1-202, which skips the
//! second). Everything runs in process.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn offt() -> PathBuf {
    here().join("../upl-exec/tests/refs/offt")
}

/// A fresh directory with a copy of the reference `offt` and a registry that names it.
fn scratch(name: &str) -> PathBuf {
    let dir =
        std::env::temp_dir().join(format!("uprobe-upl-subjects-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("ref")).unwrap();
    for file in ["offt.fa", "offt.gtf"] {
        std::fs::copy(offt().join(file), dir.join("ref").join(file)).unwrap();
    }
    std::fs::write(
        dir.join("genomes.yaml"),
        "offt:\n  fasta: ref/offt.fa\n  gtf: ref/offt.gtf\n  index_dir: idx\n",
    )
    .unwrap();
    dir
}

struct Ran {
    code: i32,
    stdout: String,
    stderr: String,
}

impl Ran {
    fn all(&self) -> String {
        format!("{}\n{}", self.stdout, self.stderr)
    }
}

fn run_in(dir: &Path, args: &[&str]) -> Ran {
    let out = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .current_dir(dir)
        .env("UPL_GENOMES", dir.join("genomes.yaml"))
        .args(args)
        .output()
        .unwrap();
    Ran {
        code: out.status.code().unwrap_or(-1),
        stdout: String::from_utf8_lossy(&out.stdout).into_owned(),
        stderr: String::from_utf8_lossy(&out.stderr).into_owned(),
    }
}

fn read(path: &Path) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn json(path: &Path) -> Value {
    serde_json::from_str(&read(path)).unwrap()
}

/// The table as rows of cells, the header first.
fn table(path: &Path) -> Vec<Vec<String>> {
    read(path)
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn column(rows: &[Vec<String>], name: &str) -> Vec<String> {
    let at = rows[0]
        .iter()
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column `{name}` in {:?}", rows[0]));
    rows[1..].iter().map(|r| r[at].clone()).collect()
}

fn numbers(rows: &[Vec<String>], name: &str) -> Vec<f64> {
    column(rows, name)
        .iter()
        .map(|v| v.parse().unwrap_or_else(|_| panic!("`{name}`: {v}")))
        .collect()
}

/// Runs `p.upl` of `dir` into `out/`, building the indexes it needs.
fn design(dir: &Path, protocol: &str) -> Ran {
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    run_in(dir, &["run", "p.upl", "-o", "out", "--build-missing"])
}

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

/// The definition of `subject_mismatches` for one strand, written out: the fewest
/// mismatches of the reverse complement of the oligo on the strand, without gaps.
fn mismatches(oligo: &str, strand: &str) -> usize {
    let query = revcomp(oligo);
    let (short, long) = if query.len() <= strand.len() {
        (query.as_bytes(), strand.as_bytes())
    } else {
        (strand.as_bytes(), query.as_bytes())
    };
    long.windows(short.len())
        .map(|w| w.iter().zip(short).filter(|(a, b)| a != b).count())
        .min()
        .unwrap()
}

const MIR16: &str = "TAGCAGCACGTAAATATTGGCG";
const MIR15A: &str = "TAGCAGCACATAATGGTTTGTG";
const MIR15B: &str = "TAGCAGCACATCATGGTTTACA";
const MIR195: &str = "TAGCAGCACAGAAATATTGGC";

/// Two miRNAs as literal targets, with relatives in a table: every kind of given sequence,
/// and the targets against each other. No reference is declared.
fn mirnas() -> String {
    format!(
        r#"protocol mir "miRNA probes against their relatives"
targets {{
  sequence mir16 = "{MIR16}" with relatives a
  sequence mir15a = "{MIR15A}" with relatives b
}}
table relatives(avoid: seq, more: seq[2]) {{
  a = ["{MIR15B}", ["{MIR195}", ""]]
  b = ["", ["", ""]]
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM)
experiment {{
  target rna
  hybridize probe at hyb
}}
site = windows(literal(), length: 18 nt)
oligo probe = rc(site)
measure own = subject_mismatches(probe, on: rna("{MIR16}"))
measure own_dna = subject_mismatches(probe, on: dna("{MIR16}"))
measure other_strand = subject_mismatches(probe, on: dna("{rc16}"))
measure duplex = subject_mismatches(probe, on: dsdna("{rc16}"))
measure each_other = subject_mismatches(probe, on: [target(mir16), target(mir15a)])
measure column = subject_mismatches(probe, on: rna(relatives.avoid))
measure list = subject_mismatches(probe, on: rna(relatives.more))
measure nearest = subject_mismatches(probe, on: [rna(relatives.avoid), rna(relatives.more), target(mir16), target(mir15a)])
measure column_dg = subject_dg(probe, on: rna(relatives.avoid))
measure column_bound = subject_bound(probe, on: rna(relatives.avoid))
measure own_bound = subject_bound(probe, on: rna("{MIR16}"))
measure perfect = bound_fraction(probe)
emit probe
"#,
        rc16 = revcomp(MIR16)
    )
}

#[test]
fn each_kind_of_given_sequence_and_targets_against_each_other() {
    let dir = scratch("kinds");
    let ran = design(&dir, &mirnas());
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/mir_probes.tsv"));
    let targets = column(&rows, "target");
    let probes = column(&rows, "probe");
    let get = |name: &str| numbers(&rows, name);
    let (own, own_dna, other, duplex) = (
        get("own"),
        get("own_dna"),
        get("other_strand"),
        get("duplex"),
    );
    let (each, col, list, nearest) = (
        get("each_other"),
        get("column"),
        get("list"),
        get("nearest"),
    );
    let (col_dg, col_bound) = (get("column_dg"), get("column_bound"));
    assert_eq!(probes.len(), 10, "five windows per 22-nt target");
    for (r, probe) in probes.iter().enumerate() {
        let mine = targets[r] == "mir16";
        let n = probe.len() as f64;
        // An RNA and a single DNA strand are read as written: the probe pairs with the
        // strand it is the reverse complement of, and not with the other one.
        assert_eq!(own[r], mismatches(probe, MIR16) as f64);
        assert_eq!(own_dna[r], own[r]);
        assert_eq!(other[r], mismatches(probe, &revcomp(MIR16)) as f64);
        // Both strands of a double-stranded DNA: the better of the two.
        assert_eq!(duplex[r], own[r].min(other[r]));
        if mine {
            assert_eq!(own[r], 0.0, "a probe of mir16 on mir16");
            assert!(
                other[r] > 5.0,
                "the same strand does not pair: {}",
                other[r]
            );
        }
        // A target is never its own subject: each target is measured against the other.
        let against = if mine { MIR15A } else { MIR16 };
        assert_eq!(each[r], mismatches(probe, against) as f64);
        assert!(each[r] > 0.0);
        // A table column gives the sequence of the candidate's target; an empty sequence
        // is no subject, and without a subject the count is the length of the oligo.
        if mine {
            assert_eq!(col[r], mismatches(probe, MIR15B) as f64);
            assert_eq!(list[r], mismatches(probe, MIR195) as f64);
            assert_eq!(nearest[r], col[r].min(list[r]).min(each[r]));
            assert!(col_dg[r] < 0.0 && col_bound[r] > 0.0);
        } else {
            assert_eq!((col[r], list[r]), (n, n));
            assert_eq!(nearest[r], each[r]);
            assert_eq!((col_dg[r], col_bound[r]), (0.0, 0.0));
        }
    }
    // On its own target a probe is bound as on a perfect target (the flanking bases of the
    // target add a dangling end, so not less).
    let (own_bound, perfect) = (get("own_bound"), get("perfect"));
    for r in (0..probes.len()).filter(|r| targets[*r] == "mir16") {
        assert!(
            own_bound[r] >= perfect[r] - 1e-9,
            "{} {}",
            own_bound[r],
            perfect[r]
        );
        assert!(own_bound[r] > 0.5);
    }

    // The lock file names every subject with its checksum, per measurement and target.
    let lock = json(&dir.join("out/mir.lock.json"));
    let subjects = &lock["subjects"];
    assert_eq!(
        subjects["column"]["mir16"][0]["subject"],
        "rna relatives.avoid"
    );
    assert_eq!(subjects["column"]["mir16"][0]["length"], 22);
    assert_eq!(subjects["column"]["mir15a"], serde_json::json!([]));
    assert_eq!(
        subjects["list"]["mir16"][0]["subject"],
        "rna relatives.more[1]"
    );
    assert_eq!(subjects["list"]["mir16"].as_array().unwrap().len(), 1);
    assert_eq!(
        subjects["each_other"]["mir16"][0]["subject"],
        "target mir15a"
    );
    assert_eq!(
        subjects["each_other"]["mir15a"][0]["subject"],
        "target mir16"
    );
    assert_eq!(subjects["duplex"]["mir16"][0]["strands"], "both");
    assert_eq!(subjects["own_dna"]["mir16"][0]["molecule"], "dna");
    assert_eq!(subjects["own"]["mir16"][0]["strands"], "as_written");
    assert!(lock["backends"]
        .as_array()
        .unwrap()
        .iter()
        .any(|b| b["backend"] == "subject"));
}

/// The wrong strand is not measured silently: the site instead of the oligo is an error
/// with the fix, and a bare sequence does not say what it is.
#[test]
fn the_sense_sequence_and_a_bare_sequence_are_rejected() {
    let dir = scratch("sense");
    let check = |from: &str, to: &str| {
        let text = mirnas().replace(from, to);
        assert!(text != mirnas(), "{from}");
        std::fs::write(dir.join("p.upl"), text).unwrap();
        run_in(&dir, &["check", "p.upl"])
    };
    let ran = check(
        "subject_bound(probe, on: rna(relatives.avoid))",
        "subject_bound(site, on: rna(relatives.avoid))",
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0550]"), "{}", ran.all());
    assert!(
        ran.all().contains("replace with `rc(site)`"),
        "{}",
        ran.all()
    );
    // Also through a slice of the site and a concatenation, and for a target as subject.
    let ran = check(
        "subject_mismatches(probe, on: [target(mir16), target(mir15a)])",
        "subject_mismatches(site[1 .. 9] + \"AA\", on: [target(mir16), target(mir15a)])",
    );
    assert!(ran.all().contains("error[E0550]"), "{}", ran.all());
    // A DNA of which either strand may be given is not judged.
    let ran = check(
        "subject_mismatches(probe, on: dna(\"TAGCAGCACGTAAATATTGGCG\"))",
        "subject_mismatches(site, on: dna(\"TAGCAGCACGTAAATATTGGCG\"))",
    );
    assert_eq!(ran.code, 0, "{}", ran.all());
    let ran = check(
        "on: rna(relatives.avoid))\nmeasure list",
        "on: relatives.avoid)\nmeasure list",
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0200]"), "{}", ran.all());
    assert!(
        ran.all().contains("a subject says what it is"),
        "{}",
        ran.all()
    );
}

/// Two isoforms of one gene as two targets that name each other.
const ISOFORMS: &str = r#"protocol iso "two isoforms, each against the other"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1
  transcript ISO1_short = "ISO1-202" of ISO1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 30 %)
experiment { hybridize probe at hyb }
site = windows(mrna(), length: 24 nt)
oligo probe = rc(site)
measure leak = subject_bound(probe, on: [target(ISO1_long), target(ISO1_short)])
measure near = subject_mismatches(probe, on: sibling_targets())
measure own = bound_fraction(probe)
require own >= 90 %
require leak <= 5 %
emit probe
"#;

#[test]
fn two_transcript_targets_name_each_other() {
    let dir = scratch("isoforms");
    let ran = design(&dir, ISOFORMS);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/iso_probes.tsv"));
    let targets = column(&rows, "target");
    let starts = numbers(&rows, "start");
    let near = numbers(&rows, "near");
    let of =
        |name: &str| -> Vec<usize> { (0..targets.len()).filter(|r| targets[*r] == name).collect() };
    // Negative requirement. The long isoform keeps windows that need exon 2 (bases 301-500
    // of its 900): about half of each or more lies in it. The short one keeps only windows
    // across its own junction of exons 1 and 3 (after base 300), about centred on it.
    let (long, short) = (of("ISO1_long"), of("ISO1_short"));
    assert!(
        long.len() > 150 && !short.is_empty(),
        "{} {}",
        long.len(),
        short.len()
    );
    for r in &long {
        let (a, b) = (starts[*r], starts[*r] + 23.0);
        let inside = b.min(500.0) - a.max(301.0) + 1.0;
        assert!(inside >= 10.0, "window {a}-{b} of the long isoform");
        assert!(near[*r] >= 6.0);
    }
    for r in &short {
        let a = starts[*r];
        assert!(
            (283.0..=295.0).contains(&a),
            "window at {a} of the short isoform"
        );
        assert!(near[*r] >= 6.0);
    }

    // Each target has the other as its only subject, in both spellings.
    let lock = json(&dir.join("out/iso.lock.json"));
    for measure in ["leak", "near"] {
        let s = &lock["subjects"][measure];
        assert_eq!(s["ISO1_long"].as_array().unwrap().len(), 1, "{s}");
        assert_eq!(s["ISO1_long"][0]["subject"], "target ISO1_short (ISO1-202)");
        assert_eq!(s["ISO1_long"][0]["length"], 700);
        assert_eq!(s["ISO1_long"][0]["molecule"], "rna");
        assert_eq!(s["ISO1_short"][0]["subject"], "target ISO1_long (ISO1-201)");
        assert_eq!(s["ISO1_short"][0]["length"], 900);
    }

    // Positive requirement: probes that also bind the other isoform lie in what both have.
    let both = ISOFORMS.replace("require leak <= 5 %", "require leak >= 90 %");
    let ran = design(&dir, &both);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/iso_probes.tsv"));
    let targets = column(&rows, "target");
    let starts = numbers(&rows, "start");
    assert!(targets.iter().any(|t| t == "ISO1_long") && targets.iter().any(|t| t == "ISO1_short"));
    for (r, target) in targets.iter().enumerate() {
        let (a, b) = (starts[r], starts[r] + 23.0);
        let (junction, exon2_end) = (300.0, 500.0);
        let shared = if target == "ISO1_long" {
            // Mostly outside exon 2.
            (b.min(exon2_end) - a.max(junction + 1.0) + 1.0).max(0.0) <= 14.0
        } else {
            // Mostly on one side of the junction of exons 1 and 3.
            let before = (junction - a + 1.0).clamp(0.0, 24.0);
            before <= 10.0 || before >= 14.0
        };
        assert!(shared, "{target} window {a}-{b}");
    }

    // The design passes its own audit; a probe that binds the other isoform fails it. A
    // table with probes of one target only still has the other target as subject.
    let ran = design(&dir, ISOFORMS);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let audited = run_in(
        &dir,
        &["audit", "out/iso_probes.tsv", "-p", "p.upl", "-o", "aud"],
    );
    assert_eq!(audited.code, 0, "{}", audited.all());
    let text = read(&dir.join("out/iso_probes.tsv"));
    let one: Vec<&str> = text
        .lines()
        .enumerate()
        .filter(|(i, l)| *i == 0 || l.starts_with("ISO1_long\t"))
        .map(|(_, l)| l)
        .take(6)
        .collect();
    std::fs::write(dir.join("one.tsv"), one.join("\n") + "\n").unwrap();
    let audited = run_in(&dir, &["audit", "one.tsv", "-p", "p.upl", "-o", "aud1"]);
    assert_eq!(audited.code, 0, "{}", audited.all());
    assert!(
        audited.all().contains("5 of 5 probe(s) without errors"),
        "{}",
        audited.all()
    );

    let free = ISOFORMS.replace("require leak <= 5 %\n", "");
    std::fs::write(dir.join("free.upl"), free).unwrap();
    let ran = run_in(&dir, &["run", "free.upl", "-o", "free"]);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let text = read(&dir.join("free/iso_probes.tsv"));
    let shared: Vec<&str> = text
        .lines()
        .enumerate()
        .filter(|(i, l)| *i == 0 || l.starts_with("ISO1_long\t"))
        .map(|(_, l)| l)
        .take(3)
        .collect();
    std::fs::write(dir.join("shared.tsv"), shared.join("\n") + "\n").unwrap();
    let audited = run_in(&dir, &["audit", "shared.tsv", "-p", "p.upl", "-o", "aud2"]);
    assert_ne!(audited.code, 0, "{}", audited.all());
    assert!(
        audited.all().contains("error[E0822]: leak <= 5 %"),
        "{}",
        audited.all()
    );
}

/// A transcript of the reference as a subject, without making it a target: by id, and as
/// "every other transcript of my gene"; in a protocol of gene targets and in one whose
/// targets are literal sequences.
#[test]
fn transcripts_of_the_reference_as_subjects() {
    let dir = scratch("reference");
    let protocol = r#"protocol one "one isoform against the other transcripts of its gene"
reference offt
targets {
  gene ISO1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 30 %)
experiment { hybridize probe at hyb }
site = windows(mrna(transcripts: canonical), length: 24 nt, step: 4 nt)
oligo probe = rc(site)
measure siblings = subject_dg(probe, on: sibling_transcripts())
measure named = subject_dg(probe, on: transcript("ISO1-202", of: ISO1))
measure paralog = subject_dg(probe, on: transcript("PARA1-201", of: PARA1))
measure as_dna = subject_dg(probe, on: transcript("ISO1-202", of: ISO1), target: dna)
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/one_probes.tsv"));
    let (siblings, named) = (numbers(&rows, "siblings"), numbers(&rows, "named"));
    // The gene is tiled over ISO1-201; its only other transcript is ISO1-202.
    assert_eq!(siblings, named);
    assert!(siblings.iter().any(|v| *v < -15.0) && siblings.iter().any(|v| *v > -8.0));
    // Another gene's transcript is a different molecule, a DNA duplex another model.
    assert!(numbers(&rows, "paralog") != named);
    assert!(numbers(&rows, "as_dna") != named);
    let lock = json(&dir.join("out/one.lock.json"));
    let s = &lock["subjects"];
    assert_eq!(s["siblings"]["ISO1"][0]["subject"], "transcript ISO1-202");
    assert_eq!(s["siblings"]["ISO1"].as_array().unwrap().len(), 1);
    assert_eq!(
        s["named"]["ISO1"][0]["sha256"],
        s["siblings"]["ISO1"][0]["sha256"]
    );
    assert_eq!(s["as_dna"]["ISO1"][0]["strands"], "both");
    assert_eq!(s["as_dna"]["ISO1"][0]["molecule"], "dna");

    // A literal target: the reference is bound for the subject alone. The literal is a
    // stretch of exon 2 of ISO1-201, which ISO1-202 does not have, and the paralog is the
    // candidate's own sequence elsewhere.
    let exon2 = column(&rows, "site")
        .into_iter()
        .zip(numbers(&rows, "start"))
        .find(|(_, start)| *start >= 380.0)
        .unwrap()
        .0;
    let literal = format!(
        r#"protocol lit "a literal against transcripts of the reference"
reference offt
targets {{
  sequence piece = "{exon2}"
}}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 30 %)
experiment {{
  target rna
  hybridize probe at hyb
}}
site = windows(literal(), length: 24 nt)
oligo probe = rc(site)
measure long = subject_mismatches(probe, on: transcript("ISO1-201", of: ISO1))
measure short = subject_mismatches(probe, on: transcript("ISO1-202", of: ISO1))
emit probe
"#
    );
    let ran = design(&dir, &literal);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/lit_probes.tsv"));
    assert_eq!(numbers(&rows, "long"), vec![0.0]);
    assert!(numbers(&rows, "short")[0] >= 6.0);

    // An id the annotation does not have, and one of another gene than stated, stop the run.
    let ran = design(
        &dir,
        &literal.replace("\"ISO1-202\", of: ISO1", "\"ISO1-209\", of: ISO1"),
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0620]"), "{}", ran.all());
    let ran = design(
        &dir,
        &literal.replace("\"ISO1-202\", of: ISO1", "\"PARA1-201\", of: ISO1"),
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0621]"), "{}", ran.all());
    assert!(
        ran.all().contains("belongs to gene `PARA1`"),
        "{}",
        ran.all()
    );
    let summary = json(&dir.join("out/summary.json"));
    assert_eq!(summary["stopped_at"], "resolve_subjects", "{summary}");

    // A subject that is an invalid target is not skipped with the target.
    let invalid = protocol
        .replace("  gene ISO1\n", "  gene ISO1\n  gene NOPE\n")
        .replace("on: sibling_transcripts())", "on: target(NOPE))");
    std::fs::write(dir.join("p.upl"), invalid).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--continue-invalid"]);
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("warning[W0601]"), "{}", ran.all());
    assert!(ran.all().contains("error[E0622]"), "{}", ran.all());
}

/// A locked run stops when a subject changed although the target did not: another value in
/// the table, another sequence of the transcript in the annotation.
#[test]
fn a_locked_run_detects_a_changed_subject() {
    let dir = scratch("lock");
    let protocol = r#"protocol held "a target and what it must not bind"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1 with relatives a
}
table relatives(avoid: seq) {
  a = ["TAGCAGCACATCATGGTTTACA"]
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 30 %)
experiment { hybridize probe at hyb }
site = windows(mrna(), length: 24 nt, step: 6 nt)
oligo probe = rc(site)
measure leak = subject_bound(probe, on: [sibling_transcripts(), rna(relatives.avoid)])
require leak <= 5 %
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let lock = json(&dir.join("out/held.lock.json"));
    let subjects = lock["subjects"]["leak"]["ISO1_long"]
        .as_array()
        .unwrap()
        .clone();
    assert_eq!(subjects.len(), 2);
    assert_eq!(subjects[0]["subject"], "transcript ISO1-202");
    assert_eq!(subjects[1]["subject"], "rna relatives.avoid");
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.all());

    // The table value changed.
    std::fs::write(
        dir.join("p.upl"),
        protocol.replace("TAGCAGCACATCATGGTTTACA", "TAGCAGCACATCATGGTTTACC"),
    )
    .unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(
        ran.all()
            .contains("lock: subjects.leak.ISO1_long[1].sha256: locked"),
        "{}",
        ran.all()
    );
    assert!(
        !ran.all().contains("subjects.leak.ISO1_long[0]"),
        "{}",
        ran.all()
    );
    assert!(ran.all().contains("nothing was run"), "{}", ran.all());
    std::fs::write(dir.join("p.upl"), protocol).unwrap();

    // The subject transcript changed in the annotation (its last exon starts 12 bases
    // later); the targeted transcript did not.
    let gtf = read(&dir.join("ref/offt.gtf"));
    let moved: String = gtf
        .lines()
        .map(|l| {
            if l.contains("transcript_id \"ISO1-202\"") && l.contains("\texon\t38901\t39300\t") {
                l.replace("\texon\t38901\t", "\texon\t38913\t")
            } else {
                l.to_string()
            }
        })
        .map(|l| l + "\n")
        .collect();
    assert!(moved != gtf);
    std::fs::write(dir.join("ref/offt.gtf"), moved).unwrap();
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(
        ran.all()
            .contains("lock: subjects.leak.ISO1_long[0].length: locked 700, current 688"),
        "{}",
        ran.all()
    );
    assert!(
        ran.all().contains("subjects.leak.ISO1_long[0].sha256"),
        "{}",
        ran.all()
    );
    assert!(
        !ran.all().contains("reference.transcripts"),
        "{}",
        ran.all()
    );
}

/// `subject_dg` is the off-target model on a named molecule: for every site of a probe that
/// the off-target recall lists on the other isoform, the two energies are the same.
#[test]
fn subject_dg_agrees_with_the_off_target_scoring() {
    let dir = scratch("agree");
    let protocol = r#"protocol cmp "subject and off-target scoring of the same probe"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1
  transcript ISO1_short = "ISO1-202" of ISO1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
conditions low(temperature: 37 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
experiment {
  hybridize probe at hyb
  wash at low
}
site = windows(mrna(), length: 24 nt)
oligo probe = rc(site)
measure dg = subject_dg(probe, on: sibling_targets())
measure theta = subject_bound(probe, on: sibling_targets())
measure off = offtarget_dg(probe, exclude: none, min_bound: 0.0001 %)
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/cmp_probes.tsv"));
    let targets = column(&rows, "target");
    let sites = column(&rows, "site");
    let probes = column(&rows, "probe");
    let details = column(&rows, "off.sites");
    let (dg, theta) = (numbers(&rows, "dg"), numbers(&rows, "theta"));
    // The spliced sequence of a target, from its windows of step 1.
    let sequence = |name: &str| -> String {
        let mut text = String::new();
        for r in (0..targets.len()).filter(|r| targets[*r] == name) {
            if text.is_empty() {
                text.push_str(&sites[r]);
            } else {
                text.push(sites[r].chars().last().unwrap());
            }
        }
        text
    };
    let (long, short) = (sequence("ISO1_long"), sequence("ISO1_short"));
    assert_eq!((long.len(), short.len()), (900, 700));
    let (mut listed, mut unlisted) = (0, 0);
    for r in 0..targets.len() {
        let (other, subject) = if targets[r] == "ISO1_long" {
            ("ISO1-202", &short)
        } else {
            ("ISO1-201", &long)
        };
        // `GENE:TRANSCRIPT:START:DG` per site, two decimals.
        let on_other: Vec<f64> = details[r]
            .split(", ")
            .filter_map(|site| {
                let fields: Vec<&str> = site.split(':').collect();
                (fields.len() == 4 && fields[1] == other).then(|| fields[3].parse().unwrap())
            })
            .collect();
        match on_other.iter().copied().reduce(f64::min) {
            Some(recalled) => {
                listed += 1;
                assert!(
                    (dg[r] - recalled).abs() <= 0.005 + 1e-9,
                    "row {r} ({}): subject_dg {} but the recall has {recalled} on {other}",
                    probes[r],
                    dg[r]
                );
            }
            None => {
                // The recall lists nothing: the site is bound below `min_bound`, or the
                // probe has no exact 12-nt seed on the other isoform.
                unlisted += 1;
                let query = revcomp(&probes[r]);
                let seeded = (0..=query.len() - 12).any(|i| subject.contains(&query[i..i + 12]));
                assert!(
                    theta[r] < 1e-6 || !seeded,
                    "row {r}: bound {} with a seed, and not recalled",
                    theta[r]
                );
            }
        }
        assert!(dg[r] <= 0.0 && (0.0..=1.0).contains(&theta[r]));
    }
    assert!(
        listed > 1000 && unlisted > 50,
        "{listed} listed, {unlisted} not"
    );
}
