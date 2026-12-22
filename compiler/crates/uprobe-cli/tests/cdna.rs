//! First-strand cDNA targets (`experiment { target cdna }`, `compiler/spec/upl.md` 18): the
//! bound molecule is the reverse complement of the window and is DNA. On the reference
//! `offt`: the thermodynamic measurements score it exactly as `target dna`, a transcript as
//! a subject is its first-strand cDNA, the off-target recall searches the reverse strands of
//! the transcripts with the DNA/DNA model (and agrees with the subject search, a separate
//! implementation), the lock records `cdna`, and `conditions` refuses the protocol.

use serde_json::Value;
use std::path::{Path, PathBuf};
use std::process::Command;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn offt() -> PathBuf {
    here().join("../upl-exec/tests/refs/offt")
}

/// A fresh directory with a copy of the reference `offt` and a registry that names it.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-cdna-{}-{name}", std::process::id()));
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

fn table(path: &Path) -> Vec<Vec<String>> {
    std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

fn column(rows: &[Vec<String>], name: &str) -> Vec<String> {
    let at = rows[0]
        .iter()
        .position(|c| c == name)
        .unwrap_or_else(|| panic!("no column {name} in {:?}", rows[0]));
    rows[1..].iter().map(|r| r[at].clone()).collect()
}

fn numbers(rows: &[Vec<String>], name: &str) -> Vec<f64> {
    column(rows, name)
        .iter()
        .map(|v| v.parse().unwrap_or_else(|_| panic!("{name}: {v}")))
        .collect()
}

fn json(path: &Path) -> Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// Padlock-style probes that are the sense sequence, on the cDNA of two isoforms.
const CDNA: &str = r#"protocol cdna "sense probes on first-strand cDNA, each isoform against the other"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1
  transcript ISO1_short = "ISO1-202" of ISO1
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM, formamide: 10 %)
conditions low(temperature: 37 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %)
experiment {
  target cdna
  hybridize probe at hyb
  wash at low
}
site = windows(mrna(), length: 24 nt)
oligo probe = site
measure dg = subject_dg(probe, on: sibling_targets())
measure theta = subject_bound(probe, on: sibling_targets())
measure near = subject_mismatches(probe, on: sibling_targets())
measure off = offtarget_dg(probe, exclude: none, min_bound: 0.0001 %)
measure load_all = offtarget_load(probe, exclude: none)
measure load = offtarget_load(probe)
measure own = duplex_dg(probe)
measure own_dna = duplex_dg(probe, target: dna)
measure on = bound_fraction(probe)
measure on_dna = bound_fraction(probe, target: dna)
measure as_rna = subject_dg(rc(site), on: sibling_targets(), target: rna)
emit probe
"#;

#[test]
fn cdna_is_scored_as_dna_on_the_reverse_strand_of_the_transcripts() {
    let dir = scratch("run");
    std::fs::write(dir.join("p.upl"), CDNA).unwrap();
    let checked = run_in(&dir, &["check", "p.upl"]);
    assert_eq!(checked.code, 0, "{}", checked.all());
    assert!(!checked.all().contains("warning["), "{}", checked.all());
    let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--build-missing"]);
    assert_eq!(ran.code, 0, "{}", ran.all());
    let rows = table(&dir.join("out/cdna_probes.tsv"));
    let targets = column(&rows, "target");
    let sites = column(&rows, "site");
    let probes = column(&rows, "probe");
    let details = column(&rows, "off.sites");
    let (dg, theta) = (numbers(&rows, "dg"), numbers(&rows, "theta"));
    assert_eq!(sites, probes, "the probe is the sense sequence");

    // Rule 3: exactly the values of `target: dna`.
    assert_eq!(column(&rows, "own"), column(&rows, "own_dna"));
    assert_eq!(column(&rows, "on"), column(&rows, "on_dna"));
    assert!(numbers(&rows, "own").iter().all(|v| *v < 0.0));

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

    // Rules 4 and 5: the subject search on the cDNA of the other isoform and the recall on
    // the reverse strands of the transcripts give the same energy for the same site.
    let near = numbers(&rows, "near");
    let as_rna = numbers(&rows, "as_rna");
    let (mut listed, mut unlisted, mut shared, mut differ) = (0, 0, 0, 0);
    for r in 0..targets.len() {
        let (other, subject) = if targets[r] == "ISO1_long" {
            ("ISO1-202", &short)
        } else {
            ("ISO1-201", &long)
        };
        // The probe is a copy of the transcript: where the other isoform holds it too, its
        // cDNA holds the reverse complement, and the probe has no mismatch on it.
        if subject.contains(&probes[r]) {
            shared += 1;
            assert_eq!(near[r], 0.0, "row {r}");
            assert!(dg[r] < -10.0, "row {r}: {}", dg[r]);
        }
        // The same site read as RNA (probe `rc(site)`): another parameter set.
        if (dg[r] - as_rna[r]).abs() > 0.05 {
            differ += 1;
        }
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
                unlisted += 1;
                let seeded =
                    (0..=probes[r].len() - 12).any(|i| subject.contains(&probes[r][i..i + 12]));
                assert!(
                    theta[r] < 1e-6 || !seeded,
                    "row {r}: bound {} with a seed, and not recalled",
                    theta[r]
                );
            }
        }
    }
    assert!(
        listed > 1000 && unlisted > 50 && shared > 500 && differ > 500,
        "{listed} listed, {unlisted} not, {shared} shared, {differ} differ"
    );
    // Every probe has its own perfect site on the cDNA of its transcript; it is not an
    // off-target site.
    let (all, off) = (numbers(&rows, "load_all"), numbers(&rows, "load"));
    assert!(all.iter().all(|v| *v > 0.05), "{all:?}");
    assert!(all.iter().zip(&off).all(|(a, o)| o < a), "{off:?}");

    // The lock: `cdna` on the thermodynamic entry, the subjects as cDNA strands, the
    // orientation of the recall.
    let lock = json(&dir.join("out/cdna.lock.json"));
    let backends = lock["backends"].as_array().unwrap();
    let thermo = backends.iter().find(|b| b["backend"] == "thermo").unwrap();
    assert_eq!(
        thermo["flags_used"]["own"]["targets"],
        serde_json::json!(["cdna"])
    );
    assert_eq!(
        thermo["flags_used"]["on"]["targets"],
        serde_json::json!(["cdna"])
    );
    assert_eq!(
        thermo["flags_used"]["own_dna"]["targets"],
        serde_json::json!(["dna"])
    );
    let recall = backends
        .iter()
        .find(|b| b["backend"] == "thermo/recall")
        .unwrap();
    assert!(
        recall["parameters"]["cdna"]
            .as_str()
            .is_some_and(|t| t.contains("reverse strands")),
        "{recall}"
    );
    let subject = &lock["subjects"]["dg"]["ISO1_long"][0];
    assert_eq!(subject["molecule"], "dna", "{subject}");
    assert_eq!(subject["strands"], "as_written");
    assert_eq!(subject["length"], 700);
    assert!(
        subject["subject"]
            .as_str()
            .unwrap()
            .starts_with("first-strand cDNA of target ISO1_short"),
        "{subject}"
    );
    // The same transcript read as RNA is another subject (another sequence).
    assert_ne!(
        lock["subjects"]["as_rna"]["ISO1_long"][0]["sha256"],
        subject["sha256"]
    );

    // A locked run reproduces the table.
    let before = std::fs::read(dir.join("out/cdna_probes.tsv")).unwrap();
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.all());
    assert_eq!(
        std::fs::read(dir.join("out/cdna_probes.tsv")).unwrap(),
        before
    );

    // `explain` states the target; `plan` carries it on every call that reads it.
    let explained = run_in(&dir, &["explain", "p.upl"]);
    assert!(
        explained
            .stdout
            .contains("experiment\n    target: cdna    [written;")
            && explained
                .stdout
                .contains("    hybridize: probe at hyb    [written]")
            && explained
                .stdout
                .contains("target: cdna    [from experiment or source; enumeration]"),
        "{}",
        explained.stdout
    );
    let plan = run_in(&dir, &["plan", "p.upl"]);
    assert!(
        plan.stdout.contains("target: cdna") && plan.stdout.contains("scope: transcriptome"),
        "{}",
        plan.stdout
    );
}

#[test]
fn the_strand_rules_are_inverted_and_checked() {
    let dir = scratch("check");
    let check = |from: &str, to: &str| {
        let text = CDNA.replace(from, to);
        assert!(text != CDNA, "{from}");
        std::fs::write(dir.join("p.upl"), text).unwrap();
        run_in(&dir, &["check", "p.upl"])
    };
    // E0550, inverted: the antisense sequence is a copy of the cDNA.
    let ran = check(
        "subject_dg(probe, on: sibling_targets())",
        "subject_dg(rc(site), on: sibling_targets())",
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0550]"), "{}", ran.all());
    assert!(ran.all().contains("replace with `site`"), "{}", ran.all());
    // W0023: an `rc` binding part on cDNA.
    let ran = check("oligo probe = site", "oligo probe = rc(site)");
    assert!(ran.all().contains("warning[W0023]"), "{}", ran.all());
    // E0540: no cDNA of the genome.
    let ran = check(
        "windows(mrna(), length: 24 nt)",
        "windows(genome(), length: 24 nt)",
    );
    assert_eq!(ran.code, 1, "{}", ran.all());
    assert!(ran.all().contains("error[E0540]"), "{}", ran.all());
}

#[test]
fn conditions_refuses_a_cdna_protocol() {
    let dir = scratch("sweep");
    std::fs::write(dir.join("p.upl"), CDNA).unwrap();
    std::fs::write(dir.join("probes.fa"), ">p1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
    let ran = run_in(&dir, &["conditions", "probes.fa", "--protocol", "p.upl"]);
    assert_eq!(ran.code, 2, "{}", ran.all());
    assert!(
        ran.all().contains("not yet supported for cDNA targets"),
        "{}",
        ran.all()
    );
}
