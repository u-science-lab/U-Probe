//! Positions relative to exon-exon junctions (`compiler/spec/upl.md` 9.2):
//! `junction_distance` and `junction_overhang`, with `absent_from:`, run on the synthetic
//! reference `offt` (`upl-exec/tests/refs/offt`). ISO1-201 has three exons (300, 200 and
//! 400 nt: junctions after bases 300 and 500), ISO1-202 skips the second (one junction,
//! after base 300); PARA2 lies on the minus strand; REP3 has one exon. No external program
//! is needed.

use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::{json, Value};

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn offt() -> PathBuf {
    here().join("../upl-exec/tests/refs/offt")
}

/// A fresh directory with a copy of the reference `offt` and a registry that names it.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "uprobe-upl-junctions-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("ref")).unwrap();
    for file in ["offt.fa", "offt.gtf", "expr_genes.tsv"] {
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

fn lock(dir: &Path, out: &str, protocol: &str) -> Value {
    serde_json::from_str(&read(&dir.join(out).join(format!("{protocol}.lock.json")))).unwrap()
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

fn numbers(rows: &[Vec<String>], name: &str) -> Vec<i64> {
    column(rows, name)
        .iter()
        .map(|v| v.parse().unwrap_or_else(|_| panic!("`{name}` = `{v}`")))
        .collect()
}

/// Runs `p.upl` of `dir` into `out/`, building the indexes it needs.
fn design(dir: &Path, protocol: &str) -> Ran {
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    run_in(dir, &["run", "p.upl", "-o", "out", "--build-missing"])
}

/// An exon line of a transcript of ISO1 (chrA, plus strand).
fn exon(id: &str, start: u32, end: u32) -> String {
    format!(
        "chrA\tsynthetic\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"OTG0019\"; gene_name \
         \"ISO1\"; gene_biotype \"protein_coding\"; transcript_id \"{id}\"; \
         transcript_biotype \"protein_coding\";\n"
    )
}

fn append_gtf(dir: &Path, lines: &str) {
    let gtf = dir.join("ref/offt.gtf");
    let mut text = read(&gtf);
    if !text.ends_with('\n') {
        text.push('\n');
    }
    text.push_str(lines);
    std::fs::write(&gtf, text).unwrap();
}

const HEAD: &str = r#"protocol jx "junction positions"
reference offt
targets {
  transcript ISO1_long = "ISO1-201" of ISO1 with label long
  transcript ISO1_short = "ISO1-202" of ISO1 with label short
}
table label(tag: seq) {
  long = ["ACGTACGTAC"]
  short = ["TTGGCCAATT"]
}
"#;

/// Use 1: the boundary between two parts lies on a junction. The rows are those a position
/// written by hand gives.
#[test]
fn a_part_boundary_is_put_on_a_junction() {
    let dir = scratch("boundary");
    let by_junction = format!(
        "{HEAD}site = windows(mrna(), length: 36 nt, parts: [up 16 nt, down 20 nt])
oligo padlock = rc(site.up) + label.tag + rc(site.down)
measure nick = end(site.up)
measure to_junction = junction_distance(site.up)
require to_junction == 0 nt
emit padlock
"
    );
    let ran = design(&dir, &by_junction);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let found: Vec<(String, i64, i64)> = column(&rows, "target")
        .into_iter()
        .zip(numbers(&rows, "nick"))
        .zip(numbers(&rows, "start"))
        .map(|((t, n), s)| (t, n, s))
        .collect();
    // One window per junction: the 16-nt part ends on the last base before it.
    assert_eq!(
        found,
        vec![
            ("ISO1_long".to_string(), 300, 285),
            ("ISO1_long".to_string(), 500, 485),
            ("ISO1_short".to_string(), 300, 285),
        ]
    );
    assert!(numbers(&rows, "to_junction").iter().all(|d| *d == 0));
    let padlocks = column(&rows, "padlock");

    // The same design with the positions computed outside the compiler.
    let by_hand = format!(
        "{}site = windows(mrna(), length: 36 nt, parts: [up 16 nt, down 20 nt])
oligo padlock = rc(site.up) + label.tag + rc(site.down)
measure nick = end(site.up)
require nick == label.first or nick == label.second
emit padlock
",
        HEAD.replace(
            "table label(tag: seq)",
            "table label(tag: seq, first: nt, second: nt)"
        )
        .replace("[\"ACGTACGTAC\"]", "[\"ACGTACGTAC\", 300, 500]")
        .replace("[\"TTGGCCAATT\"]", "[\"TTGGCCAATT\", 300, 300]")
    );
    std::fs::write(dir.join("hand.upl"), by_hand).unwrap();
    let ran = run_in(&dir, &["run", "hand.upl", "-o", "hand"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let hand = table(&dir.join("hand/jx_probes.tsv"));
    assert_eq!(column(&hand, "padlock"), padlocks);
    assert_eq!(column(&hand, "target"), column(&rows, "target"));

    // "Within 2 nt of a junction": five boundaries per junction.
    let near = by_junction.replace("to_junction == 0 nt", "to_junction <= 2 nt");
    let ran = design(&dir, &near);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    assert_eq!(rows.len() - 1, 15);
    assert_eq!(
        numbers(&rows, "nick")[..5],
        [298, 299, 300, 301, 302],
        "{rows:?}"
    );
}

/// Both measurements for every window of both targets, against the definition.
#[test]
fn the_values_follow_the_definition_for_every_window() {
    let dir = scratch("values");
    let protocol = format!(
        "{HEAD}site = windows(mrna(), length: 30 nt .. 31 nt, parts: [left 12 nt, gap 0 nt .. 3 nt, right 16 nt .. 18 nt])
oligo probe = rc(site) + label.tag
measure first = start(site.gap)
measure last = end(site.gap)
measure site_over = junction_overhang(site)
measure left_over = junction_overhang(site.left)
measure gap_over = junction_overhang(site.gap)
measure site_to = junction_distance(site)
measure gap_to = junction_distance(site.gap)
emit probe
"
    );
    let ran = design(&dir, &protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    let get = |name: &str| numbers(&rows, name);
    let (start, end, first, last) = (get("start"), get("end"), get("first"), get("last"));
    let (site_over, left_over, gap_over) = (get("site_over"), get("left_over"), get("gap_over"));
    let (site_to, gap_to) = (get("site_to"), get("gap_to"));
    assert!(targets.len() > 3000, "{}", targets.len());
    let overhang = |junctions: &[i64], a: i64, b: i64| {
        junctions
            .iter()
            .filter(|p| a <= **p && **p < b)
            .map(|p| (p - a + 1).min(b - p))
            .max()
            .unwrap_or(0)
    };
    let distance =
        |junctions: &[i64], b: i64| junctions.iter().map(|p| (p - b).abs()).min().unwrap();
    let mut empty_gaps = 0;
    for i in 0..targets.len() {
        let junctions: &[i64] = if targets[i] == "ISO1_long" {
            &[300, 500]
        } else {
            &[300]
        };
        let (a, b) = (start[i], end[i]);
        assert_eq!(site_over[i], overhang(junctions, a, b), "row {i}");
        assert_eq!(left_over[i], overhang(junctions, a, a + 11), "row {i}");
        // An empty part ends one base before it starts: its boundary is where it stands.
        empty_gaps += usize::from(last[i] == first[i] - 1);
        assert_eq!(
            gap_over[i],
            overhang(junctions, first[i], last[i]),
            "row {i}"
        );
        assert_eq!(site_to[i], distance(junctions, b), "row {i}");
        assert_eq!(gap_to[i], distance(junctions, last[i]), "row {i}");
    }
    assert!(empty_gaps > 0);
}

/// Use 2: a window spans a junction with a minimum on each side; and the opposite, windows
/// that keep off the junctions.
#[test]
fn a_window_spans_a_junction_with_a_minimum_overhang() {
    let dir = scratch("span");
    let protocol = format!(
        "{HEAD}site = windows(mrna(), length: 30 nt, parts: [left 14 nt, gap 2 nt, right 14 nt])
oligo probe = rc(site.left) + label.tag + rc(site.right)
measure across = junction_overhang(site)
measure left_on = junction_overhang(site.left)
measure right_on = junction_overhang(site.right)
require across >= 10 nt
emit probe
"
    );
    let ran = design(&dir, &protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    let count = |name: &str| targets.iter().filter(|t| *t == name).count();
    // Starts 281 .. 291 around each junction: 10 to 20 nt on the 5' side.
    assert_eq!((count("ISO1_long"), count("ISO1_short")), (22, 11));
    assert_eq!(
        numbers(&rows, "start")[..11],
        (281..=291).collect::<Vec<_>>()[..]
    );
    assert!(numbers(&rows, "across")
        .iter()
        .all(|v| (10..=15).contains(v)));

    // A split pair around the junction, each half on one exon: the junction is in the gap
    // or at one of its edges.
    let halves = protocol.replace(
        "require across >= 10 nt",
        "require across >= 10 nt\nrequire left_on == 0 nt and right_on == 0 nt",
    );
    let ran = design(&dir, &halves);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    assert_eq!(
        numbers(&rows, "start"),
        [285, 286, 287, 485, 486, 487, 285, 286, 287]
    );

    // No junction inside the window: 29 starts per junction are lost.
    let off = protocol.replace("require across >= 10 nt", "require across == 0 nt");
    let ran = design(&dir, &off);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    let count = |name: &str| targets.iter().filter(|t| *t == name).count();
    assert_eq!(
        (count("ISO1_long"), count("ISO1_short")),
        (871 - 2 * 29, 671 - 29)
    );
}

/// The junctions of a set as the lock file records them.
fn recorded(lock: &Value, filter: &str, target: &str) -> Vec<String> {
    lock["reference"]["junctions"][filter][target]
        .as_array()
        .unwrap_or_else(|| panic!("no junctions `{filter}` of `{target}` in {lock:#}"))
        .iter()
        .map(|v| v.as_str().unwrap().to_string())
        .collect()
}

/// Use 3: which junctions count. A junction is the same when donor and acceptor are the
/// same; one shared side is not enough.
#[test]
fn absent_from_selects_the_junctions_another_transcript_does_not_have() {
    let dir = scratch("absent");
    // Both isoforms get a common first exon (a junction they share), and a third
    // transcript, not a target, has the first two exons of ISO1-201.
    append_gtf(
        &dir,
        &[
            exon("ISO1-201", 37801, 37900),
            exon("ISO1-202", 37801, 37900),
            exon("ISO1-203", 38001, 38300),
            exon("ISO1-203", 38501, 38700),
        ]
        .concat(),
    );
    let protocol = format!(
        "{HEAD}site = windows(mrna(), length: 36 nt, parts: [up 16 nt, down 20 nt])
oligo padlock = rc(site.up) + label.tag + rc(site.down)
measure nick = end(site.up)
measure any = junction_distance(site.up)
measure own = junction_distance(site.up, absent_from: sibling_targets())
measure unique = junction_distance(site.up, absent_from: sibling_transcripts())
measure named = junction_distance(site.up, absent_from: [transcript(\"ISO1-203\", of: ISO1), transcript(\"ISO1-202\", of: ISO1)])
measure spans = junction_overhang(site, absent_from: sibling_transcripts())
require own == 0 nt
emit padlock
"
    );
    let ran = design(&dir, &protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let lock = lock(&dir, "out", "jx");
    let shared = "100:chrA:37900|38001(+)";
    let (into, out_of, skip) = (
        "400:chrA:38300|38501(+)",
        "600:chrA:38700|38901(+)",
        "400:chrA:38300|38901(+)",
    );
    assert_eq!(recorded(&lock, "all", "ISO1_long"), [shared, into, out_of]);
    assert_eq!(recorded(&lock, "all", "ISO1_short"), [shared, skip]);
    // Against the other target: the common junction is left out. The junction into the
    // included exon shares its donor with the skipping junction and still counts, as does
    // the one out of it, which shares the acceptor.
    assert_eq!(
        recorded(&lock, "sibling_targets()", "ISO1_long"),
        [into, out_of]
    );
    assert_eq!(recorded(&lock, "sibling_targets()", "ISO1_short"), [skip]);
    // Against every other transcript of the gene: ISO1-203 also has the first of them.
    assert_eq!(
        recorded(&lock, "sibling_transcripts()", "ISO1_long"),
        [out_of]
    );
    assert_eq!(
        recorded(&lock, "sibling_transcripts()", "ISO1_short"),
        [skip]
    );
    // Named transcripts; a target's own transcript is never subtracted from it.
    let named = "transcript(\"ISO1-203\", of: ISO1), transcript(\"ISO1-202\", of: ISO1)";
    assert_eq!(recorded(&lock, named, "ISO1_long"), [out_of]);
    assert_eq!(recorded(&lock, named, "ISO1_short"), [shared, skip]);

    let rows = table(&dir.join("out/jx_probes.tsv"));
    let found: Vec<(String, i64)> = column(&rows, "target")
        .into_iter()
        .zip(numbers(&rows, "nick"))
        .collect();
    assert_eq!(
        found,
        vec![
            ("ISO1_long".to_string(), 400),
            ("ISO1_long".to_string(), 600),
            ("ISO1_short".to_string(), 400),
        ]
    );
    assert_eq!(numbers(&rows, "any"), [0, 0, 0]);
    assert_eq!(numbers(&rows, "unique"), [200, 0, 0]);
    assert_eq!(numbers(&rows, "named"), [200, 0, 0]);
    assert_eq!(numbers(&rows, "spans"), [0, 16, 16]);
}

/// A gene target with one chosen transcript, on the minus strand, and the CDS source.
#[test]
fn gene_targets_with_one_transcript_and_the_cds_source_have_junctions() {
    let dir = scratch("gene");
    let protocol = r#"protocol jx "junctions of gene targets"
reference offt
targets {
  gene PARA2
  gene PARA1
}
site = windows(cds(transcripts: canonical), length: 30 nt)
oligo probe = rc(site)
measure across = junction_overhang(site)
require across >= 15 nt
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let lock = lock(&dir, "out", "jx");
    // CDS segments of 270, 400 and 470 nt; donor and acceptor in transcript order.
    assert_eq!(
        recorded(&lock, "all", "PARA2"),
        ["270:chrB:3301|3100(-)", "670:chrB:2701|2500(-)"]
    );
    assert_eq!(
        recorded(&lock, "all", "PARA1"),
        ["270:chrA:2300|2501(+)", "670:chrA:2900|3101(+)"]
    );
    let rows = table(&dir.join("out/jx_probes.tsv"));
    assert_eq!(numbers(&rows, "start"), [256, 656, 256, 656]);
    assert_eq!(
        column(&rows, "segment")[0],
        "chrB:3301-3570(-);chrB:2701-3100(-)"
    );
}

fn stopped(dir: &Path, protocol: &str, code: &str, parts: &[&str]) {
    let ran = design(dir, protocol);
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr.contains(&format!("error[{code}]")),
        "{code}:\n{}",
        ran.stderr
    );
    for part in parts {
        assert!(ran.stderr.contains(part), "{part}:\n{}", ran.stderr);
    }
    assert!(!dir.join("out/jx_probes.tsv").exists());
}

const SIMPLE: &str = "site = windows(mrna(), length: 30 nt)
oligo probe = rc(site) + label.tag
measure d = junction_distance(site)
require d <= 5 nt
emit probe
";

/// What only the annotation can say: `E0613`, `E0614`, `E0620`, `E0621`, `W0606`.
#[test]
fn binding_reports_targets_and_references_without_usable_junctions() {
    // A reference without any intron, as `genome add --transcriptome` registers: an error,
    // not an empty table.
    let dir = scratch("flat");
    let gtf = dir.join("ref/offt.gtf");
    let single: String = read(&gtf)
        .lines()
        .filter(|l| {
            ["\"REP3\"", "\"PSEUDO1\"", "\"LNCCOPY\""]
                .iter()
                .any(|g| l.contains(g))
        })
        .map(|l| format!("{l}\n"))
        .collect();
    std::fs::write(&gtf, single).unwrap();
    let flat = r#"protocol jx "no introns"
reference offt
targets {
  transcript rep = "REP3-201" of REP3
}
site = windows(mrna(), length: 30 nt)
oligo probe = rc(site)
measure across = junction_overhang(site)
require across == 0 nt
emit probe
"#;
    stopped(
        &dir,
        flat,
        "E0614",
        &[
            "`across` needs exon-exon junctions",
            "every one of its 3 transcripts is a single exon",
            "transcriptome FASTA",
        ],
    );

    // A gene target for which `canonical` finds two transcripts.
    let dir = scratch("several");
    let gtf = dir.join("ref/offt.gtf");
    let text = read(&gtf).replace(
        "transcript_id \"ISO1-202\"; transcript_biotype \"protein_coding\";",
        "transcript_id \"ISO1-202\"; transcript_biotype \"protein_coding\"; tag \"Ensembl_canonical\";",
    );
    std::fs::write(&gtf, text).unwrap();
    let several = r#"protocol jx "two canonical transcripts"
reference offt
targets {
  gene ISO1
}
site = windows(mrna(transcripts: canonical), length: 30 nt)
oligo probe = rc(site)
measure d = junction_distance(site)
require d == 0 nt
emit probe
"#;
    stopped(
        &dir,
        several,
        "E0613",
        &[
            "`d` needs one transcript per target",
            "gene `ISO1`",
            "ISO1-201",
            "ISO1-202",
        ],
    );

    // A transcript of `absent_from` that the annotation does not have, or has under
    // another gene.
    let dir = scratch("named");
    let unknown = format!(
        "{HEAD}{}",
        SIMPLE.replace(
            "junction_distance(site)",
            "junction_distance(site, absent_from: transcript(\"ISO1-209\", of: ISO1))"
        )
    );
    stopped(
        &dir,
        &unknown,
        "E0620",
        &[
            "`absent_from` of `d`",
            "transcript `ISO1-209` is not in the annotation",
        ],
    );
    let other_gene = unknown.replace("\"ISO1-209\", of: ISO1", "\"PARA1-201\", of: ISO1");
    stopped(&dir, &other_gene, "E0621", &["belongs to gene `PARA1`"]);

    // A single-exon transcript, and a transcript all of whose junctions another transcript
    // has: not errors. The run says which targets have no junction that counts.
    let dir = scratch("none");
    append_gtf(
        &dir,
        &[
            exon("ISO1-204", 38001, 38300),
            exon("ISO1-204", 38501, 38700),
            exon("ISO1-204", 38901, 39200),
        ]
        .concat(),
    );
    let protocol = r#"protocol jx "targets without a junction that counts"
reference offt
targets {
  transcript rep = "REP3-201" of REP3
  transcript long = "ISO1-201" of ISO1
  transcript short = "ISO1-202" of ISO1
}
site = windows(mrna(), length: 30 nt)
oligo probe = rc(site)
measure d = junction_distance(site, absent_from: sibling_transcripts())
measure across = junction_overhang(site, absent_from: sibling_transcripts())
measure plain = junction_overhang(site)
require d <= 5 nt
emit probe
"#;
    let ran = design(&dir, protocol);
    assert!(ran.code == 0 || ran.code == 3, "{}", ran.stderr);
    // A warning, as every `W` code is printed (`diagnostics.md`); for `sibling_transcripts()`
    // it says how many transcripts the junctions were compared with and that no specific
    // junction is the usual result, not a failure.
    for part in [
        "warning[W0606]: target `rep`: transcript `REP3-201` has no exon-exon junction",
        "warning[W0606]: target `long`: each of the 2 junction(s) of transcript `ISO1-201` is \
         also a junction of one of the 2 transcript(s) `absent_from` names (every other \
         transcript annotated for `ISO1`), so none is specific to it; this is usual for a \
         canonical transcript: to tell particular isoforms apart, name them \
         (`sibling_targets()` or `transcript(\"ID\", of: ISO1)`)",
        "`junction_distance` is undefined",
    ] {
        assert!(ran.stderr.contains(part), "{part}:\n{}", ran.stderr);
    }
    assert!(!ran.stderr.contains("target `short`"), "{}", ran.stderr);
    assert!(!ran.stderr.contains("note[W0606]"), "{}", ran.stderr);
    // The specification calls it what the run prints.
    for (file, text) in [
        (
            "upl.md",
            "with one warning per target and setting (`W0606`)",
        ),
        (
            "diagnostics.md",
            "One warning per target and `absent_from` setting",
        ),
    ] {
        let spec = read(&here().join("../../spec").join(file));
        assert!(spec.contains(text), "spec/{file}: {text}");
        for line in spec.lines().filter(|l| l.contains("`W0606`")) {
            assert!(
                !line.contains("one note") && !line.contains("One note"),
                "{line}"
            );
        }
    }
    // spec 9.2 states what is done with annotation gaps of a few bases, with the default
    // the compiler applies.
    let spec = read(&here().join("../../spec/upl.md"));
    assert!(
        spec.contains("**Minimum intron length.**")
            && spec.contains(&format!(
                "{} nt\nunless the `reference` declaration states another value",
                upl_check::builtins::DEFAULT_MIN_INTRON
            )),
        "spec/upl.md 9.2"
    );
    // Undefined fails the requirement: only the target with a junction has rows.
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    assert!(targets.iter().all(|t| t == "short"), "{targets:?}");
    assert_eq!(targets.len(), 11);
    let lock = lock(&dir, "out", "jx");
    assert_eq!(
        lock["reference"]["junctions"]["sibling_transcripts()"],
        json!({"rep": [], "long": [], "short": ["300:chrA:38300|38901(+)"]})
    );

    // Without the requirement the undefined value is an empty cell and the overhang is 0.
    let kept = protocol.replace("require d <= 5 nt\n", "");
    let ran = design(&dir, &kept);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    let (d, across, plain) = (
        column(&rows, "d"),
        column(&rows, "across"),
        numbers(&rows, "plain"),
    );
    let mut crossing = 0;
    for i in 0..targets.len() {
        if targets[i] != "short" {
            assert_eq!((d[i].as_str(), across[i].as_str()), ("", "0"), "row {i}");
        }
        crossing += usize::from(targets[i] == "long" && plain[i] > 0);
    }
    assert_eq!(crossing, 58);
}

/// `--locked` holds a run to the junctions that counted: a change of a transcript that is
/// not a target, and of the chosen transcript of a gene target, are both found.
#[test]
fn a_locked_run_detects_a_change_of_the_junctions_used() {
    let dir = scratch("lock");
    append_gtf(
        &dir,
        &[
            exon("ISO1-203", 38001, 38300),
            exon("ISO1-203", 38501, 38700),
        ]
        .concat(),
    );
    let protocol = r#"protocol jx "locked junctions"
reference offt
targets {
  transcript long = "ISO1-201" of ISO1
  gene PARA2
}
site = windows(mrna(transcripts: canonical), length: 30 nt)
oligo probe = rc(site)
measure d = junction_distance(site, absent_from: sibling_transcripts())
require d == 0 nt
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let written = lock(&dir, "out", "jx");
    assert_eq!(
        written["reference"]["junctions"],
        json!({"sibling_transcripts()": {
            "long": ["500:chrA:38700|38901(+)"],
            "PARA2": ["300:chrB:3301|3100(-)", "700:chrB:2701|2500(-)"],
        }})
    );
    // A gene target records its ids only: the junctions are what holds it to its exons.
    assert_eq!(
        written["reference"]["transcripts"]["PARA2"],
        json!({"selection": "canonical", "chosen_by": "Ensembl_canonical", "ids": ["PARA2-201"]})
    );
    // No gap was left out and the protocol states no `min_intron`: the lock has neither
    // key, as before the setting existed.
    assert!(written["reference"].get("min_intron").is_none());
    assert!(written["reference"].get("excluded_gaps").is_none());
    let table_before = read(&dir.join("out/jx_probes.tsv"));
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.stderr);

    let gtf = dir.join("ref/offt.gtf");
    let original = read(&gtf);
    let locked = |text: &str| {
        assert_ne!(text, original);
        std::fs::write(&gtf, text).unwrap();
        let ran = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
        std::fs::write(&gtf, &original).unwrap();
        ran
    };
    let moved = |id: &str, from: &str, to: &str| -> String {
        original
            .lines()
            .map(|line| {
                if line.contains(&format!("transcript_id \"{id}\"")) && line.contains("\texon\t") {
                    line.replace(from, to) + "\n"
                } else {
                    line.to_string() + "\n"
                }
            })
            .collect()
    };

    // ISO1-203 is no target. Its second exon moves: the first junction of ISO1-201 is no
    // longer shared and counts.
    let ran = locked(&moved("ISO1-203", "\t38501\t", "\t38511\t"));
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    for what in [
        "lock: reference.gtf.sha256",
        "lock: reference.junctions.sibling_transcripts().long: locked [\"500:chrA:38700|38901(+)\"], current [\"300:chrA:38300|38501(+)\",\"500:chrA:38700|38901(+)\"]",
        "nothing was run",
    ] {
        assert!(ran.stderr.contains(what), "{what}:\n{}", ran.stderr);
    }
    // The targeted transcript itself did not change, and nor did PARA2.
    assert!(
        !ran.stderr.contains("reference.transcripts"),
        "{}",
        ran.stderr
    );
    assert!(!ran.stderr.contains("PARA2"), "{}", ran.stderr);

    // An exon of the transcript chosen for the gene target ends elsewhere.
    let ran = locked(&moved("PARA2-201", "\t2701\t", "\t2711\t"));
    assert_eq!(ran.code, 1, "{}", ran.stderr);
    assert!(
        ran.stderr
            .contains("lock: reference.junctions.sibling_transcripts().PARA2"),
        "{}",
        ran.stderr
    );
    assert!(
        !ran.stderr.contains("junctions.sibling_transcripts().long"),
        "{}",
        ran.stderr
    );
    // Nothing was written.
    assert_eq!(read(&dir.join("out/jx_probes.tsv")), table_before);

    // A protocol without a junction measurement records none.
    let plain = protocol
        .replace(
            "measure d = junction_distance(site, absent_from: sibling_transcripts())\n",
            "",
        )
        .replace("require d == 0 nt\n", "");
    std::fs::write(dir.join("plain.upl"), plain).unwrap();
    let ran = run_in(&dir, &["run", "plain.upl", "-o", "plain"]);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(lock(&dir, "plain", "jx")["reference"]
        .get("junctions")
        .is_none());
}

/// `examples/isoform_padlock.upl` on the fixture: the junction requirement gives the
/// padlocks that the hand-computed positions of its earlier form gave.
#[test]
fn the_isoform_padlock_example_gives_the_probes_of_its_hand_computed_form() {
    let dir = scratch("example");
    let example = read(&here().join("../../examples/isoform_padlock.upl"));
    let swap = |text: &str, pairs: &[(&str, &str)]| -> String {
        let mut out = text.to_string();
        for (from, to) in pairs {
            assert!(out.contains(from), "`{from}` is not in the example");
            out = out.replace(from, to);
        }
        out
    };
    // The analogue on the fixture: ISO1-201 includes the exon that ISO1-202 skips.
    let on_fixture = swap(
        &example,
        &[
            ("reference hg38", "reference offt"),
            ("\"ENST00000356142\" of RAC1", "\"ISO1-201\" of ISO1"),
            ("\"ENST00000348035\" of RAC1", "\"ISO1-202\" of ISO1"),
        ],
    );
    // The plan: the junction measurement is cheap and its filter stands before the search
    // of the transcriptome.
    std::fs::write(dir.join("p.upl"), &on_fixture).unwrap();
    let planned = run_in(&dir, &["plan", "p.upl"]);
    assert_eq!(planned.code, 0, "{}", planned.stderr);
    let line = |what: &str| {
        planned
            .stdout
            .lines()
            .position(|l| l.contains(what))
            .unwrap_or_else(|| panic!("no `{what}` in:\n{}", planned.stdout))
    };
    let measured = line("to_junction: length = junction_distance(site.up, absent_from: sibling_targets())  [cheap; native;");
    assert_eq!(measured, line("extract") + 1, "{}", planned.stdout);
    assert_eq!(line("filter   to_junction == 0 nt"), measured + 1);
    assert!(line("mapped_genes(") > measured + 1, "{}", planned.stdout);

    let ran = design(&dir, &on_fixture);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let rows = table(&dir.join("out/isoform_padlock_probes.tsv"));
    assert_eq!(column(&rows, "target"), ["RAC1_incl", "RAC1_skip"]);
    assert_eq!(numbers(&rows, "to_junction"), [0, 0]);
    let (padlocks, nicks) = (column(&rows, "padlock"), numbers(&rows, "nick"));
    assert_eq!(nicks[1], 300);
    assert!(nicks[0] == 300 || nicks[0] == 500, "{nicks:?}");

    // The earlier form: the position of the nick as a table column, one per target.
    let by_hand = |incl: i64| {
        swap(
            &on_fixture,
            &[
                ("table junction(id: seq)", "table junction(nick: nt, id: seq)"),
                ("incl = [", &format!("incl = [{incl}, ")),
                ("skip = [", "skip = [300, "),
                (
                    "measure to_junction = junction_distance(site.up, absent_from: sibling_targets())\n",
                    "",
                ),
                ("require to_junction == 0 nt", "require nick == junction.nick"),
                ("[nick, to_junction, ", "[nick, "),
            ],
        )
    };
    let mut spreads = Vec::new();
    for incl in [300, 500] {
        std::fs::write(dir.join("hand.upl"), by_hand(incl)).unwrap();
        let ran = run_in(&dir, &["run", "hand.upl", "-o", "hand"]);
        assert_eq!(ran.code, 0, "{}", ran.stderr);
        let hand = table(&dir.join("hand/isoform_padlock_probes.tsv"));
        assert_eq!(numbers(&hand, "nick"), [incl, 300]);
        // The skipping isoform has one junction: the same padlock either way.
        assert_eq!(column(&hand, "padlock")[1], padlocks[1]);
        if incl == nicks[0] {
            assert_eq!(column(&hand, "padlock"), padlocks);
        }
        let spread: f64 = column(&hand, "arm_tm_spread")[0].parse().unwrap();
        spreads.push((spread, incl));
    }
    // Of the two junctions of the including isoform the example keeps the one `take_best`
    // ranks first.
    let best = spreads
        .iter()
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|s| s.1);
    assert_eq!(best, Some(nicks[0]), "{spreads:?}");
}

/// A gap between two exons shorter than the minimum intron length is not a junction
/// (`upl.md` 9.2, "Minimum intron length"): by default 20 nt, so the one-base gap of the
/// fixture is left out, reported once (`W0607`) and recorded in the lock; the windows are
/// cut as before. `min_intron: 1 nt` counts it. Exons that abut never have a junction.
#[test]
fn a_gap_shorter_than_the_minimum_intron_is_not_a_junction() {
    let dir = scratch("tiny");
    append_gtf(
        &dir,
        &[
            // One base (38301) left out, then an exon that abuts the next.
            exon("ISO1-205", 38001, 38300),
            exon("ISO1-205", 38302, 38500),
            exon("ISO1-205", 38501, 38700),
            // The same gap, then the intron of ISO1-201 (200 nt).
            exon("ISO1-206", 38001, 38300),
            exon("ISO1-206", 38302, 38700),
            exon("ISO1-206", 38901, 39300),
        ]
        .concat(),
    );
    let protocol = r#"protocol jx "a one-base gap"
reference offt
targets {
  transcript tiny = "ISO1-205" of ISO1
  transcript mixed = "ISO1-206" of ISO1
  transcript long = "ISO1-201" of ISO1
}
site = windows(mrna(), length: 30 nt)
oligo probe = rc(site)
measure d = junction_distance(site)
measure across = junction_overhang(site)
measure specific = junction_overhang(site, absent_from: sibling_targets())
require across == 0 nt
emit probe
"#;
    let ran = design(&dir, protocol);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    // One warning for the run, with both targets and no other.
    assert_eq!(ran.stderr.matches("W0607").count(), 1, "{}", ran.stderr);
    for what in [
        "shorter than `min_intron` (20 nt, the default) are not counted as junctions",
        "target `tiny`: after base 300 (chrA:38300|38302(+), 1 nt)",
        "target `mixed`: after base 300 (chrA:38300|38302(+), 1 nt)",
        "reference offt(min_intron: 1 nt)",
    ] {
        assert!(ran.stderr.contains(what), "{what}:\n{}", ran.stderr);
    }
    assert!(
        !ran.stderr.contains("target `long`: after"),
        "{}",
        ran.stderr
    );
    // `tiny` has no junction left, under either setting: one `W0606` each, which says why
    // (the third is `mixed` under `sibling_targets()`: its one junction is shared).
    assert_eq!(ran.stderr.matches("W0606").count(), 3, "{}", ran.stderr);
    assert!(
        ran.stderr.contains(
            "target `tiny`: transcript `ISO1-205` has no exon-exon junction in the sequence \
             the windows are cut from: the 1 gap(s) between its segments are shorter than \
             `min_intron` (20 nt)"
        ),
        "{}",
        ran.stderr
    );
    let written = lock(&dir, "out", "jx");
    assert_eq!(
        written["reference"]["junctions"]["all"],
        json!({
            "tiny": [],
            "mixed": ["699:chrA:38700|38901(+)"],
            "long": ["300:chrA:38300|38501(+)", "500:chrA:38700|38901(+)"],
        })
    );
    // The gap is no junction of `mixed`, so nothing of it is "absent from" anything; its
    // one junction is also a junction of `long`.
    assert_eq!(
        written["reference"]["junctions"]["sibling_targets()"],
        json!({
            "tiny": [],
            "mixed": [],
            "long": ["300:chrA:38300|38501(+)"],
        })
    );
    assert_eq!(written["reference"]["min_intron"], json!(20));
    assert_eq!(
        written["reference"]["excluded_gaps"],
        json!({
            "tiny": ["300:chrA:38300|38302(+)"],
            "mixed": ["300:chrA:38300|38302(+)"],
        })
    );
    // Window generation is unchanged: every window of `tiny` (699 nt: 670 windows) is
    // there, those across the gap included, and they lie "within one exon".
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let targets = column(&rows, "target");
    let starts = numbers(&rows, "start");
    let tiny: Vec<i64> = targets
        .iter()
        .zip(&starts)
        .filter(|(t, _)| *t == "tiny")
        .map(|(_, s)| *s)
        .collect();
    assert_eq!(tiny, (1..=670).collect::<Vec<i64>>());
    // `mixed`: the windows across base 699|700 are gone, those across the gap are kept, and
    // the distance is measured to the junction that is left.
    let d = column(&rows, "d");
    let mixed: Vec<(i64, &str)> = targets
        .iter()
        .zip(starts.iter().zip(&d))
        .filter(|(t, _)| *t == "mixed")
        .map(|(_, (s, d))| (*s, d.as_str()))
        .collect();
    assert!(mixed.contains(&(271, "399")), "{mixed:?}"); // ends on base 300, the gap
    assert!(mixed.contains(&(285, "385")), "{mixed:?}"); // across the gap
    assert!(mixed.contains(&(670, "0")), "{mixed:?}"); // ends on base 699
    assert!(!mixed.iter().any(|(s, _)| (671..=699).contains(s)));
    // A locked run agrees with the lock it wrote.
    let again = run_in(&dir, &["run", "p.upl", "-o", "out", "--locked"]);
    assert_eq!(again.code, 0, "{}", again.stderr);

    // Stated: `1 nt` counts every gap, as before the setting existed. No warning, the
    // value in the lock, no list of gaps.
    let every = protocol
        .replace("reference offt\n", "reference offt(min_intron: 1 nt)\n")
        .replace("require across == 0 nt", "require across >= 10 nt");
    let ran = design(&dir, &every);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(!ran.stderr.contains("W0607"), "{}", ran.stderr);
    assert!(!ran.stderr.contains("W0016"), "{}", ran.stderr);
    let written = lock(&dir, "out", "jx");
    assert_eq!(
        written["reference"]["junctions"]["all"]["tiny"],
        json!(["300:chrA:38300|38302(+)"])
    );
    assert_eq!(written["reference"]["min_intron"], json!(1));
    assert!(written["reference"].get("excluded_gaps").is_none());
    // Windows of `tiny` with 10 to 20 nt on each side of the gap: 11 of them.
    let rows = table(&dir.join("out/jx_probes.tsv"));
    let tiny = column(&rows, "target")
        .iter()
        .filter(|t| *t == "tiny")
        .count();
    assert_eq!(tiny, 11);

    // Stated at the default: the same junctions as unstated, and the value is in the lock
    // although it is the default. A larger value leaves out the 200-nt intron too.
    let stated = protocol.replace("reference offt\n", "reference offt(min_intron: 20 nt)\n");
    let ran = design(&dir, &stated);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    assert!(
        ran.stderr.contains("shorter than `min_intron` (20 nt) are"),
        "{}",
        ran.stderr
    );
    let large = protocol.replace("reference offt\n", "reference offt(min_intron: 201 nt)\n");
    let ran = design(&dir, &large);
    assert_eq!(ran.code, 0, "{}", ran.stderr);
    let written = lock(&dir, "out", "jx");
    assert_eq!(written["reference"]["min_intron"], json!(201));
    assert_eq!(
        written["reference"]["excluded_gaps"]["long"],
        json!(["300:chrA:38300|38501(+)", "500:chrA:38700|38901(+)"])
    );

    // `explain` shows the value and where it comes from; `fmt` keeps the argument.
    let shown = |text: &str| -> Value {
        std::fs::write(dir.join("e.upl"), text).unwrap();
        let ran = run_in(&dir, &["explain", "e.upl", "--json"]);
        assert_eq!(ran.code, 0, "{}", ran.stderr);
        serde_json::from_str(&ran.stdout).unwrap()
    };
    assert_eq!(
        shown(protocol)["reference"]["min_intron"],
        json!({"nt": 20, "defaulted": true})
    );
    let explained = shown(&every);
    assert_eq!(
        explained["reference"]["min_intron"],
        json!({"nt": 1, "defaulted": false})
    );
    let fact = explained["after_binding"]
        .as_array()
        .unwrap()
        .iter()
        .find(|f| f["fact"] == "exon_junctions")
        .unwrap_or_else(|| panic!("{explained}"));
    assert!(
        fact["text"]
            .as_str()
            .unwrap()
            .contains("shorter than `min_intron` (1 nt) is not a junction"),
        "{fact}"
    );
    let text = run_in(&dir, &["explain", "p.upl"]);
    assert!(
        text.stdout.contains("reference offt(min_intron: 201 nt)\n"),
        "{}",
        text.stdout
    );
    std::fs::write(dir.join("p.upl"), protocol).unwrap();
    let text = run_in(&dir, &["explain", "p.upl"]);
    assert!(
        text.stdout
            .contains("reference offt\n    min_intron: 20 nt    [default; nt]\n"),
        "{}",
        text.stdout
    );
    std::fs::write(dir.join("f.upl"), &every).unwrap();
    let formatted = run_in(&dir, &["fmt", "f.upl"]);
    assert_eq!(formatted.code, 0, "{}", formatted.stderr);
    assert!(
        (formatted.stdout.clone() + &read(&dir.join("f.upl")))
            .contains("reference offt(min_intron: 1 nt)\n"),
        "{}",
        formatted.stdout
    );
    // A protocol without a junction measurement and without the argument shows nothing.
    let plain = protocol
        .lines()
        .filter(|l| !l.contains("junction_") && !l.starts_with("require"))
        .collect::<Vec<_>>()
        .join("\n");
    assert!(shown(&plain)["reference"].get("min_intron").is_none());
}
