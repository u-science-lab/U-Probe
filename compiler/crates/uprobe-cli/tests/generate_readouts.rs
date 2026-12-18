//! `uprobe-upl generate-readouts` (`spec/encoding.md` 4.6, 11) and `migrate --codebook`.

use std::path::PathBuf;
use std::process::{Command, Output};
use upl_code::orthogonal::overlaps;

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_uprobe-upl"))
        .args(args)
        .output()
        .expect("run uprobe-upl")
}

fn stdout(o: &Output) -> String {
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    String::from_utf8(o.stdout.clone()).unwrap()
}

fn scratch(name: &str, text: &str) -> String {
    let dir = std::env::temp_dir().join(format!("uprobe-generate-readouts-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path.display().to_string()
}

/// The sequences of the TSV output.
fn tsv(out: &str) -> Vec<String> {
    let mut lines = out.lines();
    assert_eq!(lines.next(), Some("name\tsequence"));
    lines
        .enumerate()
        .map(|(i, l)| {
            let (name, seq) = l.split_once('\t').unwrap();
            assert_eq!(name, format!("R{}", i + 1));
            seq.to_string()
        })
        .collect()
}

/// The `k` of the `from` of the UPL output.
fn k_of(upl: &str) -> usize {
    let at = upl.rfind("(k = ").expect("k in from");
    upl[at + 5..].split(')').next().unwrap().parse().unwrap()
}

fn orthogonal(seqs: &[String], k: usize) {
    let bytes: Vec<&[u8]> = seqs.iter().map(|s| s.as_bytes()).collect();
    let found = overlaps(&bytes, k);
    assert!(found.is_empty(), "shared runs of {k} nt: {found:?}");
}

fn gc(s: &str) -> usize {
    s.bytes().filter(|b| matches!(b, b'G' | b'C')).count()
}

#[test]
fn deterministic_for_a_seed_and_orthogonal() {
    let args = [
        "generate-readouts",
        "--count",
        "12",
        "--length",
        "20",
        "--alphabet",
        "ACT",
        "--seed",
        "7",
    ];
    let a = stdout(&run(&args));
    let b = stdout(&run(&args));
    assert_eq!(a, b);
    let mut other = args;
    other[8] = "8";
    assert_ne!(a, stdout(&run(&other)));
    assert!(
        a.starts_with("table readouts(probe: readout) {\n  R1 = [\""),
        "{a}"
    );
    let k = k_of(&a);
    assert!(a.contains(&format!(
        "}} from \"uprobe-upl generate-readouts --count 12 --length 20 --alphabet ACT --seed 7 (k = {k})\""
    )));
    // TSV: the same sequences; no two share k nt in either orientation, none pairs with itself.
    let mut t = args.to_vec();
    t.extend(["--format", "tsv"]);
    let seqs = tsv(&stdout(&run(&t)));
    assert_eq!(seqs.len(), 12);
    for (i, s) in seqs.iter().enumerate() {
        assert_eq!(s.len(), 20);
        assert!(s.bytes().all(|b| b"ACT".contains(&b)));
        assert!(a.contains(&format!("R{} = [\"{s}\"]", i + 1)));
    }
    orthogonal(&seqs, k);
    // The smallest k: one less has no such set (as the generator searches it).
    assert!(k > 1);
}

#[test]
fn fixed_k_gc_forbid_and_avoid() {
    let base = [
        "generate-readouts",
        "--count",
        "6",
        "--length",
        "20",
        "--k",
        "8",
        "--gc",
        "0.4..0.6",
        "--forbid",
        "AAAA",
        "--forbid",
        "GGG",
        "--seed",
        "1",
        "--format",
        "tsv",
    ];
    let first = tsv(&stdout(&run(&base)));
    assert_eq!(first.len(), 6);
    for s in &first {
        assert!((8..=12).contains(&gc(s)), "{s}");
        // Forbidden patterns and their reverse complements.
        for p in ["AAAA", "TTTT", "GGG", "CCC"] {
            assert!(!s.contains(p), "{s} has {p}");
        }
    }
    orthogonal(&first, 8);
    // --avoid: the k-mers of the first set are taken; the union stays orthogonal.
    let fasta: String = first
        .iter()
        .enumerate()
        .map(|(i, s)| format!(">r{i}\n{}\n{}\n", &s[..10], &s[10..].to_lowercase()))
        .collect();
    let avoid = scratch("avoid.fa", &fasta);
    let mut args = base.to_vec();
    args[14] = "2";
    args.extend(["--avoid", &avoid]);
    let second = tsv(&stdout(&run(&args)));
    let mut all = first.clone();
    all.extend(second);
    orthogonal(&all, 8);
    // One per line works too.
    let lines = scratch("avoid.txt", &format!("# readouts\n{}\n", first.join("\n")));
    let mut args2 = base.to_vec();
    args2[14] = "2";
    args2.extend(["--avoid", &lines]);
    assert_eq!(run(&args).stdout, run(&args2).stdout);
}

#[test]
fn presets_have_the_values_of_0_7_0() {
    let pcr = stdout(&run(&[
        "generate-readouts",
        "--preset",
        "pcr",
        "--count",
        "10",
    ]));
    assert!(pcr.contains("from \"uprobe-upl generate-readouts --count 10 --length 8 --alphabet ACGT --gc 0.25..0.75 --forbid AAAA --forbid CCCC --forbid GGGG --forbid TTTT --seed 0 (k = "), "{pcr}");
    let seqs = tsv(&stdout(&run(&[
        "generate-readouts",
        "--preset",
        "pcr",
        "--count",
        "10",
        "--format",
        "tsv",
    ])));
    for s in &seqs {
        assert!(s.len() == 8 && (2..=6).contains(&gc(s)), "{s}");
        assert!(!["AAAA", "CCCC", "GGGG", "TTTT"]
            .iter()
            .any(|p| s.contains(p)));
    }
    orthogonal(&seqs, k_of(&pcr));
    // sequencing: 12 nt, 4 .. 8 GC bases as 33 .. 67 %, which 0.7.0 turned into 3 .. 9.
    let seq = stdout(&run(&[
        "generate-readouts",
        "--preset",
        "sequencing",
        "--count",
        "6",
    ]));
    assert!(seq.contains("--length 12 --alphabet ACGT --gc 0.33..0.67 --forbid AAA --forbid CCC --forbid GGG --forbid TTT --seed 0"), "{seq}");
    // A length rescales the GC limits as 0.7.0 did (8 nt: 2 .. 5 bases, 25 .. 62 % half to even).
    let short = stdout(&run(&[
        "generate-readouts",
        "--preset",
        "sequencing",
        "--count",
        "3",
        "--length",
        "8",
    ]));
    assert!(
        short.contains("--length 8 --alphabet ACGT --gc 0.25..0.62 "),
        "{short}"
    );
    // A preset fixes the alphabet, GC and patterns.
    assert_eq!(
        run(&[
            "generate-readouts",
            "--preset",
            "pcr",
            "--count",
            "3",
            "--alphabet",
            "ACT"
        ])
        .status
        .code(),
        Some(2)
    );
}

#[test]
fn config_yaml_maps_barcode_generation() {
    let cfg = scratch(
        "bg.yaml",
        "barcode_generation:\n  strategy: max_orthogonality\n  num_barcodes: 6\n  length: 12\n  gc_limits: [33, 67]\n  prevent_patterns: [AAAA, CCCC]\n",
    );
    let out = stdout(&run(&[
        "generate-readouts",
        "--config",
        &cfg,
        "--seed",
        "4",
    ]));
    // Percentages become fractions; 0.7.0's alphabet default is ACT.
    assert!(out.contains("from \"uprobe-upl generate-readouts --count 6 --length 12 --alphabet ACT --gc 0.33..0.67 --forbid AAAA --forbid CCCC --seed 4 (k = "), "{out}");
    // The same as the flags it maps to.
    let flags = stdout(&run(&[
        "generate-readouts",
        "--count",
        "6",
        "--length",
        "12",
        "--alphabet",
        "ACT",
        "--gc",
        "0.33..0.67",
        "--forbid",
        "AAAA",
        "--forbid",
        "CCCC",
        "--seed",
        "4",
    ]));
    assert_eq!(out, flags);
    let seqs = tsv(&stdout(&run(&[
        "generate-readouts",
        "--config",
        &cfg,
        "--seed",
        "4",
        "--format",
        "tsv",
    ])));
    // floor(0.33 * 12) = 3 .. ceil(0.67 * 12) = 9 GC bases.
    assert!(seqs.iter().all(|s| (3..=9).contains(&gc(s))));
    orthogonal(&seqs, k_of(&out));

    // max_size: k_constraint, as many as fit.
    let ms = scratch(
        "ms.yaml",
        "barcode_generation:\n  strategy: max_size\n  length: 10\n  k_constraint: 6\n",
    );
    let out = stdout(&run(&[
        "generate-readouts",
        "--config",
        &ms,
        "--format",
        "tsv",
    ]));
    let seqs = tsv(&out);
    assert!(seqs.len() > 20, "{}", seqs.len());
    orthogonal(&seqs, 6);
    assert_eq!(
        out,
        stdout(&run(&[
            "generate-readouts",
            "--k",
            "6",
            "--length",
            "10",
            "--alphabet",
            "ACT",
            "--format",
            "tsv"
        ]))
    );

    // pcr / sequencing strategies are the presets.
    let p = scratch(
        "pcr.yaml",
        "barcode_generation: {strategy: pcr, num_barcodes: 5}\n",
    );
    assert_eq!(
        stdout(&run(&["generate-readouts", "--config", &p])),
        stdout(&run(&[
            "generate-readouts",
            "--preset",
            "pcr",
            "--count",
            "5"
        ]))
    );
}

#[test]
fn bad_input_exits_2_and_too_few_exits_1() {
    for args in [
        vec!["generate-readouts", "--count", "3"],
        vec!["generate-readouts", "--length", "20"],
        vec![
            "generate-readouts",
            "--count",
            "3",
            "--length",
            "20",
            "--gc",
            "0.7..0.2",
        ],
        vec![
            "generate-readouts",
            "--count",
            "3",
            "--length",
            "20",
            "--alphabet",
            "ACX",
        ],
        vec![
            "generate-readouts",
            "--count",
            "3",
            "--length",
            "20",
            "--name",
            "table",
        ],
        vec!["generate-readouts", "--config", "/nonexistent/bg.yaml"],
    ] {
        assert_eq!(run(&args).status.code(), Some(2), "{args:?}");
    }
    let none = scratch("none.yaml", "genome: hg38\n");
    let unknown = scratch(
        "unknown.yaml",
        "barcode_generation: {strategy: walk, num_barcodes: 3, length: 8}\n",
    );
    let pct = scratch(
        "pct.yaml",
        "barcode_generation: {num_barcodes: 3, length: 8, gc_limits: [40]}\n",
    );
    for cfg in [none, unknown, pct] {
        assert_eq!(
            run(&["generate-readouts", "--config", &cfg]).status.code(),
            Some(2),
            "{cfg}"
        );
    }
    let few = run(&[
        "generate-readouts",
        "--count",
        "1000",
        "--length",
        "6",
        "--k",
        "5",
    ]);
    assert_eq!(few.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&few.stderr).contains("found"));
}

#[test]
fn output_file() {
    let path = std::env::temp_dir()
        .join(format!("uprobe-generate-readouts-{}", std::process::id()))
        .join("out.upl");
    std::fs::create_dir_all(path.parent().unwrap()).unwrap();
    let o = run(&[
        "generate-readouts",
        "--count",
        "4",
        "--length",
        "15",
        "--name",
        "extra",
        "-o",
        path.to_str().unwrap(),
    ]);
    assert!(o.status.success() && o.stdout.is_empty());
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.starts_with("table extra(probe: readout) {"));
    // The table is canonical UPL.
    let protocol = format!("protocol p\n\n{text}");
    assert_eq!(upl_syntax::format(&protocol).unwrap(), protocol);
}

fn template(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../../uprobe/templates")
        .join(format!("{name}.yaml"))
        .display()
        .to_string()
}

#[test]
fn migrate_codebook_output_checks() {
    for t in ["merfish", "seqfish_plus"] {
        let out = std::env::temp_dir()
            .join(format!("uprobe-generate-readouts-{}", std::process::id()))
            .join(format!("{t}.upl"));
        std::fs::create_dir_all(out.parent().unwrap()).unwrap();
        let m = run(&[
            "migrate",
            "--codebook",
            &template(t),
            "-o",
            out.to_str().unwrap(),
        ]);
        assert!(m.status.success(), "{}", String::from_utf8_lossy(&m.stderr));
        assert!(String::from_utf8_lossy(&m.stderr).contains("M0040"));
        let c = run(&["check", out.to_str().unwrap()]);
        assert_eq!(
            c.status.code(),
            Some(0),
            "{}",
            String::from_utf8_lossy(&c.stderr)
        );
        let text = std::fs::read_to_string(&out).unwrap();
        assert_eq!(text.contains("codebook code(words: words"), t == "merfish");
    }
}
