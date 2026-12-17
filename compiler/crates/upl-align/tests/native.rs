//! The in-process back ends behind the back-end traits give what the programs give: equal
//! [`Hits`] (reference names, order, ends, mismatch counts) from [`Native`] and [`Bowtie`],
//! equal counts from [`NativeKmers`] and [`Jellyfish`], every local alignment of [`Bowtie2`]
//! among the native ones, on the off-target test reference
//! (`upl-exec/tests/refs/offt`) with queries of every kind the measurements send.
//!
//! Without the programs the test says so on standard error and passes. The property tests
//! on random references are in `upl-index/tests`.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use upl_align::native::{Native, NativeKmers};
use upl_align::search::{
    Bowtie, Bowtie2, Jellyfish, KmerCounter, Mode, Params, ReadNames, Searcher, Strand,
};
use upl_align::tools::Tools;

fn queries(fasta: &Path) -> Vec<Vec<u8>> {
    let text = std::fs::read(fasta).unwrap();
    let genome: Vec<u8> = text
        .split(|b| *b == b'\n')
        .filter(|l| l.first() != Some(&b'>'))
        .flatten()
        .map(u8::to_ascii_uppercase)
        .collect();
    let mut state = 11u64;
    let mut next = |n: usize| {
        state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (state >> 33) as usize % n
    };
    let mut out: Vec<Vec<u8>> = vec![Vec::new(), b"ACGTN".to_vec()];
    for i in 0..1500 {
        let length = [18, 20, 25, 30, 42, 60][i % 6];
        let at = next(genome.len() - length);
        let mut q = genome[at..at + length].to_vec();
        for _ in 0..next(4) {
            let p = next(length);
            q[p] = b"ACGT"[next(4)];
        }
        if i % 17 == 0 {
            let p = next(length);
            q[p] = b'N';
        }
        if i % 3 == 0 {
            q = upl_align::reverse_complement(&q);
        }
        out.push(q);
    }
    out
}

fn run(mut command: Command) {
    let status = command
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .unwrap();
    assert!(status.success(), "{command:?}");
}

#[test]
fn native_back_ends_equal_the_programs() {
    let tools = Tools::from_env();
    let missing: Vec<&str> = ["bowtie", "bowtie-build", "jellyfish"]
        .into_iter()
        .filter(|p| tools.find(p).is_none())
        .collect();
    if !missing.is_empty() {
        let _ = writeln!(
            std::io::stderr(),
            "\nSKIPPED: upl-align tests/native.rs did not run: {} not found in UPL_TOOLS_DIR or \
             on PATH.\n",
            missing.join(", ")
        );
        return;
    }
    let fasta =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../upl-exec/tests/refs/offt/offt.fa");
    let dir = std::env::temp_dir().join(format!("upl-align-native-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let queries = queries(&fasta);
    let queries: Vec<&[u8]> = queries.iter().map(|q| &q[..]).collect();

    let prefix = dir.join("offt");
    let mut build = tools.command(&tools.find("bowtie-build").unwrap());
    build.arg("-q").arg(&fasta).arg(&prefix);
    run(build);
    let native_path = dir.join("offt.fmi");
    upl_index::build(&fasta, &native_path, &upl_index::BuildOptions::default()).unwrap();
    let bowtie = Bowtie::new(&tools).unwrap();
    let native = Native::open(&native_path).unwrap();
    let mut hits = 0usize;
    for mismatches in 0..=3u8 {
        for strand in [Strand::Both, Strand::Sense, Strand::Antisense] {
            let params = |threads| Params {
                mode: Mode::EndToEnd { mismatches },
                strand,
                threads,
                names: ReadNames::Sequence,
            };
            let want = bowtie.search(&prefix, &queries, &params(2)).unwrap();
            let got = native.search(&native_path, &queries, &params(3)).unwrap();
            assert_eq!(got, want, "-v {mismatches} {strand:?}");
            hits += want.by_query.iter().map(Vec::len).sum::<usize>();
        }
    }
    assert!(hits > 10_000, "{hits} hits compared");

    // Local alignment: every locus of Bowtie 2 overlaps a native one on the same strand
    // (below both caps; the scores are compared in upl-index/tests/bowtie2.rs).
    if let (Ok(bowtie2), Some(build2)) = (
        Bowtie2::new(&tools, "the test"),
        tools.find("bowtie2-build"),
    ) {
        let prefix2 = dir.join("offt2");
        let mut build = tools.command(&build2);
        build.arg("-q").arg(&fasta).arg(&prefix2);
        run(build);
        let (mut alignments, mut found) = (0usize, 0usize);
        for strand in [Strand::Both, Strand::Sense, Strand::Antisense] {
            let params = |threads| Params {
                mode: Mode::Local { budgeted: false },
                strand,
                threads,
                names: ReadNames::Sequence,
            };
            let want = bowtie2.search(&prefix2, &queries, &params(2)).unwrap();
            let got = native.search(&native_path, &queries, &params(3)).unwrap();
            assert_eq!(got.references, want.references);
            assert_eq!(
                got,
                native.search(&native_path, &queries, &params(1)).unwrap()
            );
            for (q, (w, g)) in want.by_query.iter().zip(&got.by_query).enumerate() {
                assert!(g.len() <= upl_align::native::LOCAL_CAP);
                if w.len() >= upl_align::native::LOCAL_CAP
                    || g.len() >= upl_align::native::LOCAL_CAP
                {
                    continue;
                }
                for a in w {
                    alignments += 1;
                    let hit = g.iter().any(|b| {
                        b.reference == a.reference
                            && b.forward == a.forward
                            && b.start < a.end
                            && a.start < b.end
                    });
                    assert!(hit, "query {q}, {strand:?}: bowtie2 {a:?}, native {g:?}");
                    found += 1;
                }
            }
        }
        assert!(
            found > 1_000,
            "{found} of {alignments} local alignments compared"
        );
    } else {
        let _ = writeln!(
            std::io::stderr(),
            "\nSKIPPED: the local-alignment part of upl-align tests/native.rs: bowtie2 or \
             bowtie2-build not found in UPL_TOOLS_DIR or on PATH.\n"
        );
    }

    let jellyfish = Jellyfish::new(&tools).unwrap();
    for (k, canonical) in [(12usize, true), (20, true), (20, false), (35, true)] {
        let table = dir.join("k.jf");
        let mut count = tools.command(&tools.find("jellyfish").unwrap());
        count.args(["count", "-m", &k.to_string(), "-s", "1000000", "-t", "2"]);
        if canonical {
            count.arg("-C");
        }
        count.arg("-o").arg(&table).arg(&fasta);
        run(count);
        let want = jellyfish.max_counts(&table, k, &queries).unwrap();
        let got = NativeKmers::new(canonical, 3)
            .max_counts(&fasta, k, &queries)
            .unwrap();
        assert_eq!(got, want, "k {k}, canonical {canonical}");
        assert!(want.iter().any(|c| c.is_none()) && want.iter().any(|c| *c > Some(1)));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
