//! The readers on small files written by the test: FASTA index and fetch, GTF model and its
//! cache, registry, repeat mask.

use std::path::PathBuf;
use upl_ref::fasta::Fasta;
use upl_ref::gtf::{Annotation, CacheMode, Kind};
use upl_ref::mask::RepeatMask;
use upl_ref::registry::Registry;
use upl_ref::ErrorKind;

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("upl-ref-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

const FASTA: &str = ">chr1 first\nACGTACGTAC\nGGGGnnnnCC\nTTT\n>2\nAAAAA\nCCCCC\n";

#[test]
fn fasta_is_indexed_once_and_fetched_by_range() {
    let d = dir("fasta");
    let path = d.join("g.fa");
    std::fs::write(&path, FASTA).unwrap();
    let fasta = Fasta::open(&path).unwrap();
    assert!(fasta.index_built && fasta.index_written);
    // The index is the samtools one: name, length, offset, bases per line, bytes per line.
    let fai = std::fs::read_to_string(d.join("g.fa.fai")).unwrap();
    assert_eq!(fai, "chr1\t23\t12\t10\t11\n2\t10\t41\t5\t6\n");
    let again = Fasta::open(&path).unwrap();
    assert!(!again.index_built, "the .fai is used when it is there");
    let c = again.contig("chr1").unwrap();
    assert_eq!(c.len, 23);
    // 1-based, inclusive, across line ends, case as in the file.
    assert_eq!(again.fetch(c, 9, 16).unwrap(), b"ACGGGGnn");
    assert_eq!(again.fetch(c, 21, 23).unwrap(), b"TTT");
    // Past the end: clipped, as pyfaidx does.
    assert_eq!(again.fetch(c, 22, 99).unwrap(), b"TT");
    // The chr alias in both directions.
    assert_eq!(again.resolve("1").unwrap().name, "chr1");
    assert_eq!(again.resolve("chr2").unwrap().name, "2");
    assert!(again.resolve("3").is_none());
    // Compressed FASTA is rejected, not read.
    let gz = d.join("g.fa.gz");
    std::fs::write(&gz, [0x1f, 0x8b, 8, 0]).unwrap();
    assert_eq!(Fasta::open(&gz).unwrap_err().kind, ErrorKind::Compressed);
    let _ = std::fs::remove_dir_all(&d);
}

fn gtf_text() -> String {
    let attr = |t: &str, extra: &str| {
        format!("gene_id \"G1\"; gene_name \"Alpha\"; gene_biotype \"protein_coding\"; transcript_id \"{t}\"; transcript_biotype \"protein_coding\";{extra}")
    };
    let mut lines = vec!["# comment".to_string()];
    let mut line = |kind: &str, a: u32, b: u32, attr: String| {
        lines.push(format!("chr1\tsrc\t{kind}\t{a}\t{b}\t.\t-\t.\t{attr}"));
    };
    line(
        "gene",
        100,
        900,
        "gene_id \"G1\"; gene_name \"Alpha\";".into(),
    );
    let tags = " tag \"Ensembl_canonical\"; tag \"MANE_Select\";";
    line("transcript", 100, 900, attr("T1.2", tags));
    line("exon", 700, 900, attr("T1.2", tags));
    line("exon", 100, 300, attr("T1.2", tags));
    line("CDS", 700, 800, attr("T1.2", tags));
    line("CDS", 250, 300, attr("T1.2", tags));
    line("five_prime_utr", 801, 900, attr("T1.2", tags));
    line("three_prime_utr", 100, 249, attr("T1.2", tags));
    line("exon", 500, 600, attr("T2.1", ""));
    lines.push(
        "chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G2\"; gene \"Beta\"; transcript_id \"NR_1\";"
            .into(),
    );
    lines.push("chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G3\"; transcript_id \"X\";".into());
    lines.join("\n") + "\n"
}

fn check_model(a: &Annotation) {
    assert_eq!(a.genes.len(), 2);
    assert_eq!(
        a.unnamed, 1,
        "a line without gene_name / gene is counted, not kept"
    );
    let alpha = a.gene("Alpha").unwrap();
    assert_eq!(alpha.biotype, "protein_coding");
    assert_eq!(alpha.transcripts.len(), 2);
    let t1 = &alpha.transcripts[0];
    assert_eq!(
        (t1.id.as_str(), t1.canonical, t1.mane),
        ("T1.2", true, true)
    );
    assert!(!alpha.transcripts[1].canonical);
    // Features stay in file order (the order 0.7.0 enumerates UTRs in).
    let exons: Vec<(u32, u32)> = t1.of(Kind::Exon).map(|f| (f.start, f.end)).collect();
    assert_eq!(exons, [(700, 900), (100, 300)]);
    assert_eq!(t1.of(Kind::Cds).count(), 2);
    assert_eq!(t1.features.iter().filter(|f| f.kind.is_utr()).count(), 2);
    assert_eq!(a.contigs[t1.features[0].contig as usize], "chr1");
    assert_eq!(t1.features[0].strand, b'-');
    // `gene` names a gene when gene_name is missing (RefSeq GTFs).
    assert_eq!(a.gene("Beta").unwrap().transcripts[0].id, "NR_1");
    assert_eq!(a.transcript_count(), 3);
}

#[test]
fn gtf_model_and_its_cache() {
    let d = dir("gtf");
    let path = d.join("a.gtf");
    std::fs::write(&path, gtf_text()).unwrap();
    let parsed = Annotation::parse(&path).unwrap();
    check_model(&parsed);

    // Next to the GTF: written on the first load, read on the second, equal to the parse.
    let (first, report) = Annotation::load(&path, &CacheMode::NextToGtf).unwrap();
    assert!(!report.from_cache && report.cache_written);
    assert_eq!(
        report.cache.as_deref(),
        Some(d.join("a.gtf.uplgtf").as_path())
    );
    let (second, report) = Annotation::load(&path, &CacheMode::NextToGtf).unwrap();
    assert!(report.from_cache && !report.cache_written);
    assert_eq!(first, parsed);
    assert_eq!(second, parsed);

    // In a cache directory, keyed by the content hash.
    let cache = d.join("cache");
    let (_, report) = Annotation::load(&path, &CacheMode::Dir(cache.clone())).unwrap();
    assert!(report.cache_written);
    assert!(report.cache.unwrap().starts_with(&cache));

    // A changed GTF does not match its old cache: parsed again, cache replaced.
    std::fs::write(&path, gtf_text().replace("Alpha", "Gamma")).unwrap();
    let (changed, report) = Annotation::load(&path, &CacheMode::NextToGtf).unwrap();
    assert!(!report.from_cache);
    assert!(changed.gene("Gamma").is_some() && changed.gene("Alpha").is_none());
    // A damaged cache is ignored.
    std::fs::write(d.join("a.gtf.uplgtf"), b"UPLGTF\x01\ngarbage").unwrap();
    let (again, report) = Annotation::load(&path, &CacheMode::NextToGtf).unwrap();
    assert!(!report.from_cache);
    assert_eq!(again, changed);
    // Off: nothing is written.
    std::fs::remove_file(d.join("a.gtf.uplgtf")).unwrap();
    let (_, report) = Annotation::load(&path, &CacheMode::Off).unwrap();
    assert!(!report.cache_written && !d.join("a.gtf.uplgtf").exists());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn registry_reads_the_0_7_0_format() {
    let text = "# genomes\nhg38:\n  description: \"human\"\n  fasta: /data/hg38.fa   # absolute\n  gtf: 'ann/hg38.gtf'\n  align_index:\n    - bowtie2\n  jellyfish: true\ntoy: {fasta: toy.fa, gtf: toy.gtf, align_index: []}\nbare:\n  fasta: only.fa\n";
    let registry = Registry::parse(text, std::path::Path::new("/etc/uprobe/genomes.yaml")).unwrap();
    assert_eq!(registry.names(), ["hg38", "toy", "bare"]);
    let hg38 = registry.resolve("hg38").unwrap();
    assert_eq!(
        hg38.fasta.as_deref(),
        Some(std::path::Path::new("/data/hg38.fa"))
    );
    // Relative paths are relative to the registry file.
    assert_eq!(
        hg38.gtf.as_deref(),
        Some(std::path::Path::new("/etc/uprobe/ann/hg38.gtf"))
    );
    assert_eq!(hg38.ignored, ["description", "align_index", "jellyfish"]);
    assert_eq!(registry.resolve("toy").unwrap().ignored, ["align_index"]);
    assert!(registry.resolve("bare").unwrap().gtf.is_none());
    assert_eq!(
        registry.resolve("mm10").unwrap_err().kind,
        ErrorKind::NotFound
    );
}

#[test]
fn masks_are_bed_or_soft_masked_loci() {
    let d = dir("mask");
    let bed = d.join("m.bed");
    std::fs::write(&bed, "# c\ntrack name=x\nchr1\t10\t20\trep\n2\t0\t5\n").unwrap();
    let mask = RepeatMask::open(&bed).unwrap();
    // BED is 0-based, end exclusive: bases 11..=20. Queries are 1-based, inclusive.
    let flags = mask.flags("chr1", 9, 22);
    let expect: Vec<bool> = (9..=22).map(|p| (11..=20).contains(&p)).collect();
    assert_eq!(flags, expect);
    assert!(mask.flags("3", 1, 4).iter().all(|f| !f));
    let loci = d.join("m.fa");
    std::fs::write(&loci, ">chr1:101-110\nACgtAC\nGTac\n").unwrap();
    let mask = RepeatMask::open(&loci).unwrap();
    let flags = mask.flags("chr1", 101, 110);
    assert_eq!(
        flags,
        [false, false, true, true, false, false, false, false, true, true]
    );
    assert_eq!(
        RepeatMask::open(&d.join("none.bed")).unwrap_err().kind,
        ErrorKind::Io
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn regions_and_checksums() {
    assert_eq!(
        upl_ref::parse_region("chr1:5-9").unwrap(),
        ("chr1".to_string(), 5, 9)
    );
    assert!(upl_ref::parse_region("chr1").is_err());
    assert!(upl_ref::parse_region("chr1:9-5").is_err());
    let d = dir("sum");
    let path = d.join("f");
    std::fs::write(&path, b"abc").unwrap();
    let id = upl_ref::identify(&path, upl_ref::FULL_CHECKSUM_LIMIT).unwrap();
    assert_eq!((id.size, id.scope), (3, "full"));
    // A file over the limit is identified by its size and its first and last MiB.
    let id = upl_ref::identify(&path, 2).unwrap();
    assert_eq!(id.scope, "head-tail-1MiB");
    let _ = std::fs::remove_dir_all(&d);
}
