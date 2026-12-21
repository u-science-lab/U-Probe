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
    line("exon", 500, 600, attr("T2", " transcript_version \"1\";"));
    lines.push(
        "chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G2\"; gene \"Beta\"; transcript_id \"NR_1\";"
            .into(),
    );
    lines.push("chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G3\"; transcript_id \"X\";".into());
    lines.push("chr2\tsrc\texon\t60\t70\t.\t+\t.\tgene_id \"G3\"; transcript_id \"X\";".into());
    lines.push("chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G3\"; transcript_id \"Y\";".into());
    lines.push("chr2\tsrc\texon\t5\t50\t.\t+\t.\tgene_id \"G4\"; transcript_id \"Z\";".into());
    lines.join("\n") + "\n"
}

fn check_model(a: &Annotation) {
    assert_eq!(a.genes.len(), 2);
    assert_eq!(
        a.unnamed, 4,
        "a line without gene_name / gene is counted, not kept"
    );
    // Their genes and transcripts are counted too: the off-target searches read them.
    assert_eq!((a.unnamed_genes, a.unnamed_transcripts), (2, 3));
    assert_eq!(a.searched_counts(), (4, 6, 2));
    let alpha = a.gene("Alpha").unwrap();
    assert_eq!(alpha.biotype, "protein_coding");
    assert_eq!(alpha.transcripts.len(), 2);
    let t1 = &alpha.transcripts[0];
    assert_eq!(
        (t1.id.as_str(), t1.canonical, t1.mane),
        ("T1.2", true, true)
    );
    assert!(!alpha.transcripts[1].canonical);
    // The version: the `.N` of the id, else `transcript_version`, else none.
    assert_eq!(t1.version(), Some("2"));
    assert_eq!(alpha.transcripts[1].id, "T2");
    assert_eq!(alpha.transcripts[1].version(), Some("1"));
    assert_eq!(a.gene("Beta").unwrap().transcripts[0].version(), None);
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
fn registry_entries_are_written_and_read_back() {
    use upl_ref::registry::{entry_text, upsert, yaml_scalar, Value};
    assert_eq!(yaml_scalar("/data/hg38.fa"), "/data/hg38.fa");
    assert_eq!(
        yaml_scalar("Human GRCh38 (release 116, toplevel)"),
        "Human GRCh38 (release 116, toplevel)"
    );
    assert_eq!(yaml_scalar("a: b"), "'a: b'");
    assert_eq!(yaml_scalar("it's"), "'it''s'");
    assert_eq!(yaml_scalar("true"), "'true'");
    assert_eq!(yaml_scalar("9606"), "'9606'");
    let keys = vec![
        ("description".to_string(), Value::Str("x: it's".into())),
        ("fasta".into(), Value::Str("/g/a.fa".into())),
        ("align_index".into(), Value::List(vec!["bowtie2".into()])),
        ("jellyfish".into(), Value::Bool(false)),
        (
            "source".into(),
            Value::Map(vec![("release".into(), Value::Int(116))]),
        ),
    ];
    let entry = entry_text("hg38", &keys);
    assert_eq!(
        entry,
        "hg38:\n  description: 'x: it''s'\n  fasta: /g/a.fa\n  align_index:\n    - bowtie2\n  \
         jellyfish: false\n  source:\n    release: 116\n"
    );
    let text = "# top\nmm39:\n  fasta: m.fa\n\n# hg38 below\nhg38:\n  fasta: old.fa\n  gtf: old.gtf\n# trailing\n\nzz: {fasta: z.fa}\n";
    let updated = upsert(text, "hg38", &entry);
    assert_eq!(
        updated,
        format!("# top\nmm39:\n  fasta: m.fa\n\n# hg38 below\n{entry}# trailing\n\nzz: {{fasta: z.fa}}\n")
    );
    assert_eq!(
        upsert("a:\n  fasta: a.fa", "b", "b:\n  fasta: b.fa\n"),
        "a:\n  fasta: a.fa\n\nb:\n  fasta: b.fa\n"
    );
    assert_eq!(upsert("", "b", "b: {}\n"), "b: {}\n");
    let registry = Registry::parse(&updated, std::path::Path::new("/r/genomes.yaml")).unwrap();
    let hg38 = registry.resolve("hg38").unwrap();
    assert_eq!(hg38.value("description"), Some("x: it's"));
    assert_eq!(hg38.value("align_index"), Some("[bowtie2]"));
    assert_eq!(hg38.value("jellyfish"), Some("false"));
    assert_eq!(hg38.value("source.release"), Some("116"));
    assert_eq!(registry.names(), ["mm39", "hg38", "zz"]);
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

/// One BGZF block: a gzip member whose extra field `BC` holds its size minus one.
fn bgzf_block(data: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut encoder = flate2::GzBuilder::new()
        .extra(vec![b'B', b'C', 2, 0, 0, 0])
        .write(Vec::new(), flate2::Compression::default());
    encoder.write_all(data).unwrap();
    let mut block = encoder.finish().unwrap();
    let size = (block.len() - 1) as u16;
    block[16..18].copy_from_slice(&size.to_le_bytes());
    block
}

/// The text in blocks of `chunk` bytes plus the empty end block, and its `.gzi`.
fn bgzip(text: &[u8], chunk: usize) -> (Vec<u8>, Vec<u8>) {
    let (mut file, mut entries) = (Vec::new(), Vec::new());
    for (i, piece) in text.chunks(chunk).enumerate() {
        if i > 0 {
            entries.push((file.len() as u64, (i * chunk) as u64));
        }
        file.extend(bgzf_block(piece));
    }
    file.extend(bgzf_block(b""));
    let mut gzi = (entries.len() as u64).to_le_bytes().to_vec();
    for (compressed, plain) in entries {
        gzi.extend(compressed.to_le_bytes());
        gzi.extend(plain.to_le_bytes());
    }
    (file, gzi)
}

#[test]
fn bgzipped_fasta_is_read_through_fai_and_gzi() {
    let d = dir("bgzf");
    let plain = d.join("g.fa");
    std::fs::write(&plain, FASTA).unwrap();
    let reference = Fasta::open(&plain).unwrap();
    let path = d.join("g.fa.gz");
    // Blocks of 7 bytes: every fetch below starts inside a block and most cross several.
    let (file, gzi) = bgzip(FASTA.as_bytes(), 7);
    std::fs::write(&path, &file).unwrap();
    // Without indexes: rejected, naming the missing file and the command that writes it.
    let e = Fasta::open(&path).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Compressed);
    for part in ["g.fa.gz.fai", "samtools faidx", "does not exist"] {
        assert!(e.message.contains(part), "{}", e.message);
    }
    // Written now (a copy would keep the older time stamp): the offsets are those of the text.
    let fai = std::fs::read(d.join("g.fa.fai")).unwrap();
    std::fs::write(d.join("g.fa.gz.fai"), fai).unwrap();
    let e = Fasta::open(&path).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Compressed);
    assert!(e.message.contains("g.fa.gz.gzi"), "{}", e.message);
    std::fs::write(d.join("g.fa.gz.gzi"), &gzi).unwrap();
    let fasta = Fasta::open(&path).unwrap();
    assert!(!fasta.index_built && !fasta.index_written);
    for contig in reference.contigs() {
        let c = fasta.contig(&contig.name).unwrap();
        for start in 1..=contig.len {
            for end in start..=contig.len + 1 {
                assert_eq!(
                    fasta.fetch(c, start, end).unwrap(),
                    reference.fetch(contig, start, end).unwrap(),
                    "{}:{start}-{end}",
                    contig.name
                );
            }
        }
    }
    // A truncated `.gzi` is an error, not a wrong sequence.
    std::fs::write(d.join("g.fa.gz.gzi"), &gzi[..gzi.len() - 3]).unwrap();
    assert_eq!(Fasta::open(&path).unwrap_err().kind, ErrorKind::Format);
    // Plain gzip (one member, no BGZF field) has no random access: rejected with the remedy.
    let gz = d.join("plain.fa.gz");
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut encoder, FASTA.as_bytes()).unwrap();
    std::fs::write(&gz, encoder.finish().unwrap()).unwrap();
    let e = Fasta::open(&gz).unwrap_err();
    assert_eq!(e.kind, ErrorKind::Compressed);
    assert!(e.message.contains("bgzip") && e.message.contains("compressed FASTA"));
}

#[test]
fn tables_are_read_through_gzip_by_name() {
    let d = dir("table-gz");
    let member = |text: &str| {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        std::io::Write::write_all(&mut e, text.as_bytes()).unwrap();
        e.finish().unwrap()
    };
    // Two members (as `cat a.gz b.gz`), and the suffix in upper case.
    let mut bytes = member("gene\tTPM\n");
    bytes.extend(member("G1\t2.5\n"));
    let path = d.join("EXPR.TSV.GZ");
    std::fs::write(&path, &bytes).unwrap();
    assert_eq!(
        upl_ref::read_table_text(&path).unwrap(),
        "gene\tTPM\nG1\t2.5\n"
    );
    let plain = d.join("expr.tsv");
    std::fs::write(&plain, "gene\tTPM\n").unwrap();
    assert_eq!(upl_ref::read_table_text(&plain).unwrap(), "gene\tTPM\n");
}

/// How a written transcript id is matched (`upl.md` 5.1): as written; without a version, by
/// the id without its version; with a version, only the transcript of that version.
#[test]
fn a_written_transcript_version_is_matched_or_reported() {
    use upl_ref::gtf::{match_id, split_version, IdMatch};
    assert_eq!(split_version("ENST1.4"), ("ENST1", Some("4")));
    assert_eq!(split_version("ENST1"), ("ENST1", None));
    assert_eq!(split_version("ISO1-201.a"), ("ISO1-201.a", None));
    // (transcript_id, transcript_version)
    let annotation = [
        ("ENST1", Some("4")),
        ("ENST2.7", None),
        ("ENST3.1", None),
        ("ENST3.2", None),
        ("PLAIN", None),
    ];
    let matched = |written: &'static str| {
        match_id(
            written,
            |id| annotation.iter().map(|t| t.0).find(|t| *t == id),
            |base| {
                annotation
                    .iter()
                    .map(|t| t.0)
                    .filter(|t| split_version(t).0 == base)
                    .collect()
            },
            |id| {
                let t = annotation.iter().find(|t| t.0 == id)?;
                split_version(t.0).1.or(t.1)
            },
        )
    };
    assert_eq!(matched("ENST1"), IdMatch::Ids(vec!["ENST1"]));
    assert_eq!(matched("ENST1.4"), IdMatch::Ids(vec!["ENST1"]));
    assert_eq!(
        matched("ENST1.3"),
        IdMatch::OtherVersion(vec![("ENST1", Some("4"))])
    );
    assert_eq!(matched("ENST2"), IdMatch::Ids(vec!["ENST2.7"]));
    assert_eq!(matched("ENST2.7"), IdMatch::Ids(vec!["ENST2.7"]));
    assert_eq!(
        matched("ENST2.6"),
        IdMatch::OtherVersion(vec![("ENST2.7", Some("7"))])
    );
    assert_eq!(matched("ENST3"), IdMatch::Ids(vec!["ENST3.1", "ENST3.2"]));
    assert_eq!(
        matched("PLAIN.2"),
        IdMatch::OtherVersion(vec![("PLAIN", None)])
    );
    assert_eq!(matched("NONE.2"), IdMatch::Ids(vec![]));
    assert_eq!(matched("NONE"), IdMatch::Ids(vec![]));
    let message =
        IdMatch::other_version("transcript `ENST2.6`", "ENST2.6", &[("ENST2.7", Some("7"))]);
    assert!(
        message.contains("is written with version 6")
            && message.contains("it has `ENST2.7`;")
            && message.contains("write \"ENST2.7\""),
        "{message}"
    );
}
