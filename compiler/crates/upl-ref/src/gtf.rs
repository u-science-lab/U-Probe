//! GTF annotation as transcript models, with a binary on-disk cache.
//!
//! Genes are keyed by **name** (`gene_name`, else the attribute `gene`), as U-Probe 0.7.0
//! matches targets: two loci that share a name are one [`Gene`] whose transcripts lie on
//! several contigs or strands. Every exon, CDS and UTR line is a [`Feature`] of its
//! transcript and remembers its line number, so that the features of a gene can be read back
//! in file order (the order 0.7.0 enumerates UTRs in).
//!
//! The cache (`<gtf>.uplgtf` next to the GTF, or in a cache directory) is valid for one
//! [`CacheKey`]: size, modification time and SHA-256 of the first and last mebibyte of the
//! GTF. A human GTF is parsed once; later runs read the cache.

use crate::{open_text, RefError};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    Exon = 0,
    Cds = 1,
    /// GENCODE `UTR`: the side follows from the CDS ([`Transcript::utr_side`]).
    Utr = 2,
    /// Ensembl `five_prime_utr`.
    FivePrimeUtr = 3,
    /// Ensembl `three_prime_utr`.
    ThreePrimeUtr = 4,
}

impl Kind {
    pub fn is_utr(self) -> bool {
        matches!(self, Kind::Utr | Kind::FivePrimeUtr | Kind::ThreePrimeUtr)
    }
    fn from_type(text: &str) -> Option<Kind> {
        Some(match text {
            "exon" => Kind::Exon,
            "CDS" => Kind::Cds,
            "UTR" => Kind::Utr,
            "five_prime_utr" => Kind::FivePrimeUtr,
            "three_prime_utr" => Kind::ThreePrimeUtr,
            _ => return None,
        })
    }
    fn from_u8(v: u8) -> Option<Kind> {
        Some(match v {
            0 => Kind::Exon,
            1 => Kind::Cds,
            2 => Kind::Utr,
            3 => Kind::FivePrimeUtr,
            4 => Kind::ThreePrimeUtr,
            _ => return None,
        })
    }
}

/// One exon, CDS or UTR line: 1-based inclusive coordinates on a contig of
/// [`Annotation::contigs`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Feature {
    pub kind: Kind,
    pub contig: u32,
    pub start: u32,
    pub end: u32,
    /// `b'+'` or `b'-'` (anything else in the GTF is kept as written).
    pub strand: u8,
    /// Number of the line among the data lines of the GTF, from 0.
    pub line: u32,
}

impl Feature {
    pub fn len(&self) -> u64 {
        (self.end as u64 + 1).saturating_sub(self.start as u64)
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Transcript {
    /// `transcript_id`; empty for the features of a gene that name no transcript.
    pub id: String,
    pub gene_id: String,
    /// `transcript_biotype` or `transcript_type`.
    pub biotype: String,
    /// Tag `Ensembl_canonical` on any line of the transcript.
    pub canonical: bool,
    /// Tag `MANE_Select` on any line of the transcript.
    pub mane: bool,
    /// The attribute `transcript_version` of the first line that has one (Ensembl writes the
    /// version there and not in the id); empty without it.
    pub version: String,
    /// Exon, CDS and UTR lines in file order.
    pub features: Vec<Feature>,
}

/// `id` without a trailing `.N` version, and that version.
pub fn split_version(id: &str) -> (&str, Option<&str>) {
    match id.rsplit_once('.') {
        Some((base, version))
            if !version.is_empty() && version.bytes().all(|b| b.is_ascii_digit()) =>
        {
            (base, Some(version))
        }
        _ => (id, None),
    }
}

/// How a transcript id written in a protocol is matched against the annotation (`upl.md`
/// 5.1, "Id").
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IdMatch<'a> {
    /// The `transcript_id`s that fit: none (unknown), one, or several (an id written without
    /// version that fits several versions).
    Ids(Vec<&'a str>),
    /// The id is written with a version the annotation does not have: the transcripts with
    /// the same id without version, each with the version the annotation gives it (`None`:
    /// it gives none).
    OtherVersion(Vec<(&'a str, Option<&'a str>)>),
}

impl IdMatch<'_> {
    /// The message of an [`IdMatch::OtherVersion`]; `subject` is how the diagnostic names the
    /// transcript (`transcript `X` (target `T`)`).
    pub fn other_version(subject: &str, written: &str, found: &[(&str, Option<&str>)]) -> String {
        let (base, version) = split_version(written);
        let version = version.unwrap_or("");
        let has: Vec<String> = found
            .iter()
            .map(|(id, v)| match (v, split_version(id).1) {
                (Some(v), None) => format!("`{id}` in version {v} (`transcript_version`)"),
                (Some(_), Some(_)) => format!("`{id}`"),
                (None, _) => format!("`{id}` without a version"),
            })
            .collect();
        let advice = match found {
            [(id, Some(v))] => {
                let full = match split_version(id).1 {
                    Some(_) => id.to_string(),
                    None => format!("{id}.{v}"),
                };
                format!(
                    "write \"{full}\" once the transcript of that version is known to be the \
                     one meant (its exons may differ), or \"{base}\" to take the version the \
                     annotation has"
                )
            }
            [_] => format!("write \"{base}\" to take the transcript the annotation has"),
            _ => "write the id of the one that is meant".to_string(),
        };
        format!(
            "{subject} is written with version {version}, which the annotation does not have: \
             it has {}; {advice}",
            has.join(", ")
        )
    }
}

/// Matches a transcript id as written against the transcripts of an annotation. `exact`:
/// whether a `transcript_id` equals the text. `by_base`: the `transcript_id`s that equal the
/// text once their own `.N` version is removed (an id without version is its own base).
/// `version_of`: the version the annotation gives a `transcript_id` ([`Transcript::version`]).
///
/// The rule: an id is matched as written; else, written without version, it fits every
/// transcript whose id without version it is; written with a version, it fits the transcript
/// of that id whose version the annotation gives separately and equal, and nothing else: a
/// transcript of another version is [`IdMatch::OtherVersion`], never a silent match.
pub fn match_id<'a>(
    written: &'a str,
    exact: impl Fn(&str) -> Option<&'a str>,
    by_base: impl Fn(&str) -> Vec<&'a str>,
    version_of: impl Fn(&str) -> Option<&'a str>,
) -> IdMatch<'a> {
    if let Some(id) = exact(written) {
        return IdMatch::Ids(vec![id]);
    }
    let (base, version) = split_version(written);
    let candidates = by_base(base);
    let Some(version) = version else {
        return IdMatch::Ids(candidates);
    };
    if candidates.is_empty() {
        return IdMatch::Ids(candidates);
    }
    let same: Vec<&str> = candidates
        .iter()
        .copied()
        .filter(|id| *id == base && version_of(id) == Some(version))
        .collect();
    if !same.is_empty() {
        return IdMatch::Ids(same);
    }
    IdMatch::OtherVersion(
        candidates
            .into_iter()
            .map(|id| (id, version_of(id)))
            .collect(),
    )
}

impl Transcript {
    /// The version of the transcript: the `.N` its id ends with, else its
    /// `transcript_version`; `None` when the annotation gives neither.
    pub fn version(&self) -> Option<&str> {
        split_version(&self.id)
            .1
            .or(Some(self.version.as_str()).filter(|v| !v.is_empty()))
    }
    pub fn of(&self, kind: Kind) -> impl Iterator<Item = &Feature> {
        self.features.iter().filter(move |f| f.kind == kind)
    }
    /// `5` or `3` for a UTR feature of this transcript: Ensembl names the side; a GENCODE
    /// `UTR` is 5' when it lies before the CDS in the direction of transcription. `None`
    /// for a transcript without CDS.
    pub fn utr_side(&self, utr: &Feature) -> Option<u8> {
        match utr.kind {
            Kind::FivePrimeUtr => return Some(5),
            Kind::ThreePrimeUtr => return Some(3),
            Kind::Utr => {}
            _ => return None,
        }
        let first = self.of(Kind::Cds).map(|f| f.start).min()?;
        let last = self.of(Kind::Cds).map(|f| f.end).max()?;
        let before = utr.end < first;
        let after = utr.start > last;
        match (utr.strand, before, after) {
            (b'-', true, _) => Some(3),
            (b'-', _, true) => Some(5),
            (_, true, _) => Some(5),
            (_, _, true) => Some(3),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Gene {
    /// `gene_name`, else the attribute `gene` (RefSeq).
    pub name: String,
    /// Every `gene_id` seen under this name; more than one: the name is not unique.
    pub ids: Vec<String>,
    /// `gene_biotype` or `gene_type` of the first line that has one.
    pub biotype: String,
    /// In order of first appearance; a transcript with the empty id holds the features that
    /// name no transcript.
    pub transcripts: Vec<Transcript>,
}

impl Gene {
    /// Every feature of the gene with its transcript, in file order.
    pub fn features(&self) -> Vec<(&Transcript, &Feature)> {
        let mut all: Vec<(&Transcript, &Feature)> = self
            .transcripts
            .iter()
            .flat_map(|t| t.features.iter().map(move |f| (t, f)))
            .collect();
        all.sort_by_key(|(_, f)| f.line);
        all
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Annotation {
    /// Chromosome names as the GTF writes them.
    pub contigs: Vec<String>,
    /// In order of first appearance.
    pub genes: Vec<Gene>,
    by_name: HashMap<String, usize>,
    /// Data lines read.
    pub lines: u64,
    /// Data lines without a gene name (they belong to no gene and are not kept).
    pub unnamed: u64,
    /// The distinct `gene_id`s of those lines, and the distinct transcripts (`gene_id` and
    /// `transcript_id`) among them: not kept, but part of the transcriptome that the
    /// off-target searches read (`upl_align::gtf`).
    pub unnamed_genes: u64,
    pub unnamed_transcripts: u64,
}

/// What identifies the GTF a cache was made from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CacheKey {
    pub size: u64,
    pub mtime_secs: i64,
    pub mtime_nanos: u32,
    /// SHA-256 of the first and last mebibyte, hex.
    pub hash: String,
}

impl CacheKey {
    pub fn of(gtf: &Path) -> Result<CacheKey, RefError> {
        let meta = std::fs::metadata(gtf).map_err(|e| RefError::io(gtf, e))?;
        let (secs, nanos) = meta
            .modified()
            .ok()
            .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
            .map_or((0, 0), |d| (d.as_secs() as i64, d.subsec_nanos()));
        let (size, hash) = crate::head_tail_sha256(gtf)?;
        Ok(CacheKey {
            size,
            mtime_secs: secs,
            mtime_nanos: nanos,
            hash,
        })
    }
}

/// Where the cache of a GTF lives.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub enum CacheMode {
    /// `<gtf>.uplgtf` next to the GTF.
    #[default]
    NextToGtf,
    /// `<dir>/<gtf file name>.<hash prefix>.uplgtf`.
    Dir(PathBuf),
    /// Parse every time, write nothing.
    Off,
}

/// How an annotation was loaded.
#[derive(Debug, Clone, PartialEq)]
pub struct LoadReport {
    pub from_cache: bool,
    /// Seconds spent parsing the GTF (0 when read from the cache).
    pub parse_seconds: f64,
    /// Seconds spent reading the cache (0 when parsed).
    pub cache_seconds: f64,
    pub cache: Option<PathBuf>,
    /// Whether a new cache was written by this load.
    pub cache_written: bool,
}

const MAGIC: &[u8; 8] = b"UPLGTF\x02\n";

/// Calls `f(key, value, quoted)` for each attribute of a GTF attribute column.
fn attributes<'a>(text: &'a str, mut f: impl FnMut(&'a str, &'a str, bool)) {
    let bytes = text.as_bytes();
    let mut i = 0;
    let n = bytes.len();
    while i < n {
        while i < n && (bytes[i] == b';' || bytes[i].is_ascii_whitespace()) {
            i += 1;
        }
        let key_start = i;
        while i < n && !bytes[i].is_ascii_whitespace() && bytes[i] != b';' {
            i += 1;
        }
        let key = &text[key_start..i];
        while i < n && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i < n && bytes[i] == b'"' {
            let value_start = i + 1;
            i += 1;
            while i < n && bytes[i] != b'"' {
                i += 1;
            }
            f(key, &text[value_start..i.min(n)], true);
            i += 1;
        } else {
            let value_start = i;
            while i < n && bytes[i] != b';' {
                i += 1;
            }
            if !key.is_empty() {
                f(key, text[value_start..i].trim(), false);
            }
        }
    }
}

struct Builder {
    annotation: Annotation,
    contig_ids: HashMap<String, u32>,
    /// (gene, transcript id) -> index in the gene's transcripts.
    transcripts: HashMap<(usize, String), usize>,
    last: Option<(usize, usize)>,
    /// Lines without a gene name: the gene ids and `(gene_id, transcript_id)` seen, and the
    /// pair of the previous such line.
    unnamed_genes: HashSet<String>,
    unnamed_transcripts: HashSet<(String, String)>,
    last_unnamed: (String, String),
}

impl Builder {
    fn line(&mut self, line: &str, number: u32) -> Result<(), String> {
        let mut fields = line.splitn(9, '\t');
        let mut next = || fields.next().ok_or("fewer than 9 tab-separated fields");
        let chrom = next()?;
        let _source = next()?;
        let kind = next()?;
        let start = next()?;
        let end = next()?;
        let _score = next()?;
        let strand = next()?;
        let _frame = next()?;
        let attrs = next()?;
        let (mut gene_name, mut gene, mut gene_id, mut transcript_id) = ("", "", "", "");
        let (mut gene_biotype, mut transcript_biotype) = ("", "");
        let (mut canonical, mut mane) = (false, false);
        let mut transcript_version = "";
        attributes(attrs, |key, value, quoted| {
            if key == "transcript_version" && transcript_version.is_empty() {
                transcript_version = value;
            }
            if !quoted {
                return;
            }
            match key {
                "gene_name" if gene_name.is_empty() => gene_name = value,
                "gene" if gene.is_empty() => gene = value,
                "gene_id" if gene_id.is_empty() => gene_id = value,
                "transcript_id" if transcript_id.is_empty() => transcript_id = value,
                "gene_biotype" | "gene_type" if gene_biotype.is_empty() => gene_biotype = value,
                "transcript_biotype" | "transcript_type" if transcript_biotype.is_empty() => {
                    transcript_biotype = value
                }
                "tag" => match value {
                    "Ensembl_canonical" => canonical = true,
                    "MANE_Select" => mane = true,
                    _ => {}
                },
                _ => {}
            }
        });
        let name = if gene_name.trim().is_empty() {
            gene
        } else {
            gene_name
        };
        if name.trim().is_empty() {
            self.annotation.unnamed += 1;
            let last = &self.last_unnamed;
            if !gene_id.is_empty() && (last.0 != gene_id || last.1 != transcript_id) {
                if last.0 != gene_id && !self.unnamed_genes.contains(gene_id) {
                    self.unnamed_genes.insert(gene_id.to_string());
                }
                let pair = (gene_id.to_string(), transcript_id.to_string());
                if !transcript_id.is_empty() && !self.unnamed_transcripts.contains(&pair) {
                    self.unnamed_transcripts.insert(pair.clone());
                }
                self.last_unnamed = pair;
            }
            return Ok(());
        }
        let a = &mut self.annotation;
        let gi = match self.last {
            Some((gi, _)) if a.genes[gi].name == name => gi,
            _ => match a.by_name.get(name) {
                Some(gi) => *gi,
                None => {
                    a.genes.push(Gene {
                        name: name.to_string(),
                        ..Gene::default()
                    });
                    a.by_name.insert(name.to_string(), a.genes.len() - 1);
                    a.genes.len() - 1
                }
            },
        };
        let g = &mut a.genes[gi];
        if !gene_id.is_empty() && !g.ids.iter().any(|i| i == gene_id) {
            g.ids.push(gene_id.to_string());
        }
        if g.biotype.is_empty() && !gene_biotype.is_empty() {
            g.biotype = gene_biotype.to_string();
        }
        let feature = Kind::from_type(kind);
        if transcript_id.is_empty() && feature.is_none() {
            self.last = self.last.filter(|(l, _)| *l == gi);
            return Ok(());
        }
        let ti = match self.last {
            Some((lg, lt)) if lg == gi && g.transcripts[lt].id == transcript_id => lt,
            _ => {
                let key = (gi, transcript_id.to_string());
                match self.transcripts.get(&key) {
                    Some(ti) => *ti,
                    None => {
                        g.transcripts.push(Transcript {
                            id: transcript_id.to_string(),
                            gene_id: gene_id.to_string(),
                            ..Transcript::default()
                        });
                        self.transcripts.insert(key, g.transcripts.len() - 1);
                        g.transcripts.len() - 1
                    }
                }
            }
        };
        self.last = Some((gi, ti));
        let t = &mut g.transcripts[ti];
        t.canonical |= canonical;
        t.mane |= mane;
        if t.biotype.is_empty() && !transcript_biotype.is_empty() {
            t.biotype = transcript_biotype.to_string();
        }
        if t.version.is_empty() && !transcript_version.is_empty() {
            t.version = transcript_version.to_string();
        }
        if let Some(kind) = feature {
            let number_of = |text: &str, what: &str| -> Result<u32, String> {
                text.trim()
                    .parse()
                    .map_err(|_| format!("the {what} `{text}` is not a position"))
            };
            let contig = match self.contig_ids.get(chrom) {
                Some(c) => *c,
                None => {
                    a.contigs.push(chrom.to_string());
                    self.contig_ids
                        .insert(chrom.to_string(), a.contigs.len() as u32 - 1);
                    a.contigs.len() as u32 - 1
                }
            };
            t.features.push(Feature {
                kind,
                contig,
                start: number_of(start, "start")?,
                end: number_of(end, "end")?,
                strand: strand.bytes().next().unwrap_or(b'.'),
                line: number,
            });
        }
        Ok(())
    }
}

struct Reader<'a> {
    data: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn bytes(&mut self, n: usize) -> Option<&[u8]> {
        let out = self.data.get(self.at..self.at.checked_add(n)?)?;
        self.at += n;
        Some(out)
    }
    fn u8(&mut self) -> Option<u8> {
        self.bytes(1).map(|b| b[0])
    }
    fn u32(&mut self) -> Option<u32> {
        Some(u32::from_le_bytes(self.bytes(4)?.try_into().ok()?))
    }
    fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.bytes(8)?.try_into().ok()?))
    }
    fn string(&mut self) -> Option<String> {
        let n = self.u32()? as usize;
        String::from_utf8(self.bytes(n)?.to_vec()).ok()
    }
}

fn put_str(out: &mut Vec<u8>, s: &str) {
    out.extend_from_slice(&(s.len() as u32).to_le_bytes());
    out.extend_from_slice(s.as_bytes());
}

impl Annotation {
    pub fn gene(&self, name: &str) -> Option<&Gene> {
        self.by_name.get(name).map(|i| &self.genes[*i])
    }

    pub fn transcript_count(&self) -> usize {
        self.genes
            .iter()
            .map(|g| g.transcripts.iter().filter(|t| !t.id.is_empty()).count())
            .sum()
    }

    /// The genes and transcripts of the transcriptome as the off-target searches read it:
    /// one gene per `gene_id` (a gene name that several ids carry counts once per id) and one
    /// transcript per `transcript_id` of a gene, the genes without a name included. The
    /// third number is how many of the genes have no name.
    pub fn searched_counts(&self) -> (usize, usize, usize) {
        let named: usize = self.genes.iter().map(|g| g.ids.len().max(1)).sum();
        (
            named + self.unnamed_genes as usize,
            self.transcript_count() + self.unnamed_transcripts as usize,
            self.unnamed_genes as usize,
        )
    }

    pub fn feature_count(&self) -> usize {
        self.genes
            .iter()
            .flat_map(|g| &g.transcripts)
            .map(|t| t.features.len())
            .sum()
    }

    /// Parses a GTF (plain or `.gz`). Lines starting with `#` and empty lines are skipped.
    pub fn parse(gtf: &Path) -> Result<Annotation, RefError> {
        let mut reader = open_text(gtf)?;
        let mut builder = Builder {
            annotation: Annotation::default(),
            contig_ids: HashMap::new(),
            transcripts: HashMap::new(),
            last: None,
            unnamed_genes: HashSet::new(),
            unnamed_transcripts: HashSet::new(),
            last_unnamed: (String::new(), String::new()),
        };
        let mut line = String::new();
        let mut number = 0u32;
        let mut physical = 0u64;
        loop {
            line.clear();
            let n = reader
                .read_line(&mut line)
                .map_err(|e| RefError::io(gtf, e))?;
            if n == 0 {
                break;
            }
            physical += 1;
            let text = line.trim_end_matches(['\n', '\r']);
            if text.is_empty() || text.starts_with('#') {
                continue;
            }
            builder
                .line(text, number)
                .map_err(|e| RefError::format(gtf, format!("line {physical}: {e}")))?;
            number += 1;
        }
        builder.annotation.lines = number as u64;
        builder.annotation.unnamed_genes = builder.unnamed_genes.len() as u64;
        builder.annotation.unnamed_transcripts = builder.unnamed_transcripts.len() as u64;
        Ok(builder.annotation)
    }

    fn encode(&self, key: &CacheKey) -> Vec<u8> {
        let mut out = Vec::with_capacity(64 + self.feature_count() * 18);
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&key.size.to_le_bytes());
        out.extend_from_slice(&(key.mtime_secs as u64).to_le_bytes());
        out.extend_from_slice(&key.mtime_nanos.to_le_bytes());
        put_str(&mut out, &key.hash);
        out.extend_from_slice(&self.lines.to_le_bytes());
        out.extend_from_slice(&self.unnamed.to_le_bytes());
        out.extend_from_slice(&self.unnamed_genes.to_le_bytes());
        out.extend_from_slice(&self.unnamed_transcripts.to_le_bytes());
        out.extend_from_slice(&(self.contigs.len() as u32).to_le_bytes());
        for c in &self.contigs {
            put_str(&mut out, c);
        }
        out.extend_from_slice(&(self.genes.len() as u32).to_le_bytes());
        for g in &self.genes {
            put_str(&mut out, &g.name);
            put_str(&mut out, &g.biotype);
            out.extend_from_slice(&(g.ids.len() as u32).to_le_bytes());
            for id in &g.ids {
                put_str(&mut out, id);
            }
            out.extend_from_slice(&(g.transcripts.len() as u32).to_le_bytes());
            for t in &g.transcripts {
                put_str(&mut out, &t.id);
                put_str(&mut out, &t.gene_id);
                put_str(&mut out, &t.biotype);
                put_str(&mut out, &t.version);
                out.push(u8::from(t.canonical) | (u8::from(t.mane) << 1));
                out.extend_from_slice(&(t.features.len() as u32).to_le_bytes());
                for f in &t.features {
                    out.push(f.kind as u8);
                    out.push(f.strand);
                    out.extend_from_slice(&f.contig.to_le_bytes());
                    out.extend_from_slice(&f.start.to_le_bytes());
                    out.extend_from_slice(&f.end.to_le_bytes());
                    out.extend_from_slice(&f.line.to_le_bytes());
                }
            }
        }
        out
    }

    /// `None`: not a cache of this key (another GTF, an older format, a damaged file).
    fn decode(data: &[u8], key: &CacheKey) -> Option<Annotation> {
        let mut r = Reader { data, at: 0 };
        if r.bytes(8)? != MAGIC {
            return None;
        }
        let found = CacheKey {
            size: r.u64()?,
            mtime_secs: r.u64()? as i64,
            mtime_nanos: r.u32()?,
            hash: r.string()?,
        };
        if found != *key {
            return None;
        }
        let mut a = Annotation {
            lines: r.u64()?,
            unnamed: r.u64()?,
            unnamed_genes: r.u64()?,
            unnamed_transcripts: r.u64()?,
            ..Annotation::default()
        };
        for _ in 0..r.u32()? {
            a.contigs.push(r.string()?);
        }
        let genes = r.u32()? as usize;
        a.genes.reserve(genes);
        for gi in 0..genes {
            let mut g = Gene {
                name: r.string()?,
                biotype: r.string()?,
                ..Gene::default()
            };
            for _ in 0..r.u32()? {
                g.ids.push(r.string()?);
            }
            let transcripts = r.u32()? as usize;
            g.transcripts.reserve(transcripts);
            for _ in 0..transcripts {
                let mut t = Transcript {
                    id: r.string()?,
                    gene_id: r.string()?,
                    biotype: r.string()?,
                    version: r.string()?,
                    ..Transcript::default()
                };
                let flags = r.u8()?;
                t.canonical = flags & 1 != 0;
                t.mane = flags & 2 != 0;
                let features = r.u32()? as usize;
                t.features.reserve(features);
                for _ in 0..features {
                    t.features.push(Feature {
                        kind: Kind::from_u8(r.u8()?)?,
                        strand: r.u8()?,
                        contig: r.u32()?,
                        start: r.u32()?,
                        end: r.u32()?,
                        line: r.u32()?,
                    });
                }
                g.transcripts.push(t);
            }
            a.by_name.insert(g.name.clone(), gi);
            a.genes.push(g);
        }
        (r.at == data.len()).then_some(a)
    }

    /// The path of the cache of `gtf` under `mode`.
    pub fn cache_path(gtf: &Path, key: &CacheKey, mode: &CacheMode) -> Option<PathBuf> {
        match mode {
            CacheMode::Off => None,
            CacheMode::NextToGtf => {
                let mut name = gtf.as_os_str().to_os_string();
                name.push(".uplgtf");
                Some(PathBuf::from(name))
            }
            CacheMode::Dir(dir) => {
                let file = gtf.file_name()?.to_string_lossy().into_owned();
                Some(dir.join(format!("{file}.{}.uplgtf", &key.hash[..16])))
            }
        }
    }

    /// Loads the annotation of `gtf`: from its cache when one fits the file, else by
    /// parsing, after which the cache is written (a cache that cannot be written is not an
    /// error: the next run parses again).
    pub fn load(gtf: &Path, mode: &CacheMode) -> Result<(Annotation, LoadReport), RefError> {
        let key = CacheKey::of(gtf)?;
        let cache = Annotation::cache_path(gtf, &key, mode);
        if let Some(path) = &cache {
            let started = Instant::now();
            if let Some(a) = std::fs::read(path)
                .ok()
                .and_then(|data| Annotation::decode(&data, &key))
            {
                return Ok((
                    a,
                    LoadReport {
                        from_cache: true,
                        parse_seconds: 0.0,
                        cache_seconds: started.elapsed().as_secs_f64(),
                        cache,
                        cache_written: false,
                    },
                ));
            }
        }
        let started = Instant::now();
        let annotation = Annotation::parse(gtf)?;
        let parse_seconds = started.elapsed().as_secs_f64();
        let mut cache_written = false;
        if let Some(path) = &cache {
            if let Some(dir) = path.parent() {
                let _ = std::fs::create_dir_all(dir);
            }
            // Write beside, then rename: a reader never sees half a cache.
            let mut partial = path.as_os_str().to_os_string();
            partial.push(format!(".{}.tmp", std::process::id()));
            let partial = PathBuf::from(partial);
            cache_written = std::fs::File::create(&partial)
                .and_then(|mut f| f.write_all(&annotation.encode(&key)))
                .and_then(|_| std::fs::rename(&partial, path))
                .is_ok();
            if !cache_written {
                let _ = std::fs::remove_file(&partial);
            }
        }
        Ok((
            annotation,
            LoadReport {
                from_cache: false,
                parse_seconds,
                cache_seconds: 0.0,
                cache,
                cache_written,
            },
        ))
    }
}
