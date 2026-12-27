//! Binding: between planning and execution, the plan meets the reference.
//!
//! [`bind`] resolves `reference NAME` in the registry (`--genomes`, the 0.7.0 `genomes.yaml`;
//! an inline `reference NAME(fasta: ..., gtf: ...)` names its files instead),
//! opens the FASTA and the annotation, validates every target (a `gene` is a gene name of the
//! annotation, a `region` lies inside its contig), chooses the transcripts `transcripts:` asks
//! for, and reads the sequence every target is tiled over: its [`Tile`]s. `eval::extract`
//! then only enumerates windows.
//!
//! What a tile is follows U-Probe 0.7.0 exactly (`uprobe/core/gen/fun.py`,
//! `uprobe/core/utils.py`; the surprises are in `compiler/spec/python-behaviours.md`):
//!
//! - `sequence` target: one tile, the literal.
//! - `region` target (`genome`): one tile, the region on the + strand, upper-cased; with
//!   `masked: drop` it carries the masked bases (lower case or `N` in the FASTA, and `mask`).
//! - `gene` with `mrna` / `cds` and several transcripts (`all`, or two or more chosen): one
//!   tile per distinct segment (exon; CDS, or exon for a gene without CDS), in the order
//!   (chromosome, start, end, strand); positions on the target are those of the merged
//!   segment model ([`segment_offsets`]). `cds` leaves out segments shorter than the window.
//! - `gene` with `mrna` / `cds` and exactly one chosen transcript: one tile, the segments of
//!   the transcript joined 5'->3' (windows cross the junctions).
//! - `gene` with `utr`: one tile per UTR line at least as long as the window, in file order.
//! - `transcript` target (`upl.md` 5): the rows of that one transcript, as a `gene` with
//!   exactly one chosen transcript; `transcripts:` of the source does not apply to it.

// Diagnostics are returned by value on the cold path of binding.
#![allow(clippy::result_large_err)]

use crate::eval::arg;
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::path::{Path, PathBuf};
use upl_plan::{Extract, Op, Plan, Value};
use upl_ref::gtf::IdMatch;
use upl_ref::{Annotation, CacheMode, ErrorKind, Fasta, Feature, Gene, Kind, Transcript};
use upl_syntax::{Diagnostic, Span};

/// No registry was found (`--genomes`, `$UPL_GENOMES`, `./genomes.yaml`, the user's
/// registry), or it cannot be read.
pub const NO_REGISTRY: &str = "E0600";
/// `reference NAME` is not an entry of the registry, or the entry lacks `fasta` / `gtf`.
pub const UNKNOWN_REFERENCE: &str = "E0601";
/// A reference file is missing, unreadable, malformed, or a compressed FASTA.
pub const REFERENCE_FILE: &str = "E0602";
/// A `gene` target is not a gene name of the annotation.
pub const UNKNOWN_GENE: &str = "E0603";
/// A `region` target names an unknown contig or lies outside it; a gene on a contig the
/// FASTA does not have.
pub const OUT_OF_CONTIG: &str = "E0604";
/// `transcripts:` does not fit the targets or the annotation.
pub const TRANSCRIPT_SELECTION: &str = "E0605";
/// The `mask` file is missing or malformed.
pub const MASK_FILE: &str = "E0606";
/// The id of a `transcript` target is not in the annotation, or names several transcripts.
pub const UNKNOWN_TRANSCRIPT: &str = "E0607";
/// The transcript of a `transcript` target belongs to another gene than the target states.
pub const TRANSCRIPT_GENE: &str = "E0608";
/// A transcript id written with a version the annotation does not have (a `transcript`
/// target, `transcripts: [ids]`, a `transcript(...)` subject).
pub const TRANSCRIPT_VERSION: &str = "E0609";
/// A transcript of `absent_from: [ids]` is not in the annotation, or names several.
pub const JUNCTION_TRANSCRIPT: &str = "E0612";
/// A junction measurement on a gene target tiled over several transcripts, or over none.
pub const JUNCTION_SEVERAL_TRANSCRIPTS: &str = "E0613";
/// A junction measurement on a reference whose annotation has no intron at all.
pub const JUNCTION_NO_INTRONS: &str = "E0614";
/// Keys of the registry entry that are not read.
pub const NOTE_IGNORED_KEYS: &str = "W0600";
/// Registry keys of U-Probe that are accepted without a note and have no effect here: the
/// index lists of 0.7.0, and what `uprobe genome fetch` / `uprobe-upl genome fetch` record.
const UNDERSTOOD_KEYS: &[&str] = &[
    "align_index",
    "jellyfish",
    "description",
    "species",
    "out",
    "source",
];
/// Invalid targets skipped under `--continue-invalid`.
pub const NOTE_SKIPPED_TARGET: &str = "W0601";
/// `transcripts: mane` fell back to the `Ensembl_canonical` transcript.
pub const NOTE_MANE_FALLBACK: &str = "W0602";
/// A gene target whose name the annotation gives to several genes or loci.
pub const NOTE_DUPLICATE_GENE_NAME: &str = "W0603";
/// A target without a junction that a junction measurement counts.
pub const NOTE_NO_JUNCTION: &str = "W0606";
/// Gaps between exons shorter than the minimum intron length, not counted as junctions.
pub const NOTE_SHORT_GAPS: &str = "W0607";

pub const CODES: &[(&str, &str)] = &[
    (NO_REGISTRY, "no reference registry"),
    (UNKNOWN_REFERENCE, "reference not in the registry"),
    (
        REFERENCE_FILE,
        "reference file missing, unreadable or malformed",
    ),
    (UNKNOWN_GENE, "gene target not in the annotation"),
    (
        OUT_OF_CONTIG,
        "region or gene outside the contigs of the FASTA",
    ),
    (
        TRANSCRIPT_SELECTION,
        "`transcripts` does not fit the targets or the annotation",
    ),
    (MASK_FILE, "mask file missing or malformed"),
    (
        UNKNOWN_TRANSCRIPT,
        "transcript target not in the annotation, or ambiguous",
    ),
    (
        TRANSCRIPT_GENE,
        "transcript target of another gene than stated",
    ),
    (
        TRANSCRIPT_VERSION,
        "transcript id written with a version the annotation does not have",
    ),
    (
        JUNCTION_TRANSCRIPT,
        "transcript of `absent_from` not in the annotation, or ambiguous",
    ),
    (
        JUNCTION_SEVERAL_TRANSCRIPTS,
        "junction measurement on a target tiled over several transcripts",
    ),
    (
        JUNCTION_NO_INTRONS,
        "junction measurement on a reference without introns",
    ),
    (
        NOTE_IGNORED_KEYS,
        "keys of the registry entry that are not read",
    ),
    (
        NOTE_SKIPPED_TARGET,
        "invalid target skipped (`--continue-invalid`)",
    ),
    (
        NOTE_MANE_FALLBACK,
        "`mane` fell back to the canonical transcript",
    ),
    (
        NOTE_NO_JUNCTION,
        "target without a junction that a junction measurement counts",
    ),
    (
        NOTE_SHORT_GAPS,
        "annotation gaps shorter than the minimum intron length are not junctions",
    ),
];

/// The measurements of a position against the exon-exon junctions (`upl.md` 9.1).
pub const JUNCTION_MEASURES: &[&str] =
    &["junction_distance", "junction_overhang", "nearest_junction"];

/// One exon-exon junction of the transcript a target is tiled over.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Junction {
    /// The 1-based position on the target of the last base 5' of the junction: the
    /// junction lies between the bases `after` and `after + 1`.
    pub after: i64,
    /// `chrom:donor|acceptor(strand)`: the genome coordinates of the last base 5' and of the
    /// first base 3' of the junction, the contig as the annotation writes it.
    pub place: String,
}

impl Junction {
    /// The junction as the lock file records it.
    pub fn text(&self) -> String {
        format!("{}:{}", self.after, self.place)
    }

    /// The number of genome bases between the two sides (`place` is
    /// `chrom:donor|acceptor(strand)`, a contig name may hold `:`).
    pub fn gap(&self) -> u64 {
        let coordinates = self.place.rsplit(':').next().unwrap_or("");
        let coordinates = coordinates.split('(').next().unwrap_or("");
        match coordinates.split_once('|') {
            Some((a, b)) => match (a.parse::<u64>(), b.parse::<u64>()) {
                (Ok(a), Ok(b)) => a.abs_diff(b).saturating_sub(1),
                _ => 0,
            },
            None => 0,
        }
    }
}

/// The minimum intron length of a reference that does not state `min_intron`
/// (`upl.md` 9.2).
pub const DEFAULT_MIN_INTRON: u32 = upl_check::builtins::DEFAULT_MIN_INTRON;

/// What the junction measurements of a plan take for an intron (`upl.md` 9.2,
/// "Minimum intron length").
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ShortGaps {
    /// The minimum intron length applied, in nt.
    pub min_intron: u32,
    /// Whether the protocol states it (`reference NAME(min_intron: N nt)`).
    pub stated: bool,
    /// Per target of the plan: the gaps between two segments of its sequence that are
    /// shorter and so are no junction, 5'->3', written as a junction is.
    pub per_target: Vec<Vec<Junction>>,
}

impl ShortGaps {
    pub fn any(&self) -> bool {
        self.per_target.iter().any(|gaps| !gaps.is_empty())
    }
}

/// The junctions one `absent_from` setting counts, per target of the plan.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct JunctionSet {
    /// [`junction_filter`] of the measurements that read the set.
    pub filter: String,
    /// In 5'->3' order; empty for a target without such a junction.
    pub per_target: Vec<Vec<Junction>>,
}

/// The transcripts `absent_from` of a junction measurement names, as the subject
/// constructors of `upl.md` 9.1: `(function, fields)`.
fn absent_from(args: &[(String, Value)]) -> Vec<(&str, &[(String, Value)])> {
    fn one(v: &Value) -> Option<(&str, &[(String, Value)])> {
        match v {
            Value::Record {
                function, fields, ..
            } => Some((function.as_str(), fields.as_slice())),
            _ => None,
        }
    }
    match arg(args, "absent_from") {
        Some(Value::List(items)) => items.iter().filter_map(one).collect(),
        Some(v) => one(v).into_iter().collect(),
        None => Vec::new(),
    }
}

fn field<'a>(fields: &'a [(String, Value)], name: &str) -> &'a str {
    match arg(fields, name) {
        Some(Value::Str(s) | Value::Word(s)) => s.trim(),
        _ => "",
    }
}

/// The `absent_from` setting of a junction measurement as text: `all` without the argument,
/// else the constructors as written, joined by `, ` (`sibling_targets()`,
/// `transcript("ID", of: GENE)`). It names the set in [`Bound::junctions`] and in the lock
/// file.
pub fn junction_filter(args: &[(String, Value)]) -> String {
    let named = absent_from(args);
    if named.is_empty() {
        return "all".into();
    }
    named
        .iter()
        .map(|(function, fields)| match *function {
            "transcript" => format!(
                "transcript(\"{}\", of: {})",
                field(fields, "id"),
                field(fields, "of")
            ),
            other => format!("{other}()"),
        })
        .collect::<Vec<_>>()
        .join(", ")
}

/// The arguments of a measurement.
type Args<'a> = &'a [(String, Value)];

/// An intron as what identifies a junction: contig, strand, the last exon base before it and
/// the first exon base after it in genome coordinates.
type Intron = (u32, u8, u32, u32);

/// The introns between the exons of a transcript; abutting exons have none between them.
fn introns(t: &Transcript) -> BTreeSet<Intron> {
    let mut exons: Vec<&Feature> = t.of(Kind::Exon).collect();
    exons.sort_by_key(|f| (f.contig, f.strand, f.start, f.end));
    exons
        .windows(2)
        .filter(|w| {
            w[0].contig == w[1].contig && w[0].strand == w[1].strand && w[1].start > w[0].end + 1
        })
        .map(|w| (w[0].contig, w[0].strand, w[0].end, w[1].start))
        .collect()
}

/// A stretch of genome a tile is made of, 1-based inclusive; `len` bases of it were read
/// (fewer than `end - start + 1` only when the annotation runs past the contig).
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    pub start: u64,
    pub end: u64,
    pub len: usize,
}

/// A sequence windows are enumerated on, 5'->3' in the sense of the target.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tile {
    /// Upper case.
    pub seq: Vec<u8>,
    /// Added to a 1-based position on the tile to give the position on the target.
    pub offset: i64,
    /// `masked: drop`: element `i` counts the masked bases of `seq[..i]`.
    pub masked: Option<Vec<u32>>,
    /// The genome under the tile, 5'->3'; empty for a literal.
    pub pieces: Vec<Piece>,
    /// Contig as the FASTA names it.
    pub chrom: String,
    /// `+` or `-`; 0 for a literal.
    pub strand: u8,
    /// Transcript ids, sorted, joined by `;`.
    pub transcripts: String,
}

/// Where a window of a tile lies.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Place {
    /// The pieces the window lies on, `chrom:start-end(strand)` joined by `;`, 5'->3'.
    pub segment: String,
    /// 1-based position of the window on those pieces joined.
    pub segment_start: i64,
    pub segment_end: i64,
    /// Smallest and largest genome coordinate of the window.
    pub genome_start: i64,
    pub genome_end: i64,
}

impl Tile {
    /// The exon-exon junctions of a spliced tile (one chosen transcript, a `transcript`
    /// target): for each, the number of tile bases 5' of it, so that the junction lies
    /// between bases `n` and `n + 1` (1-based) of the tile. Empty for a tile of one piece.
    pub fn junctions(&self) -> Vec<usize> {
        let mut before = 0;
        let mut out = Vec::new();
        for piece in self.pieces.iter().take(self.pieces.len().saturating_sub(1)) {
            before += piece.len;
            out.push(before);
        }
        out
    }

    /// The place of the window `seq[start..start + len]`; `None` for a literal.
    pub fn place(&self, start: usize, len: usize) -> Option<Place> {
        if self.pieces.is_empty() || len == 0 {
            return None;
        }
        let last_base = start + len - 1;
        let (mut before, mut first, mut last) = (0usize, None, None);
        let mut first_before = 0usize;
        let coordinate = |piece: &Piece, k: usize| -> i64 {
            if self.strand == b'-' {
                piece.end as i64 - k as i64
            } else {
                piece.start as i64 + k as i64
            }
        };
        let (mut a, mut b) = (0i64, 0i64);
        for (i, piece) in self.pieces.iter().enumerate() {
            let end = before + piece.len;
            if first.is_none() && start < end {
                first = Some(i);
                first_before = before;
                a = coordinate(piece, start - before);
            }
            if last_base < end {
                last = Some(i);
                b = coordinate(piece, last_base - before);
                break;
            }
            before = end;
        }
        let (first, last) = (first?, last?);
        let strand = self.strand as char;
        let segment = self.pieces[first..=last]
            .iter()
            .map(|p| format!("{}:{}-{}({strand})", self.chrom, p.start, p.end))
            .collect::<Vec<_>>()
            .join(";");
        let segment_start = (start - first_before) as i64 + 1;
        Some(Place {
            segment,
            segment_start,
            segment_end: segment_start + len as i64 - 1,
            genome_start: a.min(b),
            genome_end: a.max(b),
        })
    }
}

/// Which provenance columns the table carries (`upl.md` 11).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Provenance {
    /// Literal targets only.
    #[default]
    None,
    /// `genome`: `chrom`, `strand`, `genome_start`, `genome_end`.
    Genome,
    /// `mrna`, `cds`, `utr`: also `transcripts`, `segment`, `segment_start`, `segment_end`.
    Transcript,
}

/// One reference file as recorded in `summary.json` and the lock file.
#[derive(Debug, Clone, PartialEq)]
pub struct FileRecord {
    pub path: PathBuf,
    pub size: u64,
    pub sha256: String,
    pub scope: &'static str,
}

impl FileRecord {
    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({
            "path": self.path.display().to_string(), "size": self.size,
            "sha256": self.sha256, "checksum_scope": self.scope,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct ReferenceInfo {
    pub name: String,
    /// The registry file; `None` for an inline reference.
    pub registry: Option<PathBuf>,
    pub fasta: Option<FileRecord>,
    pub gtf: Option<FileRecord>,
    /// Sequences of the FASTA and genes / transcripts of the annotation.
    pub contigs: usize,
    pub genes: usize,
    pub transcripts: usize,
    /// How many of the genes have no name.
    pub unnamed_genes: usize,
    /// Whether the annotation came from its cache, and the seconds the load took.
    pub gtf_from_cache: bool,
    pub gtf_seconds: f64,
}

impl ReferenceInfo {
    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({
            "name": self.name,
            "fasta": self.fasta.as_ref().map(FileRecord::json),
            "gtf": self.gtf.as_ref().map(FileRecord::json),
        })
    }
}

/// The transcripts a gene target's windows come from (0.7.0 `select_transcripts`).
#[derive(Debug, Clone, PartialEq)]
pub struct Chosen {
    /// `all`, `canonical`, `mane` or `list`; `target` for a `transcript` target.
    pub selection: &'static str,
    /// `all`, `MANE_Select`, `Ensembl_canonical` or `listed`; `target` for a `transcript`
    /// target.
    pub chosen_by: &'static str,
    /// For a `transcript` target: the one id, as the annotation writes it (with its version
    /// when the annotation has one).
    pub ids: Vec<String>,
    /// `transcript` targets only: what the lock holds the transcript to.
    pub identity: Option<TranscriptIdentity>,
}

/// What identifies the transcript of a `transcript` target in the lock file (`lock.md` 1).
#[derive(Debug, Clone, PartialEq)]
pub struct TranscriptIdentity {
    /// The gene name of the annotation (equal to the stated gene).
    pub gene: String,
    /// `chrom:start-end(strand)` of every exon of the transcript, 5'->3', joined by `;`.
    pub exons: String,
    /// Bases the windows are cut from (the tiles of the source).
    pub length: usize,
    /// SHA-256 of those bases, the tiles joined by a line feed.
    pub sha256: String,
    /// The `transcript_version` of the annotation, when it gives the version there and not
    /// in the id (Ensembl).
    pub version: Option<String>,
}

impl Chosen {
    pub fn json(&self) -> serde_json::Value {
        let mut json = serde_json::json!({
            "selection": self.selection, "chosen_by": self.chosen_by, "ids": self.ids,
        });
        if let Some(i) = &self.identity {
            json["gene"] = serde_json::json!(i.gene);
            json["exons"] = serde_json::json!(i.exons);
            json["length"] = serde_json::json!(i.length);
            json["sha256"] = serde_json::json!(i.sha256);
            if let Some(version) = &i.version {
                json["version"] = serde_json::json!(version);
            }
        }
        json
    }
}

/// The transcripts of a gene as `(id, spliced sequence)`, or why there are none.
pub type Isoforms = Result<Vec<(String, Vec<u8>)>, String>;

/// A plan bound to its reference.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Bound {
    pub reference: Option<ReferenceInfo>,
    /// Per target of the plan; empty for an invalid target.
    pub tiles: Vec<Vec<Tile>>,
    /// Per target: not in the reference, skipped under `--continue-invalid`.
    pub invalid: Vec<bool>,
    /// Per target: the transcripts of a `gene` target; the transcript of a `transcript`
    /// target (one id, `selection: "target"`).
    pub transcripts: Vec<Option<Chosen>>,
    /// `transcripts:` of the source as written (`all`, `canonical`, `mane`, or the ids).
    pub selection: Option<serde_json::Value>,
    pub provenance: Provenance,
    /// Per target, when the plan has `isoform_coverage` and the target is a gene: every
    /// annotated transcript as spliced 5'->3' RNA (0.7.0 `load_evaluation_transcripts`), or
    /// why the gene cannot be evaluated.
    pub isoforms: Vec<Option<Isoforms>>,
    /// Gene targets whose name the annotation gives to several genes or loci, with the loci
    /// (`chrom:start-end(strand) gene_id`), in target order.
    pub duplicate_gene_names: Vec<(String, Vec<String>)>,
    /// One entry per distinct `absent_from` setting of the junction measurements of the plan
    /// (`upl.md` 9.1); empty for a plan without one.
    pub junctions: std::sync::Arc<Vec<JunctionSet>>,
    /// The minimum intron length the junctions were found with and the gaps it left out;
    /// `None` for a plan without a junction measurement.
    pub short_gaps: Option<ShortGaps>,
    /// Warnings of the binding (`W0600`-`W0607`).
    pub notes: Vec<Diagnostic>,
    /// The subjects of the `subject_*` measurements, per measurement and target
    /// (`upl.md` 9.1); empty for a plan without one.
    pub subjects: crate::subject::Subjects,
}

/// Why binding did not give a bound plan.
#[derive(Debug, Clone, PartialEq)]
pub enum Failure {
    /// The reference itself is not available: nothing ran, nothing is written.
    Fatal(Vec<Diagnostic>),
    /// The run started and stopped at `step` (a 0.7.0 step name): `summary.json` is written
    /// with status `error`.
    Stopped {
        step: &'static str,
        diagnostics: Vec<Diagnostic>,
        /// What is known so far (invalid targets, reference identity).
        bound: Box<Bound>,
    },
}

/// What binding needs from the caller.
#[derive(Debug, Clone, Default)]
pub struct Inputs<'a> {
    pub genomes: Option<&'a Path>,
    pub continue_invalid: bool,
    /// Relative paths of the protocol (`mask:`) are taken from here.
    pub base_dir: Option<&'a Path>,
    pub gtf_cache: CacheMode,
    /// The span of each target in the UPL source.
    pub target_spans: &'a [Span],
}

/// 0.7.0 `read_gtf`: every `chr` is removed from the chromosome name.
pub fn python_chromosome(name: &str) -> String {
    name.replace("chr", "")
}

/// A genomic interval as 0.7.0 keys it: (chromosome without `chr`, start, end, strand).
type Interval = (String, u32, u32, u8);

/// Offset of each segment on the merged segment model of a gene (0.7.0 `segment_offsets`):
/// the union of the segments with the introns removed, read 5'->3'; groups of
/// (chromosome, strand) follow each other in sorted order.
pub fn segment_offsets(intervals: &BTreeSet<Interval>) -> BTreeMap<Interval, i64> {
    let mut groups: BTreeMap<(String, u8), Vec<&Interval>> = BTreeMap::new();
    for interval in intervals {
        groups
            .entry((interval.0.clone(), interval.3))
            .or_default()
            .push(interval);
    }
    let mut offsets = BTreeMap::new();
    let mut position = 0i64;
    for ((_, strand), mut group) in groups {
        group.sort_by_key(|iv| (iv.1, iv.2));
        let mut blocks: Vec<(u32, u32, Vec<&Interval>)> = Vec::new();
        for interval in group {
            match blocks.last_mut() {
                Some(block) if interval.1 <= block.1 => {
                    block.1 = block.1.max(interval.2);
                    block.2.push(interval);
                }
                _ => blocks.push((interval.1, interval.2, vec![interval])),
            }
        }
        if strand == b'-' {
            blocks.reverse();
        }
        for (start, end, segments) in blocks {
            for interval in segments {
                let inside = if strand == b'-' {
                    end - interval.2
                } else {
                    interval.1 - start
                };
                offsets.insert(interval.clone(), position + inside as i64);
            }
            position += end as i64 - start as i64 + 1;
        }
    }
    offsets
}

fn extract_of(plan: &Plan) -> Option<&Extract> {
    match &plan.nodes.first()?.op {
        Op::Extract(x) => Some(x),
        _ => None,
    }
}

/// The shortest window length that has a layout (0.7.0 filters segments by it).
pub fn shortest_window(x: &Extract) -> u64 {
    crate::eval::window_lengths(x)
        .first()
        .map_or(x.length.min, |(len, _)| *len as u64)
}

/// The `transcripts` setting of a source as the summary reports it (`inputs.transcripts`).
pub fn selection_setting(x: &Extract) -> serde_json::Value {
    match arg(&x.source_args, "transcripts") {
        Some(Value::Word(w)) => serde_json::json!(w),
        Some(Value::List(items)) => serde_json::json!(items
            .iter()
            .filter_map(|v| match v {
                Value::Str(s) => Some(s.as_str()),
                _ => None,
            })
            .collect::<Vec<_>>()),
        _ => serde_json::json!("all"),
    }
}

pub(crate) struct Binder<'a> {
    pub(crate) plan: &'a Plan,
    inputs: &'a Inputs<'a>,
    pub(crate) bound: Bound,
}

fn stopped(step: &'static str, diagnostics: Vec<Diagnostic>, bound: Bound) -> Failure {
    Failure::Stopped {
        step,
        diagnostics,
        bound: Box::new(bound),
    }
}

/// The rows of a gene that a source extracts (0.7.0 `gene_segments`), in file order, of the
/// chosen transcripts (`None`: all, the lines without a transcript included).
fn gene_segments<'g>(
    gene: &'g Gene,
    source: &str,
    chosen: Option<&HashSet<&str>>,
) -> Vec<(&'g Transcript, &'g Feature)> {
    let rows: Vec<(&Transcript, &Feature)> = gene
        .features()
        .into_iter()
        .filter(|(t, _)| chosen.is_none_or(|c| !t.id.is_empty() && c.contains(t.id.as_str())))
        .collect();
    let of = |want: &dyn Fn(Kind) -> bool| -> Vec<(&'g Transcript, &'g Feature)> {
        rows.iter().copied().filter(|(_, f)| want(f.kind)).collect()
    };
    match source {
        "mrna" => of(&|k| k == Kind::Exon),
        "utr" => of(&Kind::is_utr),
        _ => {
            let cds = of(&|k| k == Kind::Cds);
            if cds.is_empty() {
                of(&|k| k == Kind::Exon)
            } else {
                cds
            }
        }
    }
}

impl Binder<'_> {
    fn span(&self, target: usize) -> Span {
        self.inputs
            .target_spans
            .get(target)
            .copied()
            .unwrap_or_default()
    }

    /// The sequence of a GTF interval 5'->3' on its strand, upper case (0.7.0 `_read_segment`).
    fn read_segment(
        &self,
        fasta: &Fasta,
        annotation: &Annotation,
        f: &Feature,
        target: usize,
    ) -> Result<(Vec<u8>, String), Diagnostic> {
        let written = &annotation.contigs[f.contig as usize];
        let Some(contig) = fasta.resolve(&python_chromosome(written)) else {
            return Err(Diagnostic::error(
                OUT_OF_CONTIG,
                self.span(target),
                format!(
                    "gene `{}` lies on `{written}`, which the FASTA {} does not have (its \
                     sequences: {})",
                    self.plan.targets[target].gene_name(),
                    fasta.path().display(),
                    preview(fasta.contigs().iter().map(|c| c.name.as_str()))
                ),
            ));
        };
        let mut seq = fasta
            .fetch(contig, f.start as u64, f.end as u64)
            .map_err(|e| Diagnostic::error(REFERENCE_FILE, self.span(target), e.message))?;
        seq.make_ascii_uppercase();
        if f.strand == b'-' {
            seq.reverse();
            for b in &mut seq {
                *b = upl_seq::complement(*b);
            }
        }
        Ok((seq, contig.name.clone()))
    }

    /// Every annotated transcript of a gene as full spliced RNA, in the order the GTF first
    /// names them; `Err`: the 0.7.0 reason why the gene has no evaluation universe.
    pub(crate) fn isoforms(
        &self,
        fasta: &Fasta,
        annotation: &Annotation,
        gene: &Gene,
        target: usize,
    ) -> Isoforms {
        let unnamed = |t: &Transcript| matches!(t.id.trim(), "" | ".");
        if gene.transcripts.is_empty() || gene.transcripts.iter().any(unnamed) {
            return Err("reference annotation has missing transcript IDs".into());
        }
        let mut out = Vec::new();
        for t in &gene.transcripts {
            let only: HashSet<&str> = std::iter::once(t.id.as_str()).collect();
            let exons = gene_segments(gene, "mrna", Some(&only));
            if exons.is_empty() || exons.iter().any(|(_, f)| !matches!(f.strand, b'+' | b'-')) {
                return Err(format!(
                    "transcript {} has missing or invalid exon annotation",
                    t.id
                ));
            }
            if exons.iter().any(|(_, f)| f.start < 1 || f.end < f.start) {
                return Err(format!("transcript {} has invalid exon coordinates", t.id));
            }
            let inconsistent = || {
                format!(
                    "transcript {} is inconsistent with the reference FASTA or annotation",
                    t.id
                )
            };
            let mut distinct: BTreeMap<Interval, &Feature> = BTreeMap::new();
            for (_, f) in &exons {
                let key = (
                    python_chromosome(&annotation.contigs[f.contig as usize]),
                    f.start,
                    f.end,
                    f.strand,
                );
                distinct.entry(key).or_insert(f);
            }
            let mut order: Vec<&Feature> = distinct.values().copied().collect();
            order.sort_by_key(|f| (f.start, f.end));
            let places: BTreeSet<(u32, u8)> = order.iter().map(|f| (f.contig, f.strand)).collect();
            if places.len() != 1 {
                return Err(inconsistent());
            }
            if order[0].strand == b'-' {
                order.reverse();
            }
            let mut sequence = Vec::new();
            for f in order {
                let (seq, _) = self
                    .read_segment(fasta, annotation, f, target)
                    .map_err(|_| inconsistent())?;
                sequence.extend_from_slice(&seq);
            }
            if sequence.is_empty() {
                return Err(format!("transcript {} has no reference sequence", t.id));
            }
            out.push((t.id.clone(), sequence));
        }
        Ok(out)
    }

    fn gene_tiles(
        &self,
        fasta: &Fasta,
        annotation: &Annotation,
        target: usize,
        source: &str,
        chosen: &Chosen,
        lower: u64,
    ) -> Result<Vec<Tile>, Diagnostic> {
        let gene = annotation
            .gene(self.plan.targets[target].gene_name())
            .expect("validated");
        let set: Option<HashSet<&str>> =
            (chosen.selection != "all").then(|| chosen.ids.iter().map(String::as_str).collect());
        let rows = gene_segments(gene, source, set.as_ref());
        let key = |f: &Feature| -> Interval {
            (
                python_chromosome(&annotation.contigs[f.contig as usize]),
                f.start,
                f.end,
                f.strand,
            )
        };
        let strand_of = |f: &Feature| if f.strand == b'-' { b'-' } else { b'+' };
        // One transcript: its segments joined 5'->3' (0.7.0 `extract_spliced`).
        if source != "utr" && chosen.selection != "all" && chosen.ids.len() == 1 {
            let mut distinct: BTreeMap<Interval, &Feature> = BTreeMap::new();
            for (_, f) in &rows {
                distinct.entry(key(f)).or_insert(f);
            }
            let mut order: Vec<&Feature> = distinct.values().copied().collect();
            order.sort_by_key(|f| (f.start, f.end));
            let places: BTreeSet<(u32, u8)> = order.iter().map(|f| (f.contig, f.strand)).collect();
            if places.len() > 1 {
                return Err(Diagnostic::error(
                    TRANSCRIPT_SELECTION,
                    self.span(target),
                    format!(
                        "transcript `{}` of `{}` has segments on {} contigs or strands; it \
                         cannot be tiled as one spliced sequence",
                        chosen.ids[0],
                        gene.name,
                        places.len()
                    ),
                ));
            }
            if order.is_empty() {
                return Ok(Vec::new());
            }
            if order[0].strand == b'-' {
                order.reverse();
            }
            let mut tile = Tile {
                strand: strand_of(order[0]),
                transcripts: chosen.ids[0].clone(),
                ..Tile::default()
            };
            for f in order {
                let (seq, chrom) = self.read_segment(fasta, annotation, f, target)?;
                tile.chrom = chrom;
                tile.pieces.push(Piece {
                    start: f.start as u64,
                    end: f.end as u64,
                    len: seq.len(),
                });
                tile.seq.extend_from_slice(&seq);
            }
            return Ok(vec![tile]);
        }
        let long_enough = |f: &Feature| source == "mrna" || f.len() >= lower;
        let kept: Vec<(&Transcript, &Feature)> =
            rows.into_iter().filter(|(_, f)| long_enough(f)).collect();
        let intervals: BTreeSet<Interval> = kept.iter().map(|(_, f)| key(f)).collect();
        let offsets = segment_offsets(&intervals);
        let mut tiles = Vec::new();
        let tile_of = |f: &Feature, transcripts: String| -> Result<Tile, Diagnostic> {
            let (seq, chrom) = self.read_segment(fasta, annotation, f, target)?;
            Ok(Tile {
                offset: offsets[&key(f)],
                masked: None,
                pieces: vec![Piece {
                    start: f.start as u64,
                    end: f.end as u64,
                    len: seq.len(),
                }],
                chrom,
                strand: strand_of(f),
                transcripts,
                seq,
            })
        };
        if source == "utr" {
            // One tile per UTR line, in file order: a UTR two transcripts share is tiled twice.
            for (t, f) in &kept {
                tiles.push(tile_of(f, t.id.clone())?);
            }
        } else {
            // One tile per distinct segment, in the order of the pandas group-by.
            let mut groups: BTreeMap<Interval, (&Feature, BTreeSet<&str>)> = BTreeMap::new();
            for (t, f) in &kept {
                let entry = groups.entry(key(f)).or_insert((f, BTreeSet::new()));
                if !t.id.is_empty() {
                    entry.1.insert(t.id.as_str());
                }
            }
            for (f, ids) in groups.values() {
                let ids: Vec<&str> = ids.iter().copied().collect();
                tiles.push(tile_of(f, ids.join(";"))?);
            }
        }
        Ok(tiles)
    }
}

impl Binder<'_> {
    /// The junctions every junction measurement of the plan counts, per target
    /// (`upl.md` 9.1). `Err`: the annotation or the targets do not give each target one
    /// spliced transcript (`E0612`-`E0614`).
    fn junction_sets(
        &mut self,
        annotation: &Annotation,
        annotated: &[usize],
    ) -> Result<(), Vec<Diagnostic>> {
        let plan = self.plan;
        // (filter, the measurement arguments, the first measurement that uses it)
        let mut wanted: Vec<(String, Args, String)> = Vec::new();
        let measures = plan.nodes.iter().flat_map(|n| match &n.op {
            Op::Measure(m) => std::slice::from_ref(m),
            Op::Finalize(f) => f.measures.as_slice(),
            _ => &[],
        });
        for m in measures {
            if m.external.is_some() || !JUNCTION_MEASURES.contains(&m.function.as_str()) {
                continue;
            }
            let filter = junction_filter(&m.args);
            if !wanted.iter().any(|w| w.0 == filter) {
                wanted.push((filter, &m.args, plan.columns[m.out].name.clone()));
            }
        }
        let Some((_, _, first)) = wanted.first() else {
            return Ok(());
        };
        let name = self
            .bound
            .reference
            .as_ref()
            .map_or("", |r| r.name.as_str());
        // A reference registered from a transcriptome FASTA: every record is one exon.
        let spliced = annotation
            .genes
            .iter()
            .flat_map(|g| &g.transcripts)
            .any(|t| !introns(t).is_empty());
        if !spliced {
            return Err(vec![Diagnostic::error(
                JUNCTION_NO_INTRONS,
                plan.spans.column(first),
                format!(
                    "`{first}` needs exon-exon junctions, and the annotation of reference \
                     `{name}` has none: every one of its {} transcripts is a single exon, as \
                     in a reference registered from a transcriptome FASTA (`genome add \
                     --transcriptome`), where each transcript is a sequence of its own and \
                     the exon structure is not recorded; use a reference made of a genome \
                     FASTA and its GTF",
                    annotation.transcript_count()
                ),
            )]);
        }
        let mut problems: Vec<Diagnostic> = Vec::new();
        // One transcript per target.
        for &ti in annotated {
            let chosen = self.bound.transcripts[ti].as_ref();
            let ids = chosen.map_or(&[][..], |c| c.ids.as_slice());
            if chosen.is_some_and(|c| c.selection != "all") && ids.len() == 1 {
                continue;
            }
            let how = match chosen {
                Some(c) if c.selection != "all" => format!(
                    "`transcripts: {}` chose {} of its transcripts ({})",
                    c.selection,
                    ids.len(),
                    preview(ids.iter().map(String::as_str))
                ),
                _ => "it is tiled over the merged exons of all its transcripts".to_string(),
            };
            problems.push(Diagnostic::error(
                JUNCTION_SEVERAL_TRANSCRIPTS,
                self.span(ti),
                format!(
                    "`{first}` needs one transcript per target, and for gene `{}` {how}: list \
                     one transcript id for it (`transcripts: [...]`) or name the transcript \
                     as a `transcript` target",
                    plan.targets[ti].gene_name()
                ),
            ));
        }
        // The transcripts `transcript("ID", of: GENE)` names, found as a subject is.
        let ids = wanted
            .iter()
            .any(|w| absent_from(w.1).iter().any(|(f, _)| *f == "transcript"))
            .then(|| crate::subject::Ids::new(annotation));
        let mut listed: Vec<Vec<&str>> = Vec::new();
        for (_, args, measure) in &wanted {
            let mut found = Vec::new();
            for (_, fields) in absent_from(args).iter().filter(|(f, _)| *f == "transcript") {
                let ids = ids.as_ref().expect("built for a transcript");
                match ids.find(field(fields, "id"), field(fields, "of")) {
                    Ok((id, _)) => found.push(id),
                    Err((code, message)) => problems.push(Diagnostic::error(
                        code,
                        plan.spans.column(measure),
                        format!("`absent_from` of `{measure}`: {message}"),
                    )),
                }
            }
            listed.push(found);
        }
        if !problems.is_empty() {
            return Err(problems);
        }
        let n = plan.targets.len();
        let own_id =
            |bound: &Bound, ti: usize| bound.transcripts[ti].as_ref().map(|c| c.ids[0].clone());
        let own: Vec<Option<String>> = (0..n)
            .map(|ti| {
                annotated
                    .contains(&ti)
                    .then(|| own_id(&self.bound, ti))
                    .flatten()
            })
            .collect();
        let min_intron = plan.min_intron.unwrap_or(DEFAULT_MIN_INTRON).max(1) as u64;
        let mut short: Vec<Vec<Junction>> = vec![Vec::new(); n];
        let mut sets = Vec::new();
        for ((filter, args, _), listed) in wanted.iter().zip(&listed) {
            let named = absent_from(args);
            let names = |function: &str| named.iter().any(|(f, _)| *f == function);
            let mut per_target = vec![Vec::new(); n];
            for &ti in annotated {
                let Some(id) = own[ti].as_deref() else {
                    continue;
                };
                let target = &plan.targets[ti];
                let gene_name = target.gene_name();
                let gene = annotation.gene(gene_name).expect("valid");
                let Some(tile) = self.bound.tiles[ti].first() else {
                    continue;
                };
                let Some(at) = gene
                    .transcripts
                    .iter()
                    .filter(|t| t.id == id)
                    .flat_map(|t| t.of(Kind::Exon))
                    .next()
                else {
                    continue;
                };
                // The transcripts whose junctions do not count, as the subjects of
                // `upl.md` 9.1 are read: never the target's own transcript.
                let mut other_ids: BTreeSet<&str> = listed.iter().copied().collect();
                if names("sibling_targets") && target.kind == "transcript" {
                    other_ids.extend(
                        annotated
                            .iter()
                            .filter(|tj| {
                                let other = &plan.targets[**tj];
                                **tj != ti
                                    && other.kind == "transcript"
                                    && other.gene_name() == gene_name
                            })
                            .filter_map(|tj| own[*tj].as_deref()),
                    );
                }
                other_ids.remove(id);
                let all_of_gene = names("sibling_transcripts");
                let others: Vec<&Transcript> = annotation
                    .genes
                    .iter()
                    .filter(|g| !other_ids.is_empty() || std::ptr::eq(*g, gene))
                    .flat_map(|g| g.transcripts.iter().map(move |t| (g, t)))
                    .filter(|(g, t)| {
                        !t.id.is_empty()
                            && t.id != id
                            && (other_ids.contains(t.id.as_str())
                                || (all_of_gene && std::ptr::eq(*g, gene)))
                    })
                    .map(|(_, t)| t)
                    .collect();
                let shared: BTreeSet<Intron> = others.iter().flat_map(|t| introns(t)).collect();
                let minus = tile.strand == b'-';
                let (mut before, mut total) = (0usize, 0usize);
                for pair in tile.pieces.windows(2) {
                    before += pair[0].len;
                    let (donor, acceptor) = if minus {
                        (pair[0].start, pair[1].end)
                    } else {
                        (pair[0].end, pair[1].start)
                    };
                    let (lo, hi) = (donor.min(acceptor), donor.max(acceptor));
                    if hi <= lo + 1 {
                        continue; // abutting pieces: no intron between them
                    }
                    let place = || Junction {
                        after: tile.offset + before as i64,
                        place: format!(
                            "{}:{donor}|{acceptor}({})",
                            annotation.contigs[at.contig as usize], tile.strand as char
                        ),
                    };
                    if hi - lo - 1 < min_intron {
                        // A gap of the annotation too short to be an intron: no junction
                        // under any setting. Recorded once per target.
                        let gap = place();
                        if !short[ti].contains(&gap) {
                            short[ti].push(gap);
                        }
                        continue;
                    }
                    total += 1;
                    if shared.contains(&(at.contig, at.strand, lo as u32, hi as u32)) {
                        continue;
                    }
                    per_target[ti].push(place());
                }
                if per_target[ti].is_empty() {
                    let target = &target.name;
                    let why = if total == 0 && !short[ti].is_empty() {
                        format!(
                            "transcript `{id}` has no exon-exon junction in the sequence the \
                             windows are cut from: the {} gap(s) between its segments are \
                             shorter than `min_intron` ({min_intron} nt)",
                            short[ti].len()
                        )
                    } else if total == 0 {
                        format!(
                            "transcript `{id}` has no exon-exon junction in the sequence the \
                             windows are cut from ({} segment)",
                            tile.pieces.len()
                        )
                    } else {
                        // `sibling_transcripts()`: say how many transcripts that is and
                        // that the result is the usual one, or the reader takes "undefined"
                        // for a failure (it is what a canonical transcript gives).
                        if all_of_gene {
                            format!(
                                "each of the {total} junction(s) of transcript `{id}` is also \
                                 a junction of one of the {} transcript(s) `absent_from` names \
                                 (every other transcript annotated for `{gene_name}`), so none \
                                 is specific to it; this is usual for a canonical transcript: \
                                 to tell particular isoforms apart, name them \
                                 (`sibling_targets()` or `transcript(\"ID\", of: {gene_name})`)",
                                others.len()
                            )
                        } else {
                            format!(
                                "each of the {total} junction(s) of transcript `{id}` is also \
                                 a junction of {}",
                                preview(others.iter().map(|t| t.id.as_str()))
                            )
                        }
                    };
                    self.bound.notes.push(Diagnostic::warning(
                        NOTE_NO_JUNCTION,
                        self.span(ti),
                        format!(
                            "target `{target}`: {why}; `junction_distance` is undefined for \
                             it (a `require` on it removes every candidate of the target) \
                             and `junction_overhang` is 0 nt{}",
                            if filter == "all" {
                                String::new()
                            } else {
                                format!(" (`absent_from: {filter}`)")
                            }
                        ),
                    ));
                }
            }
            sets.push(JunctionSet {
                filter: filter.clone(),
                per_target,
            });
        }
        let gaps = ShortGaps {
            min_intron: min_intron as u32,
            stated: plan.min_intron.is_some(),
            per_target: short,
        };
        if gaps.any() {
            // One warning for the run: the targets and their gaps.
            let listed: Vec<String> = plan
                .targets
                .iter()
                .zip(&gaps.per_target)
                .filter(|(_, found)| !found.is_empty())
                .map(|(t, found)| {
                    let places: Vec<String> = found
                        .iter()
                        .map(|g| format!("after base {} ({}, {} nt)", g.after, g.place, g.gap()))
                        .collect();
                    format!("target `{}`: {}", t.name, places.join(", "))
                })
                .collect();
            let first = plan
                .targets
                .iter()
                .zip(&gaps.per_target)
                .position(|(_, found)| !found.is_empty())
                .unwrap_or(0);
            self.bound.notes.push(Diagnostic::warning(
                NOTE_SHORT_GAPS,
                self.span(first),
                format!(
                    "gaps between exons shorter than `min_intron` ({min_intron} nt{}) are not \
                     counted as junctions: {}. Such a gap is not an intron (an annotation uses it \
                     for a translational frameshift, a correction of the genome sequence or \
                     a gap in the alignment of a pseudogene), and `junction_distance` and `junction_overhang` treat the two segments \
                     around it as one exon. The windows across it are still cut from the \
                     annotated sequence, which lacks the bases of the gap: keep windows off \
                     it with a `require` on `start(site)` and `end(site)`, or write \
                     `reference {name}(min_intron: 1 nt)` to count every gap",
                    if gaps.stated { "" } else { ", the default" },
                    listed.join("; ")
                ),
            ));
        }
        self.bound.short_gaps = Some(gaps);
        self.bound.junctions = std::sync::Arc::new(sets);
        Ok(())
    }
}

/// Why the features of a gene or transcript (`label`) cannot be read from the FASTA: a
/// sequence it does not have, or features past its end.
fn contig_problem(
    fasta: &Fasta,
    annotation: &Annotation,
    label: &str,
    features: &[&Feature],
) -> Option<String> {
    let mut ends: Vec<(u32, u64)> = Vec::new();
    for f in features {
        match ends.iter_mut().find(|(c, _)| *c == f.contig) {
            Some((_, end)) => *end = (*end).max(u64::from(f.end)),
            None => ends.push((f.contig, u64::from(f.end))),
        }
    }
    ends.into_iter().find_map(|(c, end)| {
        let written = &annotation.contigs[c as usize];
        match fasta.resolve(&python_chromosome(written)) {
            None => Some(format!(
                "{label} lies on `{written}`, which the FASTA {} does not have (its \
                 sequences: {})",
                fasta.path().display(),
                preview(fasta.contigs().iter().map(|c| c.name.as_str()))
            )),
            Some(contig) if end > contig.len => Some(format!(
                "the features of {label} end at {end}, after the end of `{}` ({} bases): the \
                 annotation and the FASTA are not of one assembly",
                contig.name, contig.len
            )),
            Some(_) => None,
        }
    })
}

fn preview<'a>(names: impl Iterator<Item = &'a str>) -> String {
    let all: Vec<&str> = names.collect();
    let shown = all.iter().take(8).copied().collect::<Vec<_>>().join(", ");
    if all.len() > 8 {
        format!("{shown}, ... ({} in all)", all.len())
    } else {
        shown
    }
}

/// Up to three gene names close to `name`: a case-only difference first, then by edit
/// distance (at most a third of the length, at least 1).
pub fn close_names<'a>(name: &str, annotation: &'a Annotation) -> Vec<&'a str> {
    let limit = (name.len() / 3).clamp(1, 3);
    let mut found: Vec<(usize, &str)> = Vec::new();
    for gene in &annotation.genes {
        let candidate = gene.name.as_str();
        if candidate.len().abs_diff(name.len()) > limit {
            continue;
        }
        let distance = if candidate.eq_ignore_ascii_case(name) {
            0
        } else {
            upl_check::util::edit_distance(name, candidate)
        };
        if distance <= limit {
            found.push((distance, candidate));
        }
    }
    found.sort();
    found.into_iter().take(3).map(|(_, n)| n).collect()
}

fn without_version(id: &str) -> &str {
    upl_ref::gtf::split_version(id).0
}

/// The start of the hint of `E0600` that only UPL has (an inline reference): the YAML front end
/// leaves out the hint from here to the end of the code span that follows.
pub const INLINE_HINT: &str = "; or name its files in the protocol: ";

/// The registry entry of the plan's reference: from the registry for `reference NAME`, made
/// from the protocol for an inline `reference NAME(fasta: ..., gtf: ...)`.
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedReference {
    pub entry: upl_ref::Entry,
    /// The registry file; `None` for an inline reference.
    pub registry: Option<PathBuf>,
}

impl ResolvedReference {
    /// Where the entry comes from, for messages: `of genomes.yaml`, `named in the protocol`.
    pub fn origin(&self) -> String {
        match &self.registry {
            Some(path) => format!("of {}", path.display()),
            None => "named in the protocol".to_string(),
        }
    }

    /// The arguments of `uprobe-upl reference build` that name this reference:
    /// `NAME --genomes FILE`, or `--fasta F --gtf G --index-dir D` for an inline one.
    pub fn build_args(&self) -> String {
        match &self.registry {
            Some(path) => format!("{} --genomes {}", self.entry.name, path.display()),
            None => {
                let mut out = Vec::new();
                for (flag, path) in [
                    ("--fasta", &self.entry.fasta),
                    ("--gtf", &self.entry.gtf),
                    ("--index-dir", &self.entry.index_dir),
                ] {
                    if let Some(p) = path {
                        out.push(format!("{flag} {}", p.display()));
                    }
                }
                out.join(" ")
            }
        }
    }
}

/// The entry of an inline reference: its paths resolved against `base_dir` (the directory of
/// the protocol file).
pub fn inline_entry(
    name: &str,
    files: &upl_plan::ReferenceFiles,
    base_dir: Option<&Path>,
) -> upl_ref::Entry {
    let resolve = |p: &str| -> PathBuf {
        let path = PathBuf::from(p);
        match base_dir {
            Some(dir) if path.is_relative() => dir.join(path),
            _ => path,
        }
    };
    upl_ref::Entry {
        fasta: Some(resolve(&files.fasta)),
        gtf: files.gtf.as_deref().map(resolve),
        index_dir: files.index_dir.as_deref().map(resolve),
        ..upl_ref::Entry::new(name)
    }
}

/// Resolves the reference of `plan`: the inline files, or `reference NAME` in the registry
/// `genomes`. The error carries its code: `E0600` (no registry, or unreadable), `E0601`
/// (not in the registry).
pub fn resolve_reference(
    plan: &Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
) -> Result<ResolvedReference, (&'static str, String)> {
    let Some(name) = plan.reference.as_deref() else {
        return Err((
            UNKNOWN_REFERENCE,
            "the plan has gene or region targets but no reference".into(),
        ));
    };
    if let Some(files) = &plan.reference_files {
        return Ok(ResolvedReference {
            entry: inline_entry(name, files, base_dir),
            registry: None,
        });
    }
    let Some(registry_path) = genomes else {
        return Err((
            NO_REGISTRY,
            format!(
                "`reference {name}` needs the reference registry, and none was found (searched: \
                 {}). Pass `--genomes FILE` (a genomes.yaml as U-Probe 0.7.0 reads it: \
                 `{name}: {{fasta: PATH, gtf: PATH}}`), set UPL_GENOMES, or register the genome \
                 with `uprobe-upl genome fetch` or `genome add`{INLINE_HINT}`reference \
                 {name}(fasta: \"genome.fa\", gtf: \"genes.gtf\")`",
                upl_ref::registry::searched()
            ),
        ));
    };
    let registry = upl_ref::Registry::load(registry_path).map_err(|e| {
        (
            NO_REGISTRY,
            format!("the reference registry cannot be read: {e}"),
        )
    })?;
    let entry = registry
        .resolve(name)
        .map_err(|e| (UNKNOWN_REFERENCE, e.message))?;
    Ok(ResolvedReference {
        entry: entry.clone(),
        registry: Some(registry.path.clone()),
    })
}

/// Binds `plan` to its reference. A plan whose targets are all literal sequences binds
/// without one.
pub fn bind(plan: &Plan, inputs: &Inputs) -> Result<Bound, Failure> {
    let n = plan.targets.len();
    let mut b = Binder {
        plan,
        inputs,
        bound: Bound {
            tiles: vec![Vec::new(); n],
            invalid: vec![false; n],
            transcripts: vec![None; n],
            ..Bound::default()
        },
    };
    let Some(x) = extract_of(plan) else {
        return Ok(b.bound);
    };
    for (ti, target) in plan.targets.iter().enumerate() {
        if let Some(text) = &target.sequence {
            b.bound.tiles[ti] = vec![Tile {
                seq: text.as_bytes().to_vec(),
                ..Tile::default()
            }];
        }
    }
    let genes: Vec<usize> = (0..n).filter(|t| plan.targets[*t].kind == "gene").collect();
    let named: Vec<usize> = (0..n)
        .filter(|t| plan.targets[*t].kind == "transcript")
        .collect();
    let regions: Vec<usize> = (0..n)
        .filter(|t| plan.targets[*t].kind == "region")
        .collect();
    // A subject read from the annotation (`transcript(...)`, `sibling_transcripts()`) binds
    // the reference also in a protocol whose targets are all literal sequences.
    let subject_annotation = crate::subject::needs_annotation(plan);
    if genes.is_empty() && named.is_empty() && regions.is_empty() {
        if !subject_annotation {
            if let Err(problems) = b.resolve_subjects(None) {
                return Err(stopped("resolve_subjects", problems, b.bound));
            }
            return Ok(b.bound);
        }
    } else {
        b.bound.provenance = if x.source == "genome" {
            Provenance::Genome
        } else {
            Provenance::Transcript
        };
    }

    // 1. The reference.
    // At the `reference` declaration; without one, at the first target that needs it.
    let reference_span = if plan.spans.reference == Span::default() {
        genes
            .iter()
            .chain(&named)
            .chain(&regions)
            .min()
            .map(|t| b.span(*t))
            .unwrap_or_default()
    } else {
        plan.spans.reference
    };
    let fatal = |code: &'static str, message: String| {
        Failure::Fatal(vec![Diagnostic::error(code, reference_span, message)])
    };
    let resolved = resolve_reference(plan, inputs.genomes, inputs.base_dir)
        .map_err(|(code, message)| fatal(code, message))?;
    let (entry, origin) = (&resolved.entry, resolved.origin());
    let name = entry.name.as_str();
    let file_error = |e: upl_ref::RefError| {
        let hint = if e.kind == ErrorKind::Io {
            format!(" (reference `{name}` {origin})")
        } else {
            String::new()
        };
        fatal(REFERENCE_FILE, format!("{}{hint}", e.message))
    };
    let Some(fasta_path) = &entry.fasta else {
        return Err(fatal(
            UNKNOWN_REFERENCE,
            format!("reference `{name}` {origin} has no `fasta`"),
        ));
    };
    let fasta = Fasta::open(fasta_path).map_err(file_error)?;
    let record = |path: &Path| -> Result<FileRecord, Failure> {
        let id = upl_ref::identify(path, upl_ref::FULL_CHECKSUM_LIMIT).map_err(file_error)?;
        Ok(FileRecord {
            path: id.path,
            size: id.size,
            sha256: id.sha256,
            scope: id.scope,
        })
    };
    let mut info = ReferenceInfo {
        name: name.to_string(),
        registry: resolved.registry.clone(),
        fasta: Some(record(fasta_path)?),
        contigs: fasta.contigs().len(),
        ..ReferenceInfo::default()
    };
    // `align_index` and `jellyfish` tell U-Probe which indexes to build during a run. They
    // are understood and have no effect here: a run searches the indexes its measurements
    // need, found under `index_dir` / `indexes` or next to the FASTA, and never builds one
    // (`uprobe-upl reference build` does). Any other key is unknown.
    let unknown: Vec<String> = entry
        .ignored
        .iter()
        .filter(|k| !UNDERSTOOD_KEYS.contains(&k.as_str()))
        .map(|k| format!("`{k}`"))
        .collect();
    if !unknown.is_empty() {
        b.bound.notes.push(Diagnostic::warning(
            NOTE_IGNORED_KEYS,
            reference_span,
            format!(
                "reference `{name}`: the registry key(s) {} are not read (read: `fasta`, `gtf`, \
                 `index_dir`, `indexes`; `align_index` and `jellyfish` are accepted and have no \
                 effect: a run uses the indexes that exist and `uprobe-upl reference build` \
                 builds them; `description`, `species`, `out` and `source` are records of \
                 `genome fetch`)",
                unknown.join(", ")
            ),
        ));
    }
    let annotation = if genes.is_empty() && named.is_empty() && !subject_annotation {
        // The annotation is not read for regions; its identity is recorded when it exists.
        if let Some(gtf) = entry.gtf.as_ref().filter(|p| p.exists()) {
            info.gtf = Some(record(gtf)?);
        }
        None
    } else {
        let Some(gtf) = &entry.gtf else {
            return Err(fatal(
                UNKNOWN_REFERENCE,
                format!(
                    "reference `{name}` {origin} has no `gtf`, and the protocol has {}",
                    if genes.is_empty() && named.is_empty() {
                        "a subject that is a transcript of the annotation"
                    } else {
                        "gene targets"
                    }
                ),
            ));
        };
        let (annotation, report) = Annotation::load(gtf, &inputs.gtf_cache).map_err(file_error)?;
        info.gtf = Some(record(gtf)?);
        // What the off-target searches read: every gene id, the genes without a name too.
        (info.genes, info.transcripts, info.unnamed_genes) = annotation.searched_counts();
        info.gtf_from_cache = report.from_cache;
        info.gtf_seconds = report.parse_seconds + report.cache_seconds;
        Some(annotation)
    };
    b.bound.reference = Some(info);

    // 2. The targets.
    let mut problems: Vec<Diagnostic> = Vec::new();
    for &ti in &genes {
        let annotation = annotation.as_ref().expect("loaded for gene targets");
        let target = &plan.targets[ti].name;
        if let Some(gene) = annotation.gene(target) {
            // The sequences of the gene must be in the FASTA and its features within them
            // (U-Probe `gene_target_problems`): an annotation of another assembly.
            let mut features = gene.features();
            features.sort_by_key(|(_, f)| f.line);
            let features: Vec<&Feature> = features.into_iter().map(|(_, f)| f).collect();
            let label = format!("gene `{target}`");
            if let Some(message) = contig_problem(&fasta, annotation, &label, &features) {
                b.bound.invalid[ti] = true;
                problems.push(Diagnostic::error(OUT_OF_CONTIG, b.span(ti), message));
            }
            continue;
        }
        b.bound.invalid[ti] = true;
        let close = close_names(target, annotation);
        let hint = match close.as_slice() {
            [] => String::new(),
            [one] => format!("; did you mean `{one}`?"),
            many => format!(
                "; close names: {}",
                many.iter()
                    .map(|c| format!("`{c}`"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        };
        let mut d = Diagnostic::error(
            UNKNOWN_GENE,
            b.span(ti),
            format!(
                "gene `{target}` is not in the annotation of reference `{name}` (targets are \
                 matched against the GTF `gene_name`, case-sensitively){hint}"
            ),
        );
        if let (Some(first), Some(span)) = (close.first(), inputs.target_spans.get(ti)) {
            d = d.with_label(*span, format!("the annotation has `{first}`"));
        }
        problems.push(d);
    }
    // `transcript` targets: the id is found once (as written, or without its version), in the
    // gene the target states.
    let mut resolved: Vec<Option<String>> = vec![None; n];
    if !named.is_empty() {
        let annotation = annotation.as_ref().expect("loaded for transcript targets");
        let mut by_id: BTreeMap<&str, Vec<&Gene>> = BTreeMap::new();
        let mut by_base: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
        let mut version_of: BTreeMap<&str, Option<&str>> = BTreeMap::new();
        for gene in &annotation.genes {
            for t in gene.transcripts.iter().filter(|t| !t.id.is_empty()) {
                by_id.entry(t.id.as_str()).or_default().push(gene);
                version_of.entry(t.id.as_str()).or_insert(t.version());
                by_base
                    .entry(without_version(&t.id))
                    .or_default()
                    .insert(t.id.as_str());
            }
        }
        for &ti in &named {
            let target = &plan.targets[ti];
            let (written, stated) = (
                target.transcript.as_deref().unwrap_or_default().trim(),
                target.gene_name(),
            );
            let matched = upl_ref::gtf::match_id(
                written,
                |id| by_id.get_key_value(id).map(|(k, _)| *k),
                |base| {
                    by_base
                        .get(base)
                        .map(|ids| ids.iter().copied().collect())
                        .unwrap_or_default()
                },
                |id| version_of.get(id).copied().flatten(),
            );
            let ids: Vec<&str> = match matched {
                IdMatch::Ids(ids) => ids,
                IdMatch::OtherVersion(found) => {
                    b.bound.invalid[ti] = true;
                    problems.push(Diagnostic::error(
                        TRANSCRIPT_VERSION,
                        b.span(ti),
                        IdMatch::other_version(
                            &format!("transcript `{written}` (target `{}`)", target.name),
                            written,
                            &found,
                        ),
                    ));
                    continue;
                }
            };
            let problem = match ids.as_slice() {
                [] => {
                    let hint = match annotation.gene(stated) {
                        Some(gene) => {
                            let mut own: Vec<&str> = gene
                                .transcripts
                                .iter()
                                .filter(|t| !t.id.is_empty())
                                .map(|t| t.id.as_str())
                                .collect();
                            own.sort_unstable();
                            format!("; gene `{stated}` has: {}", preview(own.into_iter()))
                        }
                        None => format!("; nor is `{stated}` a gene name of it"),
                    };
                    Some((
                        UNKNOWN_TRANSCRIPT,
                        format!(
                            "transcript `{written}` (target `{}`) is not in the annotation of \
                             reference `{name}` (matched against the GTF `transcript_id`, as \
                             written or without its `.N` version){hint}",
                            target.name
                        ),
                    ))
                }
                [id] => match by_id[id].as_slice() {
                    [gene] if gene.name == stated => {
                        let features: Vec<&Feature> = gene
                            .transcripts
                            .iter()
                            .filter(|t| t.id == *id)
                            .flat_map(|t| t.features.iter())
                            .collect();
                        let label = format!("transcript `{id}`");
                        match contig_problem(&fasta, annotation, &label, &features) {
                            Some(message) => Some((OUT_OF_CONTIG, message)),
                            None => {
                                resolved[ti] = Some(id.to_string());
                                None
                            }
                        }
                    }
                    [gene] => Some((
                        TRANSCRIPT_GENE,
                        format!(
                            "transcript `{id}` (target `{}`) belongs to gene `{}` in the \
                             annotation of reference `{name}`, not to `{stated}` as the target \
                             states: correct the id or write `of {}`",
                            target.name, gene.name, gene.name
                        ),
                    )),
                    genes => Some((
                        UNKNOWN_TRANSCRIPT,
                        format!(
                            "transcript `{id}` (target `{}`) is annotated under {} gene names \
                             ({}); it does not name one transcript",
                            target.name,
                            genes.len(),
                            preview(genes.iter().map(|g| g.name.as_str()))
                        ),
                    )),
                },
                many => Some((
                    UNKNOWN_TRANSCRIPT,
                    format!(
                        "transcript `{written}` (target `{}`) matches {} in the annotation; \
                         give the version",
                        target.name,
                        many.join(", ")
                    ),
                )),
            };
            if let Some((code, message)) = problem {
                b.bound.invalid[ti] = true;
                problems.push(Diagnostic::error(code, b.span(ti), message));
            }
        }
    }
    let mut region_of: Vec<Option<(String, u64, u64)>> = vec![None; n];
    for &ti in &regions {
        let text = &plan.targets[ti].name;
        let problem = match upl_ref::parse_region(text) {
            Err(e) => Some(e),
            Ok((chrom, start, end)) => match fasta.contig(&chrom) {
                None => {
                    let alias = fasta.resolve(&chrom).map_or(String::new(), |c| {
                        format!("; the FASTA names it `{}`", c.name)
                    });
                    Some(format!(
                        "region `{text}`: the FASTA of reference `{name}` has no sequence \
                         `{chrom}`{alias} (its sequences: {})",
                        preview(fasta.contigs().iter().map(|c| c.name.as_str()))
                    ))
                }
                Some(contig) if start > contig.len => Some(format!(
                    "region `{text}` starts at {start}, after the end of `{chrom}` ({} bases)",
                    contig.len
                )),
                Some(contig) if end > contig.len => Some(format!(
                    "region `{text}` ends at {end}, after the end of `{chrom}` ({} bases); a \
                     region is never clipped",
                    contig.len
                )),
                Some(_) => {
                    region_of[ti] = Some((chrom, start, end));
                    None
                }
            },
        };
        if let Some(message) = problem {
            b.bound.invalid[ti] = true;
            problems.push(Diagnostic::error(OUT_OF_CONTIG, b.span(ti), message));
        }
    }
    if !problems.is_empty() {
        if !inputs.continue_invalid {
            let last = problems.len() - 1;
            problems[last].message.push_str(
                "; fix the targets, or pass `--continue-invalid` to skip them and design the others",
            );
            return Err(stopped("validate_targets", problems, b.bound));
        }
        for mut d in problems {
            d.severity = upl_syntax::diagnostic::Severity::Warning;
            d.code = NOTE_SKIPPED_TARGET;
            d.message.push_str("; skipped (`--continue-invalid`)");
            b.bound.notes.push(d);
        }
    }

    // 3. The windows of regions.
    if !regions.is_empty() {
        let drop = matches!(arg(&x.source_args, "masked"), Some(Value::Word(w)) if w == "drop");
        let mask = match arg(&x.source_args, "mask") {
            Some(Value::Str(path)) if drop => {
                let path = match inputs.base_dir {
                    Some(dir) if Path::new(path).is_relative() => dir.join(path),
                    _ => PathBuf::from(path),
                };
                match upl_ref::RepeatMask::open(&path) {
                    Ok(mask) => Some(mask),
                    Err(e) => {
                        let d = Diagnostic::error(
                            MASK_FILE,
                            plan.spans.column("site"),
                            format!("the mask cannot be read: {}", e.message),
                        );
                        return Err(stopped("extract_target_regions", vec![d], b.bound));
                    }
                }
            }
            _ => None,
        };
        for &ti in &regions {
            let Some((chrom, start, end)) = &region_of[ti] else {
                continue;
            };
            let contig = fasta.contig(chrom).expect("validated");
            let raw = match fasta.fetch(contig, *start, *end) {
                Ok(raw) => raw,
                Err(e) => {
                    let d = Diagnostic::error(REFERENCE_FILE, b.span(ti), e.message);
                    return Err(stopped("extract_target_regions", vec![d], b.bound));
                }
            };
            let masked = drop.then(|| {
                let flags = mask.as_ref().map(|m| m.flags(chrom, *start, *end));
                let mut prefix = Vec::with_capacity(raw.len() + 1);
                let mut count = 0u32;
                prefix.push(0);
                for (i, base) in raw.iter().enumerate() {
                    let marked = flags.as_ref().is_some_and(|f| f.get(i) == Some(&true));
                    count += u32::from(base.is_ascii_lowercase() || *base == b'N' || marked);
                    prefix.push(count);
                }
                prefix
            });
            let mut seq = raw;
            seq.make_ascii_uppercase();
            b.bound.tiles[ti] = vec![Tile {
                offset: 0,
                masked,
                pieces: vec![Piece {
                    start: *start,
                    end: *end,
                    len: seq.len(),
                }],
                chrom: chrom.clone(),
                strand: b'+',
                transcripts: String::new(),
                seq,
            }];
        }
    }

    // 4. The transcripts and segments of genes.
    let valid: Vec<usize> = genes
        .iter()
        .copied()
        .filter(|t| !b.bound.invalid[*t])
        .collect();
    // A `transcript` target is its own selection: `transcripts:` chooses among the
    // transcripts of `gene` targets only.
    for &ti in &named {
        if let Some(id) = &resolved[ti] {
            b.bound.transcripts[ti] = Some(Chosen {
                selection: "target",
                chosen_by: "target",
                ids: vec![id.clone()],
                identity: None,
            });
        }
    }
    let annotated: Vec<usize> = (0..n)
        .filter(|t| valid.contains(t) || resolved[*t].is_some())
        .collect();
    if let (Some(annotation), false) = (annotation.as_ref(), annotated.is_empty()) {
        // A gene name the GTF gives to several genes or loci is one target (U-Probe
        // `duplicate_gene_loci`): reported, with the loci.
        for &ti in &valid {
            let gene = annotation.gene(&plan.targets[ti].name).expect("valid");
            let mut features = gene.features();
            features.sort_by_key(|(_, f)| f.line);
            let mut loci: Vec<(&str, u32, u8, u32, u32)> = Vec::new();
            for (t, f) in features {
                match loci
                    .iter_mut()
                    .find(|l| l.0 == t.gene_id && l.1 == f.contig && l.2 == f.strand)
                {
                    Some(l) => (l.3, l.4) = (l.3.min(f.start), l.4.max(f.end)),
                    None => loci.push((&t.gene_id, f.contig, f.strand, f.start, f.end)),
                }
            }
            if loci.len() > 1
                && !b
                    .bound
                    .duplicate_gene_names
                    .iter()
                    .any(|d| d.0 == gene.name)
            {
                let loci: Vec<String> = loci
                    .iter()
                    .map(|(id, contig, strand, start, end)| {
                        let chrom = python_chromosome(&annotation.contigs[*contig as usize]);
                        format!("{chrom}:{start}-{end}({}) {id}", *strand as char)
                            .trim()
                            .to_string()
                    })
                    .collect();
                b.bound.notes.push(Diagnostic::warning(
                    NOTE_DUPLICATE_GENE_NAME,
                    b.span(ti),
                    format!(
                        "the annotation gives the name `{}` to {} genes or loci, which are \
                         extracted together as one target: {}",
                        gene.name,
                        loci.len(),
                        loci.join("; ")
                    ),
                ));
                b.bound.duplicate_gene_names.push((gene.name.clone(), loci));
            }
        }
        let setting = arg(&x.source_args, "transcripts");
        if !valid.is_empty() {
            b.bound.selection = Some(selection_setting(x));
        }
        let mut problems: Vec<Diagnostic> = Vec::new();
        let tagged = |gene: &Gene, mane: bool| -> Vec<String> {
            let ids: BTreeSet<&str> = gene
                .transcripts
                .iter()
                .filter(|t| !t.id.is_empty() && if mane { t.mane } else { t.canonical })
                .map(|t| t.id.as_str())
                .collect();
            ids.into_iter().map(String::from).collect()
        };
        match setting {
            Some(Value::List(items)) => {
                // 0.7.0 `_listed_transcripts`: an id is matched as written, else without its
                // version; it must belong to a target.
                let listed: Vec<&str> = items
                    .iter()
                    .filter_map(|v| match v {
                        Value::Str(s) => Some(s.trim()),
                        _ => None,
                    })
                    .collect();
                let mut owner: BTreeMap<&str, &str> = BTreeMap::new();
                let mut version_of: BTreeMap<&str, Option<&str>> = BTreeMap::new();
                for gene in &annotation.genes {
                    for t in gene.transcripts.iter().filter(|t| !t.id.is_empty()) {
                        owner.insert(t.id.as_str(), gene.name.as_str());
                        version_of.entry(t.id.as_str()).or_insert(t.version());
                    }
                }
                let mut by_base: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
                for id in owner.keys() {
                    by_base.entry(without_version(id)).or_default().push(id);
                }
                let target_of = |gene: &str| {
                    valid
                        .iter()
                        .copied()
                        .find(|t| plan.targets[*t].name == gene)
                };
                let mut chosen: BTreeMap<usize, Vec<String>> = BTreeMap::new();
                let mut seen: Vec<&str> = Vec::new();
                for id in listed {
                    if seen.contains(&id) {
                        continue;
                    }
                    seen.push(id);
                    let matched = upl_ref::gtf::match_id(
                        id,
                        |id| owner.get_key_value(id).map(|(k, _)| *k),
                        |base| by_base.get(base).cloned().unwrap_or_default(),
                        |id| version_of.get(id).copied().flatten(),
                    );
                    let matches: Vec<&str> = match matched {
                        IdMatch::Ids(ids) => ids,
                        IdMatch::OtherVersion(found) => {
                            problems.push(Diagnostic::error(
                                TRANSCRIPT_VERSION,
                                plan.spans.column("site"),
                                IdMatch::other_version(
                                    &format!("transcript `{id}` of `transcripts:`"),
                                    id,
                                    &found,
                                ),
                            ));
                            continue;
                        }
                    };
                    let problem = match matches.as_slice() {
                        [] => Some(format!("transcript `{id}` is not in the annotation")),
                        [one] => match target_of(owner[one]) {
                            Some(ti) => {
                                chosen.entry(ti).or_default().push(one.to_string());
                                None
                            }
                            None => Some(format!(
                                "transcript `{id}` belongs to `{}`, which is not a target",
                                owner[one]
                            )),
                        },
                        many => Some(format!(
                            "transcript `{id}` matches {} in the annotation; give the version",
                            many.join(", ")
                        )),
                    };
                    if let Some(message) = problem {
                        problems.push(Diagnostic::error(
                            TRANSCRIPT_SELECTION,
                            plan.spans.column("site"),
                            message,
                        ));
                    }
                }
                for &ti in &valid {
                    match chosen.remove(&ti) {
                        Some(mut ids) => {
                            ids.sort();
                            b.bound.transcripts[ti] = Some(Chosen {
                                selection: "list",
                                chosen_by: "listed",
                                ids,
                                identity: None,
                            });
                        }
                        None => {
                            let gene = annotation.gene(&plan.targets[ti].name).expect("valid");
                            let mut example = tagged(gene, true);
                            if example.is_empty() {
                                example = tagged(gene, false);
                            }
                            if example.is_empty() {
                                example = gene
                                    .transcripts
                                    .iter()
                                    .filter(|t| !t.id.is_empty())
                                    .map(|t| t.id.clone())
                                    .collect();
                                example.sort();
                            }
                            let Some(example) = example.first() else {
                                continue;
                            };
                            problems.push(Diagnostic::error(
                                TRANSCRIPT_SELECTION,
                                b.span(ti),
                                format!(
                                    "no listed transcript belongs to target `{}`; list one of \
                                     its transcripts (e.g. `{example}`) or use `canonical`, \
                                     `mane` or `all`",
                                    gene.name
                                ),
                            ));
                        }
                    }
                }
            }
            Some(Value::Word(w)) if w == "canonical" || w == "mane" => {
                let mane = w == "mane";
                for &ti in &valid {
                    let gene = annotation.gene(&plan.targets[ti].name).expect("valid");
                    if gene.transcripts.iter().all(|t| t.id.is_empty()) {
                        continue; // 0.7.0: a gene without transcript ids is extracted whole
                    }
                    let (mut ids, mut chosen_by) = (Vec::new(), "MANE_Select");
                    if mane {
                        ids = tagged(gene, true);
                    }
                    if ids.is_empty() {
                        ids = tagged(gene, false);
                        chosen_by = "Ensembl_canonical";
                        if mane && !ids.is_empty() {
                            b.bound.notes.push(Diagnostic::warning(
                                NOTE_MANE_FALLBACK,
                                b.span(ti),
                                format!(
                                    "`{}` has no `MANE_Select` transcript; using its \
                                     `Ensembl_canonical` transcript {}",
                                    gene.name,
                                    ids.join(", ")
                                ),
                            ));
                        }
                    }
                    if ids.is_empty() {
                        let wanted = if mane {
                            "`MANE_Select` or `Ensembl_canonical`"
                        } else {
                            "`Ensembl_canonical`"
                        };
                        problems.push(Diagnostic::error(
                            TRANSCRIPT_SELECTION,
                            b.span(ti),
                            format!(
                                "no transcript of `{}` is tagged {wanted} in the annotation; \
                                 list its transcript ids or use `transcripts: all`",
                                gene.name
                            ),
                        ));
                        continue;
                    }
                    b.bound.transcripts[ti] = Some(Chosen {
                        selection: if mane { "mane" } else { "canonical" },
                        chosen_by,
                        ids,
                        identity: None,
                    });
                }
            }
            _ => {}
        }
        if !problems.is_empty() {
            // A protocol error, found before anything is extracted (U-Probe checks the
            // selection in `validate_targets`); `--continue-invalid` does not skip it.
            return Err(stopped("validate_targets", problems, b.bound));
        }
        let lower = shortest_window(x);
        let wants_isoforms = plan.nodes.iter().any(|n| {
            matches!(&n.op, upl_plan::Op::Select(s)
                if s.external.is_none() && s.function == "isoform_coverage")
        });
        for &ti in &annotated {
            let gene = annotation
                .gene(plan.targets[ti].gene_name())
                .expect("valid");
            let chosen = b.bound.transcripts[ti].clone().unwrap_or(Chosen {
                selection: "all",
                chosen_by: "all",
                ids: Vec::new(),
                identity: None,
            });
            if wants_isoforms {
                let isoforms = b.isoforms(&fasta, annotation, gene, ti);
                b.bound.isoforms.resize(n, None);
                b.bound.isoforms[ti] = Some(isoforms);
            }
            match b.gene_tiles(&fasta, annotation, ti, &x.source, &chosen, lower) {
                Ok(tiles) => b.bound.tiles[ti] = tiles,
                Err(d) => return Err(stopped("extract_target_regions", vec![d], b.bound)),
            }
            if chosen.selection == "target" {
                let id = chosen.ids[0].as_str();
                let mut exons: Vec<&Feature> = gene
                    .transcripts
                    .iter()
                    .filter(|t| t.id == id)
                    .flat_map(|t| t.of(Kind::Exon))
                    .collect();
                exons.sort_by_key(|f| (f.start, f.end));
                exons.dedup_by_key(|f| (f.contig, f.start, f.end, f.strand));
                if exons.first().is_some_and(|f| f.strand == b'-') {
                    exons.reverse();
                }
                let exons: Vec<String> = exons
                    .iter()
                    .map(|f| {
                        let chrom = &annotation.contigs[f.contig as usize];
                        format!("{chrom}:{}-{}({})", f.start, f.end, f.strand as char)
                    })
                    .collect();
                let tiles = &b.bound.tiles[ti];
                let joined = tiles
                    .iter()
                    .map(|t| t.seq.as_slice())
                    .collect::<Vec<_>>()
                    .join(&b'\n');
                b.bound.transcripts[ti] = Some(Chosen {
                    identity: Some(TranscriptIdentity {
                        gene: gene.name.clone(),
                        exons: exons.join(";"),
                        length: tiles.iter().map(|t| t.seq.len()).sum(),
                        sha256: crate::sha256_hex(&joined),
                        version: gene
                            .transcripts
                            .iter()
                            .find(|t| t.id == id)
                            .filter(|t| upl_ref::gtf::split_version(&t.id).1.is_none())
                            .and_then(|t| t.version())
                            .map(String::from),
                    }),
                    ..chosen
                });
            } else if chosen.selection == "all" {
                // 0.7.0 records the transcripts that have segments of the source.
                let ids: BTreeSet<&str> = gene_segments(gene, &x.source, None)
                    .into_iter()
                    .filter(|(t, _)| !t.id.is_empty())
                    .map(|(t, _)| t.id.as_str())
                    .collect();
                b.bound.transcripts[ti] = Some(Chosen {
                    ids: ids.into_iter().map(String::from).collect(),
                    ..chosen
                });
            }
        }
        // 5. The junctions the junction measurements count.
        if let Err(problems) = b.junction_sets(annotation, &annotated) {
            return Err(stopped("validate_targets", problems, b.bound));
        }
    }
    // 5. The subjects of the `subject_*` measurements: sequences, so nothing of a target's
    // candidates is needed and two targets may name each other.
    let reference = crate::subject::Reference {
        fasta: &fasta,
        annotation: annotation.as_ref(),
    };
    if let Err(problems) = b.resolve_subjects(Some(&reference)) {
        return Err(stopped("resolve_subjects", problems, b.bound));
    }
    Ok(b.bound)
}

#[cfg(test)]
mod tests {
    use super::{Piece, Tile};

    #[test]
    fn junctions_of_a_spliced_tile() {
        let piece = |start: u64, len: usize| Piece {
            start,
            end: start + len as u64 - 1,
            len,
        };
        let spliced = Tile {
            pieces: vec![piece(101, 300), piece(901, 200), piece(1501, 400)],
            ..Tile::default()
        };
        // Between bases 300 | 301 and 500 | 501 of the tile.
        assert_eq!(spliced.junctions(), vec![300, 500]);
        let one = Tile {
            pieces: vec![piece(101, 300)],
            ..Tile::default()
        };
        assert!(one.junctions().is_empty());
        assert!(Tile::default().junctions().is_empty());
    }
}
