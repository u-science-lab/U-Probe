//! Where the indexes of a reference live, building them, and telling whether they still
//! belong to the reference.
//!
//! The layout is that of U-Probe 0.7.0 (`uprobe/core/genome_paths.py`, `tools/__init__.py`),
//! so that an index built by either program is found and used by the other:
//!
//! ```text
//! <root>/transcript.fa                         records {gene_id}_{transcript_id}
//! <root>/bowtie_transcript/<stem>.*.ebwt       Bowtie 1, transcriptome
//! <root>/bowtie2_transcript/<stem>.*.bt2       Bowtie 2, transcriptome
//! <root>/bowtie2_genome/<stem>.*.bt2           Bowtie 2, genome
//! <root>/jf_genome/<stem>.k<K>.jf              Jellyfish, canonical K-mers
//! <root>/jf_genome/<stem>.k<K>.stranded.jf     Jellyfish, K-mers of the forward strand
//! <root>/upl_transcript/<stem>.fmi             in-process FM-index, transcriptome
//! <root>/upl_genome/<stem>.fmi                 in-process FM-index, genome
//! ```
//!
//! `<root>` is the `index_dir` of the registry entry, else the directory of the FASTA;
//! `<stem>` the FASTA file name without its last extension. `indexes: {bowtie_transcript:
//! PREFIX}` of the entry names an index that exists elsewhere: it is used and never built.
//!
//! Next to an index it builds, this crate writes `<index>.upl.json` with the identity (size,
//! SHA-256) of the FASTA and GTF it was built from. 0.7.0 ignores that file.

use crate::tools::Tools;
use crate::{gtf, AlignError, ErrorKind};
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Files up to this size are hashed whole (`lock.md`, `checksum_scope`).
pub const FULL_HASH_LIMIT: u64 = 256 << 20;

/// A reference of the registry as the index layer needs it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    pub name: String,
    pub fasta: PathBuf,
    pub gtf: Option<PathBuf>,
    pub index_dir: Option<PathBuf>,
    /// `indexes:` of the entry: (`<aligner>_<kind>`, prefix).
    pub indexes: Vec<(String, PathBuf)>,
}

/// One index of a reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Kind {
    /// Bowtie 1 on `transcript.fa` (`mapped_genes(method: end_to_end)`).
    BowtieTranscript,
    /// Bowtie 2 on `transcript.fa` (`mapped_genes(method: local)`).
    Bowtie2Transcript,
    /// Bowtie 2 on the genome (`mapped_sites`).
    Bowtie2Genome,
    /// Jellyfish counts of the genome's k-mers (`kmer_count`); `canonical`: both strands.
    Jellyfish { k: u32, canonical: bool },
    /// The in-process FM-index (`upl-index`) of `transcript.fa`: `mapped_genes` (end to end
    /// and local) with the native back end.
    NativeTranscript,
    /// The in-process FM-index of the genome FASTA: `mapped_sites` with the native back end.
    NativeGenome,
}

const BOWTIE: [&str; 6] = [
    ".1.ebwt",
    ".2.ebwt",
    ".3.ebwt",
    ".4.ebwt",
    ".rev.1.ebwt",
    ".rev.2.ebwt",
];
const BOWTIE2: [&str; 6] = [
    ".1.bt2",
    ".2.bt2",
    ".3.bt2",
    ".4.bt2",
    ".rev.1.bt2",
    ".rev.2.bt2",
];

fn nonempty(path: &Path) -> bool {
    path.metadata().is_ok_and(|m| m.is_file() && m.len() > 0)
}

fn with_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

impl Kind {
    /// The aligner and kind as 0.7.0 names the folder and the `indexes:` key.
    pub fn aligner(self) -> &'static str {
        match self {
            Kind::BowtieTranscript => "bowtie",
            Kind::Bowtie2Transcript | Kind::Bowtie2Genome => "bowtie2",
            Kind::Jellyfish { .. } => "jellyfish",
            Kind::NativeTranscript | Kind::NativeGenome => "upl",
        }
    }
    pub fn of(self) -> &'static str {
        match self {
            Kind::BowtieTranscript | Kind::Bowtie2Transcript | Kind::NativeTranscript => {
                "transcript"
            }
            Kind::Bowtie2Genome | Kind::Jellyfish { .. } | Kind::NativeGenome => "genome",
        }
    }
    /// Built and searched in process, without an external program.
    pub fn native(self) -> bool {
        matches!(self, Kind::NativeTranscript | Kind::NativeGenome)
    }
    /// The program that searches the index, and the one that builds it.
    pub fn programs(self) -> (&'static str, &'static str) {
        match self {
            Kind::BowtieTranscript => ("bowtie", "bowtie-build"),
            Kind::Bowtie2Transcript | Kind::Bowtie2Genome => ("bowtie2", "bowtie2-build"),
            Kind::Jellyfish { .. } => ("jellyfish", "jellyfish"),
            Kind::NativeTranscript | Kind::NativeGenome => {
                (crate::native::PROGRAM, crate::native::PROGRAM)
            }
        }
    }
    /// The word of `reference build --index`.
    pub fn word(self) -> String {
        match self {
            Kind::BowtieTranscript => "bowtie".into(),
            Kind::Bowtie2Transcript => "bowtie2".into(),
            Kind::Bowtie2Genome => "bowtie2-genome".into(),
            Kind::Jellyfish { k, canonical: true } => format!("jellyfish:{k}"),
            Kind::Jellyfish {
                k,
                canonical: false,
            } => format!("jellyfish:{k}:stranded"),
            Kind::NativeTranscript => "native".into(),
            Kind::NativeGenome => "native:genome".into(),
        }
    }
    /// Parses a word of `--index`: `bowtie`, `bowtie2`, `bowtie2-genome`,
    /// `jellyfish[:K[:stranded]]`, `native[:transcriptome|genome]`.
    pub fn parse(word: &str) -> Result<Kind, String> {
        let parts: Vec<&str> = word.trim().split(':').collect();
        match parts.as_slice() {
            ["bowtie"] => Ok(Kind::BowtieTranscript),
            ["bowtie2"] => Ok(Kind::Bowtie2Transcript),
            ["bowtie2-genome"] => Ok(Kind::Bowtie2Genome),
            ["native"] | ["native", "transcriptome"] => Ok(Kind::NativeTranscript),
            ["native", "genome"] => Ok(Kind::NativeGenome),
            ["jellyfish"] => Ok(Kind::Jellyfish {
                k: 35,
                canonical: true,
            }),
            ["jellyfish", k] | ["jellyfish", k, "stranded"] => {
                let k: u32 = k
                    .parse()
                    .map_err(|_| format!("`{word}`: the k of a Jellyfish index is a number"))?;
                Ok(Kind::Jellyfish {
                    k,
                    canonical: parts.len() == 2,
                })
            }
            _ => Err(format!(
                "unknown index `{word}`; expected bowtie, bowtie2, bowtie2-genome, \
                 jellyfish[:K[:stranded]] or native[:transcriptome|genome]"
            )),
        }
    }
    /// The measurement that reads the index, for messages.
    pub fn needed_by(self) -> String {
        match self {
            Kind::BowtieTranscript => "`mapped_genes(method: end_to_end)`".into(),
            Kind::Bowtie2Transcript => "`mapped_genes(method: local)`".into(),
            Kind::Bowtie2Genome => "`mapped_sites`".into(),
            Kind::Jellyfish { k, canonical } => format!(
                "`kmer_count(k: {k} nt, strand: {})`",
                if canonical {
                    "both"
                } else {
                    "sense | antisense"
                }
            ),
            Kind::NativeTranscript => "`mapped_genes` with the native back end".into(),
            Kind::NativeGenome => "`mapped_sites` with the native back end".into(),
        }
    }
}

impl Reference {
    pub fn from_entry(entry: &upl_ref::Entry) -> Result<Reference, AlignError> {
        let fasta = entry.fasta.clone().ok_or_else(|| {
            AlignError::new(
                ErrorKind::MissingIndex,
                format!("reference `{}` has no `fasta` in the registry", entry.name),
            )
        })?;
        Ok(Reference {
            name: entry.name.clone(),
            fasta,
            gtf: entry.gtf.clone(),
            index_dir: entry.index_dir.clone(),
            indexes: entry.indexes.clone(),
        })
    }

    /// The directory holding the derived folders and `transcript.fa`.
    pub fn root(&self) -> PathBuf {
        match &self.index_dir {
            Some(dir) => dir.clone(),
            None => self.fasta.parent().unwrap_or(Path::new(".")).to_path_buf(),
        }
    }

    /// The FASTA file name without its last extension (Python `Path.stem`).
    pub fn stem(&self) -> String {
        self.fasta
            .file_stem()
            .map_or(String::new(), |s| s.to_string_lossy().into_owned())
    }

    /// The prefix of an existing index listed under `indexes:`.
    pub fn pointed(&self, kind: Kind) -> Option<&Path> {
        let key = format!("{}_{}", kind.aligner(), kind.of());
        self.indexes
            .iter()
            .find(|(k, _)| *k == key)
            .map(|(_, p)| p.as_path())
    }

    /// The prefix (Bowtie, Bowtie 2) or file (Jellyfish) of an index. For Jellyfish the
    /// `<stem>.jf` of older U-Probe versions is used when it exists and holds the same k.
    pub fn path(&self, kind: Kind) -> PathBuf {
        if let Some(p) = self.pointed(kind) {
            return p.to_path_buf();
        }
        match kind {
            Kind::Jellyfish { k, canonical } => {
                let dir = self.root().join("jf_genome");
                let path = dir.join(format!(
                    "{}.k{k}{}.jf",
                    self.stem(),
                    if canonical { "" } else { ".stranded" }
                ));
                let legacy = dir.join(format!("{}.jf", self.stem()));
                if !nonempty(&path) && canonical && jellyfish_k(&legacy) == Some(k) {
                    return legacy;
                }
                path
            }
            Kind::NativeTranscript | Kind::NativeGenome => self
                .root()
                .join(format!("{}_{}", kind.aligner(), kind.of()))
                .join(format!("{}.fmi", self.stem())),
            _ => self
                .root()
                .join(format!("{}_{}", kind.aligner(), kind.of()))
                .join(self.stem()),
        }
    }

    /// The `transcript.fa` a transcriptome index is built from: in the root, or in the
    /// folder of the index; the path in the root when neither exists.
    pub fn transcript_fasta(&self, kind: Kind) -> PathBuf {
        let root = self.root();
        let first = root.join("transcript.fa");
        let second = root
            .join(format!("{}_transcript", kind.aligner()))
            .join("transcript.fa");
        if !nonempty(&first) && nonempty(&second) {
            second
        } else {
            first
        }
    }
}

/// The k of a Jellyfish file, from the JSON header it starts with (`key_len` = 2k bits).
pub fn jellyfish_k(path: &Path) -> Option<u32> {
    use std::io::Read;
    let mut head = vec![0u8; 1 << 16];
    let n = std::fs::File::open(path).ok()?.read(&mut head).ok()?;
    let text = String::from_utf8_lossy(&head[..n]);
    let at = text.find("\"key_len\"")?;
    let digits: String = text[at + 9..]
        .chars()
        .skip_while(|c| !c.is_ascii_digit())
        .take_while(char::is_ascii_digit)
        .collect();
    digits.parse::<u32>().ok().map(|bits| bits / 2)
}

/// The files of an index, or `None` when it is missing or incomplete (0.7.0
/// `_bowtie_index_exists`: every file present and not empty, small or large format).
pub fn files(kind: Kind, path: &Path) -> Option<Vec<PathBuf>> {
    let complete = |suffixes: &[&str], large: bool| -> Option<Vec<PathBuf>> {
        let files: Vec<PathBuf> = suffixes
            .iter()
            .map(|s| with_suffix(path, &format!("{s}{}", if large { "l" } else { "" })))
            .collect();
        files.iter().all(|f| nonempty(f)).then_some(files)
    };
    match kind {
        Kind::BowtieTranscript => complete(&BOWTIE, false).or_else(|| complete(&BOWTIE, true)),
        Kind::Bowtie2Transcript | Kind::Bowtie2Genome => {
            complete(&BOWTIE2, false).or_else(|| complete(&BOWTIE2, true))
        }
        Kind::Jellyfish { .. } | Kind::NativeTranscript | Kind::NativeGenome => {
            nonempty(path).then(|| vec![path.to_path_buf()])
        }
    }
}

/// The identity of a reference file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FileId {
    pub size: u64,
    pub sha256: String,
}

impl FileId {
    pub fn of(path: &Path) -> Result<FileId, AlignError> {
        let id = upl_ref::identify(path, FULL_HASH_LIMIT)?;
        Ok(FileId {
            size: id.size,
            sha256: id.sha256,
        })
    }
    fn json(&self) -> serde_json::Value {
        serde_json::json!({"size": self.size, "sha256": self.sha256})
    }
    fn from_json(v: &serde_json::Value) -> Option<FileId> {
        Some(FileId {
            size: v.get("size")?.as_u64()?,
            sha256: v.get("sha256")?.as_str()?.to_string(),
        })
    }
}

/// Where the identity of the files an index was built from is recorded.
pub fn stamp_path(path: &Path) -> PathBuf {
    with_suffix(path, ".upl.json")
}

/// Whether an index belongs to the bound reference.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Freshness {
    /// Built by this program from exactly these files.
    Verified,
    /// No record next to the index (built by 0.7.0 or by hand): used as it is. `older`: the
    /// index is older than a file it derives from.
    Unverified { older: bool },
    /// Built from other files.
    Stale(String),
}

/// Compares the record next to the index with the identity of the bound FASTA (and, for a
/// transcriptome index, GTF).
pub fn freshness(
    kind: Kind,
    path: &Path,
    reference: &Reference,
    fasta: &FileId,
    gtf: Option<&FileId>,
) -> Freshness {
    let stamp = stamp_path(path);
    let recorded: Option<serde_json::Value> = std::fs::read_to_string(&stamp)
        .ok()
        .and_then(|t| serde_json::from_str(&t).ok());
    let Some(recorded) = recorded else {
        let modified = |p: &Path| p.metadata().and_then(|m| m.modified()).ok();
        let index_time = files(kind, path).and_then(|f| f.iter().filter_map(|p| modified(p)).min());
        let mut sources = vec![reference.fasta.clone()];
        if kind.of() == "transcript" {
            sources.extend(reference.gtf.clone());
        }
        let older = sources
            .iter()
            .filter_map(|p| modified(p))
            .any(|t| index_time.is_some_and(|i| i < t));
        return Freshness::Unverified { older };
    };
    let mut checks = vec![("fasta", Some(fasta), &reference.fasta)];
    if kind.of() == "transcript" {
        if let Some(path) = &reference.gtf {
            checks.push(("gtf", gtf, path));
        }
    }
    for (what, current, file) in checks {
        let (Some(was), Some(now)) = (FileId::from_json(&recorded[what]), current) else {
            continue;
        };
        if was != *now {
            return Freshness::Stale(format!(
                "the index {} was built from another {what} than {} (recorded size {} sha256 \
                 {}..., now size {} sha256 {}...)",
                path.display(),
                file.display(),
                was.size,
                &was.sha256[..12.min(was.sha256.len())],
                now.size,
                &now.sha256[..12.min(now.sha256.len())]
            ));
        }
    }
    Freshness::Verified
}

/// The identity of an index for the lock file: its files with sizes, and one SHA-256 over
/// their names, sizes and checksums (whole files up to 256 MiB, else first and last MiB).
pub fn identity(kind: Kind, path: &Path) -> Result<serde_json::Value, AlignError> {
    let list = files(kind, path).ok_or_else(|| {
        AlignError::new(
            ErrorKind::MissingIndex,
            format!("the index {} is missing", path.display()),
        )
    })?;
    let mut hasher = Sha256::new();
    let mut bytes = 0u64;
    let mut names = Vec::new();
    for file in &list {
        let id = upl_ref::identify(file, FULL_HASH_LIMIT)?;
        let name = file
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into_owned());
        hasher.update(format!("{name}\t{}\t{}\n", id.size, id.sha256).as_bytes());
        bytes += id.size;
        names.push(name);
    }
    let digest: String = hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let built_from: serde_json::Value = std::fs::read_to_string(stamp_path(path))
        .ok()
        .and_then(|t| serde_json::from_str(&t).ok())
        .unwrap_or(serde_json::Value::Null);
    let mut identity = serde_json::json!({
        "index": kind.word(),
        "path": path.display().to_string(),
        "files": names,
        "bytes": bytes,
        "sha256": digest,
        "built_from": built_from,
    });
    if kind.native() {
        // What the header of the index says of itself.
        let index = upl_index::Index::open(path).map_err(crate::native::error)?;
        let info = index.info();
        identity["format_version"] = info.format_version.into();
        identity["parameters"] = serde_json::json!({
            "sa_rate": info.sa_rate, "rank_block_rows": info.block_rows,
            "bases": info.bases, "records": info.records, "fragments": info.fragments,
        });
        identity["source"] = serde_json::json!({
            "size": info.source_size, "sha256": info.source_sha256,
        });
    }
    Ok(identity)
}

/// The record names of a transcriptome index, each up to its first white space: Bowtie and
/// Bowtie 2 through `<aligner>-inspect -n`, the in-process index from its header. `Ok(None)`:
/// the inspect program is not installed.
pub fn record_names(
    kind: Kind,
    path: &Path,
    tools: &Tools,
) -> Result<Option<Vec<String>>, AlignError> {
    if kind.native() {
        let index = upl_index::Index::open(path).map_err(crate::native::error)?;
        let records = u32::try_from(index.info().records).unwrap_or(u32::MAX);
        return Ok(Some(
            (0..records)
                .map(|r| index.record_name(r).into_owned())
                .collect(),
        ));
    }
    let program = format!("{}-inspect", kind.aligner());
    let Some(tool) = tools.find(&program) else {
        return Ok(None);
    };
    let out = std::process::Command::new(&tool)
        .arg("-n")
        .arg(path)
        .stdin(std::process::Stdio::null())
        .output()
        .map_err(|e| AlignError::failed(format!("{program} cannot start: {e}")))?;
    if !out.status.success() {
        let stderr = String::from_utf8_lossy(&out.stderr);
        let short: String = stderr.trim().chars().take(300).collect();
        return Err(AlignError::failed(format!(
            "{program} -n {} failed: {short}",
            path.display()
        )));
    }
    Ok(Some(
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .filter_map(|l| l.split_whitespace().next().map(String::from))
            .collect(),
    ))
}

/// Whether the records of a transcriptome index are named `<gene_id>_<transcript_id>` after
/// the annotation, as `mapped_genes` reads the gene of a hit from its record name.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RecordCheck {
    pub records: u64,
    /// Records that name no gene of the annotation.
    pub wrong: u64,
    /// Up to four of them.
    pub examples: Vec<String>,
}

impl RecordCheck {
    /// Checks `names`; `maps`: the record names a gene of the annotation.
    pub fn of(names: &[String], maps: impl Fn(&str) -> bool) -> RecordCheck {
        let mut check = RecordCheck {
            records: names.len() as u64,
            wrong: 0,
            examples: Vec::new(),
        };
        for name in names.iter().filter(|n| !maps(n)) {
            check.wrong += 1;
            if check.examples.len() < 4 {
                check.examples.push(name.clone());
            }
        }
        check
    }
}

/// Where the result of [`RecordCheck`] on an index is kept, so that `<aligner>-inspect`
/// does not run again while the index files and the annotation stay the same.
pub fn record_check_path(path: &Path) -> PathBuf {
    with_suffix(path, ".upl.names.json")
}

/// The files of an index with their sizes and modification times: what the cached
/// [`RecordCheck`] is keyed by, with the annotation's identity.
fn record_check_key(kind: Kind, path: &Path, gtf: &FileId) -> Option<serde_json::Value> {
    let files: Vec<serde_json::Value> = files(kind, path)?
        .iter()
        .map(|f| {
            let meta = f.metadata().ok()?;
            let modified = meta
                .modified()
                .ok()?
                .duration_since(std::time::UNIX_EPOCH)
                .ok()?
                .as_nanos();
            Some(serde_json::json!([
                f.file_name()?.to_string_lossy(),
                meta.len(),
                modified.to_string()
            ]))
        })
        .collect::<Option<_>>()?;
    Some(serde_json::json!({"files": files, "gtf": gtf.json()}))
}

/// The [`RecordCheck`] kept for this index and annotation, if any.
pub fn cached_record_check(kind: Kind, path: &Path, gtf: &FileId) -> Option<RecordCheck> {
    let key = record_check_key(kind, path, gtf)?;
    let text = std::fs::read_to_string(record_check_path(path)).ok()?;
    let kept: serde_json::Value = serde_json::from_str(&text).ok()?;
    if kept.get("key")? != &key {
        return None;
    }
    Some(RecordCheck {
        records: kept.get("records")?.as_u64()?,
        wrong: kept.get("wrong")?.as_u64()?,
        examples: kept
            .get("examples")?
            .as_array()?
            .iter()
            .filter_map(|e| e.as_str().map(String::from))
            .collect(),
    })
}

/// Keeps a [`RecordCheck`] next to the index; a directory that cannot be written is left
/// alone (the check then runs again next time).
pub fn keep_record_check(kind: Kind, path: &Path, gtf: &FileId, check: &RecordCheck) {
    let Some(key) = record_check_key(kind, path, gtf) else {
        return;
    };
    let text = serde_json::json!({
        "key": key, "records": check.records, "wrong": check.wrong,
        "examples": check.examples,
    })
    .to_string();
    let target = record_check_path(path);
    // Unique per process and per call: threads of one process may write it at once.
    static WRITES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let n = WRITES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let temporary = with_suffix(path, &format!(".upl.names.{}.{n}.tmp", std::process::id()));
    if std::fs::write(&temporary, text).is_err() || std::fs::rename(&temporary, &target).is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
}

/// What [`build`] did.
#[derive(Debug, Clone, PartialEq)]
pub struct Built {
    pub kind: Kind,
    pub path: PathBuf,
    /// `false`: a complete index was already there (or is pointed to by `indexes:`).
    pub built: bool,
    pub seconds: f64,
    /// The transcriptome FASTA, when this call wrote it.
    pub transcripts: Option<gtf::TranscriptStats>,
}

fn run_quiet(mut command: std::process::Command, what: &str) -> Result<(), AlignError> {
    let out = command
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::piped())
        .output()
        .map_err(|e| AlignError::failed(format!("{what} cannot start: {e}")))?;
    if out.status.success() {
        return Ok(());
    }
    let text = String::from_utf8_lossy(&out.stderr);
    let tail: Vec<&str> = text.lines().rev().take(6).collect();
    Err(AlignError::failed(format!(
        "{what} failed ({}): {}",
        out.status,
        tail.into_iter().rev().collect::<Vec<_>>().join(" | ")
    )))
}

/// Renames the files `<from>.*` of `dir` to `<to>.*` (`discard`: removes them instead).
fn move_index(dir: &Path, from: &str, to: &str, discard: bool) -> Result<(), AlignError> {
    let entries = std::fs::read_dir(dir).map_err(|e| AlignError::io(dir, e))?;
    let mut names: Vec<String> = entries
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with(from))
        .collect();
    names.sort();
    for name in names {
        let old = dir.join(&name);
        if discard {
            let _ = std::fs::remove_file(&old);
        } else {
            let new = dir.join(format!("{to}{}", &name[from.len()..]));
            std::fs::rename(&old, &new).map_err(|e| AlignError::io(&new, e))?;
        }
    }
    Ok(())
}

/// The lock of an index being built: `.<name>.build.lock` next to it, holding the builder's
/// process id; removed when the build ends, whatever its result.
struct BuildLock(PathBuf);

impl Drop for BuildLock {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

impl BuildLock {
    /// `Ok(None)`: another process built the index while this one waited (`complete`).
    /// The lock of a process that no longer runs on this machine is taken over.
    fn acquire(index: &Path, complete: impl Fn() -> bool) -> Result<Option<BuildLock>, AlignError> {
        use std::io::Write;
        let name = index
            .file_name()
            .map_or(String::new(), |n| n.to_string_lossy().into_owned());
        let lock = index.with_file_name(format!(".{name}.build.lock"));
        let mut announced = false;
        loop {
            match std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&lock)
            {
                Ok(mut file) => {
                    let _ = writeln!(file, "{}", std::process::id());
                    if complete() {
                        // Finished by another process between the caller's check and the lock.
                        drop(BuildLock(lock));
                        return Ok(None);
                    }
                    return Ok(Some(BuildLock(lock)));
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    if complete() && !lock.exists() {
                        return Ok(None);
                    }
                    let holder = std::fs::read_to_string(&lock)
                        .ok()
                        .and_then(|t| t.trim().parse::<u32>().ok());
                    if holder.is_some_and(|pid| !process_runs(pid)) {
                        let _ = std::fs::remove_file(&lock);
                        continue;
                    }
                    if !announced {
                        eprintln!(
                            "waiting for another process to finish building {} (lock {})",
                            index.display(),
                            lock.display()
                        );
                        announced = true;
                    }
                    std::thread::sleep(std::time::Duration::from_millis(500));
                }
                Err(e) => return Err(AlignError::io(&lock, e)),
            }
        }
    }
}

/// Whether a process of this machine still runs (`kill -0`); `true` when that cannot be told.
fn process_runs(pid: u32) -> bool {
    if pid == std::process::id() {
        return true;
    }
    if !cfg!(unix) {
        return true;
    }
    std::process::Command::new("kill")
        .args(["-0", &pid.to_string()])
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .map_or(true, |s| s.success())
}

/// A temporary Jellyfish index of only the k-mers of `sequences`, counted over the whole
/// FASTA in one pass, as 0.7.0 `locus_kmer_index` builds it for `locus_only: true`:
/// `dir/locus_kmers.fa` lists every distinct sequence of at least `k` bases and its reverse
/// complement (`>i`, `>ir`), then `jellyfish count -m K -s SIZE -t N [-C] --if
/// locus_kmers.fa -o locus_kmers.jf FASTA` with `SIZE` = max(1000000, 2 x listed k-mers).
/// A listed k-mer the FASTA lacks has count 0. The counts do not depend on `threads`.
pub fn locus_index(
    fasta: &Path,
    sequences: &[&[u8]],
    k: u32,
    canonical: bool,
    tools: &Tools,
    threads: usize,
    dir: &Path,
) -> Result<PathBuf, AlignError> {
    use std::io::Write;
    let program = tools.require("jellyfish", "`kmer_count(scope: locus)`")?;
    std::fs::create_dir_all(dir).map_err(|e| AlignError::io(dir, e))?;
    let listed = dir.join("locus_kmers.fa");
    let index = dir.join("locus_kmers.jf");
    let mut kmers = 0u64;
    {
        let file = std::fs::File::create(&listed).map_err(|e| AlignError::io(&listed, e))?;
        let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
        let mut seen: std::collections::HashSet<&[u8]> = std::collections::HashSet::new();
        let mut i = 0usize;
        let mut write = |seq: &[u8]| -> std::io::Result<()> {
            writeln!(out, ">{i}")?;
            out.write_all(seq)?;
            writeln!(out, "\n>{i}r")?;
            out.write_all(&crate::reverse_complement(seq))?;
            out.write_all(b"\n")?;
            i += 1;
            Ok(())
        };
        for seq in sequences {
            if seq.len() >= k as usize && seen.insert(seq) {
                kmers += 2 * (seq.len() - k as usize + 1) as u64;
                write(seq).map_err(|e| AlignError::io(&listed, e))?;
            }
        }
        out.flush().map_err(|e| AlignError::io(&listed, e))?;
    }
    let size = kmers.saturating_mul(2).max(1_000_000).to_string();
    let mut command = tools.command(&program);
    command.args([
        "count",
        "-m",
        &k.to_string(),
        "-s",
        &size,
        "-t",
        &threads.max(1).to_string(),
    ]);
    if canonical {
        command.arg("-C");
    }
    command
        .arg("--if")
        .arg(&listed)
        .arg("-o")
        .arg(&index)
        .arg(fasta);
    run_quiet(command, "jellyfish count --if")?;
    if !nonempty(&index) {
        return Err(AlignError::failed(format!(
            "jellyfish count --if left no index at {}",
            index.display()
        )));
    }
    Ok(index)
}

/// Writes `transcript.fa` under a temporary name and renames it: a failed extraction leaves
/// no file behind.
pub fn ensure_transcript_fasta(
    reference: &Reference,
    kind: Kind,
) -> Result<(PathBuf, Option<gtf::TranscriptStats>), AlignError> {
    let path = reference.transcript_fasta(kind);
    if nonempty(&path) {
        return Ok((path, None));
    }
    let gtf_path = reference.gtf.as_ref().ok_or_else(|| {
        AlignError::new(
            ErrorKind::MissingIndex,
            format!(
                "reference `{}` has no `gtf`: the transcriptome cannot be built",
                reference.name
            ),
        )
    })?;
    let fasta = upl_ref::Fasta::open(&reference.fasta)?;
    let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
    std::fs::create_dir_all(&dir).map_err(|e| AlignError::io(&dir, e))?;
    let temporary = dir.join(format!(".transcript-{}.fa", std::process::id()));
    let result = (|| {
        let file = std::fs::File::create(&temporary).map_err(|e| AlignError::io(&temporary, e))?;
        let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
        let stats = gtf::write_transcripts(gtf_path, &fasta, &mut out)?;
        std::io::Write::flush(&mut out).map_err(|e| AlignError::io(&temporary, e))?;
        std::fs::rename(&temporary, &path).map_err(|e| AlignError::io(&path, e))?;
        Ok(stats)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
    }
    result.map(|stats| (path, Some(stats)))
}

/// Builds one index where 0.7.0 would build it, with the command 0.7.0 runs
/// (`bowtie-build --threads N FASTA PREFIX`, `bowtie2-build --threads N FASTA PREFIX`,
/// `jellyfish count -m K -s SIZE -t N [-C] -o FILE FASTA`). A complete index is left alone.
/// The Jellyfish hash is sized for the genome (0.7.0 asks for `1G` entries whatever the
/// genome; the counts do not depend on it).
pub fn build(
    reference: &Reference,
    kind: Kind,
    tools: &Tools,
    threads: usize,
) -> Result<Built, AlignError> {
    build_with_memory(reference, kind, tools, threads, None)
}

/// Reads a memory budget such as `8G` (for [`build_with_memory`]).
pub use upl_index::parse_memory;

/// [`build`], with the memory budget of the native index builder in bytes
/// (`upl_index::default_memory()` when `None`; the other builders ignore it).
pub fn build_with_memory(
    reference: &Reference,
    kind: Kind,
    tools: &Tools,
    threads: usize,
    memory: Option<u64>,
) -> Result<Built, AlignError> {
    let started = Instant::now();
    let path = reference.path(kind);
    let done = |built: bool, transcripts| Built {
        kind,
        path: path.clone(),
        built,
        seconds: started.elapsed().as_secs_f64(),
        transcripts,
    };
    if files(kind, &path).is_some() {
        return Ok(done(false, None));
    }
    if reference.pointed(kind).is_some() {
        return Err(AlignError::new(
            ErrorKind::MissingIndex,
            format!(
                "indexes.{}_{} points to {}, where no complete {} index exists; fix the prefix \
                 or remove the entry so that the index is built",
                kind.aligner(),
                kind.of(),
                path.display(),
                kind.aligner()
            ),
        ));
    }
    if kind.native() {
        return build_native(reference, kind, threads, memory, started);
    }
    let (_, builder) = kind.programs();
    let program = tools.require(
        builder,
        &format!("building the index of {}", kind.needed_by()),
    )?;
    let version = tools.version(builder).unwrap_or_default();
    let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
    std::fs::create_dir_all(&dir).map_err(|e| AlignError::io(&dir, e))?;
    // One builder per index: a second process waits, then finds the index complete.
    let Some(_lock) = BuildLock::acquire(&path, || files(kind, &path).is_some())? else {
        return Ok(done(false, None));
    };
    let threads = threads.max(1).to_string();
    let mut transcripts = None;
    let fasta_id = FileId::of(&reference.fasta)?;
    let mut gtf_id = None;
    // The record is written before the index gets its name: a run that finds the index
    // complete finds the record too.
    let write_stamp = |gtf_id: &Option<FileId>| -> Result<(), AlignError> {
        let stamp = serde_json::json!({
            "built_by": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
            "program": builder,
            "version": version,
            "fasta": fasta_id.json(),
            "gtf": gtf_id.as_ref().map(FileId::json),
        });
        let stamp_file = stamp_path(&path);
        std::fs::write(&stamp_file, format!("{stamp:#}\n"))
            .map_err(|e| AlignError::io(&stamp_file, e))
    };
    match kind {
        Kind::BowtieTranscript | Kind::Bowtie2Transcript | Kind::Bowtie2Genome => {
            let source = if kind == Kind::Bowtie2Genome {
                reference.fasta.clone()
            } else {
                let (source, stats) = ensure_transcript_fasta(reference, kind)?;
                transcripts = stats;
                if let Some(g) = &reference.gtf {
                    gtf_id = Some(FileId::of(g)?);
                }
                source
            };
            // Built under a temporary prefix and renamed: an interrupted build leaves no
            // file that a later run (or a concurrent one) would read as an index.
            let name = path
                .file_name()
                .map_or(String::new(), |n| n.to_string_lossy().into_owned());
            let temporary_name = format!(".{name}.{}.tmp", std::process::id());
            let temporary = dir.join(&temporary_name);
            let mut command = tools.command(&program);
            command
                .arg("--threads")
                .arg(&threads)
                .arg(&source)
                .arg(&temporary);
            let result = run_quiet(command, builder)
                .and_then(|()| write_stamp(&gtf_id))
                .and_then(|()| move_index(&dir, &temporary_name, &name, false));
            if result.is_err() {
                let _ = move_index(&dir, &temporary_name, &name, true);
                let _ = std::fs::remove_file(stamp_path(&path));
            }
            result?;
        }
        Kind::NativeTranscript | Kind::NativeGenome => unreachable!("built in process above"),
        Kind::Jellyfish { k, canonical } => {
            let name = path
                .file_name()
                .map_or(String::new(), |n| n.to_string_lossy().into_owned());
            let temporary = dir.join(format!(".{name}.{}.tmp", std::process::id()));
            let size = fasta_id.size.max(1_000_000).to_string();
            let mut command = tools.command(&program);
            command.args(["count", "-m", &k.to_string(), "-s", &size, "-t", &threads]);
            if canonical {
                command.arg("-C");
            }
            command.arg("-o").arg(&temporary).arg(&reference.fasta);
            let result = run_quiet(command, "jellyfish count")
                .and_then(|()| write_stamp(&gtf_id))
                .and_then(|()| {
                    std::fs::rename(&temporary, &path).map_err(|e| AlignError::io(&path, e))
                });
            if result.is_err() {
                let _ = std::fs::remove_file(&temporary);
                let _ = std::fs::remove_file(stamp_path(&path));
            }
            result?;
        }
    }
    if files(kind, &path).is_none() {
        return Err(AlignError::failed(format!(
            "{builder} left an incomplete index at {}",
            path.display()
        )));
    }
    Ok(done(true, transcripts))
}

/// Builds the in-process FM-index of the transcriptome or the genome (`upl-index`), under the
/// same rules as the external indexes: one builder at a time, a temporary name until it is
/// complete, the record of the reference files next to it.
fn build_native(
    reference: &Reference,
    kind: Kind,
    threads: usize,
    memory: Option<u64>,
    started: Instant,
) -> Result<Built, AlignError> {
    let path = reference.path(kind);
    let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
    std::fs::create_dir_all(&dir).map_err(|e| AlignError::io(&dir, e))?;
    let done = |built: bool, transcripts| Built {
        kind,
        path: path.clone(),
        built,
        seconds: started.elapsed().as_secs_f64(),
        transcripts,
    };
    let Some(_lock) = BuildLock::acquire(&path, || files(kind, &path).is_some())? else {
        return Ok(done(false, None));
    };
    let fasta_id = FileId::of(&reference.fasta)?;
    let (source, transcripts, gtf_id, source_id) = if kind == Kind::NativeGenome {
        (reference.fasta.clone(), None, None, fasta_id.clone())
    } else {
        let (source, stats) = ensure_transcript_fasta(reference, kind)?;
        let gtf_id = reference.gtf.as_deref().map(FileId::of).transpose()?;
        let id = FileId::of(&source)?;
        (source, stats, gtf_id, id)
    };
    let name = path
        .file_name()
        .map_or(String::new(), |n| n.to_string_lossy().into_owned());
    let temporary = dir.join(format!(".{name}.{}.tmp", std::process::id()));
    let options = upl_index::BuildOptions {
        threads: threads.max(1),
        source_sha256: source_id.sha256.clone(),
        memory,
        ..upl_index::BuildOptions::default()
    };
    let result = upl_index::build(&source, &temporary, &options)
        .map_err(crate::native::error)
        .and_then(|_| {
            let stamp = serde_json::json!({
                "built_by": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
                "program": crate::native::PROGRAM,
                "version": crate::native::version(),
                "fasta": fasta_id.json(),
                "gtf": gtf_id.as_ref().map(FileId::json),
                "source": source_id.json(),
            });
            let stamp_file = stamp_path(&path);
            std::fs::write(&stamp_file, format!("{stamp:#}\n"))
                .map_err(|e| AlignError::io(&stamp_file, e))
        })
        .and_then(|()| std::fs::rename(&temporary, &path).map_err(|e| AlignError::io(&path, e)));
    if result.is_err() {
        let _ = std::fs::remove_file(&temporary);
        let _ = std::fs::remove_file(stamp_path(&path));
    }
    result?;
    Ok(done(true, transcripts))
}

/// The error for an index that is not there: which index, what needs it, how to build it.
/// `build_args`: the arguments of `uprobe-upl reference build` that name the reference
/// (`NAME --genomes FILE`, or `--fasta F --gtf G` for an inline reference).
pub fn missing(reference: &Reference, kind: Kind, build_args: &str) -> AlignError {
    AlignError::new(
        ErrorKind::MissingIndex,
        format!(
            "{} needs the {} index of the {} of reference `{}`, which is not built (expected at \
             {}). Build it with `uprobe-upl reference build {} --index {}`{}",
            kind.needed_by(),
            if kind.native() {
                "native"
            } else {
                kind.aligner()
            },
            if kind.of() == "transcript" {
                "transcriptome"
            } else {
                "genome"
            },
            reference.name,
            reference.path(kind).display(),
            build_args,
            kind.word(),
            if kind.native() {
                ""
            } else {
                " (U-Probe 0.7.0 builds the same index with `uprobe build-index`)"
            }
        ),
    )
}
