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
        }
    }
    pub fn of(self) -> &'static str {
        match self {
            Kind::BowtieTranscript | Kind::Bowtie2Transcript => "transcript",
            Kind::Bowtie2Genome | Kind::Jellyfish { .. } => "genome",
        }
    }
    /// The program that searches the index, and the one that builds it.
    pub fn programs(self) -> (&'static str, &'static str) {
        match self {
            Kind::BowtieTranscript => ("bowtie", "bowtie-build"),
            Kind::Bowtie2Transcript | Kind::Bowtie2Genome => ("bowtie2", "bowtie2-build"),
            Kind::Jellyfish { .. } => ("jellyfish", "jellyfish"),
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
        }
    }
    /// Parses a word of `--index`: `bowtie`, `bowtie2`, `bowtie2-genome`, `jellyfish[:K[:stranded]]`.
    pub fn parse(word: &str) -> Result<Kind, String> {
        let parts: Vec<&str> = word.trim().split(':').collect();
        match parts.as_slice() {
            ["bowtie"] => Ok(Kind::BowtieTranscript),
            ["bowtie2"] => Ok(Kind::Bowtie2Transcript),
            ["bowtie2-genome"] => Ok(Kind::Bowtie2Genome),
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
                "unknown index `{word}`; expected bowtie, bowtie2, bowtie2-genome or \
                 jellyfish[:K[:stranded]]"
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
        Kind::Jellyfish { .. } => nonempty(path).then(|| vec![path.to_path_buf()]),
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
    Ok(serde_json::json!({
        "index": kind.word(),
        "path": path.display().to_string(),
        "files": names,
        "bytes": bytes,
        "sha256": digest,
        "built_from": built_from,
    }))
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
    let (_, builder) = kind.programs();
    let program = tools.require(
        builder,
        &format!("building the index of {}", kind.needed_by()),
    )?;
    let version = tools.version(builder).unwrap_or_default();
    let dir = path.parent().unwrap_or(Path::new(".")).to_path_buf();
    std::fs::create_dir_all(&dir).map_err(|e| AlignError::io(&dir, e))?;
    let threads = threads.max(1).to_string();
    let mut transcripts = None;
    let fasta_id = FileId::of(&reference.fasta)?;
    let mut gtf_id = None;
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
            let mut command = tools.command(&program);
            command
                .arg("--threads")
                .arg(&threads)
                .arg(&source)
                .arg(&path);
            run_quiet(command, builder)?;
        }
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
            let result = run_quiet(command, "jellyfish count").and_then(|()| {
                std::fs::rename(&temporary, &path).map_err(|e| AlignError::io(&path, e))
            });
            if result.is_err() {
                let _ = std::fs::remove_file(&temporary);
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
    let stamp = serde_json::json!({
        "built_by": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
        "program": builder,
        "version": version,
        "fasta": fasta_id.json(),
        "gtf": gtf_id.as_ref().map(FileId::json),
    });
    let stamp_file = stamp_path(&path);
    std::fs::write(&stamp_file, format!("{stamp:#}\n"))
        .map_err(|e| AlignError::io(&stamp_file, e))?;
    Ok(done(true, transcripts))
}

/// The error for an index that is not there: which index, what needs it, how to build it.
pub fn missing(reference: &Reference, kind: Kind, registry: &Path) -> AlignError {
    AlignError::new(
        ErrorKind::MissingIndex,
        format!(
            "{} needs the {} index of the {} of reference `{}`, which is not built (expected at \
             {}). Build it with `uprobe-upl reference build {} --genomes {} --index {}` \
             (U-Probe 0.7.0 builds the same index with `uprobe build-index`)",
            kind.needed_by(),
            kind.aligner(),
            if kind.of() == "transcript" {
                "transcriptome"
            } else {
                "genome"
            },
            reference.name,
            reference.path(kind).display(),
            reference.name,
            registry.display(),
            kind.word()
        ),
    )
}
