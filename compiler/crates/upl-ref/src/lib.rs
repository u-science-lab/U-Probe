//! Reference data of the U-Probe compiler.
//!
//! - [`Fasta`]: random access to a genome through its `.fai` index (created when missing);
//!   the genome is never loaded whole. Compressed FASTA is rejected with a clear message.
//! - [`Annotation`]: the transcript models of a GTF (genes by name, transcripts, exons, CDS,
//!   UTRs, the `Ensembl_canonical` and `MANE_Select` tags, biotypes), parsed once and kept in
//!   a binary cache keyed by the size, the modification time and a hash of the first and last
//!   mebibyte of the GTF ([`gtf::CacheKey`]). `.gz` GTFs are read through `flate2`.
//! - [`RepeatMask`]: masked bases given apart from the genome (BED, or a soft-masked FASTA of
//!   loci), as `extracts.target_region.mask` of U-Probe 0.7.0.
//! - [`Registry`]: the reference registry in the 0.7.0 `genomes.yaml` format.
//! - [`identify`]: path, size and checksum of a reference file, for `summary.json` and the
//!   lock file.
//!
//! Coordinates are 1-based and inclusive throughout, as in GTF and in UPL regions.

pub mod fasta;
pub mod gtf;
pub mod mask;
pub mod registry;

pub use fasta::{Contig, Fasta};
pub use gtf::{Annotation, CacheMode, Feature, Gene, Kind, LoadReport, Transcript};
pub use mask::RepeatMask;
pub use registry::{Entry, Registry};

use sha2::{Digest, Sha256};
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// What went wrong with a reference file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorKind {
    /// The file cannot be opened or read.
    Io,
    /// The file is not what its role needs (malformed FASTA, GTF, BED, registry).
    Format,
    /// A compressed FASTA: not supported.
    Compressed,
    /// A name that is not there (a reference of the registry, a contig).
    NotFound,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RefError {
    pub kind: ErrorKind,
    pub message: String,
}

impl RefError {
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> RefError {
        RefError {
            kind,
            message: message.into(),
        }
    }
    pub(crate) fn io(path: &Path, e: std::io::Error) -> RefError {
        RefError::new(ErrorKind::Io, format!("{}: {e}", path.display()))
    }
    pub(crate) fn format(path: &Path, what: impl std::fmt::Display) -> RefError {
        RefError::new(ErrorKind::Format, format!("{}: {what}", path.display()))
    }
}

impl std::fmt::Display for RefError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for RefError {}

/// `chrom:start-end`, 1-based and inclusive (0.7.0 `parse_region`): the chromosome is
/// everything before the last `:` and holds no white space; `1 <= start <= end`.
pub fn parse_region(text: &str) -> Result<(String, u64, u64), String> {
    let text = text.trim();
    let bad = || format!("region `{text}` is not chrom:start-end");
    let (chrom, range) = text.rsplit_once(':').ok_or_else(bad)?;
    let (a, b) = range.split_once('-').ok_or_else(bad)?;
    let digits = |x: &str| !x.is_empty() && x.bytes().all(|c| c.is_ascii_digit());
    if chrom.is_empty() || chrom.contains(char::is_whitespace) || !digits(a) || !digits(b) {
        return Err(bad());
    }
    let (start, end): (u64, u64) = (a.parse().map_err(|_| bad())?, b.parse().map_err(|_| bad())?);
    if start < 1 {
        return Err(format!(
            "region `{text}` starts at {start}; positions are 1-based, the first base is 1"
        ));
    }
    if end < start {
        return Err(format!("region `{text}` ends before it starts"));
    }
    Ok((chrom.to_string(), start, end))
}

const MEBIBYTE: u64 = 1 << 20;

/// Files up to this size get a checksum of every byte; larger ones of the first and last
/// mebibyte only (a human genome would cost seconds on every run).
pub const FULL_CHECKSUM_LIMIT: u64 = 256 * MEBIBYTE;

/// SHA-256 over the first and the last mebibyte of a file (the whole file when it is not
/// longer than two), hex.
pub fn head_tail_sha256(path: &Path) -> Result<(u64, String), RefError> {
    let mut file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
    let size = file.metadata().map_err(|e| RefError::io(path, e))?.len();
    let mut hasher = Sha256::new();
    let mut buffer = vec![0u8; MEBIBYTE as usize];
    let mut feed = |file: &mut std::fs::File, mut left: u64| -> std::io::Result<()> {
        while left > 0 {
            let n = file.read(&mut buffer[..left.min(MEBIBYTE) as usize])?;
            if n == 0 {
                break;
            }
            hasher.update(&buffer[..n]);
            left -= n as u64;
        }
        Ok(())
    };
    if size <= 2 * MEBIBYTE {
        feed(&mut file, size).map_err(|e| RefError::io(path, e))?;
    } else {
        feed(&mut file, MEBIBYTE).map_err(|e| RefError::io(path, e))?;
        file.seek(SeekFrom::Start(size - MEBIBYTE))
            .map_err(|e| RefError::io(path, e))?;
        feed(&mut file, MEBIBYTE).map_err(|e| RefError::io(path, e))?;
    }
    Ok((size, hex(&hasher.finalize())))
}

pub(crate) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// The identity of a reference file as recorded in `summary.json` and the lock file.
#[derive(Debug, Clone, PartialEq)]
pub struct FileIdentity {
    pub path: PathBuf,
    pub size: u64,
    pub sha256: String,
    /// `full`, or `head-tail-1MiB` for a file above [`FULL_CHECKSUM_LIMIT`].
    pub scope: &'static str,
}

/// Size and checksum of `path`: SHA-256 of the whole file up to `full_limit` bytes, of its
/// first and last mebibyte above.
pub fn identify(path: &Path, full_limit: u64) -> Result<FileIdentity, RefError> {
    let size = std::fs::metadata(path)
        .map_err(|e| RefError::io(path, e))?
        .len();
    let (sha256, scope) = if size <= full_limit {
        let mut file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
        let mut hasher = Sha256::new();
        let mut buffer = vec![0u8; MEBIBYTE as usize];
        loop {
            let n = file.read(&mut buffer).map_err(|e| RefError::io(path, e))?;
            if n == 0 {
                break;
            }
            hasher.update(&buffer[..n]);
        }
        (hex(&hasher.finalize()), "full")
    } else {
        (head_tail_sha256(path)?.1, "head-tail-1MiB")
    };
    Ok(FileIdentity {
        path: path.to_path_buf(),
        size,
        sha256,
        scope,
    })
}

/// The text of a table, through gzip (several members included) when its name ends in
/// `.gz` in any case: the rule of 0.7.0 (`gene_expression.read_table`, pandas' inference).
pub fn read_table_text(path: &Path) -> Result<String, RefError> {
    use std::io::Read;
    let file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
    let gz = path
        .file_name()
        .is_some_and(|n| n.to_string_lossy().to_lowercase().ends_with(".gz"));
    let mut text = String::new();
    if gz {
        flate2::read::MultiGzDecoder::new(file).read_to_string(&mut text)
    } else {
        std::io::BufReader::new(file).read_to_string(&mut text)
    }
    .map_err(|e| RefError::io(path, e))?;
    Ok(text)
}

/// Opens a text file, through gzip when its name ends in `.gz`.
pub(crate) fn open_text(path: &Path) -> Result<Box<dyn std::io::BufRead>, RefError> {
    let file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
    if path.extension().is_some_and(|e| e == "gz") {
        Ok(Box::new(std::io::BufReader::with_capacity(
            1 << 16,
            flate2::read::MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(std::io::BufReader::with_capacity(1 << 16, file)))
    }
}

/// What is wrong with the expression table of a `sample`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum TableFault {
    /// There is no such file.
    Missing(String),
    /// The file cannot be read, lacks a named column, or its value column is not numeric.
    Format(String),
}

impl TableFault {
    pub fn message(&self) -> &str {
        match self {
            TableFault::Missing(m) | TableFault::Format(m) => m,
        }
    }
}

/// The rows of the expression table of a `sample`, with the positions of its named columns.
#[derive(Debug)]
pub struct ExpressionRows {
    pub header: Vec<String>,
    /// The non-empty lines after the header, split into cells.
    pub rows: Vec<Vec<String>>,
    /// The positions of the `ids` columns, in the order given.
    pub id_columns: Vec<usize>,
    /// The position of the `value` column.
    pub value_at: usize,
}

impl ExpressionRows {
    /// The value of a row; `None` for an empty cell.
    pub fn number(&self, row: &[String]) -> Option<f64> {
        row.get(self.value_at)
            .filter(|c| !c.is_empty())
            .and_then(|c| c.trim().parse::<f64>().ok())
            .filter(|v| !v.is_nan())
    }
}

/// Reads the expression table of a `sample` (0.7.0 `gene_expression.read_table`): TSV, or CSV
/// when the name contains `.csv`; gzip by name; a GCT file starts with a version and a size
/// line, other tables may start with `#` lines; cells may be double-quoted. The `ids` and
/// `value` columns must be in the header, and the value column must hold numbers (at least
/// one; empty cells are skipped). `shown` is the path as written in the protocol, for
/// messages. Used by `check` (`E0518`, `E0519`) and by the executor (`E0754`), so that both
/// accept the same files.
pub fn read_expression_table(
    path: &Path,
    shown: &str,
    ids: &[String],
    value_column: &str,
) -> Result<ExpressionRows, TableFault> {
    let name = path
        .file_name()
        .map_or(String::new(), |n| n.to_string_lossy().to_lowercase());
    let content = read_table_text(path).map_err(|e| {
        let message = format!("sample file {}", e.message);
        if path.exists() {
            TableFault::Format(message)
        } else {
            TableFault::Missing(message)
        }
    })?;
    let mut lines = content.lines().peekable();
    if lines.peek().is_some_and(|l| l.starts_with("#1.")) {
        lines.next();
        lines.next();
    } else {
        while lines.peek().is_some_and(|l| l.starts_with('#')) {
            lines.next();
        }
    }
    let sep = if name.contains(".csv") { ',' } else { '\t' };
    let unquote = |c: &str| {
        let c = c.trim_end_matches('\r');
        if c.len() >= 2 && c.starts_with('"') && c.ends_with('"') {
            c[1..c.len() - 1].to_string()
        } else {
            c.to_string()
        }
    };
    let header: Vec<String> = lines.next().unwrap_or("").split(sep).map(unquote).collect();
    let column = |wanted: &str, option: &str| {
        header.iter().position(|h| h == wanted).ok_or_else(|| {
            TableFault::Format(format!(
                "sample file {shown}: {option} `{wanted}` is not a column; columns: {}",
                header.join(", ")
            ))
        })
    };
    let id_columns = ids
        .iter()
        .map(|c| column(c, "ids"))
        .collect::<Result<Vec<usize>, TableFault>>()?;
    let value_at = column(value_column, "value")?;
    let rows: Vec<Vec<String>> = lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split(sep).map(unquote).collect())
        .collect();
    let table = ExpressionRows {
        header,
        rows,
        id_columns,
        value_at,
    };
    let mut present = table
        .rows
        .iter()
        .filter(|r| r.get(value_at).is_some_and(|c| !c.is_empty()))
        .peekable();
    if present.peek().is_none() || present.any(|r| table.number(r).is_none()) {
        return Err(TableFault::Format(format!(
            "sample file {shown}: the value column `{value_column}` is not numeric"
        )));
    }
    Ok(table)
}
