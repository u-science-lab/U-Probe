//! Indexed FASTA: random access through a samtools-style `.fai` index.
//!
//! The index `<fasta>.fai` is used when it exists and is not older than the FASTA; otherwise
//! it is built by one streaming pass and written next to the FASTA (when the directory is
//! not writable the index lives in memory only). Sequence is read by byte range: the genome
//! is never loaded whole. Compressed input (`.gz`, bgzip included) is rejected.

use crate::{ErrorKind, RefError};
use std::cell::RefCell;
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

/// One sequence of the FASTA, as a `.fai` line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    /// The header up to the first white space.
    pub name: String,
    /// Bases.
    pub len: u64,
    /// Byte offset of the first base.
    pub offset: u64,
    /// Bases per line.
    pub line_bases: u64,
    /// Bytes per line, line end included.
    pub line_width: u64,
}

#[derive(Debug)]
pub struct Fasta {
    path: PathBuf,
    contigs: Vec<Contig>,
    by_name: HashMap<String, usize>,
    file: RefCell<std::fs::File>,
    /// Whether this open built the index (false: an existing `.fai` was read).
    pub index_built: bool,
    /// Whether the built index was written next to the FASTA.
    pub index_written: bool,
}

fn fai_path(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(".fai");
    PathBuf::from(name)
}

fn build_index(path: &Path) -> Result<Vec<Contig>, RefError> {
    let file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut contigs: Vec<Contig> = Vec::new();
    let mut line: Vec<u8> = Vec::new();
    let mut position = 0u64;
    // Of the current record: a line shorter than the first was seen (only the last may be).
    let mut short_seen = false;
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| RefError::io(path, e))?;
        if n == 0 {
            break;
        }
        let start = position;
        position += n as u64;
        let mut content = line.as_slice();
        if content.last() == Some(&b'\n') {
            content = &content[..content.len() - 1];
        }
        if content.last() == Some(&b'\r') {
            content = &content[..content.len() - 1];
        }
        if content.first() == Some(&b'>') {
            let header = String::from_utf8_lossy(&content[1..]);
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                return Err(RefError::format(path, "a FASTA record without a name"));
            }
            contigs.push(Contig {
                name,
                len: 0,
                offset: position,
                line_bases: 0,
                line_width: 0,
            });
            short_seen = false;
            continue;
        }
        let Some(current) = contigs.last_mut() else {
            if content.is_empty() {
                continue;
            }
            return Err(RefError::format(
                path,
                "not a FASTA file: the first line does not start with `>`",
            ));
        };
        if content.is_empty() {
            short_seen = true;
            continue;
        }
        if short_seen {
            return Err(RefError::format(
                path,
                format!(
                    "record `{}` has lines of different lengths: it cannot be indexed (re-wrap \
                     the FASTA to a fixed line width)",
                    current.name
                ),
            ));
        }
        if current.len == 0 {
            current.offset = start;
            current.line_bases = content.len() as u64;
            current.line_width = n as u64;
        } else if content.len() as u64 > current.line_bases {
            return Err(RefError::format(
                path,
                format!(
                    "record `{}` has lines of different lengths: it cannot be indexed",
                    current.name
                ),
            ));
        }
        if (content.len() as u64) < current.line_bases || n as u64 != current.line_width {
            short_seen = true;
        }
        current.len += content.len() as u64;
    }
    Ok(contigs)
}

fn read_index(path: &Path) -> Option<Vec<Contig>> {
    let text = std::fs::read_to_string(path).ok()?;
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.is_empty()) {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            return None;
        }
        out.push(Contig {
            name: f[0].to_string(),
            len: f[1].parse().ok()?,
            offset: f[2].parse().ok()?,
            line_bases: f[3].parse().ok()?,
            line_width: f[4].parse().ok()?,
        });
    }
    Some(out)
}

impl Fasta {
    /// Opens an uncompressed FASTA, reading or building its index.
    pub fn open(path: &Path) -> Result<Fasta, RefError> {
        let mut file = std::fs::File::open(path).map_err(|e| RefError::io(path, e))?;
        let mut magic = [0u8; 2];
        let got = file.read(&mut magic).map_err(|e| RefError::io(path, e))?;
        if got == 2 && magic == [0x1f, 0x8b] {
            return Err(RefError::new(
                ErrorKind::Compressed,
                format!(
                    "{}: compressed FASTA (gzip or bgzip) is not supported; decompress it \
                     (`bgzip -d` or `gunzip`) and point the registry at the plain file",
                    path.display()
                ),
            ));
        }
        let fai = fai_path(path);
        let modified = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
        let fresh = match (modified(&fai), modified(path)) {
            (Some(index), Some(fasta)) => index >= fasta,
            _ => false,
        };
        let existing = if fresh { read_index(&fai) } else { None };
        let (contigs, index_built, index_written) = match existing {
            Some(c) => (c, false, false),
            None => {
                let contigs = build_index(path)?;
                let mut text = String::new();
                for c in &contigs {
                    text.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\n",
                        c.name, c.len, c.offset, c.line_bases, c.line_width
                    ));
                }
                let written = std::fs::File::create(&fai)
                    .and_then(|mut f| f.write_all(text.as_bytes()))
                    .is_ok();
                (contigs, true, written)
            }
        };
        let mut by_name = HashMap::new();
        for (i, c) in contigs.iter().enumerate() {
            if by_name.insert(c.name.clone(), i).is_some() {
                return Err(RefError::format(
                    path,
                    format!("the sequence name `{}` occurs twice", c.name),
                ));
            }
        }
        Ok(Fasta {
            path: path.to_path_buf(),
            contigs,
            by_name,
            file: RefCell::new(file),
            index_built,
            index_written,
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    pub fn contigs(&self) -> &[Contig] {
        &self.contigs
    }

    /// The contig with exactly this name.
    pub fn contig(&self, name: &str) -> Option<&Contig> {
        self.by_name.get(name).map(|i| &self.contigs[*i])
    }

    /// The contig an annotation chromosome names: as written, else without or with a `chr`
    /// prefix (0.7.0 `_read_segment`).
    pub fn resolve(&self, name: &str) -> Option<&Contig> {
        self.contig(name)
            .or_else(|| self.contig(&name.replace("chr", "")))
            .or_else(|| self.contig(&format!("chr{name}")))
    }

    /// The bases `start..=end` (1-based) of a contig as they are in the file (case kept),
    /// clipped to the contig: a range past the end gives fewer bases, as pyfaidx slicing.
    pub fn fetch(&self, contig: &Contig, start: u64, end: u64) -> Result<Vec<u8>, RefError> {
        let first = start.max(1) - 1;
        let last = end.min(contig.len);
        if first >= last || contig.line_bases == 0 {
            return Ok(Vec::new());
        }
        let at = |p: u64| {
            contig.offset + (p / contig.line_bases) * contig.line_width + p % contig.line_bases
        };
        let (from, to) = (at(first), at(last - 1) + 1);
        let mut raw = vec![0u8; (to - from) as usize];
        let mut file = self.file.borrow_mut();
        file.seek(SeekFrom::Start(from))
            .and_then(|_| file.read_exact(&mut raw))
            .map_err(|e| RefError::io(&self.path, e))?;
        raw.retain(|b| *b != b'\n' && *b != b'\r');
        if raw.len() as u64 != last - first {
            return Err(RefError::format(
                &self.path,
                format!(
                    "the index does not fit the file at {}:{start}-{end} (delete `{}` to rebuild it)",
                    contig.name,
                    fai_path(&self.path).display()
                ),
            ));
        }
        Ok(raw)
    }
}
