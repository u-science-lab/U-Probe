//! The exon lines of a GTF as U-Probe reads them for the transcriptome.
//!
//! U-Probe names the records of `transcript.fa` `{gene_id}_{transcript_id}` and reads the gene
//! of an alignment back from the record name: the gene id of the annotation that the name
//! starts with (`offtarget.GeneAnnotation.gene_of`; a gene id may hold underscores). Gene
//! names, biotypes and transcripts are keyed by the whole gene id
//! (`offtarget._read_genes`). This module reproduces both readers; it does not go through
//! `upl_ref::Annotation`, which is keyed by gene *name* and leaves out genes without one,
//! while the transcriptome holds every gene that has an id.

use crate::{reverse_complement_iupac, AlignError};
use std::collections::{BTreeSet, HashMap};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use upl_ref::Fasta;

/// The value of a GTF attribute: the regular expression `(?:^|;)\s*KEY\s+"([^"\r\n]*)"` of
/// 0.7.0, first match. A key is matched whole (`gene` does not match `gene_name`), only at
/// the start of the column or after a `;`.
pub fn attribute<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    let bytes = info.as_bytes();
    let space = |b: u8| b.is_ascii_whitespace() || b == 0x0b;
    let mut at = 0usize;
    loop {
        let mut i = at;
        while i < bytes.len() && space(bytes[i]) {
            i += 1;
        }
        if bytes[i..].starts_with(key.as_bytes()) {
            let after_key = i + key.len();
            let mut j = after_key;
            while j < bytes.len() && space(bytes[j]) {
                j += 1;
            }
            if j > after_key && j < bytes.len() && bytes[j] == b'"' {
                let begin = j + 1;
                let mut k = begin;
                while k < bytes.len() && !matches!(bytes[k], b'"' | b'\r' | b'\n') {
                    k += 1;
                }
                if k < bytes.len() && bytes[k] == b'"' {
                    return Some(&info[begin..k]);
                }
            }
        }
        match bytes[at..].iter().position(|b| *b == b';') {
            Some(p) => at += p + 1,
            None => return None,
        }
    }
}

fn nonempty<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    attribute(info, key)
        .map(str::trim)
        .filter(|v| !v.is_empty())
}

/// The digits of the first `GeneID:<digits>` (RefSeq annotations without `gene_id`).
fn gene_number(info: &str) -> Option<&str> {
    let mut from = 0;
    while let Some(p) = info[from..].find("GeneID:") {
        let begin = from + p + "GeneID:".len();
        let digits = info[begin..].bytes().take_while(u8::is_ascii_digit).count();
        if digits > 0 {
            return Some(&info[begin..begin + digits]);
        }
        from = begin;
    }
    None
}

/// The gene id of an exon line with the fallbacks of 0.7.0: `gene_id`, else the NCBI
/// `GeneID`, else `gene_name`, else `gene`.
pub fn gene_id(info: &str) -> Option<&str> {
    nonempty(info, "gene_id")
        .or_else(|| gene_number(info))
        .or_else(|| nonempty(info, "gene_name"))
        .or_else(|| nonempty(info, "gene"))
}

/// The gene of a `transcript.fa` record `{gene_id}_{transcript_id}` given the gene ids
/// (U-Probe `gene_of_record`): the longest known gene id that the record starts with, followed
/// by `_`; a record of no known gene reads up to its first underscore.
pub fn gene_of_record(record: &str, known: impl Fn(&str) -> bool) -> &str {
    let mut cut = record.rfind('_');
    while let Some(at) = cut.filter(|at| *at > 0) {
        if known(&record[..at]) {
            return &record[..at];
        }
        cut = record[..at].rfind('_');
    }
    record.split('_').next().unwrap_or(record)
}

/// One exon line.
pub struct Exon<'a> {
    pub chrom: &'a str,
    pub start: u64,
    pub end: u64,
    pub strand: &'a str,
    pub info: &'a str,
}

/// Calls `f` for every exon line of the GTF, in file order.
pub fn for_each_exon(
    gtf: &Path,
    mut f: impl FnMut(&Exon) -> Result<(), AlignError>,
) -> Result<(), AlignError> {
    let file = std::fs::File::open(gtf).map_err(|e| AlignError::io(gtf, e))?;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let mut line = String::new();
    loop {
        line.clear();
        if reader
            .read_line(&mut line)
            .map_err(|e| AlignError::io(gtf, e))?
            == 0
        {
            return Ok(());
        }
        if line.starts_with('#') {
            continue;
        }
        let mut fields = line.splitn(9, '\t');
        let (
            Some(chrom),
            Some(_),
            Some(kind),
            Some(start),
            Some(end),
            Some(_),
            Some(strand),
            Some(_),
            Some(info),
        ) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        )
        else {
            continue;
        };
        if kind != "exon" {
            continue;
        }
        let (Ok(start), Ok(end)) = (start.trim().parse::<u64>(), end.trim().parse::<u64>()) else {
            continue;
        };
        f(&Exon {
            chrom,
            start,
            end,
            strand,
            info,
        })?;
    }
}

/// Names, biotypes and transcripts of the genes of the transcriptome, by gene key
/// (0.7.0 `offtarget.GeneAnnotation`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct GeneTable {
    /// Gene key -> gene name (`gene_name`, else `gene`); `None` when no exon line names it.
    pub names: HashMap<String, Option<String>>,
    /// Gene key -> `gene_biotype` or `gene_type` of the first exon line that has one.
    pub biotypes: HashMap<String, String>,
    /// Gene key -> (`transcript.fa` record, transcript id), in order of first appearance.
    pub records: HashMap<String, Vec<(String, String)>>,
    /// `transcript.fa` record -> gene key, as the GTF pairs them.
    record_gene: HashMap<String, String>,
    keys_by_name: HashMap<String, BTreeSet<String>>,
}

impl GeneTable {
    pub fn read(gtf: &Path) -> Result<GeneTable, AlignError> {
        let mut t = GeneTable::default();
        for_each_exon(gtf, |exon| {
            let info = exon.info;
            let Some(id) = gene_id(info) else {
                return Ok(());
            };
            let key = id;
            let named = t.names.get(key).is_some_and(Option::is_some);
            if !named {
                let name = nonempty(info, "gene_name").or_else(|| nonempty(info, "gene"));
                t.names.insert(key.to_string(), name.map(String::from));
            }
            if !t.biotypes.contains_key(key) {
                if let Some(b) =
                    nonempty(info, "gene_biotype").or_else(|| nonempty(info, "gene_type"))
                {
                    t.biotypes.insert(key.to_string(), b.to_string());
                }
            }
            if let Some(transcript) = nonempty(info, "transcript_id") {
                let record = format!("{id}_{transcript}");
                let list = t.records.entry(key.to_string()).or_default();
                if !list.iter().any(|(r, _)| *r == record) {
                    t.record_gene
                        .entry(record.clone())
                        .or_insert_with(|| key.to_string());
                    list.push((record, transcript.to_string()));
                }
            }
            Ok(())
        })?;
        for (key, name) in &t.names {
            if let Some(name) = name {
                t.keys_by_name
                    .entry(name.clone())
                    .or_default()
                    .insert(key.clone());
            }
        }
        Ok(t)
    }

    /// How a gene is written in an off-target list: its name; `name(key)` when several gene
    /// keys carry the name; the key when it has no name.
    pub fn label(&self, key: &str) -> String {
        match self.names.get(key).and_then(Option::as_ref) {
            None => key.to_string(),
            Some(name) if self.keys_by_name.get(name).map_or(0, BTreeSet::len) == 1 => name.clone(),
            Some(name) => format!("{name}({key})"),
        }
    }

    /// The gene keys of a target given by gene name (or gene id): the keys that carry the
    /// name, and the text itself.
    pub fn target_keys(&self, target: &str) -> BTreeSet<String> {
        let mut keys = self.keys_by_name.get(target).cloned().unwrap_or_default();
        keys.insert(target.to_string());
        keys
    }

    /// The gene key of a `transcript.fa` record: the gene the GTF pairs with it, else
    /// [`gene_of_record`] over the gene ids.
    pub fn gene_of<'a>(&'a self, record: &'a str) -> &'a str {
        match self.record_gene.get(record) {
            Some(key) => key,
            None => gene_of_record(record, |id| self.names.contains_key(id)),
        }
    }

    /// Whether a record name maps to a gene of the annotation (the GTF pairs it with one, or
    /// it starts with a known gene id followed by `_`).
    pub fn maps_record(&self, record: &str) -> bool {
        self.record_gene.contains_key(record) || self.names.contains_key(self.gene_of(record))
    }

    /// The transcript id of a `transcript.fa` record.
    pub fn transcript_id(&self, record: &str) -> String {
        let key = self.gene_of(record);
        self.records
            .get(key)
            .and_then(|list| list.iter().find(|(r, _)| r == record))
            .map(|(_, t)| t.clone())
            .unwrap_or_else(|| {
                match record.strip_prefix(key).and_then(|r| r.strip_prefix('_')) {
                    Some(transcript) => transcript,
                    None => record.split_once('_').map_or(record, |(_, t)| t),
                }
                .to_string()
            })
    }

    pub fn gene_transcripts(&self, key: &str) -> Vec<&str> {
        self.records
            .get(key)
            .map(|list| list.iter().map(|(_, t)| t.as_str()).collect())
            .unwrap_or_default()
    }
}

/// What [`write_transcripts`] wrote.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct TranscriptStats {
    pub records: usize,
    pub bases: u64,
    /// Exons on sequences the FASTA does not have (left out, as 0.7.0 does with a warning).
    pub skipped_exons: u64,
}

struct Model {
    gene: String,
    transcript: String,
    contig: usize,
    minus: bool,
    exons: Vec<(u64, u64)>,
}

/// Writes the transcriptome FASTA of 0.7.0 (`gen.fun.extract_trans_seqs`): one record
/// `>{gene_id}_{transcript_id}` per transcript in order of its first exon line, the exons
/// sorted by position and joined (reverse-complemented and reversed on the minus strand), the
/// bases as the genome FASTA has them (case kept), each record on one line.
pub fn write_transcripts(
    gtf: &Path,
    fasta: &Fasta,
    out: &mut dyn Write,
) -> Result<TranscriptStats, AlignError> {
    let contigs = fasta.contigs();
    let by_name: HashMap<&str, usize> = contigs
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.as_str(), i))
        .collect();
    let mut resolved: HashMap<String, Option<usize>> = HashMap::new();
    let mut models: Vec<Model> = Vec::new();
    let mut index: HashMap<(String, String), usize> = HashMap::new();
    let mut stats = TranscriptStats::default();
    let mut missing: Option<&'static str> = None;
    for_each_exon(gtf, |exon| {
        // 0.7.0 `read_gtf` removes every `chr` from the name, then accepts the name or its
        // `chr` alias in the FASTA.
        let contig = *resolved.entry(exon.chrom.to_string()).or_insert_with(|| {
            let name = exon.chrom.replace("chr", "");
            let alias = match name.strip_prefix("chr") {
                Some(rest) => rest.to_string(),
                None => format!("chr{name}"),
            };
            by_name
                .get(name.as_str())
                .or_else(|| by_name.get(alias.as_str()))
                .copied()
        });
        let Some(contig) = contig else {
            stats.skipped_exons += 1;
            return Ok(());
        };
        if exon.start > exon.end {
            return Ok(());
        }
        let Some(gene) = gene_id(exon.info) else {
            missing.get_or_insert("gene_id");
            return Ok(());
        };
        let Some(transcript) = nonempty(exon.info, "transcript_id") else {
            missing.get_or_insert("transcript_id");
            return Ok(());
        };
        let key = (gene.to_string(), transcript.to_string());
        let at = *index.entry(key).or_insert_with(|| {
            models.push(Model {
                gene: gene.to_string(),
                transcript: transcript.to_string(),
                contig,
                minus: exon.strand == "-",
                exons: Vec::new(),
            });
            models.len() - 1
        });
        models[at].exons.push((exon.start, exon.end));
        Ok(())
    })?;
    if let Some(field) = missing {
        return Err(AlignError::failed(format!(
            "{}: an exon line has no {field} (0.7.0 stops here as well: `Missing {field}`)",
            gtf.display()
        )));
    }
    if models.is_empty() {
        return Err(AlignError::failed(format!(
            "no usable transcript exons: check that the sequence names of {} occur in {}",
            gtf.display(),
            fasta.path().display()
        )));
    }
    for model in &mut models {
        model.exons.sort_unstable();
        let contig = &contigs[model.contig];
        let mut pieces: Vec<Vec<u8>> = Vec::with_capacity(model.exons.len());
        for &(start, end) in &model.exons {
            let bases = fasta.fetch(contig, start, end)?;
            pieces.push(if model.minus {
                reverse_complement_iupac(&bases)
            } else {
                bases
            });
        }
        if model.minus {
            pieces.reverse();
        }
        let length: usize = pieces.iter().map(Vec::len).sum();
        if length == 0 {
            return Err(AlignError::failed(format!(
                "transcript {} of gene {} has no sequence (its exons lie past the end of `{}`)",
                model.transcript, model.gene, contig.name
            )));
        }
        let io = |e: std::io::Error| AlignError::failed(format!("writing the transcriptome: {e}"));
        writeln!(out, ">{}_{}", model.gene, model.transcript).map_err(io)?;
        for piece in &pieces {
            out.write_all(piece).map_err(io)?;
        }
        out.write_all(b"\n").map_err(io)?;
        stats.records += 1;
        stats.bases += length as u64;
    }
    Ok(stats)
}

/// The sequences of the `transcript.fa` records whose gene (`table.gene_of`) is in `genes`,
/// in file order (U-Probe `copies.read_transcripts`).
pub fn read_transcripts(
    reader: &mut dyn BufRead,
    table: &GeneTable,
    genes: &BTreeSet<String>,
    mut f: impl FnMut(&str, &[u8]),
) -> std::io::Result<()> {
    let mut line = Vec::new();
    let mut gene = String::new();
    let mut keep = false;
    let mut seq: Vec<u8> = Vec::new();
    loop {
        line.clear();
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 || line.first() == Some(&b'>') {
            if keep {
                f(&gene, &seq);
            }
            if n == 0 {
                return Ok(());
            }
            let header = String::from_utf8_lossy(&line[1..]);
            let name = header.split_whitespace().next().unwrap_or("");
            gene = table.gene_of(name).to_string();
            keep = genes.contains(&gene);
            seq.clear();
        } else if keep {
            let text = line.trim_ascii();
            seq.extend_from_slice(text);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attributes_match_whole_keys_after_a_semicolon() {
        let info =
            r#"gene_id "G1"; other_gene "X"; gene_name "NAME 1"; gene "R"; tag "a;gene_id "Q"";"#;
        assert_eq!(attribute(info, "gene_id"), Some("G1"));
        assert_eq!(attribute(info, "gene_name"), Some("NAME 1"));
        assert_eq!(attribute(info, "gene"), Some("R"));
        assert_eq!(attribute(info, "transcript_id"), None);
        assert_eq!(
            attribute(r#"db_xref "GeneID:12"; gene "R""#, "gene"),
            Some("R")
        );
        assert_eq!(attribute(r#"gene_id"G1";"#, "gene_id"), None);
    }

    #[test]
    fn the_gene_id_falls_back_as_in_0_7_0() {
        assert_eq!(gene_id(r#"gene_id "G_1"; gene_name "N";"#), Some("G_1"));
        assert_eq!(
            gene_id(r#"gene "Actb"; db_xref "GeneID:11461"; transcript_id "NM_1";"#),
            Some("11461")
        );
        assert_eq!(gene_id(r#"gene_id ""; gene_name "N";"#), Some("N"));
        assert_eq!(gene_id(r#"gene "R";"#), Some("R"));
        assert_eq!(gene_id(r#"note "x";"#), None);
        let known = |id: &str| ["UND_X1", "UND", "PF3D7_0100100"].contains(&id);
        assert_eq!(gene_of_record("UND_X1_T-201", known), "UND_X1");
        assert_eq!(gene_of_record("UND_T_1", known), "UND");
        assert_eq!(
            gene_of_record("PF3D7_0100100_PF3D7_0100100.1", known),
            "PF3D7_0100100"
        );
        assert_eq!(gene_of_record("OTHER_T1_x", known), "OTHER");
        assert_eq!(gene_of_record("ENSG01", known), "ENSG01");
    }
}
