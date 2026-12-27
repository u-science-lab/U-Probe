//! The alignment-based measurements (`mapped_genes`, `mapped_sites`, `kmer_count`) and the
//! select steps that read them (`pool_limit`, `avoid_clusters`), as U-Probe 0.7.0 computes
//! them (`uprobe/core/offtarget.py`, `copies.py`, `gene_expression.py`,
//! `attributes/_attributes.py`, `process/off_target_pool.py`, `process/otp.py`).
//!
//! The searches themselves are done by the back ends of `upl-align`; this module turns hits
//! into genes, applies the strand, copy and expression rules, and writes the columns.
//! Every search result is kept per distinct sequence for the whole run, so a sequence is
//! searched once per (index, parameters) however many rows, measurements or evaluations
//! (candidates, then `finalize`) read it.

// The tables of hits are maps of tuples; naming each would not make them clearer.
#![allow(clippy::type_complexity)]

use crate::bind::Bound;
use crate::eval::arg;
use crate::select::Kept;
use crate::table::{Cells, Later, Seq, Table, TextSource};
use crate::{
    RunError, BACKEND_FAILED, EXPRESSION_TABLE, MISSING_INDEX, MISSING_PROGRAM,
    NOTE_UNCHECKED_RECORDS, NOTE_UNVERIFIED_INDEX, RECORD_NAMES, STALE_INDEX, STEP_FAILED,
};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::rc::Rc;
use std::time::Instant;
use upl_align::gtf::GeneTable;
use upl_align::index::{self, FileId, Freshness, Kind, Reference};
use upl_align::native::{Native, NativeKmers};
use upl_align::search::{Bowtie, Bowtie2, Jellyfish, KmerCounter, Mode, Params, Searcher, Strand};
use upl_align::tools::Tools;
use upl_align::Backend;
use upl_align::{AlignError, ErrorKind};
use upl_plan::{ColumnId, Extract, Key, Measure, Op, Origin, Plan, Step, Value};
use upl_syntax::Diagnostic;

pub mod recall;

/// The functions this module evaluates: the alignment measurements and the thermodynamic
/// off-target measurements, which search the native index of their scope.
pub const MEASURES: &[&str] = &[
    "mapped_genes",
    "mapped_sites",
    "kmer_count",
    "offtarget_dg",
    "offtarget_load",
    "specificity",
];

fn backend(e: AlignError) -> RunError {
    let code = match e.kind {
        ErrorKind::MissingProgram => MISSING_PROGRAM,
        ErrorKind::MissingIndex => MISSING_INDEX,
        ErrorKind::StaleIndex => STALE_INDEX,
        _ => BACKEND_FAILED,
    };
    RunError::new(code, e.message)
}

fn word<'a>(args: &'a [(String, Value)], name: &str) -> Option<&'a str> {
    match arg(args, name) {
        Some(Value::Word(w)) => Some(w.as_str()),
        _ => None,
    }
}

fn field<'a>(fields: &'a [(String, Value)], name: &str) -> Option<&'a Value> {
    fields.iter().find(|(n, _)| n == name).map(|(_, v)| v)
}

/// The index a measurement searches.
pub fn kind_of(m: &Measure) -> Option<Kind> {
    match m.function.as_str() {
        "mapped_genes" => Some(match word(&m.args, "method") {
            Some("local") => Kind::Bowtie2Transcript,
            _ => Kind::BowtieTranscript,
        }),
        "mapped_sites" => Some(Kind::Bowtie2Genome),
        // Always the native index, whatever `--backend`: the recall reads the FM-index.
        f if recall::FUNCTIONS.contains(&f) => Some(if recall::genome_scope(m) {
            Kind::NativeGenome
        } else {
            Kind::NativeTranscript
        }),
        "kmer_count" if !locus_scope(m) => {
            let (k, canonical) = kmer_params(m);
            Some(Kind::Jellyfish { k, canonical })
        }
        _ => None,
    }
}

/// `kmer_count(scope: locus)`: counted in a temporary index of the candidates' k-mers
/// (0.7.0 `locus_only: true`); no index of the reference is read.
pub fn locus_scope(m: &Measure) -> bool {
    m.function == "kmer_count" && word(&m.args, "scope") == Some("locus")
}

/// (k, canonical) of a `kmer_count`.
fn kmer_params(m: &Measure) -> (u32, bool) {
    (
        arg(&m.args, "k").and_then(Value::number).unwrap_or(35.0) as u32,
        word(&m.args, "strand").unwrap_or("both") == "both",
    )
}

fn strand_of(m: &Measure) -> Strand {
    word(&m.args, "strand")
        .and_then(Strand::parse)
        .unwrap_or(Strand::Both)
}

/// `search: budgeted` of `mapped_genes(method: local)` and `mapped_sites` (`native-local.md` 6).
fn budgeted(m: &Measure) -> bool {
    word(&m.args, "search") == Some("budgeted")
}

fn mode_of(m: &Measure) -> Mode {
    match word(&m.args, "method") {
        Some("local") => Mode::Local {
            budgeted: budgeted(m),
        },
        _ => Mode::EndToEnd {
            mismatches: arg(&m.args, "mismatches")
                .and_then(Value::number)
                .unwrap_or(2.0) as u8,
        },
    }
}

/// One site of a sequence on a transcriptome record.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Site {
    /// Index into [`Context::records`].
    record: u32,
    start: u64,
    forward: bool,
    mismatches: Option<u8>,
}

/// A genome alignment as 0.7.0 lists it: (sequence name, 1-based start, inclusive end).
type GenomeSite = (String, u64, u64);

/// A gene expression table (0.7.0 `gene_expression.ExpressionTable`).
#[derive(Debug)]
pub struct Expression {
    transcripts: bool,
    values: HashMap<String, f64>,
    /// Transcript ids without version; `None` where two listed ids share one.
    unversioned: HashMap<String, Option<f64>>,
    min_value: f64,
    min_fraction: Option<f64>,
    absent_ignore: bool,
    description: Json,
}

/// 0.7.0 `normalize_gene_id`: an Ensembl gene id loses its version
/// (`^(ENS[A-Z]*G\d+)\.\d+` -> group 1).
fn normalize_gene_id(value: &str) -> String {
    let v = value.trim();
    if let Some(rest) = v.strip_prefix("ENS") {
        let letters = rest.bytes().take_while(u8::is_ascii_uppercase).count();
        if letters > 0 && rest.as_bytes()[letters - 1] == b'G' {
            let digits = rest[letters..]
                .bytes()
                .take_while(u8::is_ascii_digit)
                .count();
            let after = &rest[letters + digits..];
            if digits > 0 && after.starts_with('.') {
                let version = after[1..].bytes().take_while(u8::is_ascii_digit).count();
                if version > 0 {
                    return format!("ENS{}{}", &rest[..letters + digits], &after[1 + version..]);
                }
            }
        }
    }
    v.to_string()
}

/// 0.7.0 `unversioned`: `^(.+?)\.\d+((?:_PAR_[XY])?)$` -> groups 1 and 2.
fn unversioned(id: &str) -> String {
    let (body, par) = match id
        .strip_suffix("_PAR_X")
        .or_else(|| id.strip_suffix("_PAR_Y"))
    {
        Some(body) => (body, &id[body.len()..]),
        None => (id, ""),
    };
    let digits = body.bytes().rev().take_while(u8::is_ascii_digit).count();
    let head = &body[..body.len() - digits];
    if digits > 0 && head.len() > 1 && head.ends_with('.') {
        return format!("{}{par}", &head[..head.len() - 1]);
    }
    id.to_string()
}

fn transcript_key(value: &str) -> &str {
    value.trim().split('|').next().unwrap_or("")
}

impl Expression {
    pub fn load(sample: &[(String, Value)], base: Option<&Path>) -> Result<Expression, RunError> {
        let fail = |m: String| RunError::new(EXPRESSION_TABLE, m);
        let text_of = |name: &str| match field(sample, name) {
            Some(Value::Str(s)) => s.clone(),
            _ => String::new(),
        };
        let file = text_of("file");
        let path = match base {
            Some(b) if !Path::new(&file).is_absolute() => b.join(&file),
            _ => PathBuf::from(&file),
        };
        let transcripts =
            matches!(field(sample, "level"), Some(Value::Word(w)) if w == "transcripts");
        let ids: Vec<String> = match field(sample, "ids") {
            Some(Value::List(items)) => items
                .iter()
                .filter_map(|v| match v {
                    Value::Str(s) => Some(s.clone()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        };
        let value_column = text_of("value");
        let min_value = field(sample, "min_value")
            .and_then(Value::number)
            .unwrap_or(0.0);
        let min_fraction = field(sample, "min_fraction_of_target").and_then(Value::number);
        let absent_ignore =
            matches!(field(sample, "absent"), Some(Value::Word(w)) if w == "ignore");
        // The reading rules are shared with `check` (`upl_ref::read_expression_table`).
        let table = upl_ref::read_expression_table(&path, &file, &ids, &value_column)
            .map_err(|e| fail(e.message().to_string()))?;
        let (rows, id_columns) = (&table.rows, &table.id_columns);
        let number = |row: &Vec<String>| table.number(row);
        let mut values: HashMap<String, f64> = HashMap::new();
        for &c in id_columns {
            for row in rows {
                let (Some(key), Some(value)) = (row.get(c), number(row)) else {
                    continue;
                };
                if key.trim().is_empty() {
                    continue;
                }
                let key = if transcripts {
                    transcript_key(key).to_string()
                } else {
                    normalize_gene_id(key)
                };
                // An identifier listed twice counts as its highest value.
                let entry = values.entry(key).or_insert(value);
                *entry = entry.max(value);
            }
        }
        let mut short: HashMap<String, Option<f64>> = HashMap::new();
        if transcripts {
            let mut keys: Vec<&String> = values.keys().collect();
            keys.sort();
            for key in keys {
                short
                    .entry(unversioned(key))
                    .and_modify(|v| *v = None)
                    .or_insert(Some(values[key]));
            }
        }
        let mut description = json!({
            "table": file, "level": if transcripts { "transcript" } else { "gene" },
            "value_column": value_column, "min_value": min_value,
            "min_fraction_of_target": min_fraction,
            "absent": if absent_ignore { "ignore" } else { "count" },
            "table_rows": rows.len(), "table_identifiers": values.len(),
        });
        if transcripts {
            description["transcript_column"] = json!(ids.first());
        } else {
            description["gene_columns"] = json!(ids);
        }
        Ok(Expression {
            transcripts,
            values,
            unversioned: short,
            min_value,
            min_fraction,
            absent_ignore,
            description,
        })
    }

    /// The sample is per transcript (`level: transcripts`).
    pub fn per_transcript(&self) -> bool {
        self.transcripts
    }

    /// The number of identifiers the table lists.
    pub fn identifiers(&self) -> usize {
        self.values.len()
    }

    /// The value of a gene by id (version stripped), then by name.
    pub fn value(&self, key: &str, name: Option<&str>) -> Option<f64> {
        self.values
            .get(&normalize_gene_id(key))
            .or_else(|| name.and_then(|n| self.values.get(n.trim())))
            .copied()
    }

    pub fn transcript_value(&self, id: &str) -> Option<f64> {
        let id = transcript_key(id);
        self.values
            .get(id)
            .copied()
            .or_else(|| self.unversioned.get(&unversioned(id)).copied().flatten())
    }

    fn threshold(&self, target: Option<f64>) -> f64 {
        match (self.min_fraction, target) {
            (Some(f), Some(v)) => self.min_value.max(f * v),
            _ => self.min_value,
        }
    }
}

#[cfg(test)]
mod expression_tests {
    use super::*;

    /// Two gzip members: a `#` comment, the header and one row; then a second row.
    const TABLE_GZ: &[u8] = &[
        31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 83, 86, 72, 206, 207, 205, 77, 205, 43, 225, 74, 79,
        205, 75, 141, 207, 76, 225, 4, 211, 121, 137, 185, 169, 156, 33, 1, 190, 92, 174, 126, 193,
        238, 6, 134, 122, 198, 156, 142, 142, 142, 156, 166, 122, 166, 92, 0, 241, 217, 183, 65,
        49, 0, 0, 0, 31, 139, 8, 0, 0, 0, 0, 0, 2, 255, 115, 245, 11, 118, 55, 48, 226, 116, 114,
        114, 226, 52, 208, 51, 50, 229, 2, 0, 67, 52, 58, 119, 16, 0, 0, 0,
    ];

    #[test]
    fn gzipped_expression_tables_are_read_by_name() {
        let dir = std::env::temp_dir().join(format!("upl-exec-expr-gz-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // The suffix decides, in any case (0.7.0 `read_table`).
        for name in ["expr.tsv.gz", "EXPR.TSV.GZ"] {
            std::fs::write(dir.join(name), TABLE_GZ).unwrap();
            let sample = vec![
                ("file".to_string(), Value::Str(name.to_string())),
                (
                    "ids".to_string(),
                    Value::List(vec![Value::Str("gene_id".into())]),
                ),
                ("value".to_string(), Value::Str("TPM".into())),
            ];
            let e = Expression::load(&sample, Some(&dir)).unwrap();
            assert_eq!(e.value("ENSG01", None), Some(5.5));
            assert_eq!(e.value("ENSG02.7", None), Some(0.25));
            assert_eq!(e.description["table_rows"], 2);
        }
        // Gzip bytes under a name without `.gz` are not decompressed: not a table.
        std::fs::write(dir.join("expr.tsv"), TABLE_GZ).unwrap();
        let sample = vec![
            ("file".to_string(), Value::Str("expr.tsv".to_string())),
            ("value".to_string(), Value::Str("TPM".into())),
        ];
        let e = Expression::load(&sample, Some(&dir)).err().unwrap();
        assert_eq!(e.code, EXPRESSION_TABLE);
        std::fs::remove_dir_all(&dir).ok();
    }
}

/// Python `round(x, 3)`: the nearest three-decimal number to the exact value of the float
/// (Rust formats floats from their exact value, as Python rounds them).
fn round3(v: f64) -> f64 {
    format!("{v:.3}").parse().unwrap_or(v)
}

/// Python `f'{v:g}'`: six significant digits, no trailing zeros, exponent form outside
/// 1e-4 .. 1e6.
fn format_g(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let sci = format!("{v:.5e}");
    let (mantissa, exponent) = sci.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..6).contains(&exponent) {
        let sign = if exponent < 0 { '-' } else { '+' };
        return format!("{}e{sign}{:02}", strip(mantissa), exponent.abs());
    }
    strip(&format!("{v:.*}", (5 - exponent).max(0) as usize))
}

/// 0.7.0 `format_gene_hits`: `ACTG1:0, POTEF:2`, fewest mismatches first, then by label;
/// names only for local alignments.
/// The message of `E0755`: a transcriptome index whose records do not name genes.
fn misnamed(
    reference: &Reference,
    kind: Kind,
    path: &Path,
    check: &index::RecordCheck,
    build_args: &str,
) -> String {
    let pointed = reference.pointed(kind).is_some();
    format!(
        "{} of {} records of the {} index {} are not named <gene_id>_<transcript_id> after the \
         annotation {} (e.g. {}). mapped_genes reads the gene of each hit from its record name, \
         so every transcript would count as a gene of its own and the off-target counts would \
         be wrong; the index was probably built from a plain transcriptome FASTA. {}build it \
         from the transcript.fa of the reference: `uprobe-upl reference build {build_args} \
         --index {}`; for a transcriptome without a genome, register it with `uprobe-upl genome \
         add NAME --transcriptome FASTA --records TABLE`, which writes that file",
        check.wrong,
        check.records,
        if kind.native() {
            "native"
        } else {
            kind.aligner()
        },
        path.display(),
        reference
            .gtf
            .as_ref()
            .map_or(String::new(), |g| g.display().to_string()),
        check.examples.join(", "),
        if pointed {
            format!(
                "Remove `{}_{}` from `indexes:` of the registry entry and ",
                kind.aligner(),
                kind.of()
            )
        } else {
            "Delete it and ".to_string()
        },
        kind.word()
    )
}

fn format_gene_hits(hits: &[(String, Option<u8>)], genes: &GeneTable) -> String {
    let mut labelled: Vec<(i32, String)> = hits
        .iter()
        .map(|(key, m)| (m.map_or(-1, i32::from), genes.label(key)))
        .collect();
    labelled.sort();
    labelled
        .into_iter()
        .map(|(m, label)| if m < 0 { label } else { format!("{label}:{m}") })
        .collect::<Vec<_>>()
        .join(", ")
}

type Valued = (String, Option<u8>, Vec<(String, Option<f64>)>);

/// 0.7.0 `format_hit_transcripts`: `ACTG1: ENST1=812.4; POTEF: ENST2=0, ENST3=NA`.
fn format_hit_transcripts(valued: &[Valued], genes: &GeneTable) -> String {
    let mut labelled: Vec<(i32, String, Vec<(String, Option<f64>)>)> = valued
        .iter()
        .map(|(key, m, values)| (m.map_or(-1, i32::from), genes.label(key), values.clone()))
        .collect();
    labelled.sort_by(|a, b| (a.0, &a.1).cmp(&(b.0, &b.1)));
    labelled
        .into_iter()
        .map(|(_, label, mut values)| {
            values.sort_by(|a, b| a.0.cmp(&b.0));
            let items: Vec<String> = values
                .iter()
                .map(|(t, v)| match v {
                    Some(v) => format!("{t}={}", format_g(round3(*v))),
                    None => format!("{t}=NA"),
                })
                .collect();
            format!("{label}: {}", items.join(", "))
        })
        .collect::<Vec<_>>()
        .join("; ")
}

/// 0.7.0 `parse_gene_hits`: the gene labels of an off-target list, without mismatch counts.
pub(crate) fn parse_gene_hits(text: &str) -> Vec<String> {
    text.split(',')
        .filter_map(|item| {
            let item = item.trim();
            let label = match item.rsplit_once(':') {
                Some((label, m)) if !m.is_empty() && m.bytes().all(|b| b.is_ascii_digit()) => label,
                _ => item,
            };
            (!label.is_empty()).then(|| label.to_string())
        })
        .collect()
}

/// The detail columns of `mapped_genes`, in the order of their handles.
const DETAILS: [&str; 4] = ["off_targets", "unexpressed", "copies", "hit_transcripts"];

/// What one `mapped_genes` evaluation found, kept to count the genes of every (sequence,
/// target) and to write the lists of the rows whose detail columns are read.
struct GeneLists {
    genes: Rc<GeneTable>,
    /// Gene keys by gene number, sorted.
    names: Vec<String>,
    /// Per distinct sequence or unit: (gene, fewest mismatches), by gene.
    gene_hits: Vec<Vec<(u32, Option<u8>)>>,
    /// Per distinct sequence or unit: (record, fewest mismatches), by record. Held, with
    /// `record_gene` and `records`, only for an expression sample of level `transcripts`.
    record_hits: Vec<Vec<(u32, Option<u8>)>>,
    record_gene: Vec<u32>,
    records: Vec<String>,
    /// Per target, its own genes.
    own: BTreeMap<usize, Vec<u32>>,
    /// (target, gene) of the exempt copies, with the share of k-mers.
    copies: HashMap<(usize, u32), f64>,
    expression: Option<Rc<Expression>>,
    thresholds: BTreeMap<usize, f64>,
    /// (sequence or unit, target) by handle / 4.
    pairs: Vec<(usize, usize)>,
}

/// The genes of one (sequence, target) by what happens to them.
#[derive(Default)]
struct Classified {
    count: i64,
    counted: Vec<(u32, Option<u8>)>,
    below: Vec<(u32, Option<u8>)>,
    copies: Vec<(u32, Option<u8>)>,
    valued: Vec<Valued>,
}

/// Genes seen while counting, by gene number, for the statistics of `summary.json`.
struct Seen {
    hit: Vec<bool>,
    ignored: Vec<bool>,
    below_fraction: Vec<bool>,
    missing: Vec<bool>,
    copied: Vec<bool>,
    missing_transcripts: BTreeSet<String>,
}

impl Seen {
    fn new(genes: usize) -> Seen {
        Seen {
            hit: vec![false; genes],
            ignored: vec![false; genes],
            below_fraction: vec![false; genes],
            missing: vec![false; genes],
            copied: vec![false; genes],
            missing_transcripts: BTreeSet::new(),
        }
    }
}

impl GeneLists {
    /// 0.7.0 `annotate` for one (sequence, target): the count and, with `lists`, the genes
    /// counted, ruled out by the expression sample, and exempt as copies.
    fn classify(
        &self,
        key: usize,
        t: usize,
        mut seen: Option<&mut Seen>,
        lists: bool,
    ) -> Classified {
        let own = &self.own[&t];
        let hits = &self.gene_hits[key];
        let mut c = Classified {
            count: i64::from(hits.iter().any(|(g, _)| own.contains(g))),
            ..Classified::default()
        };
        let by_transcript = self.expression.as_ref().is_some_and(|e| e.transcripts);
        // Per gene: the hit transcripts with their values (level `transcripts`).
        let mut hit_values: BTreeMap<u32, Vec<(String, Option<f64>)>> = BTreeMap::new();
        if let (true, Some(e)) = (by_transcript, &self.expression) {
            for (record, _) in &self.record_hits[key] {
                let name = &self.records[*record as usize];
                let transcript = self.genes.transcript_id(name);
                let value = e.transcript_value(&transcript);
                hit_values
                    .entry(self.record_gene[*record as usize])
                    .or_default()
                    .push((transcript, value));
            }
        }
        for (number, mismatches) in hits {
            if own.contains(number) {
                continue;
            }
            let g = *number as usize;
            if let Some(seen) = seen.as_deref_mut() {
                seen.hit[g] = true;
            }
            if !self.copies.is_empty() && self.copies.contains_key(&(t, *number)) {
                if let Some(seen) = seen.as_deref_mut() {
                    seen.copied[g] = true;
                }
                if lists {
                    c.copies.push((*number, *mismatches));
                }
                continue;
            }
            let Some(e) = &self.expression else {
                c.count += 1;
                if lists {
                    c.counted.push((*number, *mismatches));
                }
                continue;
            };
            let gene = &self.names[g];
            let (value, unlisted) = if by_transcript {
                let listed = hit_values.get(number).cloned().unwrap_or_default();
                let known: Vec<f64> = listed.iter().filter_map(|(_, v)| *v).collect();
                let mut any_unlisted = false;
                for (transcript, _) in listed.iter().filter(|(_, v)| v.is_none()) {
                    any_unlisted = true;
                    if let Some(seen) = seen.as_deref_mut() {
                        seen.missing_transcripts.insert(transcript.clone());
                    }
                }
                if lists {
                    c.valued.push((gene.clone(), *mismatches, listed));
                }
                (
                    (!known.is_empty()).then(|| known.iter().sum::<f64>()),
                    any_unlisted,
                )
            } else {
                let name = self.genes.names.get(gene).and_then(|n| n.as_deref());
                let value = e.value(gene, name);
                (value, value.is_none())
            };
            if unlisted {
                if let Some(seen) = seen.as_deref_mut() {
                    seen.missing[g] = true;
                }
            }
            let ruled_out = if unlisted && !e.absent_ignore {
                false
            } else if let Some(v) = value {
                let out = v < self.thresholds[&t];
                if out {
                    if let Some(seen) = seen.as_deref_mut() {
                        if v < e.min_value {
                            seen.ignored[g] = true;
                        } else {
                            seen.below_fraction[g] = true;
                        }
                    }
                }
                out
            } else {
                true
            };
            if !ruled_out {
                c.count += 1;
            }
            if lists {
                if ruled_out {
                    c.below.push((*number, *mismatches));
                } else {
                    c.counted.push((*number, *mismatches));
                }
            }
        }
        c
    }

    fn named(&self, hits: &[(u32, Option<u8>)]) -> Vec<(String, Option<u8>)> {
        hits.iter()
            .map(|(g, m)| (self.names[*g as usize].clone(), *m))
            .collect()
    }
}

impl TextSource for GeneLists {
    fn text(&self, handle: u32) -> String {
        let (key, t) = self.pairs[(handle / 4) as usize];
        let c = self.classify(key, t, None, true);
        match handle % 4 {
            0 => format_gene_hits(&self.named(&c.counted), &self.genes),
            1 => format_gene_hits(&self.named(&c.below), &self.genes),
            2 => format_gene_hits(&self.named(&c.copies), &self.genes),
            _ => format_hit_transcripts(&c.valued, &self.genes),
        }
    }
}

/// The 2-bit codes of the k-mers of only `ACGT`/`U` (either case) of a sequence.
fn kmer_codes(seq: &[u8], k: usize, mut f: impl FnMut(u64)) {
    let mask = if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let (mut code, mut run) = (0u64, 0usize);
    for b in seq {
        let c = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' | b'U' | b'u' => 3,
            _ => {
                run = 0;
                continue;
            }
        };
        code = ((code << 2) | c) & mask;
        run += 1;
        if run >= k {
            f(code);
        }
    }
}

/// 0.7.0 `coding_biotype`: copies of these stay counted.
fn coding_biotype(biotype: &str) -> bool {
    if biotype == "protein_coding" {
        return true;
    }
    let middle = biotype
        .strip_prefix("IG_")
        .or_else(|| biotype.strip_prefix("TR_"))
        .and_then(|rest| rest.strip_suffix("_gene"));
    middle.is_some_and(|m| !m.is_empty() && m.bytes().all(|b| b.is_ascii_uppercase()))
}

/// What a run records about one used back end, for the lock file.
struct Used {
    measures: Vec<String>,
    backend: String,
    program: &'static str,
    version: String,
    index: Json,
    verified: bool,
}

/// The alignment state of one run.
pub struct Context {
    reference: Reference,
    tools: Tools,
    threads: usize,
    base_dir: Option<PathBuf>,
    genes: Option<Rc<GeneTable>>,
    bowtie: Option<Bowtie>,
    bowtie2: Option<Bowtie2>,
    jellyfish: Option<Jellyfish>,
    /// The in-process index of the transcriptome, when `mapped_genes` runs on it instead of
    /// Bowtie or Bowtie 2.
    native: Option<Native>,
    /// The in-process index of the genome, when `mapped_sites` runs on it instead of
    /// Bowtie 2.
    native_genome: Option<Native>,
    /// The index each kind of search asked for runs on (`--backend`), once bound.
    chosen: HashMap<Kind, Kind>,
    /// The in-process k-mer counters, stranded and canonical, made when first used.
    native_kmers: [Option<NativeKmers>; 2],
    /// The `kmer_count` searches counted in process: (k, canonical, scope is locus).
    native_counts: HashSet<(u32, bool, bool)>,
    records: Vec<String>,
    record_ids: HashMap<String, u32>,
    transcript_sites: HashMap<(Kind, Mode, Strand), HashMap<Seq, Rc<Vec<Site>>>>,
    /// Sites of `mapped_sites` by `search: budgeted` and sequence.
    genome_sites: HashMap<(bool, Seq), Rc<Vec<GenomeSite>>>,
    kmer_counts: HashMap<(u32, bool), HashMap<Vec<u8>, Option<u64>>>,
    samples: HashMap<String, Rc<Expression>>,
    copy_shares: HashMap<(usize, String, String), Option<f64>>,
    /// Per target: the sequence its candidate windows cover (`N` where none does).
    coverage: Vec<Option<Vec<u8>>>,
    used: BTreeMap<Kind, Used>,
    /// The `kmer_count(scope: locus)` searches, by (k, canonical).
    locus_used: BTreeMap<(u32, bool), Used>,
    /// Where the temporary locus indexes are written.
    work_dir: PathBuf,
    stats: Map<String, Json>,
    expression_report: Option<Json>,
    /// Wall-clock seconds of the parts of the measurements since [`Context::take_parts`].
    parts: Vec<(&'static str, f64)>,
    /// Notes of the binding (`W0750`).
    pub notes: Vec<Diagnostic>,
    /// Warnings of `summary.json` with the codes of 0.7.0, from the first evaluation of each
    /// measurement.
    pub warnings: Vec<Json>,
    /// The thermodynamic recall: the native indexes it reads, its sites, its statistics and
    /// the reports of `offtarget_pool`.
    recall: recall::State,
}

/// Every alignment measurement of the plan, `finalize` included.
fn plan_measures(plan: &Plan) -> Vec<&Measure> {
    plan.measures()
        .into_iter()
        .filter(|m| m.external.is_none() && MEASURES.contains(&m.function.as_str()))
        .collect()
}

impl Context {
    /// Binds the back ends the plan needs: programs installed, indexes built and belonging
    /// to the bound reference. `Ok(None)`: the plan has no alignment measurement.
    pub fn open(
        plan: &Plan,
        bound: &Bound,
        options: &crate::Options,
    ) -> Result<Option<Context>, Vec<Diagnostic>> {
        let (genomes, tools_dir, threads, base_dir) = (
            options.genomes,
            options.tools_dir,
            options.threads,
            options.base_dir,
        );
        let measures = plan_measures(plan);
        if measures.is_empty() {
            return Ok(None);
        }
        // Where the diagnostics point: the alignment measurement being bound (before the
        // first is looked at: the first one, which is why the reference is needed).
        let here = std::cell::Cell::new(
            measures
                .first()
                .map(|m| plan.spans.column(&plan.columns[m.out].name))
                .unwrap_or_default(),
        );
        let error =
            |code: &'static str, message: String| Diagnostic::error(code, here.get(), message);
        let resolved = crate::bind::resolve_reference(plan, genomes, base_dir)
            .map_err(|(_, message)| vec![error(MISSING_INDEX, message)])?;
        let build_args = resolved.build_args();
        let reference = Reference::from_entry(&resolved.entry)
            .map_err(|e| vec![error(MISSING_INDEX, e.message)])?;
        let tools = Tools::with_dir(tools_dir);
        let mut ctx = Context {
            reference,
            tools,
            threads: threads.max(1),
            base_dir: base_dir.map(Path::to_path_buf),
            genes: None,
            bowtie: None,
            bowtie2: None,
            jellyfish: None,
            native: None,
            native_genome: None,
            chosen: HashMap::new(),
            native_kmers: [None, None],
            native_counts: HashSet::new(),
            records: Vec::new(),
            record_ids: HashMap::new(),
            transcript_sites: HashMap::new(),
            genome_sites: HashMap::new(),
            kmer_counts: HashMap::new(),
            samples: HashMap::new(),
            copy_shares: HashMap::new(),
            coverage: Vec::new(),
            used: BTreeMap::new(),
            locus_used: BTreeMap::new(),
            work_dir: options
                .work_dir
                .map_or_else(std::env::temp_dir, Path::to_path_buf),
            stats: Map::new(),
            expression_report: None,
            parts: Vec::new(),
            notes: Vec::new(),
            warnings: Vec::new(),
            recall: recall::State::default(),
        };
        ctx.recall.salt = crate::thermo::SaltUsage::new(plan, true);
        ctx.recall.lna_as_dna = crate::thermo::lna_as_dna(plan, recall::FUNCTIONS);
        ctx.recall.cdna = plan
            .measures()
            .into_iter()
            .any(|m| recall::FUNCTIONS.contains(&m.function.as_str()) && recall::cdna_scope(m));
        let id = |record: &Option<crate::bind::FileRecord>, path: &Path| match record {
            Some(r) => Some(FileId {
                size: r.size,
                sha256: r.sha256.clone(),
            }),
            None => FileId::of(path).ok(),
        };
        let bound_reference = bound.reference.as_ref();
        let fasta_id = id(
            &bound_reference.and_then(|r| r.fasta.clone()),
            &ctx.reference.fasta,
        );
        let gtf_id = ctx
            .reference
            .gtf
            .as_ref()
            .and_then(|g| id(&bound_reference.and_then(|r| r.gtf.clone()), g));
        let mut errors: Vec<Diagnostic> = Vec::new();
        for m in measures {
            let name = plan.columns[m.out].name.clone();
            here.set(plan.spans.column(&name));
            if locus_scope(m) {
                // No index of the reference: only the program, and the FASTA it reads.
                let key = kmer_params(m);
                if let Some(used) = ctx.locus_used.get_mut(&key) {
                    if !used.measures.contains(&name) {
                        used.measures.push(name);
                    }
                    continue;
                }
                if options.backend != Backend::External {
                    let (k, canonical) = key;
                    ctx.native_counts.insert((k, canonical, true));
                    ctx.locus_used.insert(
                        key,
                        Used {
                            measures: vec![name],
                            backend: m.backend.clone(),
                            program: upl_align::native::PROGRAM,
                            version: upl_align::native::version(),
                            index: native_count_identity(k, canonical, true, fasta_id.as_ref()),
                            verified: fasta_id.is_some(),
                        },
                    );
                    continue;
                }
                if ctx.jellyfish.is_none() {
                    match Jellyfish::new(&ctx.tools) {
                        Ok(j) => ctx.jellyfish = Some(j),
                        Err(e) => {
                            errors.push(error(
                                MISSING_PROGRAM,
                                format!("measurement `{name}`: {}", e.message),
                            ));
                            continue;
                        }
                    }
                }
                let version = ctx
                    .tools
                    .version("jellyfish")
                    .unwrap_or_else(|_| "unknown".into());
                let (k, canonical) = key;
                ctx.locus_used.insert(
                    key,
                    Used {
                        measures: vec![name],
                        backend: m.backend.clone(),
                        program: "jellyfish",
                        version,
                        index: json!({
                            "index": format!(
                                "jellyfish:{k}{}:locus",
                                if canonical { "" } else { ":stranded" }
                            ),
                            "scope": "locus",
                            "command": "jellyfish count --if",
                            "path": Json::Null,
                            "built_from": {"fasta": fasta_id.as_ref().map(
                                |f| json!({"size": f.size, "sha256": f.sha256}))},
                        }),
                        verified: fasta_id.is_some(),
                    },
                );
                continue;
            }
            let asked = kind_of(m).expect("an alignment measurement");
            let kind = ctx.choose(asked, options);
            ctx.chosen.insert(asked, kind);
            // The recall's own record of the index it reads (its lock entry is its own).
            let recalls = recall::FUNCTIONS.contains(&m.function.as_str());
            if recalls {
                if let Some(used) = ctx.recall.used.get_mut(&kind) {
                    if !used.measures.contains(&name) {
                        used.measures.push(name);
                    }
                    continue;
                }
                if let Some(used) = ctx.used.get(&kind) {
                    let copy = Used {
                        measures: vec![name],
                        backend: m.backend.clone(),
                        program: used.program,
                        version: used.version.clone(),
                        index: used.index.clone(),
                        verified: used.verified,
                    };
                    ctx.recall.used.insert(kind, copy);
                    continue;
                }
            } else if let Some(used) = ctx.used.get_mut(&kind) {
                if !used.measures.contains(&name) {
                    used.measures.push(name);
                }
                continue;
            }
            if let Kind::Jellyfish { k, canonical } = kind {
                let in_process = match options.backend {
                    Backend::External => false,
                    Backend::Native => true,
                    // The table that exists is the faster answer; without it, one pass.
                    Backend::Auto => {
                        index::files(kind, &ctx.reference.path(kind)).is_none()
                            || ctx.tools.find("jellyfish").is_none()
                    }
                };
                if in_process {
                    // Counted in one pass over the FASTA: no index, no program.
                    ctx.native_counts.insert((k, canonical, false));
                    ctx.used.insert(
                        kind,
                        Used {
                            measures: vec![name],
                            backend: m.backend.clone(),
                            program: upl_align::native::PROGRAM,
                            version: upl_align::native::version(),
                            index: native_count_identity(k, canonical, false, fasta_id.as_ref()),
                            verified: fasta_id.is_some(),
                        },
                    );
                    continue;
                }
            }
            let (program, _) = kind.programs();
            let found = match kind {
                Kind::NativeTranscript | Kind::NativeGenome => Ok(()),
                Kind::BowtieTranscript => Bowtie::new(&ctx.tools).map(|b| ctx.bowtie = Some(b)),
                Kind::Bowtie2Transcript | Kind::Bowtie2Genome => {
                    Bowtie2::new(&ctx.tools, &kind.needed_by()).map(|b| ctx.bowtie2 = Some(b))
                }
                Kind::Jellyfish { .. } => {
                    Jellyfish::new(&ctx.tools).map(|j| ctx.jellyfish = Some(j))
                }
            };
            if let Err(e) = found {
                errors.push(error(
                    MISSING_PROGRAM,
                    format!("measurement `{name}`: {}", e.message),
                ));
                continue;
            }
            let path = ctx.reference.path(kind);
            if index::files(kind, &path).is_none() && options.build_missing {
                // As `uprobe run`: a missing index is built where 0.7.0 keeps it.
                let log = |line: String| {
                    if let Some(log) = options.log {
                        log(&line);
                    }
                };
                log(format!(
                    "building the {} index of the {} of reference `{}` for {} (missing): {}",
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
                    ctx.reference.name,
                    kind.needed_by(),
                    path.display()
                ));
                match index::build(&ctx.reference, kind, &ctx.tools, ctx.threads) {
                    Ok(built) => log(if built.built {
                        format!("built {} in {:.1} s", built.path.display(), built.seconds)
                    } else {
                        format!("{} was built by another process", built.path.display())
                    }),
                    Err(e) => {
                        errors.push(error(
                            if e.kind == ErrorKind::MissingProgram {
                                MISSING_PROGRAM
                            } else {
                                MISSING_INDEX
                            },
                            format!("measurement `{name}`: {}", e.message),
                        ));
                        continue;
                    }
                }
            }
            if index::files(kind, &path).is_none() {
                let e = index::missing(&ctx.reference, kind, &build_args);
                errors.push(error(
                    MISSING_INDEX,
                    format!("measurement `{name}`: {}", e.message),
                ));
                continue;
            }
            let mut verified = false;
            if let Some(fasta_id) = &fasta_id {
                match index::freshness(kind, &path, &ctx.reference, fasta_id, gtf_id.as_ref()) {
                    Freshness::Verified => verified = true,
                    Freshness::Unverified { older: false } => {}
                    Freshness::Unverified { older: true } => ctx.notes.push(Diagnostic::warning(
                        NOTE_UNVERIFIED_INDEX,
                        here.get(),
                        format!(
                            "the {} index {} is older than the reference files and carries no \
                             record of what it was built from (not built by `uprobe-upl \
                             reference build`): it is used as it is",
                            kind.aligner(),
                            path.display()
                        ),
                    )),
                    Freshness::Stale(why) => {
                        errors.push(error(
                            STALE_INDEX,
                            format!(
                                "measurement `{name}`: {why}; delete it and run `uprobe-upl \
                                 reference build {build_args} --index {}`",
                                kind.word()
                            ),
                        ));
                        continue;
                    }
                }
            }
            // An index not built here from `transcript.fa` (no record next to it) may have been
            // built from a plain transcriptome FASTA: every hit would count as a gene named
            // after its transcript. Its record names must map to genes of the annotation.
            if kind.of() == "transcript" && !verified {
                match ctx.check_records(kind, &path, gtf_id.as_ref()) {
                    Ok(None) => {}
                    Ok(Some(check)) => {
                        errors.push(error(
                            RECORD_NAMES,
                            format!(
                                "measurement `{name}`: {}",
                                misnamed(&ctx.reference, kind, &path, &check, &build_args)
                            ),
                        ));
                        continue;
                    }
                    Err(why) => ctx.notes.push(Diagnostic::warning(
                        NOTE_UNCHECKED_RECORDS,
                        here.get(),
                        format!(
                            "the record names of the {} index {} are not checked ({why}); they \
                             must be <gene_id>_<transcript_id> as in the transcript.fa that \
                             `uprobe-upl reference build` writes, or `mapped_genes` counts \
                             wrong genes",
                            kind.aligner(),
                            path.display()
                        ),
                    )),
                }
            }
            let version = if kind.native() {
                upl_align::native::version()
            } else {
                ctx.tools
                    .version(program)
                    .unwrap_or_else(|_| "unknown".into())
            };
            let opened = match kind {
                Kind::NativeGenome => ctx.native_genome.is_some(),
                _ => ctx.native.is_some(),
            };
            let identity = match index::identity(kind, &path) {
                Ok(v) => v,
                Err(e) => {
                    errors.push(error(MISSING_INDEX, e.message));
                    continue;
                }
            };
            if kind.native() && !opened {
                match Native::open(&path) {
                    Ok(native) if kind == Kind::NativeGenome => ctx.native_genome = Some(native),
                    Ok(native) => ctx.native = Some(native),
                    Err(e) => {
                        errors.push(error(
                            if e.kind == ErrorKind::StaleIndex {
                                STALE_INDEX
                            } else {
                                MISSING_INDEX
                            },
                            format!("measurement `{name}`: {}", e.message),
                        ));
                        continue;
                    }
                }
            }
            let used = Used {
                measures: vec![name],
                backend: m.backend.clone(),
                program,
                version,
                index: identity,
                verified,
            };
            if recalls {
                ctx.recall.used.insert(kind, used);
            } else {
                ctx.used.insert(kind, used);
            }
        }
        if errors.is_empty() {
            Ok(Some(ctx))
        } else {
            Err(errors)
        }
    }

    /// The index a search runs on under `--backend`: the in-process one (the transcriptome's
    /// for `mapped_genes`, end to end or local; the genome's for `mapped_sites`) when asked
    /// for or (`auto`) when it is the one that is ready: the native index when it exists,
    /// else the external one when it exists and its program is installed, else the native
    /// one when the run may build it.
    fn choose(&self, kind: Kind, options: &crate::Options) -> Kind {
        let ready = |kind: Kind| index::files(kind, &self.reference.path(kind)).is_some();
        let native = match kind {
            Kind::BowtieTranscript | Kind::Bowtie2Transcript => Kind::NativeTranscript,
            Kind::Bowtie2Genome => Kind::NativeGenome,
            _ => return kind,
        };
        match options.backend {
            Backend::External => kind,
            Backend::Native => native,
            Backend::Auto => {
                let external = ready(kind) && self.tools.find(kind.programs().0).is_some();
                if ready(native) || (!external && options.build_missing) {
                    native
                } else {
                    kind
                }
            }
        }
    }

    /// The index the searches of a measurement's kind run on, once bound.
    fn bound_kind(&self, kind: Kind) -> Kind {
        self.chosen.get(&kind).copied().unwrap_or(kind)
    }

    /// The `backends` entry of the lock file: program, version and index of every search.
    pub fn lock(&self) -> Json {
        Json::Array(
            self.used
                .values()
                .chain(self.locus_used.values())
                .map(|u| {
                    json!({
                        "backend": u.backend, "measures": u.measures, "program": u.program,
                        "version": u.version, "index": u.index, "index_verified": u.verified,
                    })
                })
                .chain(self.recall.lock())
                .collect(),
        )
    }

    /// Adds the time since `started` to a part of the current measurement.
    fn part(&mut self, name: &'static str, started: Instant) {
        self.add_part(name, started.elapsed().as_secs_f64());
    }

    fn add_part(&mut self, name: &'static str, seconds: f64) {
        match self.parts.iter_mut().find(|(n, _)| *n == name) {
            Some(entry) => entry.1 += seconds,
            None => self.parts.push((name, seconds)),
        }
    }

    /// (wall, writing the reads, parsing the output) seconds of the external programs so far.
    fn program_seconds(&self) -> (f64, f64, f64) {
        let mut total = (0.0, 0.0, 0.0);
        let mut add = |c: &upl_align::search::Clock| {
            total.0 += c.seconds();
            total.1 += c.write_seconds();
            total.2 += c.parse_seconds();
        };
        if let Some(b) = &self.bowtie {
            add(b.clock());
        }
        if let Some(b) = &self.bowtie2 {
            add(b.clock());
        }
        if let Some(j) = &self.jellyfish {
            add(j.clock());
        }
        if let Some(n) = &self.native {
            add(n.clock());
        }
        for counter in self.native_kmers.iter().flatten() {
            add(counter.clock());
        }
        total
    }

    /// The breakdown of the alignment measurements evaluated since the last call, in seconds
    /// of wall clock (`spec/summary.md`, "Timings"): `aligner_process` is the time the search
    /// waited for the program, `parse_hits` the time this process spent on its output lines,
    /// `write_reads` the time of the thread that feeds it (concurrent with the two).
    pub fn take_parts(&mut self) -> Vec<(&'static str, f64)> {
        std::mem::take(&mut self.parts)
    }

    /// Seconds spent inside the external programs, and the number of calls.
    pub fn external_seconds(&self) -> (f64, u64) {
        let mut total = (0.0, 0);
        let mut add = |c: &upl_align::search::Clock| {
            total.0 += c.seconds();
            total.1 += c.calls();
        };
        if let Some(b) = &self.bowtie {
            add(b.clock());
        }
        if let Some(b) = &self.bowtie2 {
            add(b.clock());
        }
        if let Some(j) = &self.jellyfish {
            add(j.clock());
        }
        if let Some(n) = &self.native {
            add(n.clock());
        }
        for counter in self.native_kmers.iter().flatten() {
            add(counter.clock());
        }
        total
    }

    /// The `off_targets` object of `summary.json` (0.7.0 `run["off_targets"]`), or `None`
    /// when no `mapped_genes` was evaluated.
    pub fn summary(&self) -> Option<Json> {
        let mut stats = self.stats.clone();
        stats.extend(self.recall.stats());
        (!stats.is_empty())
            .then(|| json!({"gene_expression": self.expression_report, "attributes": stats}))
    }

    /// Remembers the sequence each target's windows cover (0.7.0 `copies.target_sequences`):
    /// what `exempt: copies(...)` compares other genes with. Called once, after extraction.
    pub fn capture_coverage(&mut self, plan: &Plan, table: &Table, x: &Extract) {
        let needs = plan_measures(plan)
            .iter()
            .any(|m| arg(&m.args, "exempt").is_some());
        if !needs {
            return;
        }
        let (Some(Cells::Seq(sites)), Some(Cells::Int(starts))) =
            (table.col(x.site), table.col(x.start))
        else {
            return;
        };
        let mut coverage: Vec<Option<Vec<u8>>> = vec![None; plan.targets.len()];
        for row in 0..table.rows() {
            let (Some(start), window) = (starts[row], &sites[row]) else {
                continue;
            };
            if window.is_empty() || start < 1 {
                continue;
            }
            let at = start as usize - 1;
            let bases = coverage[table.target[row]].get_or_insert_with(Vec::new);
            if bases.len() < at + window.len() {
                bases.resize(at + window.len(), b'N');
            }
            bases[at..at + window.len()].copy_from_slice(window);
        }
        self.coverage = coverage;
    }

    /// The records of a transcriptome index that do not name a gene of the annotation:
    /// `Ok(None)` when every record does (or there is no annotation to compare with), `Err`
    /// when the names cannot be read. Kept next to the index (`<index>.upl.names.json`, keyed
    /// by the sizes and times of its files and the annotation's identity) so that
    /// `<aligner>-inspect` runs once per index.
    fn check_records(
        &mut self,
        kind: Kind,
        path: &Path,
        gtf_id: Option<&FileId>,
    ) -> Result<Option<index::RecordCheck>, String> {
        if self.reference.gtf.is_none() {
            return Ok(None);
        }
        let kept = gtf_id.and_then(|g| index::cached_record_check(kind, path, g));
        let check = match kept {
            Some(check) => check,
            None => {
                let names = match index::record_names(kind, path, &self.tools) {
                    Ok(Some(names)) => names,
                    Ok(None) => return Err(format!("{}-inspect is not installed", kind.aligner())),
                    Err(e) => return Err(e.message),
                };
                let genes = self.genes().map_err(|e| e.message)?;
                let check = index::RecordCheck::of(&names, |n| genes.maps_record(n));
                if let Some(g) = gtf_id {
                    index::keep_record_check(kind, path, g, &check);
                }
                check
            }
        };
        Ok((check.wrong > 0).then_some(check))
    }

    fn genes(&mut self) -> Result<Rc<GeneTable>, RunError> {
        if self.genes.is_none() {
            let table = match &self.reference.gtf {
                Some(gtf) => GeneTable::read(gtf).map_err(backend)?,
                None => GeneTable::default(),
            };
            self.genes = Some(Rc::new(table));
        }
        Ok(self.genes.clone().expect("just set"))
    }

    fn record_id(&mut self, name: &str) -> u32 {
        if let Some(id) = self.record_ids.get(name) {
            return *id;
        }
        let id = self.records.len() as u32;
        self.records.push(name.to_string());
        self.record_ids.insert(name.to_string(), id);
        id
    }

    /// Searches the sequences not searched yet with these parameters.
    fn search_transcripts(
        &mut self,
        kind: Kind,
        mode: Mode,
        strand: Strand,
        seqs: &[Seq],
    ) -> Result<(), RunError> {
        let key = (kind, mode, strand);
        let known = self.transcript_sites.entry(key).or_default();
        let mut todo: Vec<Seq> = Vec::new();
        let mut seen: HashSet<&[u8]> = HashSet::new();
        for s in seqs {
            if !known.contains_key(s) && seen.insert(&s[..]) {
                todo.push(s.clone());
            }
        }
        if todo.is_empty() {
            return Ok(());
        }
        let queries: Vec<&[u8]> = todo.iter().map(|s| &s[..]).collect();
        let params = Params {
            mode,
            strand,
            threads: self.threads,
            names: upl_align::search::ReadNames::Sequence,
        };
        let path = self.reference.path(kind);
        let hits = match kind {
            Kind::NativeTranscript => self
                .native
                .as_ref()
                .expect("bound")
                .search(&path, &queries, &params),
            Kind::BowtieTranscript => self
                .bowtie
                .as_ref()
                .expect("bound")
                .search(&path, &queries, &params),
            _ => self
                .bowtie2
                .as_ref()
                .expect("bound")
                .search(&path, &queries, &params),
        }
        .map_err(backend)?;
        let started = Instant::now();
        let ids: Vec<u32> = hits.references.iter().map(|r| self.record_id(r)).collect();
        let known = self.transcript_sites.entry(key).or_default();
        for (seq, found) in todo.into_iter().zip(hits.by_query) {
            let sites = found
                .iter()
                .map(|h| Site {
                    record: ids[h.reference as usize],
                    start: h.start,
                    forward: h.forward,
                    mismatches: h.mismatches,
                })
                .collect();
            known.insert(seq, Rc::new(sites));
        }
        self.part("store_hits", started);
        Ok(())
    }

    fn sites_of(&self, key: (Kind, Mode, Strand), seq: &Seq) -> Rc<Vec<Site>> {
        self.transcript_sites[&key][seq].clone()
    }

    /// 0.7.0 `bowtie_unit_hits`: the records on which every oligo of a unit has a site (with
    /// `max_gap`: on the strand of the anchor's site, not overlapping it, within the gap),
    /// with the mismatches of the unit's worst oligo there.
    fn unit_hits(
        &self,
        key: (Kind, Mode, Strand),
        unit: &[Seq],
        max_gap: Option<u64>,
    ) -> BTreeMap<u32, Option<u8>> {
        // The anchor: the longest oligo, the first of equal length.
        let anchor = (0..unit.len())
            .max_by_key(|i| (unit[*i].len(), std::cmp::Reverse(*i)))
            .unwrap_or(0);
        let by_record = |seq: &Seq| -> BTreeMap<u32, Vec<Site>> {
            let mut map: BTreeMap<u32, Vec<Site>> = BTreeMap::new();
            for s in self.sites_of(key, seq).iter() {
                map.entry(s.record).or_default().push(*s);
            }
            map
        };
        let anchor_sites = by_record(&unit[anchor]);
        let others: Vec<(usize, BTreeMap<u32, Vec<Site>>)> = (0..unit.len())
            .filter(|i| *i != anchor)
            .map(|i| (unit[i].len(), by_record(&unit[i])))
            .collect();
        let fewest = |placed: &[Site]| {
            placed
                .iter()
                .filter_map(|s| s.mismatches)
                .min()
                .unwrap_or(0)
        };
        let mut found = BTreeMap::new();
        for (record, placements) in &anchor_sites {
            let other_sites: Vec<(usize, &Vec<Site>)> = others
                .iter()
                .filter_map(|(len, map)| map.get(record).map(|p| (*len, p)))
                .collect();
            if other_sites.len() != others.len() {
                continue;
            }
            let Some(max_gap) = max_gap else {
                let worst = other_sites
                    .iter()
                    .map(|(_, p)| fewest(p))
                    .chain([fewest(placements)])
                    .max()
                    .unwrap_or(0);
                found.insert(*record, Some(worst));
                continue;
            };
            let length = unit[anchor].len() as i64;
            let mut best: Option<u8> = None;
            for site in placements {
                let start = site.start as i64;
                let mut worst = site.mismatches.unwrap_or(0);
                let mut all = true;
                for (other_length, placed) in &other_sites {
                    let near = placed
                        .iter()
                        .filter(|p| {
                            let gap = (p.start as i64 - (start + length))
                                .max(start - (p.start as i64 + *other_length as i64));
                            p.forward == site.forward && gap >= 0 && gap <= max_gap as i64
                        })
                        .filter_map(|p| p.mismatches)
                        .min();
                    match near {
                        Some(m) => worst = worst.max(m),
                        None => {
                            all = false;
                            break;
                        }
                    }
                }
                if all {
                    best = Some(best.map_or(worst, |b| b.min(worst)));
                }
            }
            if let Some(best) = best {
                found.insert(*record, Some(best));
            }
        }
        found
    }

    fn sample(&mut self, m: &Measure) -> Result<Option<Rc<Expression>>, RunError> {
        let Some(Value::Record { fields, name, .. }) = arg(&m.args, "expression") else {
            return Ok(None);
        };
        let key = name.clone().unwrap_or_default();
        if let Some(found) = self.samples.get(&key) {
            return Ok(Some(found.clone()));
        }
        let genes = self.genes()?;
        let mut table = Expression::load(fields, self.base_dir.as_deref())?;
        let fail = |m: String| RunError::new(EXPRESSION_TABLE, m);
        if table.transcripts {
            if genes.records.is_empty() {
                return Err(fail(
                    "a sample of level `transcripts` needs the annotation of the reference, \
                     which assigns the transcripts to genes"
                        .into(),
                ));
            }
            let (mut total, mut found, mut with) = (0usize, 0usize, 0usize);
            for records in genes.records.values() {
                let listed = records
                    .iter()
                    .filter(|(_, t)| table.transcript_value(t).is_some())
                    .count();
                total += records.len();
                found += listed;
                with += usize::from(listed > 0);
            }
            if found == 0 {
                return Err(fail(format!(
                    "none of the {total} transcripts of the annotation is in the sample file {} \
                     (check the transcript identifiers and the species)",
                    table.description["table"].as_str().unwrap_or("")
                )));
            }
            table.description["annotation_transcripts"] = json!(total);
            table.description["annotation_transcripts_in_table"] = json!(found);
            table.description["annotation_genes"] = json!(genes.records.len());
            table.description["annotation_genes_in_table"] = json!(with);
        } else if !genes.names.is_empty() {
            let found = genes
                .names
                .iter()
                .filter(|(key, name)| table.value(key, name.as_deref()).is_some())
                .count();
            if found == 0 {
                return Err(fail(format!(
                    "none of the {} genes of the annotation is in the sample file {} (check the \
                     gene identifiers and the species)",
                    genes.names.len(),
                    table.description["table"].as_str().unwrap_or("")
                )));
            }
            table.description["annotation_genes"] = json!(genes.names.len());
            table.description["annotation_genes_in_table"] = json!(found);
        }
        self.expression_report
            .get_or_insert_with(|| table.description.clone());
        let table = Rc::new(table);
        self.samples.insert(key, table.clone());
        Ok(Some(table))
    }

    /// 0.7.0 `find_copies` / `copy_fractions`: the share of each target's distinct k-mers
    /// that one transcript of a candidate gene holds, for the pairs not computed yet.
    fn copy_shares(
        &mut self,
        k: usize,
        kind: Kind,
        plan: &Plan,
        candidates: &BTreeMap<usize, BTreeSet<String>>,
    ) -> Result<(), RunError> {
        let gene_table = self.genes()?;
        let mut wanted: BTreeSet<String> = BTreeSet::new();
        let mut targets: Vec<(usize, HashSet<u64>, Vec<String>)> = Vec::new();
        for (&t, genes) in candidates {
            let name = &plan.targets[t].name;
            let todo: Vec<String> = genes
                .iter()
                .filter(|g| {
                    !self
                        .copy_shares
                        .contains_key(&(k, name.clone(), (*g).clone()))
                })
                .cloned()
                .collect();
            if todo.is_empty() {
                continue;
            }
            let mut set = HashSet::new();
            if let Some(Some(bases)) = self.coverage.get(t) {
                kmer_codes(bases, k, |c| {
                    set.insert(c);
                });
            }
            // A target whose windows give no k-mer has no copies (0.7.0 lists it).
            let known = self.coverage.get(t).is_some_and(Option::is_some);
            for g in &todo {
                let initial = if known { Some(0.0) } else { None };
                self.copy_shares
                    .insert((k, name.clone(), g.clone()), initial);
            }
            if !set.is_empty() {
                wanted.extend(todo.iter().cloned());
                targets.push((t, set, todo));
            }
        }
        if targets.is_empty() {
            return Ok(());
        }
        // One table of the k-mers of all targets (0.7.0 `_TargetKmers`): a transcript is
        // read once, whatever the number of targets, and a k-mer that no target holds costs
        // one bit of `filter`. `entries` lists (k-mer, target) by k-mer; `stamp` marks the
        // entries already counted for the transcript being read.
        let mut entries: Vec<(u64, u32)> = Vec::new();
        for (i, (_, set, _)) in targets.iter().enumerate() {
            entries.extend(set.iter().map(|code| (*code, i as u32)));
        }
        entries.sort_unstable();
        let mut ranges: HashMap<u64, (u32, u32)> = HashMap::new();
        for (at, (code, _)) in entries.iter().enumerate() {
            ranges.entry(*code).or_insert((at as u32, 0)).1 += 1;
        }
        const FILTER_BITS: u32 = 24;
        let slot =
            |code: u64| (code.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - FILTER_BITS)) as usize;
        let mut filter = vec![0u64; 1 << (FILTER_BITS - 6)];
        for (code, _) in &entries {
            filter[slot(*code) >> 6] |= 1 << (slot(*code) & 63);
        }
        // Gene -> the targets it is a candidate of.
        let mut targets_of: HashMap<&str, Vec<u32>> = HashMap::new();
        for (i, (_, _, todo)) in targets.iter().enumerate() {
            for gene in todo {
                targets_of.entry(gene.as_str()).or_default().push(i as u32);
            }
        }
        let sizes: Vec<usize> = targets.iter().map(|(_, set, _)| set.len()).collect();
        let names: Vec<&String> = targets
            .iter()
            .map(|(t, _, _)| &plan.targets[*t].name)
            .collect();
        let mut stamp: Vec<u32> = vec![0; entries.len()];
        let mut shared: Vec<u32> = vec![0; targets.len()];
        let mut serial = 0u32;
        let mut scan =
            |gene: &str, seq: &[u8], shares: &mut HashMap<(usize, String, String), Option<f64>>| {
                let Some(wanted) = targets_of.get(gene) else {
                    return;
                };
                serial += 1;
                shared.iter_mut().for_each(|n| *n = 0);
                kmer_codes(seq, k, |code| {
                    let at = slot(code);
                    if filter[at >> 6] & (1 << (at & 63)) == 0 {
                        return;
                    }
                    if let Some((first, count)) = ranges.get(&code) {
                        for entry in *first..*first + *count {
                            if stamp[entry as usize] != serial {
                                stamp[entry as usize] = serial;
                                shared[entries[entry as usize].1 as usize] += 1;
                            }
                        }
                    }
                });
                for target in wanted {
                    let i = *target as usize;
                    let share = shared[i] as f64 / sizes[i] as f64;
                    let entry = shares
                        .entry((k, names[i].clone(), gene.to_string()))
                        .or_insert(Some(0.0));
                    if share > entry.unwrap_or(0.0) {
                        *entry = Some(share);
                    }
                }
            };
        let mut shares = std::mem::take(&mut self.copy_shares);
        let path = self.reference.transcript_fasta(kind);
        let result = if path.is_file() {
            std::fs::File::open(&path)
                .and_then(|f| {
                    let mut reader = std::io::BufReader::with_capacity(1 << 20, f);
                    upl_align::gtf::read_transcripts(&mut reader, &gene_table, &wanted, |g, s| {
                        scan(g, s, &mut shares)
                    })
                })
                .map_err(|e| RunError::new(BACKEND_FAILED, format!("{}: {e}", path.display())))
        } else {
            // The index was built elsewhere: the transcripts are cut again, in memory.
            (|| {
                let gtf = self.reference.gtf.clone().ok_or_else(|| {
                    RunError::new(
                        MISSING_INDEX,
                        "`exempt: copies(...)` needs the annotation of the reference",
                    )
                })?;
                let fasta = upl_ref::Fasta::open(&self.reference.fasta)
                    .map_err(|e| RunError::new(BACKEND_FAILED, e.to_string()))?;
                let mut buffer: Vec<u8> = Vec::new();
                upl_align::gtf::write_transcripts(&gtf, &fasta, &mut buffer).map_err(backend)?;
                upl_align::gtf::read_transcripts(&mut &buffer[..], &gene_table, &wanted, |g, s| {
                    scan(g, s, &mut shares)
                })
                .map_err(|e| RunError::new(BACKEND_FAILED, e.to_string()))
            })()
        };
        self.copy_shares = shares;
        result
    }

    /// Evaluates one alignment measurement and its detail columns.
    pub fn measure(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        let started = Instant::now();
        let before = self.program_seconds();
        let listed: f64 = self.parts.iter().map(|p| p.1).sum();
        let result = match m.function.as_str() {
            "mapped_genes" => self.mapped_genes(plan, table, m),
            "mapped_sites" => self.mapped_sites(plan, table, m),
            "kmer_count" => self.kmer_count(plan, table, m),
            f if recall::FUNCTIONS.contains(&f) => self.offtarget(plan, table, m),
            other => Err(RunError::new(
                BACKEND_FAILED,
                format!("`{other}` is not an alignment measurement"),
            )),
        };
        // The program's share: its wall time less the time this process spent on its output.
        let after = self.program_seconds();
        let (wall, write, parse) = (after.0 - before.0, after.1 - before.1, after.2 - before.2);
        self.add_part("write_reads", write);
        self.add_part("aligner_process", (wall - parse).max(0.0));
        self.add_part("parse_hits", parse);
        let known: f64 = self.parts.iter().map(|p| p.1).sum::<f64>() - listed - write;
        self.add_part("other", (started.elapsed().as_secs_f64() - known).max(0.0));
        result
    }

    fn seqs<'a>(plan: &Plan, table: &'a Table, v: Option<&Value>) -> Result<&'a [Seq], RunError> {
        match v {
            Some(Value::Column(c)) => match table.col(*c) {
                Some(Cells::Seq(cells)) => Ok(cells),
                _ => Err(RunError::new(
                    crate::RUNTIME,
                    format!(
                        "column `{}` is read before it is built",
                        plan.columns[*c].name
                    ),
                )),
            },
            _ => Err(RunError::new(
                crate::RUNTIME,
                "a measurement has no sequence argument",
            )),
        }
    }

    /// The columns a `mapped_genes` measurement searches: its `binding` entries, else `s`.
    fn searched(m: &Measure) -> Vec<Value> {
        match arg(&m.args, "binding") {
            Some(Value::List(items)) => items.clone(),
            _ => arg(&m.args, "s").cloned().into_iter().collect(),
        }
    }

    fn detail(plan: &Plan, m: &Measure, suffix: &str) -> Option<ColumnId> {
        m.details
            .iter()
            .copied()
            .find(|d| plan.columns[*d].name.rsplit('.').next() == Some(suffix))
    }

    fn mapped_genes(
        &mut self,
        plan: &Plan,
        table: &mut Table,
        m: &Measure,
    ) -> Result<(), RunError> {
        let name = plan.columns[m.out].name.clone();
        let kind = self.bound_kind(kind_of(m).expect("mapped_genes"));
        let (mode, strand) = (mode_of(m), strand_of(m));
        let key = (kind, mode, strand);
        let started = Instant::now();
        let genes = self.genes()?;
        let expression = self.sample(m)?;
        self.part("gene_table", started);
        let by_transcript = expression.as_ref().is_some_and(|e| e.transcripts);
        let rows = table.rows();

        // One search for every measurement of the batch with the same index and parameters.
        let mut to_search: Vec<Seq> = Vec::new();
        for other in plan_measures(plan) {
            let same = std::ptr::eq(other, m)
                || (m.batch.is_some()
                    && other.batch == m.batch
                    && other.function == "mapped_genes"
                    && (
                        kind_of(other).map(|k| self.bound_kind(k)),
                        mode_of(other),
                        strand_of(other),
                    ) == (Some(kind), mode, strand));
            if !same {
                continue;
            }
            for v in Self::searched(other) {
                if let Ok(cells) = Self::seqs(plan, table, Some(&v)) {
                    to_search.extend(cells.iter().cloned());
                }
            }
        }
        self.search_transcripts(kind, mode, strand, &to_search)?;
        let started = Instant::now();

        // Per row: the index of its distinct key, and per key the records hit, by record,
        // each with the fewest mismatches of its sites (the sites of one search are all
        // end to end or all local).
        let mut key_of_row: Vec<usize> = Vec::with_capacity(rows);
        let mut record_hits: Vec<Vec<(u32, Option<u8>)>> = Vec::new();
        let binding = match arg(&m.args, "binding") {
            Some(Value::List(items)) => Some(items),
            _ => None,
        };
        if let Some(items) = binding {
            let max_gap = arg(&m.args, "max_gap")
                .and_then(Value::number)
                .map(|g| g as u64);
            let columns: Vec<&[Seq]> = items
                .iter()
                .map(|v| Self::seqs(plan, table, Some(v)))
                .collect::<Result<_, _>>()?;
            let mut seen: HashMap<Vec<Seq>, usize> = HashMap::new();
            for row in 0..rows {
                let unit: Vec<Seq> = columns.iter().map(|c| c[row].clone()).collect();
                let next = record_hits.len();
                let index = *seen.entry(unit.clone()).or_insert(next);
                if index == next {
                    record_hits.push(self.unit_hits(key, &unit, max_gap).into_iter().collect());
                }
                key_of_row.push(index);
            }
        } else {
            let cells = Self::seqs(plan, table, arg(&m.args, "s"))?;
            let known = &self.transcript_sites[&key];
            let mut seen: HashMap<&[u8], usize> = HashMap::new();
            for seq in cells {
                let next = record_hits.len();
                let index = *seen.entry(&seq[..]).or_insert(next);
                if index == next {
                    let mut list: Vec<(u32, Option<u8>)> = known[seq]
                        .iter()
                        .map(|site| (site.record, site.mismatches))
                        .collect();
                    list.sort_unstable();
                    list.dedup_by_key(|hit| hit.0);
                    record_hits.push(list);
                }
                key_of_row.push(index);
            }
        }
        self.part("group_hits", started);
        let started = Instant::now();
        // Genes as numbers: the rank of the gene key among the genes of the records hit, so
        // that number order is key order. The gene of a record is looked up once.
        let (gene_names, record_gene) = {
            let mut used = vec![false; self.records.len()];
            for (record, _) in record_hits.iter().flatten() {
                used[*record as usize] = true;
            }
            let of_record: Vec<&str> = self
                .records
                .iter()
                .zip(&used)
                .map(|(record, used)| if *used { genes.gene_of(record) } else { "" })
                .collect();
            let names: BTreeSet<&str> = of_record
                .iter()
                .zip(&used)
                .filter(|(_, used)| **used)
                .map(|(gene, _)| *gene)
                .collect();
            let rank: HashMap<&str, u32> = names
                .iter()
                .enumerate()
                .map(|(i, name)| (*name, i as u32))
                .collect();
            let record_gene: Vec<u32> = of_record
                .iter()
                .zip(&used)
                .map(|(gene, used)| if *used { rank[gene] } else { u32::MAX })
                .collect();
            let names: Vec<String> = names.into_iter().map(String::from).collect();
            (names, record_gene)
        };
        // Genes of each key: the fewest mismatches over the gene's records.
        let gene_hits: Vec<Vec<(u32, Option<u8>)>> = record_hits
            .iter()
            .map(|records| {
                let mut list: Vec<(u32, Option<u8>)> = records
                    .iter()
                    .map(|(record, mismatches)| (record_gene[*record as usize], *mismatches))
                    .collect();
                list.sort_unstable();
                list.dedup_by_key(|hit| hit.0);
                list
            })
            .collect();

        let pairs: BTreeSet<(usize, usize)> = (0..rows)
            .map(|r| (key_of_row[r], table.target[r]))
            .collect();
        let targets: BTreeSet<usize> = pairs.iter().map(|p| p.1).collect();
        let target_keys: BTreeMap<usize, BTreeSet<String>> = targets
            .iter()
            .map(|t| (*t, genes.target_keys(plan.targets[*t].gene_name())))
            .collect();
        // The gene numbers of each target's own genes (those that were hit at all).
        let own_genes: BTreeMap<usize, Vec<u32>> = {
            let number: HashMap<&str, u32> = gene_names
                .iter()
                .enumerate()
                .map(|(i, name)| (name.as_str(), i as u32))
                .collect();
            target_keys
                .iter()
                .map(|(t, keys)| {
                    let own = keys.iter().filter_map(|k| number.get(k.as_str()).copied());
                    (*t, own.collect())
                })
                .collect()
        };
        let first = !self.stats.contains_key(&name);
        self.part("gene_aggregation", started);

        // Thresholds per target (0.7.0 `_thresholds`).
        let mut thresholds: BTreeMap<usize, f64> = BTreeMap::new();
        if let Some(e) = &expression {
            let gene_value = |key: &str| -> Option<f64> {
                if e.transcripts {
                    let values: Vec<f64> = genes
                        .gene_transcripts(key)
                        .iter()
                        .filter_map(|t| e.transcript_value(t))
                        .collect();
                    (!values.is_empty()).then(|| values.iter().sum())
                } else {
                    e.value(key, genes.names.get(key).and_then(|n| n.as_deref()))
                }
            };
            let mut known = Map::new();
            let mut absent: Vec<String> = Vec::new();
            for (&t, keys) in &target_keys {
                let value = keys
                    .iter()
                    .filter_map(|k| gene_value(k))
                    .fold(None, |best: Option<f64>, v| {
                        Some(best.map_or(v, |b| b.max(v)))
                    });
                let threshold = e.threshold(value);
                thresholds.insert(t, threshold);
                let target = plan.targets[t].name.clone();
                match value {
                    Some(v) => {
                        known.insert(target, json!({"value": v, "threshold": threshold}));
                    }
                    None => absent.push(target),
                }
            }
            if e.min_fraction.is_some() && first {
                absent.sort();
                if !absent.is_empty() {
                    self.warnings.push(
                        json!({"code": "targets_not_in_expression_table", "message": format!(
                            "{} target(s) are not in the gene_expression table, so only min_value, \
                             not min_fraction_of_target, applied to their off-target genes.",
                            absent.len()
                        )}),
                    );
                }
                if let Some(report) = &mut self.expression_report {
                    report["targets"] = Json::Object(known);
                    report["targets_not_in_table"] = json!(absent);
                }
            }
        }

        // Copies (0.7.0 `_copies`).
        let started = Instant::now();
        let exempt = match arg(&m.args, "exempt") {
            Some(Value::Record { fields, .. }) => Some((
                field(fields, "kmer")
                    .and_then(Value::number)
                    .unwrap_or(30.0) as usize,
                field(fields, "shared")
                    .and_then(Value::number)
                    .unwrap_or(0.5),
            )),
            _ => None,
        };
        let mut copies: HashMap<(usize, u32), f64> = HashMap::new();
        let mut not_exempt: Vec<(usize, String, f64, String)> = Vec::new();
        let mut without_sequence: Vec<String> = Vec::new();
        // Per target with other genes hit: their number and the largest share below the
        // minimum with its gene (`W0756` says why a target has no exempt copy).
        let mut below: BTreeMap<usize, (usize, Option<(f64, String)>)> = BTreeMap::new();
        if let Some((k, min_shared)) = exempt {
            // Per target, the genes hit by one of its keys that are not its own.
            let mut flags: BTreeMap<usize, Vec<bool>> = BTreeMap::new();
            for (key, t) in &pairs {
                let own = &own_genes[t];
                for (gene, _) in &gene_hits[*key] {
                    if !own.contains(gene) {
                        flags
                            .entry(*t)
                            .or_insert_with(|| vec![false; gene_names.len()])
                            [*gene as usize] = true;
                    }
                }
            }
            let candidates: BTreeMap<usize, Vec<u32>> = flags
                .into_iter()
                .map(|(t, flags)| {
                    let hit = (0..flags.len() as u32).filter(|g| flags[*g as usize]);
                    (t, hit.collect())
                })
                .collect();
            let named: BTreeMap<usize, BTreeSet<String>> = candidates
                .iter()
                .map(|(t, hit)| {
                    let names = hit.iter().map(|g| gene_names[*g as usize].clone());
                    (*t, names.collect())
                })
                .collect();
            self.copy_shares(k, kind, plan, &named)?;
            for (t, genes_hit) in &candidates {
                let target = &plan.targets[*t].name;
                let mut any_kmer = false;
                if let Some(Some(bases)) = self.coverage.get(*t) {
                    kmer_codes(bases, k, |_| any_kmer = true);
                }
                if !any_kmer {
                    without_sequence.push(target.clone());
                }
                let seen = below.entry(*t).or_insert((0, None));
                seen.0 = genes_hit.len();
                for number in genes_hit {
                    let gene = &gene_names[*number as usize];
                    let Some(Some(share)) = self
                        .copy_shares
                        .get(&(k, target.clone(), gene.clone()))
                        .copied()
                    else {
                        continue;
                    };
                    if share < min_shared {
                        if seen.1.as_ref().is_none_or(|(best, _)| share > *best) {
                            seen.1 = Some((share, gene.clone()));
                        }
                        continue;
                    }
                    match genes.biotypes.get(gene) {
                        Some(b) if !coding_biotype(b) => {
                            copies.insert((*t, *number), share);
                        }
                        other => not_exempt.push((
                            *t,
                            gene.clone(),
                            share,
                            other.cloned().unwrap_or_else(|| "unknown_biotype".into()),
                        )),
                    }
                }
            }
            without_sequence.sort();
        }

        self.part("copies", started);
        let started = Instant::now();
        // Counts per (key, target) (0.7.0 `annotate`). The lists of a row are written when
        // something reads them (`Cells::Later`): most rows are removed first.
        let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
        let lists = Rc::new(GeneLists {
            genes: genes.clone(),
            names: gene_names,
            gene_hits,
            record_hits: if by_transcript {
                record_hits
            } else {
                Vec::new()
            },
            record_gene: if by_transcript {
                record_gene
            } else {
                Vec::new()
            },
            records: if by_transcript {
                self.records.clone()
            } else {
                Vec::new()
            },
            own: own_genes,
            copies,
            expression: expression.clone(),
            thresholds,
            pairs,
        });
        let mut seen = Seen::new(lists.names.len());
        let pair_counts: Vec<i64> = lists
            .pairs
            .iter()
            .map(|(key, t)| lists.classify(*key, *t, Some(&mut seen), false).count)
            .collect();
        let pair_of: HashMap<(usize, usize), u32> = lists
            .pairs
            .iter()
            .enumerate()
            .map(|(i, pair)| (*pair, i as u32))
            .collect();
        let row_pair: Vec<u32> = (0..rows)
            .map(|r| pair_of[&(key_of_row[r], table.target[r])])
            .collect();
        let counts: Vec<Option<i64>> = row_pair
            .iter()
            .map(|p| Some(pair_counts[*p as usize]))
            .collect();
        table.cols[m.out] = Some(Cells::Int(counts));
        for (which, suffix) in DETAILS.iter().enumerate() {
            if let Some(column) = Self::detail(plan, m, suffix) {
                table.cols[column] = Some(Cells::Later(Later {
                    handles: row_pair.iter().map(|p| p * 4 + which as u32).collect(),
                    source: lists.clone(),
                }));
            }
        }
        let (copies, genes) = (&lists.copies, &lists.genes);
        let count_of = |flags: &[bool]| flags.iter().filter(|f| **f).count();
        let missing: Vec<&String> = (0..lists.names.len())
            .filter(|g| seen.missing[*g])
            .map(|g| &lists.names[g])
            .collect();

        self.part("details", started);
        // Statistics of the first evaluation, as 0.7.0 reports them for all candidates.
        if !first {
            return Ok(());
        }
        let max_mismatches = match mode {
            Mode::EndToEnd { mismatches } => json!(mismatches),
            Mode::Local { .. } => Json::Null,
        };
        let mut stats = json!({
            // `aligner`: the kind of search, as 0.7.0 names it (`bowtie`: end to end with
            // mismatches; `bowtie2`: local), whichever back end answered. `program`: the
            // program that answered, as the lock file names it.
            "aligner": kind_of(m).map_or("", Kind::aligner),
            "program": kind_of(m).map_or("", |k| self.bound_kind(k).programs().0),
            "max_mismatches": max_mismatches,
            "strand": strand.as_str(), "off_target_genes": count_of(&seen.hit),
        });
        if let Some((k, min_shared)) = exempt {
            let label = |g: &str| genes.label(g);
            let mut by_target: Map<String, Json> = Map::new();
            let mut listed: Vec<(&String, f64, String)> = copies
                .iter()
                .map(|((t, g), share)| {
                    (
                        &plan.targets[*t].name,
                        *share,
                        label(&lists.names[*g as usize]),
                    )
                })
                .collect();
            listed.sort_by(|a, b| {
                (a.0, -a.1)
                    .partial_cmp(&(b.0, -b.1))
                    .unwrap()
                    .then(a.2.cmp(&b.2))
            });
            for (target, share, label) in listed {
                let entry = by_target.entry(target.clone()).or_insert_with(|| json!({}));
                entry[label] = json!(round3(share));
            }
            stats["exempt_copies"] = json!({"kmer": k, "min_shared": min_shared});
            stats["copy_genes"] = json!(count_of(&seen.copied));
            stats["copies"] = Json::Object(by_target);
            let mut kept: Map<String, Json> = Map::new();
            let mut listed: Vec<(&String, f64, String, &String)> = not_exempt
                .iter()
                .map(|(t, g, share, why)| (&plan.targets[*t].name, *share, label(g), why))
                .collect();
            listed.sort_by(|a, b| {
                (a.0, -a.1)
                    .partial_cmp(&(b.0, -b.1))
                    .unwrap()
                    .then(a.2.cmp(&b.2))
            });
            for (target, share, label, why) in listed {
                let entry = kept.entry(target.clone()).or_insert_with(|| json!({}));
                entry[label] = json!({"share": round3(share), "not_exempt": why});
            }
            // One line for the targets whose off-target genes were all counted: without
            // it `copies: {}` does not say whether nothing was a copy or nothing qualified.
            let mut silent: Vec<String> = Vec::new();
            for (t, (hit, best)) in &below {
                if *hit == 0 || copies.keys().any(|(target, _)| target == t) {
                    continue;
                }
                let holders = not_exempt.iter().filter(|x| x.0 == *t).count();
                let mut why = Vec::new();
                if holders > 0 {
                    why.push(format!(
                        "{holders} gene(s) hold the share and stay counted, being protein-coding or of \
                         a biotype the annotation does not give"
                    ));
                }
                match best {
                    Some((share, gene)) => why.push(format!(
                        "the largest share below it is {} ({})",
                        round3(*share),
                        label(gene)
                    )),
                    None if holders == 0 => why.push("none shares a k-mer with it".into()),
                    None => {}
                }
                silent.push(format!(
                    "{} ({hit} other gene(s) hit: {})",
                    plan.targets[*t].name,
                    why.join("; ")
                ));
            }
            if !silent.is_empty() {
                let more = silent.len().saturating_sub(5);
                silent.truncate(5);
                let more = if more > 0 {
                    format!("; and {more} more target(s)")
                } else {
                    String::new()
                };
                self.notes.push(Diagnostic::warning(
                    crate::NOTE_NO_COPIES,
                    plan.spans.column(&name),
                    format!(
                        "`{name}`: `exempt: copies(kmer: {k} nt, shared: {min_shared})` exempts \
                         no gene for {}{more}. A gene is exempt when one of its transcripts \
                         holds at least that share of the distinct {k}-mers of all windows of \
                         the target and its biotype is not protein-coding \
                         (`off_targets.attributes.{name}` of summary.json)",
                        silent.join("; ")
                    ),
                ));
            }
            if !kept.is_empty() {
                stats["copies_not_exempt"] = Json::Object(kept);
            }
            if !without_sequence.is_empty() {
                stats["targets_without_sequence"] = json!(without_sequence);
                self.warnings
                    .push(json!({"code": "copies_not_checked", "message": format!(
                        "`{name}`: `exempt: copies(...)` cannot check {} target(s) whose windows \
                         give no sequence, so their off-target genes all count",
                        without_sequence.len()
                    )}));
            }
        }
        if let Some(e) = &expression {
            let mut labels: Vec<String> = missing.iter().map(|g| genes.label(g)).collect();
            labels.sort();
            stats["below_min_value"] = json!(count_of(&seen.ignored));
            stats["missing_from_table"] = json!(missing.len());
            stats["absent"] = json!(if e.absent_ignore { "ignore" } else { "count" });
            stats["missing_from_table_examples"] =
                json!(labels.iter().take(20).collect::<Vec<_>>());
            if by_transcript {
                stats["missing_transcripts"] = json!(seen.missing_transcripts.len());
            }
            if e.min_fraction.is_some() {
                stats["below_target_fraction"] = json!(count_of(&seen.below_fraction));
            }
            if !missing.is_empty() {
                self.warnings.push(
                    json!({"code": "off_target_genes_not_in_expression_table", "message": format!(
                        "`{name}`: {} off-target gene(s) are not in the gene_expression table (see \
                         off_targets).",
                        missing.len()
                    )}),
                );
            }
        }
        if binding.is_some() {
            stats["max_gap"] = json!(arg(&m.args, "max_gap").and_then(Value::number));
        }
        // The candidates these statistics describe: every row that reached the measurement
        // at its first evaluation (all candidate windows in a plan as lowered).
        stats["candidates_measured"] = json!(rows);
        self.stats.insert(name, stats);
        Ok(())
    }

    fn mapped_sites(
        &mut self,
        plan: &Plan,
        table: &mut Table,
        m: &Measure,
    ) -> Result<(), RunError> {
        let cells = Self::seqs(plan, table, arg(&m.args, "s"))?;
        let budgeted = budgeted(m);
        let mut todo: Vec<Seq> = Vec::new();
        let mut seen: HashSet<&[u8]> = HashSet::new();
        for s in cells {
            if !self.genome_sites.contains_key(&(budgeted, s.clone())) && seen.insert(&s[..]) {
                todo.push(s.clone());
            }
        }
        if !todo.is_empty() {
            let queries: Vec<&[u8]> = todo.iter().map(|s| &s[..]).collect();
            let params = Params {
                mode: Mode::Local { budgeted },
                strand: Strand::Both,
                threads: self.threads,
                // The read names of U-Probe: the same alignments in the same order.
                names: upl_align::search::ReadNames::Sha1,
            };
            let kind = self.bound_kind(Kind::Bowtie2Genome);
            let path = self.reference.path(kind);
            let hits = if kind == Kind::NativeGenome {
                self.native_genome
                    .as_ref()
                    .expect("bound")
                    .search(&path, &queries, &params)
            } else {
                self.bowtie2
                    .as_ref()
                    .expect("bound")
                    .search(&path, &queries, &params)
            }
            .map_err(backend)?;
            for (seq, found) in todo.into_iter().zip(&hits.by_query) {
                let sites: Vec<GenomeSite> = found
                    .iter()
                    .map(|h| {
                        (
                            hits.references[h.reference as usize].clone(),
                            h.start + 1,
                            h.end,
                        )
                    })
                    .collect();
                self.genome_sites.insert((budgeted, seq), Rc::new(sites));
            }
        }
        let counts: Vec<Option<i64>> = cells
            .iter()
            .map(|s| Some(self.genome_sites[&(budgeted, s.clone())].len() as i64))
            .collect();
        let lists: Vec<String> = cells
            .iter()
            .map(|s| sites_text(&self.genome_sites[&(budgeted, s.clone())]))
            .collect();
        table.cols[m.out] = Some(Cells::Int(counts));
        if let Some(column) = Self::detail(plan, m, "sites") {
            table.cols[column] = Some(Cells::Text(lists));
        }
        Ok(())
    }

    /// Before the first candidate is removed: the `kmer_count` columns not measured yet in
    /// which a present candidate has no value (a k-mer with `N`). 0.7.0 measures every
    /// attribute on every candidate before its filters, so pandas holds such a column as
    /// floats whichever rows survive; the `uprobe` profile writes it so
    /// (`Table::undefined_seen`).
    pub fn note_undefined_counts(plan: &Plan, table: &mut Table) {
        let mut pending: Vec<&Measure> = Vec::new();
        for n in &plan.nodes {
            match &n.op {
                Op::Measure(m) => pending.push(m),
                Op::Finalize(f) => pending.extend(f.measures.iter()),
                _ => {}
            }
        }
        for m in pending {
            if m.function != "kmer_count"
                || table.cols[m.out].is_some()
                || table.undefined_seen.contains(&m.out)
            {
                continue;
            }
            let k = kmer_params(m).0 as usize;
            let Ok(cells) = Self::seqs(plan, table, arg(&m.args, "s")) else {
                continue;
            };
            let undefined = cells.iter().any(|s| {
                upl_align::search::valid_kmers(s, k) != (s.len() + 1).saturating_sub(k) as u64
            });
            if undefined {
                table.undefined_seen.push(m.out);
            }
        }
    }

    fn kmer_count(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        let (k, canonical) = kmer_params(m);
        let locus = locus_scope(m);
        let antisense = strand_of(m) == Strand::Antisense;
        let cells = Self::seqs(plan, table, arg(&m.args, "s"))?;
        // The sequence as the index is asked: its reverse complement for `antisense`.
        let asked: Vec<Vec<u8>> = cells
            .iter()
            .map(|s| {
                if antisense {
                    upl_align::reverse_complement(s)
                } else {
                    s.to_vec()
                }
            })
            .collect();
        let known = self.kmer_counts.entry((k, canonical)).or_default();
        let mut todo: Vec<&[u8]> = Vec::new();
        // The candidates behind `todo`, as written (what 0.7.0 lists for a locus index).
        let mut written: Vec<&[u8]> = Vec::new();
        let mut seen: HashSet<&[u8]> = HashSet::new();
        for (q, s) in asked.iter().zip(cells) {
            if !known.contains_key(q) && seen.insert(&q[..]) {
                todo.push(q);
                written.push(s);
            }
        }
        if !todo.is_empty() && self.native_counts.contains(&(k, canonical, locus)) {
            // In process: the k-mers of these sequences are counted in one pass over the
            // FASTA, with the counts Jellyfish gives for either scope.
            let counter = self.native_kmers[usize::from(canonical)]
                .get_or_insert_with(|| NativeKmers::new(canonical, self.threads));
            let counts = counter
                .max_counts(&self.reference.fasta, k as usize, &todo)
                .map_err(backend)?;
            for (q, c) in todo.iter().zip(counts) {
                known.insert(q.to_vec(), c);
            }
        } else if !todo.is_empty() {
            // `scope: locus`: a temporary index of the k-mers of these candidates (both
            // strands listed), counted in one pass over the FASTA; the same counts as the
            // genome-wide index gives, so the two scopes share `known`.
            let mut temporary = None;
            let path = if locus {
                // One directory per evaluation, also among the runs of one process.
                static EVALUATIONS: std::sync::atomic::AtomicU64 =
                    std::sync::atomic::AtomicU64::new(0);
                let n = EVALUATIONS.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                let dir = self
                    .work_dir
                    .join(format!(".upl-locus-kmers-{}-{n}", std::process::id()));
                let started = Instant::now();
                let built = index::locus_index(
                    &self.reference.fasta,
                    &written,
                    k,
                    canonical,
                    &self.tools,
                    self.threads,
                    &dir,
                );
                temporary = Some(dir);
                match built {
                    Ok(path) => {
                        let seconds = started.elapsed().as_secs_f64();
                        match self.parts.iter_mut().find(|(n, _)| *n == "locus_index") {
                            Some(entry) => entry.1 += seconds,
                            None => self.parts.push(("locus_index", seconds)),
                        }
                        path
                    }
                    Err(e) => {
                        if let Some(dir) = &temporary {
                            let _ = std::fs::remove_dir_all(dir);
                        }
                        return Err(backend(e));
                    }
                }
            } else {
                self.reference.path(Kind::Jellyfish { k, canonical })
            };
            let counts = self
                .jellyfish
                .as_ref()
                .expect("bound")
                .max_counts(&path, k as usize, &todo);
            if let Some(dir) = &temporary {
                let _ = std::fs::remove_dir_all(dir);
            }
            for (q, c) in todo.iter().zip(counts.map_err(backend)?) {
                known.insert(q.to_vec(), c);
            }
        }
        let out: Vec<Option<i64>> = asked.iter().map(|q| known[q].map(|c| c as i64)).collect();
        table.cols[m.out] = Some(Cells::Int(out));
        Ok(())
    }
}

/// What the lock file records of a k-mer count made in process: no index, the FASTA scanned.
fn native_count_identity(k: u32, canonical: bool, locus: bool, fasta: Option<&FileId>) -> Json {
    json!({
        "index": format!(
            "native-kmer:{k}{}{}",
            if canonical { "" } else { ":stranded" },
            if locus { ":locus" } else { "" }
        ),
        "scope": if locus { "locus" } else { "genome" },
        "command": "one pass over the FASTA (upl-index kmer)",
        "path": Json::Null,
        "built_from": {"fasta": fasta.map(|f| json!({"size": f.size, "sha256": f.sha256}))},
    })
}

/// The `.sites` detail: the JSON list 0.7.0 writes, `[["chr1", 101, 130], ...]` (1-based,
/// inclusive), in the order Bowtie 2 reports the alignments of the sequence.
fn sites_text(sites: &[GenomeSite]) -> String {
    let items: Vec<String> = sites
        .iter()
        .map(|(name, start, end)| format!("[{}, {start}, {end}]", Json::String(name.clone())))
        .collect();
    format!("[{}]", items.join(", "))
}

fn parse_sites(text: &str) -> Vec<(String, i64, i64)> {
    let Ok(Json::Array(items)) = serde_json::from_str::<Json>(text) else {
        return Vec::new();
    };
    items
        .iter()
        .filter_map(|item| {
            let a = item.as_array()?;
            Some((
                a.first()?.as_str()?.to_string(),
                a.get(1)?.as_i64()?,
                a.get(2)?.as_i64()?,
            ))
        })
        .collect()
}

pub(crate) fn measure_columns(step: &Step, name: &str) -> Vec<ColumnId> {
    let mut out = Vec::new();
    for (n, v) in &step.args {
        if n == name {
            v.columns(&mut out);
        }
    }
    out
}

pub(crate) fn detail_of(plan: &Plan, measure: ColumnId, suffix: &str) -> Option<ColumnId> {
    plan.columns.iter().find_map(|c| match &c.origin {
        Origin::Detail { of } if *of == measure && c.name.rsplit('.').next() == Some(suffix) => {
            Some(c.id)
        }
        _ => None,
    })
}

pub(crate) fn texts<'a>(
    plan: &Plan,
    table: &'a Table,
    measure: ColumnId,
    suffix: &str,
    step: &str,
) -> Result<&'a [String], RunError> {
    let column = detail_of(plan, measure, suffix);
    match column.and_then(|c| table.col(c)) {
        Some(Cells::Text(cells)) => Ok(cells),
        _ => Err(RunError::new(
            STEP_FAILED,
            format!(
                "`{step}` needs the `.{suffix}` of `{}`, which is not computed",
                plan.columns[measure].name
            ),
        )),
    }
}

/// `pool_limit(m..., max_per_gene:)` (0.7.0 `limit_off_target_pool`): visits the units in the
/// current order and drops a unit when one of its off-target genes is already hit by
/// `max_per_gene` kept units of the same target.
pub fn pool_limit(plan: &Plan, table: &Table, step: &Step) -> Result<Kept, RunError> {
    let limit = arg(&step.args, "max_per_gene")
        .and_then(Value::number)
        .unwrap_or(0.0) as usize;
    let lists: Vec<&[String]> = measure_columns(step, "m")
        .into_iter()
        .map(|c| texts(plan, table, c, "off_targets", "pool_limit"))
        .collect::<Result<_, _>>()?;
    // `rank:` (0.7.0 `rank_order`): the units are visited from best to worst by these keys
    // (a stable sort, each key in its own direction, undefined values last); without it, in
    // the current order. The kept rows stay where they were either way.
    let visit = visit_order(table, step)?;
    let mut hits: HashMap<(usize, String), usize> = HashMap::new();
    let mut rows = Vec::new();
    for row in visit {
        let target = table.target[row];
        let genes: BTreeSet<String> = lists
            .iter()
            .flat_map(|l| parse_gene_hits(&l[row]))
            .collect();
        if genes
            .iter()
            .any(|g| hits.get(&(target, g.clone())).copied().unwrap_or(0) >= limit)
        {
            continue;
        }
        rows.push(row);
        for g in genes {
            *hits.entry((target, g)).or_insert(0) += 1;
        }
    }
    rows.sort_unstable();
    Ok(Kept {
        rows,
        sites: None,
        units: None,
    })
}

/// The order a pool step visits the units in: by the `rank:` keys (a stable sort, each key in
/// its own direction, undefined values last), else the current order.
pub(crate) fn visit_order(table: &Table, step: &Step) -> Result<Vec<usize>, RunError> {
    let mut keys: Vec<(Vec<f64>, bool)> = Vec::new();
    if let Some(Value::List(items)) = arg(&step.args, "rank") {
        for item in items {
            if let Value::SortKey { column, descending } = item {
                let cells = table.col(*column).ok_or_else(|| {
                    RunError::new(
                        STEP_FAILED,
                        format!("a `rank` key of `{}` is not measured yet", step.function),
                    )
                })?;
                keys.push((
                    (0..table.rows()).map(|r| cells.num(r)).collect(),
                    *descending,
                ));
            }
        }
    }
    let mut visit: Vec<usize> = (0..table.rows()).collect();
    visit.sort_by(|a, b| {
        for (values, descending) in &keys {
            let (x, y) = (values[*a], values[*b]);
            let o = match (x.is_nan(), y.is_nan()) {
                (false, false) => {
                    let o = x.partial_cmp(&y).expect("no NaN");
                    if *descending {
                        o.reverse()
                    } else {
                        o
                    }
                }
                (x_nan, y_nan) => x_nan.cmp(&y_nan),
            };
            if o != std::cmp::Ordering::Equal {
                return o;
            }
        }
        std::cmp::Ordering::Equal
    });
    Ok(visit)
}

/// The alignments kept so far on one reference sequence: (start, end, unit), 0-based
/// half-open; a set, as the interval tree of 0.7.0.
type Tree = Vec<(i64, i64, usize)>;

fn overlapping(tree: &Tree, start: i64, end: i64) -> usize {
    tree.iter()
        .filter(|(s, e, _)| *s < end && *e > start)
        .count()
}

/// The values `avoid_clusters` adds for the rows it keeps.
pub struct Clusters {
    pub kept: Kept,
    /// `on_target`, `off_target` (counts) and `target_ratio` of every kept row.
    pub on_target: Vec<Option<i64>>,
    pub off_target: Vec<Option<i64>>,
    pub ratio: Vec<f64>,
}

/// `avoid_clusters` (0.7.0 `avoid_otp`). For each target of `on_target`: units are visited
/// from the most on-target alignments down; a unit is removed when one of its alignments
/// overlaps a kept alignment inside a target region (`overlap_target`), or lies outside the
/// target regions where kept alignments within the search range reach `density` per nt; of
/// the rest, those with at least one alignment in a target region stay. Units without any
/// alignment are removed. Targets not in the map, and targets none of whose units has an
/// alignment, are untouched.
pub fn avoid_clusters(plan: &Plan, table: &Table, step: &Step) -> Result<Clusters, RunError> {
    let rows = table.rows();
    let lists: Vec<&[String]> = measure_columns(step, "m")
        .into_iter()
        .map(|c| texts(plan, table, c, "sites", "avoid_clusters"))
        .collect::<Result<_, _>>()?;
    let density = arg(&step.args, "density")
        .and_then(Value::number)
        .unwrap_or(1e-4);
    let upstream = arg(&step.args, "upstream")
        .and_then(Value::number)
        .unwrap_or(1e6);
    let downstream = arg(&step.args, "downstream")
        .and_then(Value::number)
        .unwrap_or(1e6);
    let avoid_overlap = !matches!(arg(&step.args, "overlap_target"), Some(Value::Bool(false)));
    let existing = |i: usize| -> Option<&Cells> { step.adds.get(i).and_then(|c| table.col(*c)) };
    let mut on: Vec<Option<i64>> = match existing(0) {
        Some(Cells::Int(v)) => v.clone(),
        _ => vec![None; rows],
    };
    let mut off: Vec<Option<i64>> = match existing(1) {
        Some(Cells::Int(v)) => v.clone(),
        _ => vec![None; rows],
    };
    let mut ratio: Vec<f64> = match existing(2) {
        Some(Cells::Num(v)) => v.clone(),
        _ => vec![f64::NAN; rows],
    };
    let mut keep = vec![true; rows];
    let Some(Value::Map(entries)) = arg(&step.args, "on_target") else {
        return Err(RunError::new(
            STEP_FAILED,
            "`avoid_clusters` has no `on_target` map",
        ));
    };
    for (key, value) in entries {
        let Key::Target(name) = key else { continue };
        let Some(target) = plan.targets.iter().position(|t| &t.name == name) else {
            continue;
        };
        let mut regions: Vec<(String, i64, i64)> = Vec::new();
        if let Value::List(items) = value {
            for item in items {
                let Value::Str(text) = item else { continue };
                let (chrom, start, end) = upl_ref::parse_region(text).map_err(|e| {
                    RunError::new(
                        STEP_FAILED,
                        format!("`avoid_clusters`: region `{text}`: {e}"),
                    )
                })?;
                regions.push((chrom, start as i64 - 1, end as i64));
            }
        }
        let target_rows: Vec<usize> = (0..rows).filter(|r| table.target[*r] == target).collect();
        if target_rows.is_empty() {
            continue;
        }
        // (row, alignments as 0-based half-open intervals), rows without alignment left out.
        let mut blocks: Vec<(usize, Vec<(String, i64, i64)>)> = Vec::new();
        for &row in &target_rows {
            let alignments: Vec<(String, i64, i64)> = lists
                .iter()
                .flat_map(|l| parse_sites(&l[row]))
                .map(|(name, start, end)| (name, start - 1, end))
                .collect();
            if !alignments.is_empty() {
                blocks.push((row, alignments));
            }
        }
        if blocks.is_empty() {
            continue;
        }
        let in_region = |region: &(String, i64, i64), a: &(String, i64, i64)| {
            region.0 == a.0 && region.1 < a.2 && a.1 < region.2
        };
        let inside = |alignments: &[(String, i64, i64)]| -> i64 {
            regions
                .iter()
                .map(|r| alignments.iter().filter(|a| in_region(r, a)).count() as i64)
                .sum()
        };
        if !regions.is_empty() {
            // A stable sort, most on-target alignments first.
            blocks.sort_by_key(|(_, alignments)| std::cmp::Reverse(inside(alignments)));
        }
        let mut trees: HashMap<String, Tree> = HashMap::new();
        let mut passed: Vec<&(usize, Vec<(String, i64, i64)>)> = Vec::new();
        for block in &blocks {
            let (row, alignments) = block;
            let mut inserted: Vec<(String, (i64, i64, usize))> = Vec::new();
            let mut rejected = false;
            for a in alignments {
                let interval = (a.1, a.2, *row);
                let conflict = {
                    let tree = trees.entry(a.0.clone()).or_default();
                    let mut conflict = false;
                    let mut search = true;
                    if regions.iter().any(|r| in_region(r, a)) {
                        if avoid_overlap && overlapping(tree, a.1, a.2) > 0 {
                            conflict = true;
                        } else {
                            search = false;
                        }
                    }
                    if !conflict && search {
                        let within =
                            overlapping(tree, a.1 - upstream as i64, a.2 + downstream as i64);
                        conflict = within as f64 / (downstream + upstream) >= density;
                    }
                    if !conflict && !tree.contains(&interval) {
                        tree.push(interval);
                    }
                    conflict
                };
                if conflict {
                    // The unit goes: what it added so far is taken back.
                    for (name, added) in &inserted {
                        if let Some(tree) = trees.get_mut(name) {
                            tree.retain(|i| i != added);
                        }
                    }
                    rejected = true;
                    break;
                }
                inserted.push((a.0.clone(), interval));
            }
            if !rejected {
                passed.push(block);
            }
        }
        for &row in &target_rows {
            keep[row] = false;
        }
        for (row, alignments) in passed {
            let (on_count, off_count) = if regions.is_empty() {
                (0, alignments.len() as i64)
            } else {
                let on_count = inside(alignments);
                let off_count: i64 = regions
                    .iter()
                    .map(|r| alignments.iter().filter(|a| !in_region(r, a)).count() as i64)
                    .sum();
                if on_count == 0 {
                    continue;
                }
                (on_count, off_count)
            };
            keep[*row] = true;
            on[*row] = Some(on_count);
            off[*row] = Some(off_count);
            let total = on_count + off_count;
            ratio[*row] = if total > 0 {
                on_count as f64 / total as f64
            } else {
                0.0
            };
        }
    }
    let kept: Vec<usize> = (0..rows).filter(|r| keep[*r]).collect();
    Ok(Clusters {
        on_target: kept.iter().map(|r| on[*r]).collect(),
        off_target: kept.iter().map(|r| off[*r]).collect(),
        ratio: kept.iter().map(|r| ratio[*r]).collect(),
        kept: Kept {
            rows: kept,
            sites: None,
            units: None,
        },
    })
}

/// Whether a plan node is an alignment measurement.
pub fn is_alignment(op: &Op) -> bool {
    matches!(op, Op::Measure(m) if m.external.is_none() && MEASURES.contains(&m.function.as_str()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identifiers_are_normalised_as_in_0_7_0() {
        assert_eq!(normalize_gene_id(" ENSG00000075624.17 "), "ENSG00000075624");
        assert_eq!(
            normalize_gene_id("ENSMUSG00000029580.15_PAR_Y"),
            "ENSMUSG00000029580_PAR_Y"
        );
        assert_eq!(normalize_gene_id("ENSG00000075624"), "ENSG00000075624");
        assert_eq!(normalize_gene_id("ACTB.1"), "ACTB.1");
        assert_eq!(unversioned("ENSMUST00000073605.15"), "ENSMUST00000073605");
        assert_eq!(unversioned("NM_008084.3"), "NM_008084");
        assert_eq!(
            unversioned("ENST00000381192.10_PAR_Y"),
            "ENST00000381192_PAR_Y"
        );
        assert_eq!(unversioned("ISO2-201"), "ISO2-201");
        assert_eq!(unversioned(".5"), ".5");
    }

    #[test]
    fn numbers_are_written_as_python_g() {
        for (v, text) in [
            (0.0, "0"),
            (0.2, "0.2"),
            (50.0, "50"),
            (812.4, "812.4"),
            (1234567.0, "1.23457e+06"),
            (0.00001, "1e-05"),
            (0.001, "0.001"),
            (100000.0, "100000"),
            (12.345, "12.345"),
        ] {
            assert_eq!(format_g(v), text);
        }
        assert_eq!(round3(0.76249), 0.762);
        assert_eq!(round3(2.0005), 2.001);
        assert_eq!(round3(1.0005), 1.0);
        assert_eq!(round3(0.0625), 0.062);
        assert_eq!(round3(0.1875), 0.188);
        assert_eq!(round3(0.5725), 0.573);
    }

    #[test]
    fn off_target_lists_parse_back() {
        assert_eq!(parse_gene_hits("ACTG1:0, POTEF:2"), ["ACTG1", "POTEF"]);
        assert_eq!(parse_gene_hits("DUPN(DUPNA), X:Y"), ["DUPN(DUPNA)", "X:Y"]);
        assert!(parse_gene_hits("").is_empty());
    }

    #[test]
    fn biotypes_of_coding_copies() {
        assert!(coding_biotype("protein_coding"));
        assert!(coding_biotype("IG_C_gene"));
        assert!(coding_biotype("TR_V_gene"));
        assert!(!coding_biotype("IG_C_pseudogene"));
        assert!(!coding_biotype("processed_pseudogene"));
        assert!(!coding_biotype("lncRNA"));
    }

    #[test]
    fn kmers_skip_other_letters() {
        let mut codes = Vec::new();
        kmer_codes(b"ACGNACGT", 3, |c| codes.push(c));
        assert_eq!(codes, [0b000110, 0b000110, 0b011011]);
    }
}
