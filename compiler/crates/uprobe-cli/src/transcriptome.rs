//! `uprobe-upl genome add NAME --transcriptome F --records T`: a transcriptome FASTA and a
//! transcript table registered as a reference, after `uprobe genome add` of U-Probe
//! (`uprobe/core/transcriptome.py`). Every FASTA record becomes a single-exon, plus-strand
//! "contig" of a synthetic GTF whose gene names, gene ids and tags (MANE_Select,
//! Ensembl_canonical) come from the table; `transcript.fa` holds the records named
//! `<gene_id>_<transcript_id>` as the off-target search reads them. The files, the registry
//! entry and the messages are those of U-Probe; the registry text is written by
//! `upl_ref::registry` (the same YAML values, not PyYAML's layout).

use std::collections::{BTreeSet, HashMap, HashSet};
use std::io::{BufRead, Read, Write};
use std::path::{Component, Path, PathBuf};
use upl_ref::registry::{self, Value};

const TRANSCRIPT_COLUMNS: [&str; 6] = [
    "transcript_id",
    "transcript",
    "ensembl_transcript_id",
    "enst",
    "refseq_transcript_id",
    "id",
];
const GENE_COLUMNS: [&str; 6] = [
    "gene_name",
    "gene",
    "gene_symbol",
    "symbol",
    "hgnc_symbol",
    "external_gene_name",
];
const GENE_ID_COLUMNS: [&str; 3] = ["gene_id", "ensembl_gene_id", "ensg"];
const TAG_COLUMNS: [&str; 2] = ["tag", "tags"];
const MANE_COLUMNS: [&str; 4] = ["mane_select", "mane", "is_mane_select", "mane_status"];
const CANONICAL_COLUMNS: [&str; 4] = [
    "ensembl_canonical",
    "canonical",
    "is_canonical",
    "is_ensembl_canonical",
];
const CDS_COLUMNS: [(&str, &str); 2] = [
    ("cds_start", "cds_end"),
    ("cds_start_in_transcript", "cds_end_in_transcript"),
];
const TRUE_WORDS: [&str; 5] = ["1", "true", "t", "yes", "y"];
const MANE_TAG: &str = "MANE_Select";
const CANONICAL_TAG: &str = "Ensembl_canonical";

/// What `genome add --transcriptome` was asked to do.
pub struct Request<'a> {
    pub name: &'a str,
    pub fasta: &'a Path,
    pub records: &'a Path,
    pub out: &'a Path,
    pub genomes: Option<&'a Path>,
    pub index_dir: Option<&'a Path>,
    pub existing: &'a [String],
    pub columns: Columns<'a>,
    pub unlisted_include: bool,
    pub align_index: Option<Vec<String>>,
    pub jellyfish: bool,
    pub species: Option<&'a str>,
    pub dry_run: bool,
}

/// Table columns named on the command line (`--transcript-column`, ...).
#[derive(Default)]
pub struct Columns<'a> {
    pub transcript: Option<&'a str>,
    pub gene: Option<&'a str>,
    pub gene_id: Option<&'a str>,
    pub tag: Option<&'a str>,
    pub mane: Option<&'a str>,
    pub canonical: Option<&'a str>,
}

fn warn(message: &str) {
    eprintln!("warning: {message}");
}

/// `n` with thousands separators, as Python's `{n:,}`.
pub fn thousands(n: usize) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// Python's `repr` of a string (the quotes it picks; backslashes and quotes escaped).
fn py_repr(text: &str) -> String {
    let quote = if text.contains('\'') && !text.contains('"') {
        '"'
    } else {
        '\''
    };
    let mut out = String::from(quote);
    for c in text.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            '\r' => out.push_str("\\r"),
            c if c == quote => {
                out.push('\\');
                out.push(c);
            }
            c => out.push(c),
        }
    }
    out.push(quote);
    out
}

/// `Path.resolve()` of Python (non-strict): absolute, symbolic links of the part that exists
/// resolved, `.` and `..` removed.
pub fn resolve(path: &Path) -> PathBuf {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .map(|d| d.join(path))
            .unwrap_or_else(|_| path.to_path_buf())
    };
    let mut out = PathBuf::new();
    let mut exists = true;
    for component in absolute.components() {
        match component {
            Component::Prefix(_) | Component::RootDir => out.push(component),
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            Component::Normal(part) => {
                out.push(part);
                if exists {
                    match std::fs::canonicalize(&out) {
                        Ok(real) => out = real,
                        Err(_) => exists = false,
                    }
                }
            }
        }
    }
    out
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

// ---------------------------------------------------------------------------------------------
// The records table, read as pandas `read_csv(sep, dtype=str, skiprows=preamble,
// keep_default_na=False, na_values=[''])` reads it (U-Probe `gene_expression.read_table`).

/// A table: column names and rows of cells (`None` for an empty cell).
pub struct Table {
    pub columns: Vec<String>,
    pub rows: Vec<Vec<Option<String>>>,
}

fn split_lines(text: &str) -> impl Iterator<Item = &str> {
    // Python's universal newlines: \n, \r\n and \r end a line.
    let mut rest = text;
    std::iter::from_fn(move || {
        if rest.is_empty() {
            return None;
        }
        let end = rest.find(['\n', '\r']).unwrap_or(rest.len());
        let line = &rest[..end];
        let skip = if rest[end..].starts_with("\r\n") {
            2
        } else {
            usize::from(end < rest.len())
        };
        rest = &rest[end + skip..];
        Some(line)
    })
}

/// Lines before the header: a GCT file's version and size lines, or leading `#` comments.
fn preamble_lines(text: &str) -> usize {
    let lines: Vec<&str> = split_lines(text).take(1000).collect();
    if lines.first().is_some_and(|l| l.starts_with("#1.")) {
        return 2;
    }
    lines.iter().position(|l| !l.starts_with('#')).unwrap_or(0)
}

/// The rows of `text` as pandas' C tokenizer splits them (quotes `"` with `""` inside, blank
/// lines skipped), after `skip` lines; each row with its 1-based line number.
#[allow(clippy::type_complexity)]
fn tokenize(text: &str, sep: char, skip: usize) -> Result<Vec<(usize, Vec<String>)>, String> {
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0;
    let mut line = 1;
    let end_of_line = |i: &mut usize, line: &mut usize| {
        // At a terminator: step over it.
        if chars[*i] == '\r' && chars.get(*i + 1) == Some(&'\n') {
            *i += 1;
        }
        *i += 1;
        *line += 1;
    };
    for _ in 0..skip {
        while i < chars.len() && chars[i] != '\n' && chars[i] != '\r' {
            i += 1;
        }
        if i < chars.len() {
            end_of_line(&mut i, &mut line);
        }
    }
    let mut rows = Vec::new();
    while i < chars.len() {
        // A blank line: nothing but spaces and tabs (other than the separator).
        let mut j = i;
        while j < chars.len() && (chars[j] == ' ' || chars[j] == '\t') && chars[j] != sep {
            j += 1;
        }
        if j == chars.len() {
            break;
        }
        if chars[j] == '\n' || chars[j] == '\r' {
            i = j;
            end_of_line(&mut i, &mut line);
            continue;
        }
        let start_line = line;
        let mut fields = Vec::new();
        let mut field = String::new();
        loop {
            // Start of a field.
            if i < chars.len() && chars[i] == '"' {
                i += 1;
                loop {
                    if i >= chars.len() {
                        return Err(format!(
                            "Error tokenizing data. C error: EOF inside string starting at row {}",
                            rows.len() + 1
                        ));
                    }
                    let c = chars[i];
                    if c == '"' {
                        if chars.get(i + 1) == Some(&'"') {
                            field.push('"');
                            i += 2;
                            continue;
                        }
                        i += 1;
                        break;
                    }
                    if c == '\n' || (c == '\r' && chars.get(i + 1) != Some(&'\n')) {
                        line += 1;
                    }
                    field.push(c);
                    i += 1;
                }
            }
            // The rest of the field: quotes are plain characters.
            while i < chars.len() && chars[i] != sep && chars[i] != '\n' && chars[i] != '\r' {
                field.push(chars[i]);
                i += 1;
            }
            fields.push(std::mem::take(&mut field));
            if i < chars.len() && chars[i] == sep {
                i += 1;
                continue;
            }
            if i < chars.len() {
                end_of_line(&mut i, &mut line);
            }
            break;
        }
        rows.push((start_line, fields));
    }
    Ok(rows)
}

/// Column names as pandas makes them unique: empty ones are `Unnamed: i`; a repeated name gets
/// `.1`, `.2`, ... (named columns first, then the unnamed ones).
fn unique_names(header: &[String]) -> Vec<String> {
    let mut names: Vec<String> = header
        .iter()
        .enumerate()
        .map(|(i, n)| {
            if n.is_empty() {
                format!("Unnamed: {i}")
            } else {
                n.clone()
            }
        })
        .collect();
    let unnamed: Vec<bool> = header.iter().map(String::is_empty).collect();
    let original = names.clone();
    let order: Vec<usize> = (0..names.len())
        .filter(|i| !unnamed[*i])
        .chain((0..names.len()).filter(|i| unnamed[*i]))
        .collect();
    let mut counts: HashMap<String, usize> = HashMap::new();
    for i in order {
        let old = names[i].clone();
        let mut col = old.clone();
        let mut count = counts.get(&col).copied().unwrap_or(0);
        if count > 0 {
            while count > 0 {
                counts.insert(old.clone(), count + 1);
                col = format!("{old}.{count}");
                if original.contains(&col) {
                    count += 1;
                } else {
                    count = counts.get(&col).copied().unwrap_or(0);
                }
            }
            names[i] = col.clone();
        }
        counts.insert(col, count + 1);
    }
    names
}

/// Reads a TSV (or CSV when `.csv` is in the name) table, gzipped when named `.gz`.
pub fn read_table(path: &Path) -> Result<Table, String> {
    let name = path
        .file_name()
        .map_or(String::new(), |n| n.to_string_lossy().to_lowercase());
    let mut bytes = Vec::new();
    let file = std::fs::File::open(path).map_err(|e| e.to_string())?;
    if name.ends_with(".gz") {
        flate2::read::MultiGzDecoder::new(std::io::BufReader::new(file))
            .read_to_end(&mut bytes)
            .map_err(|e| e.to_string())?;
    } else {
        std::io::BufReader::new(file)
            .read_to_end(&mut bytes)
            .map_err(|e| e.to_string())?;
    }
    let text = String::from_utf8(bytes).map_err(|e| {
        format!(
            "'utf-8' codec can't decode byte at position {}: invalid utf-8",
            e.utf8_error().valid_up_to()
        )
    })?;
    let sep = if name.contains(".csv") { ',' } else { '\t' };
    let skip = preamble_lines(&text);
    let body = if skip == 0 {
        text.strip_prefix('\u{feff}').unwrap_or(&text)
    } else {
        &text
    };
    let mut rows = tokenize(body, sep, skip)?.into_iter();
    let Some((_, header)) = rows.next() else {
        return Err("No columns to parse from file".into());
    };
    let columns = unique_names(&header);
    let width = columns.len();
    let rows: Vec<(usize, Vec<String>)> = rows.collect();
    // One field more than the header in the first row: the first column is the index.
    let index = rows.first().is_some_and(|(_, r)| r.len() == width + 1);
    let expected = width + usize::from(index);
    let mut out = Vec::with_capacity(rows.len());
    for (line, mut row) in rows {
        if row.len() > expected {
            return Err(format!(
                "Error tokenizing data. C error: Expected {expected} fields in line {line}, saw {}",
                row.len()
            ));
        }
        if index {
            row.remove(0);
        }
        let mut cells: Vec<Option<String>> = row
            .into_iter()
            .map(|c| (!c.is_empty()).then_some(c))
            .collect();
        cells.resize(width, None);
        out.push(cells);
    }
    Ok(Table { columns, rows: out })
}

// ---------------------------------------------------------------------------------------------
// The records

/// One transcript of the table.
#[derive(Debug, Clone)]
struct Record {
    gene_name: String,
    gene_id: String,
    tags: BTreeSet<String>,
    cds: Option<(i64, i64)>,
}

fn find_column(
    columns: &[String],
    aliases: &[&str],
    given: Option<&str>,
    what: &str,
    required: bool,
) -> Result<Option<usize>, String> {
    if let Some(given) = given {
        return match columns.iter().position(|c| c == given) {
            Some(i) => Ok(Some(i)),
            None => Err(format!(
                "the {what} column {} is not in the table; its columns are: {}",
                py_repr(given),
                columns.join(", ")
            )),
        };
    }
    // Python's {lower: column}: the last column of a lower-cased name wins.
    let mut lower: HashMap<String, usize> = HashMap::new();
    for (i, c) in columns.iter().enumerate() {
        lower.insert(c.trim().to_lowercase(), i);
    }
    for alias in aliases {
        if let Some(i) = lower.get(*alias) {
            return Ok(Some(*i));
        }
    }
    if required {
        return Err(format!(
            "no {what} column in the table (looked for {}); its columns are: {}. Name it with the \
             matching option.",
            aliases.join(", "),
            columns.join(", ")
        ));
    }
    Ok(None)
}

fn truthy(value: &str, mane: bool) -> bool {
    let text = value.trim().to_lowercase();
    if TRUE_WORDS.contains(&text.as_str()) {
        return true;
    }
    if mane {
        text.contains("select")
    } else {
        text == "canonical" || text == "ensembl_canonical"
    }
}

/// `int(float(text))` of Python: `None` where Python raises ValueError; an error for infinity,
/// which Python does not catch.
fn py_int(text: Option<&str>) -> Result<Option<i64>, String> {
    let Some(text) = text else {
        return Ok(None);
    };
    let t = text.trim();
    let cleaned: String = if t.contains('_') {
        // Python accepts single underscores between digits.
        let ok = !t.starts_with('_')
            && !t.ends_with('_')
            && !t.contains("__")
            && t.char_indices().all(|(i, c)| {
                c != '_'
                    || (t[..i].ends_with(|p: char| p.is_ascii_digit())
                        && t[i + 1..].starts_with(|n: char| n.is_ascii_digit()))
            });
        if !ok {
            return Ok(None);
        }
        t.replace('_', "")
    } else {
        t.to_string()
    };
    let Ok(value) = cleaned.parse::<f64>() else {
        return Ok(None);
    };
    if value.is_nan() {
        return Ok(None);
    }
    if value.is_infinite() {
        return Err("cannot convert float infinity to integer".into());
    }
    Ok(Some(value.trunc() as i64))
}

/// `{transcript id: record}` of the table, in table order.
fn read_records(path: &Path, given: &Columns) -> Result<Vec<(String, Record)>, String> {
    let table = read_table(path)
        .map_err(|e| format!("cannot read the records table {}: {e}", path.display()))?;
    let columns = &table.columns;
    let transcript = find_column(
        columns,
        &TRANSCRIPT_COLUMNS,
        given.transcript,
        "transcript id",
        true,
    )?
    .expect("required");
    let gene = find_column(columns, &GENE_COLUMNS, given.gene, "gene name", false)?;
    let gene_id = find_column(columns, &GENE_ID_COLUMNS, given.gene_id, "gene id", false)?;
    if gene.is_none() && gene_id.is_none() {
        let looked: Vec<&str> = GENE_COLUMNS
            .iter()
            .chain(&GENE_ID_COLUMNS)
            .copied()
            .collect();
        return Err(format!(
            "no gene column in the table (looked for {}); its columns are: {}",
            looked.join(", "),
            columns.join(", ")
        ));
    }
    let tag = find_column(columns, &TAG_COLUMNS, given.tag, "tag", false)?;
    let mane = find_column(columns, &MANE_COLUMNS, given.mane, "MANE Select", false)?;
    let canonical = find_column(
        columns,
        &CANONICAL_COLUMNS,
        given.canonical,
        "Ensembl canonical",
        false,
    )?;
    let by_lower: HashMap<String, usize> = columns
        .iter()
        .enumerate()
        .map(|(i, c)| (c.to_lowercase(), i))
        .collect();
    let cds = CDS_COLUMNS
        .iter()
        .find_map(|(a, b)| Some((*by_lower.get(*a)?, *by_lower.get(*b)?)));
    let mut order: Vec<String> = Vec::new();
    let mut records: HashMap<String, Record> = HashMap::new();
    for row in &table.rows {
        let cell = |i: Option<usize>| i.and_then(|i| row[i].as_deref());
        let Some(name) = cell(Some(transcript)).filter(|n| !n.trim().is_empty()) else {
            continue;
        };
        let name = name.trim().to_string();
        let gene_name = cell(gene).filter(|g| !g.trim().is_empty());
        let gid = cell(gene_id).filter(|g| !g.trim().is_empty());
        let mut tags = BTreeSet::new();
        if let Some(text) = cell(tag) {
            tags.extend(
                text.split([',', ';', '|'])
                    .map(str::trim)
                    .filter(|t| !t.is_empty())
                    .map(String::from),
            );
        }
        if cell(mane).is_some_and(|v| truthy(v, true)) {
            tags.insert(MANE_TAG.into());
        }
        if cell(canonical).is_some_and(|v| truthy(v, false)) {
            tags.insert(CANONICAL_TAG.into());
        }
        let span = match cds {
            Some((a, b)) => match py_int(cell(Some(a)))? {
                Some(start) => py_int(cell(Some(b)))?.map(|end| (start, end)),
                None => None,
            },
            None => None,
        };
        let entry = records.entry(name.clone()).or_insert_with(|| {
            order.push(name.clone());
            let name_or_id = gene_name.or(gid).unwrap_or_default().to_string();
            Record {
                gene_name: name_or_id,
                gene_id: gid.or(gene_name).unwrap_or_default().to_string(),
                tags: BTreeSet::new(),
                cds: span,
            }
        });
        entry.tags.extend(tags);
    }
    if order.is_empty() {
        return Err(format!(
            "the records table {} lists no transcript",
            path.display()
        ));
    }
    Ok(order
        .into_iter()
        .map(|n| {
            let r = records.remove(&n).expect("listed");
            (n, r)
        })
        .collect())
}

/// `\.\d+$` removed.
fn unversioned(id: &str) -> &str {
    match id.rfind('.') {
        Some(at) if at + 1 < id.len() && id[at + 1..].chars().all(|c| c.is_ascii_digit()) => {
            &id[..at]
        }
        _ => id,
    }
}

fn gtf_lines(seqid: &str, length: usize, record: &Record, gene_id: &str) -> String {
    let mut attrs = format!(
        "gene_id \"{gene_id}\"; transcript_id \"{seqid}\"; gene_name \"{}\";",
        record.gene_name
    );
    for tag in &record.tags {
        attrs.push_str(&format!(" tag \"{tag}\";"));
    }
    let mut out = format!("{seqid}\tuprobe\ttranscript\t1\t{length}\t.\t+\t.\t{attrs}\n");
    out.push_str(&format!(
        "{seqid}\tuprobe\texon\t1\t{length}\t.\t+\t.\t{attrs}\n"
    ));
    if let Some((start, end)) = record.cds {
        if 1 <= start && start <= end && end <= length as i64 {
            out.push_str(&format!(
                "{seqid}\tuprobe\tCDS\t{start}\t{end}\t.\t+\t0\t{attrs}\n"
            ));
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Indexes

/// Whether a complete index of `aligner` for `kind` is at `prefix` (U-Probe
/// `_GENOME_INDEX_EXISTS` / `_TRANSCRIPT_INDEX_EXISTS`); `None` for an aligner U-Probe has no
/// such index of.
fn index_exists(aligner: &str, kind: &str, prefix: &Path) -> Option<bool> {
    use upl_align::index::{files, Kind};
    let all = |suffixes: &[&str]| {
        suffixes.iter().all(|s| {
            std::fs::metadata(with_suffix(prefix, s)).is_ok_and(|m| m.is_file() && m.len() > 0)
        })
    };
    let blast = [".nin", ".nhr", ".nsq"];
    let mmseqs = [
        "",
        ".dbtype",
        ".index",
        "_h",
        "_h.dbtype",
        "_h.index",
        ".idx",
        ".idx.dbtype",
        ".idx.index",
    ];
    match (kind, aligner) {
        (_, "bowtie2") => Some(files(Kind::Bowtie2Transcript, prefix).is_some()),
        ("transcript", "bowtie") => Some(files(Kind::BowtieTranscript, prefix).is_some()),
        (_, "blast") => Some(all(&blast)),
        ("genome", "mmseqs") => Some(all(&mmseqs)),
        _ => None,
    }
}

/// Record names of a Bowtie or Bowtie2 index (`<aligner>-inspect -n`), each up to its first
/// whitespace; `None` when the inspect program is not installed.
fn index_record_names(aligner: &str, prefix: &str) -> Result<Option<Vec<String>>, String> {
    let program = format!("{aligner}-inspect");
    let Some(tool) = upl_align::tools::Tools::from_env().find(&program) else {
        return Ok(None);
    };
    let out = std::process::Command::new(&tool)
        .args(["-n", prefix])
        .output()
        .map_err(|e| format!("{program} -n {prefix} failed: {e}"))?;
    if !out.status.success() {
        let stderr = String::from_utf8_lossy(&out.stderr);
        let short: String = stderr.trim().chars().take(300).collect();
        return Err(format!("{program} -n {prefix} failed: {short}"));
    }
    Ok(Some(
        String::from_utf8_lossy(&out.stdout)
            .lines()
            .filter(|l| !l.trim().is_empty())
            .filter_map(|l| l.split_whitespace().next().map(String::from))
            .collect(),
    ))
}

/// An `--existing-index` must exist, and a Bowtie / Bowtie2 transcriptome one must name its
/// records `<gene_id>_<transcript_id>` with the gene ids written to the annotation.
fn check_existing_indexes(
    existing: &[(String, String)],
    genes: &HashSet<String>,
    transcript_path: &Path,
) -> Result<(), String> {
    let mut problems = Vec::new();
    for (key, value) in existing {
        let (aligner, kind) = key.split_once('_').unwrap_or((key, ""));
        if index_exists(aligner, kind, Path::new(value)) != Some(true) {
            warn(&format!(
                "indexes.{key}: no complete {aligner} index found at the prefix {value}; runs \
                 that search it will fail until it exists"
            ));
            continue;
        }
        if kind != "transcript" || aligner == "blast" {
            continue;
        }
        let names = match index_record_names(aligner, value) {
            Ok(Some(names)) => names,
            Ok(None) => {
                warn(&format!(
                    "indexes.{key}: {aligner}-inspect is not on PATH, so the record names of \
                     {value} are not checked; they must be <gene_id>_<transcript_id> as in \
                     transcript.fa"
                ));
                continue;
            }
            Err(e) => {
                warn(&format!(
                    "indexes.{key}: the record names of {value} are not checked: {e}"
                ));
                continue;
            }
        };
        let gene_of = |name: &str| -> String {
            upl_align::gtf::gene_of_record(name, |id| genes.contains(id)).to_string()
        };
        let wrong: Vec<&String> = names
            .iter()
            .filter(|n| !genes.contains(&gene_of(n)))
            .collect();
        if wrong.is_empty() {
            continue;
        }
        let examples: Vec<String> = wrong
            .iter()
            .take(4)
            .map(|n| format!("{n} -> gene {}", py_repr(&gene_of(n))))
            .collect();
        problems.push(format!(
            "--existing-index {key}={value}: {} of {} records are not named \
             <gene_id>_<transcript_id> after the genome's annotation (e.g. {}). mapped_genes \
             reads each hit's gene from the record name, so it would count wrong off-target \
             genes. Leave out --existing-index {key} so that U-Probe builds the index from the \
             transcript.fa it writes ({}), or build yours from that file.",
            thousands(wrong.len()),
            thousands(names.len()),
            examples.join(", "),
            transcript_path.display()
        ));
    }
    if problems.is_empty() {
        Ok(())
    } else {
        Err(problems.join("\n"))
    }
}

fn same_content(a: &Path, b: &Path) -> bool {
    let (Ok(ma), Ok(mb)) = (std::fs::metadata(a), std::fs::metadata(b)) else {
        return false;
    };
    if !ma.is_file() || !mb.is_file() || ma.len() != mb.len() {
        return false;
    }
    let (Ok(fa), Ok(fb)) = (std::fs::File::open(a), std::fs::File::open(b)) else {
        return false;
    };
    let (mut ra, mut rb) = (std::io::BufReader::new(fa), std::io::BufReader::new(fb));
    loop {
        let (Ok(ba), Ok(bb)) = (ra.fill_buf(), rb.fill_buf()) else {
            return false;
        };
        if ba.is_empty() || bb.is_empty() {
            return ba.is_empty() && bb.is_empty();
        }
        let n = ba.len().min(bb.len());
        if ba[..n] != bb[..n] {
            return false;
        }
        ra.consume(n);
        rb.consume(n);
    }
}

/// The index folders of the entry (`root`) built from sequences this `genome add` replaces:
/// `*_transcript/` (`upl_transcript/` too) hold indexes of transcript.fa, the others those of
/// the FASTA. Folders given with --existing-index are not U-Probe's.
fn stale_indexes(
    root: &Path,
    link: &Path,
    fasta: &Path,
    transcript_path: &Path,
    new_transcripts: &Path,
    existing: &[(String, String)],
) -> Vec<PathBuf> {
    let pointed: HashSet<PathBuf> = existing
        .iter()
        .filter_map(|(_, v)| resolve(Path::new(v)).parent().map(Path::to_path_buf))
        .collect();
    let transcript_changed =
        transcript_path.is_file() && !same_content(transcript_path, new_transcripts);
    let genome_changed = (link.is_symlink() || link.exists()) && !same_content(link, fasta);
    crate::genome::DERIVED
        .iter()
        .filter_map(|folder| {
            let changed = if folder.ends_with("_transcript") {
                transcript_changed
            } else {
                genome_changed
            };
            let path = root.join(folder);
            (path.is_dir() && changed && !pointed.contains(&resolve(&path))).then_some(path)
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------

/// `genome add --transcriptome`: writes the files, registers the entry, prints it.
pub fn add(r: &Request) -> Result<(), String> {
    if !crate::genome::valid_name(r.name) {
        return Err(format!(
            "Invalid genome name '{}': use letters, digits, '.', '_' or '-'.",
            r.name
        ));
    }
    let mut existing: Vec<(String, String)> = Vec::new();
    for item in r.existing {
        let Some((key, prefix)) = item
            .split_once('=')
            .map(|(k, p)| (k.trim(), p.trim()))
            .filter(|(_, p)| !p.is_empty())
        else {
            return Err(format!(
                "--existing-index {}: write ALIGNER_KIND=PREFIX, e.g. \
                 bowtie_transcript=/path/prefix",
                py_repr(item)
            ));
        };
        match existing.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = prefix.to_string(),
            None => existing.push((key.to_string(), prefix.to_string())),
        }
    }
    if !r.fasta.is_file() {
        return Err(format!(
            "transcriptome FASTA not found: {}",
            resolve(r.fasta).display()
        ));
    }
    if !r.records.is_file() {
        return Err(format!(
            "the records table {} does not exist",
            r.records.display()
        ));
    }
    let fasta = resolve(r.fasta);
    let fasta_name = fasta
        .file_name()
        .map_or(String::new(), |n| n.to_string_lossy().into_owned());
    if fasta.extension().is_some_and(|e| e == "gz") {
        return Err(format!(
            "{fasta_name} is compressed; decompress it first (the aligners and pyfaidx need a \
             plain FASTA)"
        ));
    }
    let table = read_records(r.records, &r.columns)?;
    let index: HashMap<&str, usize> = table
        .iter()
        .enumerate()
        .map(|(i, (k, _))| (k.as_str(), i))
        .collect();
    let mut by_version: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, (key, _)) in table.iter().enumerate() {
        by_version.entry(unversioned(key)).or_default().push(i);
    }
    for (key, _) in &existing {
        let (aligner, kind) = key.split_once('_').unwrap_or((key, ""));
        if !matches!(kind, "genome" | "transcript") || aligner.is_empty() {
            return Err(format!(
                "existing index {}: use <aligner>_<kind> with kind genome or transcript, e.g. \
                 bowtie_transcript",
                py_repr(key)
            ));
        }
    }

    let directory = resolve(&r.out.join(r.name));
    let root = r.index_dir.map_or_else(|| directory.clone(), resolve);
    let gtf_path = directory.join("annotation.gtf");
    let transcript_path = root.join("transcript.fa");
    let link = directory.join("transcriptome.fa");
    let (gtf_tmp, transcript_tmp) = (
        with_suffix(&gtf_path, ".tmp"),
        with_suffix(&transcript_path, ".tmp"),
    );
    let located = registry::locate_for_writing(r.genomes).map_err(|e| e.to_string())?;
    if !r.dry_run {
        for dir in [&directory, &root] {
            std::fs::create_dir_all(dir)
                .map_err(|e| format!("cannot create {}: {e}", dir.display()))?;
        }
    }
    let remove_tmp = || {
        let _ = std::fs::remove_file(&gtf_tmp);
        let _ = std::fs::remove_file(&transcript_tmp);
    };
    let written = write_files(
        &fasta,
        &table,
        &index,
        &by_version,
        r.unlisted_include,
        (!r.dry_run).then_some((&gtf_tmp, &transcript_tmp)),
    );
    let summary = match written {
        Ok(s) => s,
        Err(e) => {
            if !r.dry_run {
                remove_tmp();
            }
            return Err(e);
        }
    };
    if summary.transcripts == 0 {
        if !r.dry_run {
            remove_tmp();
        }
        return Err(format!(
            "none of the {} FASTA records is in the records table; check that the transcript \
             column holds the FASTA record names (the header up to the first space)",
            summary.fasta_records
        ));
    }
    if summary.unlisted > 0 && !r.unlisted_include {
        warn(&format!(
            "{} of {} FASTA records are not in the records table and are left out of the \
             annotation and the off-target index (--unlisted include keeps them as genes of \
             their own)",
            summary.unlisted, summary.fasta_records
        ));
    }
    if summary.table_only > 0 {
        warn(&format!(
            "{} transcripts of the records table are not in the FASTA",
            summary.table_only
        ));
    }
    if summary.gene_ids_changed > 0 {
        warn(&format!(
            "{} gene ids contain '_', which the off-target search reads as the end of the gene \
             id; written with '-' instead",
            summary.gene_ids_changed
        ));
    }

    let align_index = r.align_index.clone().unwrap_or_else(|| {
        let list = crate::genome::default_align_index();
        if list.len() < 2 {
            warn(
                "bowtie-build (Bowtie 1) is not on PATH, so the entry's align_index has no \
                 bowtie: mapped_genes attributes with aligner: bowtie (the exhaustive off-target \
                 search of the smFISH, seqFISH+, MERFISH and HybISS templates) cannot run. \
                 Install it (conda install -c bioconda bowtie), then add bowtie to align_index \
                 (e.g. re-run with --align-index bowtie2,bowtie).",
            );
        }
        list
    });
    let text = |p: &Path| Value::Str(p.display().to_string());
    let mut keys: Vec<(String, Value)> = vec![
        (
            "description".into(),
            Value::Str(format!(
                "Transcriptome {fasta_name} ({} transcripts, {} genes; single-exon synthetic \
                 annotation)",
                thousands(summary.transcripts),
                thousands(summary.genes)
            )),
        ),
        ("fasta".into(), text(&link)),
        ("gtf".into(), text(&gtf_path)),
        ("out".into(), text(&directory)),
        ("align_index".into(), Value::List(align_index)),
        ("jellyfish".into(), Value::Bool(r.jellyfish)),
        (
            "source".into(),
            Value::Map(vec![
                ("provider".into(), Value::Str("uprobe genome add".into())),
                ("transcriptome".into(), text(&fasta)),
                ("records".into(), text(&resolve(r.records))),
                ("transcripts".into(), Value::Int(summary.transcripts as i64)),
                ("genes".into(), Value::Int(summary.genes as i64)),
            ]),
        ),
    ];
    if let Some(species) = r.species.filter(|s| !s.is_empty()) {
        keys.push(("species".into(), Value::Str(species.into())));
    }
    keys.push(("index_dir".into(), text(&root)));
    if !existing.is_empty() {
        keys.push((
            "indexes".into(),
            Value::Map(
                existing
                    .iter()
                    .map(|(k, v)| (k.clone(), text(&resolve(Path::new(v)))))
                    .collect(),
            ),
        ));
    }
    if let Err(e) = check_existing_indexes(&existing, &summary.gene_set, &transcript_path) {
        if !r.dry_run {
            remove_tmp();
        }
        return Err(e);
    }
    let entry_text = registry::entry_text(r.name, &keys);
    let counts = format!(
        "# {} transcripts of {} genes ({} FASTA records not in the table).\n",
        thousands(summary.transcripts),
        thousands(summary.genes),
        thousands(summary.unlisted)
    );
    if r.dry_run {
        crate::emit(&format!(
            "# Dry run: nothing was written.\n{counts}{entry_text}"
        ));
        return Ok(());
    }

    let stale = stale_indexes(
        &root,
        &link,
        &fasta,
        &transcript_path,
        &transcript_tmp,
        &existing,
    );
    let rename = |from: &Path, to: &Path| {
        std::fs::rename(from, to).map_err(|e| format!("cannot write {}: {e}", to.display()))
    };
    rename(&gtf_tmp, &gtf_path)?;
    rename(&transcript_tmp, &transcript_path)?;
    if link.is_symlink() || link.exists() {
        std::fs::remove_file(&link)
            .map_err(|e| format!("cannot replace {}: {e}", link.display()))?;
    }
    if symlink(&fasta, &link).is_err() {
        std::fs::copy(&fasta, &link)
            .map_err(|e| format!("cannot write {}: {e}", link.display()))?;
    }
    for path in &stale {
        let _ = std::fs::remove_dir_all(path);
    }
    if !stale.is_empty() {
        let names: Vec<String> = stale
            .iter()
            .map(|p| {
                p.file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .into_owned()
            })
            .collect();
        warn(&format!(
            "The sequences changed since the last `genome add {}`: removed the indexes built from \
             the previous ones ({}); runs rebuild those they need",
            r.name,
            names.join(", ")
        ));
    }
    let (current, _) = crate::genome::read_registry(&located.path)?;
    crate::genome::register(&located.path, &current, r.name, &keys)?;
    eprintln!(
        "Transcriptome `{}` is registered in {} ({})",
        r.name,
        located.path.display(),
        located.origin.describe()
    );
    crate::emit(&format!(
        "# Registered in {}; use `reference {}` in your protocol.\n{counts}{entry_text}",
        located.path.display(),
        r.name
    ));
    Ok(())
}

#[cfg(unix)]
fn symlink(target: &Path, link: &Path) -> std::io::Result<()> {
    std::os::unix::fs::symlink(target, link)
}

#[cfg(not(unix))]
fn symlink(target: &Path, link: &Path) -> std::io::Result<()> {
    std::os::windows::fs::symlink_file(target, link)
}

#[derive(Default)]
struct Summary {
    fasta_records: usize,
    transcripts: usize,
    genes: usize,
    unlisted: usize,
    table_only: usize,
    gene_ids_changed: usize,
    gene_set: HashSet<String>,
}

/// One pass over the FASTA: the annotation and transcript.fa (to `out`, the temporary files,
/// unless a dry run), and the counts.
fn write_files(
    fasta: &Path,
    table: &[(String, Record)],
    index: &HashMap<&str, usize>,
    by_version: &HashMap<&str, Vec<usize>>,
    include: bool,
    out: Option<(&PathBuf, &PathBuf)>,
) -> Result<Summary, String> {
    let create = |p: &Path| {
        std::fs::File::create(p)
            .map(|f| std::io::BufWriter::with_capacity(1 << 20, f))
            .map_err(|e| format!("cannot write {}: {e}", p.display()))
    };
    let mut writers = match out {
        Some((gtf, transcripts)) => Some((create(gtf)?, create(transcripts)?, gtf, transcripts)),
        None => None,
    };
    let file =
        std::fs::File::open(fasta).map_err(|e| format!("cannot read {}: {e}", fasta.display()))?;
    let mut reader = std::io::BufReader::with_capacity(1 << 20, file);
    let mut summary = Summary::default();
    let mut seen: HashSet<String> = HashSet::new();
    let mut matched: HashSet<usize> = HashSet::new();
    let mut name: Option<String> = None;
    let mut sequence = String::new();
    let mut line = Vec::new();
    let mut finish = |name: &str,
                      sequence: &str,
                      summary: &mut Summary,
                      writers: &mut Option<(
        std::io::BufWriter<std::fs::File>,
        std::io::BufWriter<std::fs::File>,
        &PathBuf,
        &PathBuf,
    )>|
     -> Result<(), String> {
        let key = index.get(name).copied().or_else(|| {
            by_version
                .get(unversioned(name))
                .filter(|keys| keys.len() == 1)
                .map(|keys| keys[0])
        });
        let unlisted;
        let record = match key {
            None => {
                summary.unlisted += 1;
                if !include {
                    return Ok(());
                }
                unlisted = Record {
                    gene_name: name.to_string(),
                    gene_id: name.to_string(),
                    tags: BTreeSet::new(),
                    cds: None,
                };
                &unlisted
            }
            Some(i) => {
                matched.insert(i);
                &table[i].1
            }
        };
        let gene_id = record.gene_id.replace('_', "-");
        summary.gene_ids_changed += usize::from(gene_id != record.gene_id);
        let length = sequence.chars().count();
        if let Some((gtf, transcripts, gtf_path, transcripts_path)) = writers {
            gtf.write_all(gtf_lines(name, length, record, &gene_id).as_bytes())
                .map_err(|e| format!("cannot write {}: {e}", gtf_path.display()))?;
            write!(transcripts, ">{gene_id}_{name}\n{sequence}\n")
                .map_err(|e| format!("cannot write {}: {e}", transcripts_path.display()))?;
        }
        summary.gene_set.insert(gene_id);
        summary.transcripts += 1;
        Ok(())
    };
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|e| format!("cannot read {}: {e}", fasta.display()))?;
        if n == 0 {
            break;
        }
        let text = std::str::from_utf8(&line).map_err(|e| {
            format!(
                "adding the transcriptome failed: {} is not UTF-8 text: {e}",
                fasta.display()
            )
        })?;
        if let Some(header) = text.strip_prefix('>') {
            if let Some(previous) = name.take() {
                finish(&previous, &sequence, &mut summary, &mut writers)?;
            }
            sequence.clear();
            let record = header.split_whitespace().next().unwrap_or("").to_string();
            summary.fasta_records += 1;
            if !seen.insert(record.clone()) {
                return Err(format!(
                    "the FASTA has two records named {}",
                    py_repr(&record)
                ));
            }
            name = Some(record);
        } else if name.is_some() {
            sequence.push_str(text.trim_end_matches(['\r', '\n']));
        }
    }
    if let Some(previous) = name.take() {
        finish(&previous, &sequence, &mut summary, &mut writers)?;
    }
    if let Some((mut gtf, mut transcripts, gtf_path, transcripts_path)) = writers {
        gtf.flush()
            .map_err(|e| format!("cannot write {}: {e}", gtf_path.display()))?;
        transcripts
            .flush()
            .map_err(|e| format!("cannot write {}: {e}", transcripts_path.display()))?;
    }
    summary.table_only = table.len() - matched.len();
    summary.genes = summary.gene_set.len();
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(text: &str, sep: char) -> (Vec<String>, Vec<Vec<Option<String>>>) {
        let dir = std::env::temp_dir().join(format!("uprobe-tx-table-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(if sep == ',' { "t.csv" } else { "t.tsv" });
        std::fs::write(&path, text).unwrap();
        let t = read_table(&path).unwrap();
        (t.columns, t.rows)
    }

    fn s(v: &str) -> Option<String> {
        Some(v.to_string())
    }

    #[test]
    fn tables_read_as_pandas_reads_them() {
        // Expected values from pandas 3.0 read_csv(dtype=str, keep_default_na=False,
        // na_values=['']).
        assert_eq!(
            table("a\tb\n  \n1\t2\n", '\t').1,
            vec![vec![s("1"), s("2")]]
        );
        assert_eq!(
            table("a,b\n  \n1,2\n \t \n3,4\n", ',').1,
            vec![vec![s("1"), s("2")], vec![s("3"), s("4")]]
        );
        assert_eq!(
            table("a\tb\n\t\n1\t2\n", '\t').1,
            vec![vec![None, None], vec![s("1"), s("2")]]
        );
        assert_eq!(
            table("a\tb\nx\"y\t\"q\"z\n", '\t').1,
            vec![vec![s("x\"y"), s("qz")]]
        );
        assert_eq!(
            table("a\tb\n\"multi\nline\"\t2\n", '\t').1,
            vec![vec![s("multi\nline"), s("2")]]
        );
        assert_eq!(
            table("a\tb\n1\t2\t3\n4\t5\t6\n", '\t').1,
            vec![vec![s("2"), s("3")], vec![s("5"), s("6")]]
        );
        assert_eq!(
            table("a\t\ta\ta.1\n1\t2\t3\t4\n", '\t').0,
            ["a", "Unnamed: 1", "a.2", "a.1"]
        );
        assert_eq!(table("\u{feff}a\tb\n1\n", '\t').1, vec![vec![s("1"), None]]);
        assert_eq!(table(" a \tb\n 1 \t\"\"\n", '\t').0, [" a ", "b"]);
        assert_eq!(
            table(" a \tb\n 1 \t\"\"\n", '\t').1,
            vec![vec![s(" 1 "), None]]
        );
        assert_eq!(table("a\tb\r1\t2\r", '\t').1, vec![vec![s("1"), s("2")]]);
        assert_eq!(
            table("a,b\n\"x\"\",y\",2\n", ',').1,
            vec![vec![s("x\",y"), s("2")]]
        );
        assert_eq!(
            table("# c\n#1\na\tb\n1\t2\n", '\t').1,
            vec![vec![s("1"), s("2")]]
        );
        assert_eq!(table("#1.2\n3\t4\na\tb\n1\t2\n", '\t').0, ["a", "b"]);
    }

    #[test]
    fn numbers_words_and_names() {
        assert_eq!(thousands(1234567), "1,234,567");
        assert_eq!(thousands(999), "999");
        assert_eq!(py_repr("a'b"), "\"a'b\"");
        assert_eq!(py_repr("ab"), "'ab'");
        assert_eq!(py_int(Some(" 1.9 ")).unwrap(), Some(1));
        assert_eq!(py_int(Some("1_000")).unwrap(), Some(1000));
        assert_eq!(py_int(Some("x")).unwrap(), None);
        assert_eq!(py_int(Some("nan")).unwrap(), None);
        assert!(py_int(Some("inf")).is_err());
        assert_eq!(unversioned("ENST1.12"), "ENST1");
        assert_eq!(unversioned("ENST1."), "ENST1.");
        assert_eq!(unversioned("NM_1"), "NM_1");
        assert!(truthy("MANE Select", true));
        assert!(!truthy("MANE Plus Clinical", true));
        assert!(truthy(" Ensembl_Canonical ", false));
    }
}
