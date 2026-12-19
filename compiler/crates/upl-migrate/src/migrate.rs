//! The translator: model of the protocol, targets, encoding table, windows, probes and
//! expressions. Attributes, conditions, selection, summary and assembly are in `post.rs`;
//! the blocks 0.7.0 generates when a section is missing are in `defaults.rs`.

use crate::pyexpr::{self, Py};
use crate::yaml::{self, Node, Val};
use crate::{MDiag, Migration, Options, Severity};
use std::collections::{HashMap, HashSet};

/// `genome` is required only when the protocol reads a genome (gene or region targets, an
/// attribute that searches one): the checker reports that (`E0517`), as U-Probe does since #58.
pub(crate) const REQUIRED_KEYS: &[&str] = &["targets", "extracts", "encoding", "probes"];
const OPTIONAL_KEYS: &[&str] = &[
    "name",
    "description",
    "attributes",
    "post_process",
    "summary",
    "barcode_generation",
    "hybridization",
    "wash",
    "target_type",
    "salt_model",
    "gene_expression",
    "meta",
    "species",
    "probe_type",
    "probe_name",
    "probetype",
];
const REGION_KEYS: &[&str] = &[
    "source",
    "length",
    "step",
    "overlap",
    "layout",
    "transcripts",
    "masked",
    "mask",
];
const PART_KEYS: &[&str] = &["template", "parts", "expr", "length"];

/// A translation that cannot go on; the diagnostic is already recorded.
pub(crate) struct Fatal;
pub(crate) type R<T> = Result<T, Fatal>;

/// One declaration (or argument, or select step) of the output with its comments and sources.
#[derive(Debug, Clone, Default)]
pub(crate) struct Decl {
    /// YAML path the declaration comes from; `meta.parameter_sources` are matched against it.
    pub key: String,
    pub comments: Vec<String>,
    pub text: String,
    pub from: Vec<String>,
}

impl Decl {
    pub fn new(key: impl Into<String>, text: impl Into<String>) -> Decl {
        Decl {
            key: key.into(),
            text: text.into(),
            ..Decl::default()
        }
    }

    /// `render`, preceded by the origin mark of the declaration when `mark` is set.
    pub fn render_marked(&self, indent: &str, mark: bool) -> String {
        if mark && !self.key.is_empty() {
            format!(
                "{indent}{}{}\n{}",
                crate::ORIGIN_MARK,
                self.key,
                self.render(indent)
            )
        } else {
            self.render(indent)
        }
    }

    pub fn render(&self, indent: &str) -> String {
        let mut out = String::new();
        for c in &self.comments {
            out.push_str(&format!("{indent}// {}\n", ascii(c)));
        }
        out.push_str(indent);
        out.push_str(&self.text);
        for f in &self.from {
            out.push_str(&format!(" from {}", quote(f)));
        }
        out.push('\n');
        out
    }
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum TargetKind {
    Gene,
    Region,
    Literal(String),
}

#[derive(Debug, Clone)]
pub(crate) struct Target {
    pub name: String,
    pub kind: TargetKind,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) enum ColTy {
    Seq,
    SeqList(usize),
    Int,
    Float,
}

#[derive(Debug, Clone)]
pub(crate) struct Col {
    pub yaml: String,
    pub upl: String,
    pub ty: ColTy,
    /// One rendered cell per target, in target order.
    pub cells: Vec<String>,
    /// For a list column: the sequences of each target's list (`migrate --codebook`).
    pub lists: Vec<Vec<String>>,
}

#[derive(Debug, Clone, Default)]
pub(crate) struct Table {
    pub name: String,
    pub cols: Vec<Col>,
    /// Keys that exist but have no column, with the reason.
    pub dropped: HashMap<String, String>,
}

#[derive(Debug, Clone)]
pub(crate) enum Seg {
    Lit(String),
    Field(String),
}

#[derive(Debug, Clone)]
pub(crate) enum NodeKind {
    Template(Vec<Seg>),
    Expr(String),
}

#[derive(Debug, Clone)]
pub(crate) struct PNode {
    /// Dotted 0.7.0 name: `probe` or `probe.part.sub`.
    pub path: String,
    pub line: usize,
    pub kind: NodeKind,
    pub top: bool,
    /// Read by something else than its parent's template, so it gets a name.
    pub declared: bool,
    pub upl: String,
    /// (expression text, is a `+` of several operands, depends on `index`).
    pub done: Option<(String, bool, bool)>,
    pub busy: bool,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum MType {
    Float,
    Int,
    Temp,
    Energy,
    Length,
    Bool,
}

#[derive(Debug, Clone)]
pub(crate) struct Measure {
    pub upl: String,
    pub ty: MType,
    pub index_dep: bool,
    /// 0.7.0 attribute type (`annealing_temperature`), or the UPL function for added ones.
    pub kind: String,
}

pub(crate) struct Mig<'a> {
    pub root: &'a Node,
    pub genomes: Option<Node>,
    pub diags: Vec<MDiag>,
    pub names: HashSet<String>,
    pub targets: Vec<Target>,
    pub source: String,
    pub is_dna: bool,
    pub all_literal: bool,
    /// Layout parts: 0.7.0 name -> UPL name.
    pub layout: Vec<(String, String)>,
    pub table: Option<Table>,
    pub table_read: bool,
    pub nodes: Vec<PNode>,
    pub node_ix: HashMap<String, usize>,
    pub measures: Vec<Measure>,
    /// 0.7.0 column name -> index into `measures`; `None` for a column that is not numeric.
    pub columns: HashMap<String, Option<usize>>,
    pub sample: Option<String>,
    // Output, in canonical order.
    pub header: Vec<String>,
    /// The `meta` block in full, as indented comment lines after the header.
    pub meta_block: Vec<String>,
    pub protocol: String,
    pub reference: Decl,
    pub target_decls: Vec<Decl>,
    pub table_decl: Option<Decl>,
    /// `migrate --codebook`: the words and readouts tables and the written codebook.
    pub codebook_decls: Vec<Decl>,
    pub conditions: Vec<Decl>,
    pub sample_decl: Option<Decl>,
    /// The `experiment` block (thermodynamic extension).
    pub experiment_decl: Option<Decl>,
    pub site_args: Vec<Decl>,
    pub site: Decl,
    pub parts: Vec<Decl>,
    pub oligos: Vec<Decl>,
    pub modifies: Vec<Decl>,
    pub measure_decls: Vec<Decl>,
    pub requires: Vec<Decl>,
    pub steps: Vec<Decl>,
    pub emit: Vec<String>,
    pub summary: Option<Decl>,
    pub renamed_columns: Vec<String>,
    /// `Options::uprobe`.
    pub uprobe: bool,
    /// `Options::codebook`.
    pub codebook: bool,
    /// Attribute columns of 0.7.0 in order: (0.7.0 name, UPL name).
    pub py_attributes: Vec<(String, String)>,
    pub py_mapped_sites: Vec<String>,
    /// Literal targets as written: (name, sequence).
    pub py_literals: Vec<(String, String)>,
}

pub(crate) fn is_ident(s: &str) -> bool {
    let mut chars = s.chars();
    matches!(chars.next(), Some(c) if c.is_ascii_alphabetic() || c == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn is_reserved(s: &str) -> bool {
    upl_check::KEYWORDS.contains(&s) || s == "index"
}

/// A UPL string literal.
pub(crate) fn quote(s: &str) -> String {
    let mut out = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' | '\r' | '\t' => out.push(' '),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

/// A `Name`: bare when it is an identifier, else a string.
pub(crate) fn name_tok(s: &str) -> String {
    if is_ident(s) && !is_reserved(s) {
        s.to_string()
    } else {
        quote(s)
    }
}

/// Comment text: ASCII only, one line.
pub(crate) fn ascii(s: &str) -> String {
    let mut out = String::new();
    for c in s.chars() {
        match c {
            '\n' | '\r' | '\t' => out.push(' '),
            c if c.is_ascii() => out.push(c),
            '\u{b0}' => out.push_str(" deg "),
            '\u{2013}' | '\u{2014}' | '\u{2212}' => out.push('-'),
            '\u{2018}' | '\u{2019}' | '\u{2032}' => out.push('\''),
            '\u{201c}' | '\u{201d}' => out.push('"'),
            '\u{b5}' | '\u{3bc}' => out.push('u'),
            '\u{d7}' => out.push('x'),
            '\u{2265}' => out.push_str(">="),
            '\u{2264}' => out.push_str("<="),
            '\u{2192}' => out.push_str("->"),
            '\u{b1}' => out.push_str("+/-"),
            _ => out.push('?'),
        }
    }
    out.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Wraps comment text at about 96 columns.
pub(crate) fn wrap(text: &str, prefix: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut line = String::from(prefix);
    for word in ascii(text).split(' ') {
        if line.len() + word.len() + 1 > 96 && line.len() > prefix.len() {
            lines.push(std::mem::replace(&mut line, format!("{prefix}  ")));
        }
        if !line.ends_with(' ') && !line.is_empty() && line.len() > prefix.len() {
            line.push(' ');
        }
        line.push_str(word);
    }
    if line.trim().len() > prefix.trim().len() {
        lines.push(line);
    }
    lines
}

pub(crate) const IUPAC: &str = "ACGTRYSWKMBDHVN";

/// Value of an expression while it is translated.
enum Tv {
    Seq(String, bool),
    Int(i64),
    /// An `int` column of the row the target binds: its UPL text and the value of every row.
    Col(String, Vec<i64>),
    /// `probe_index + c`.
    Idx(i64),
    /// `(probe_index + c) % n`.
    IdxMod(i64, i64),
    Enc,
    EncRow(Option<usize>),
    List(usize, Option<usize>),
    Parts,
    Target,
}

type ExprErr = (&'static str, String);

impl<'a> Mig<'a> {
    pub fn diag(
        &mut self,
        severity: Severity,
        code: &'static str,
        path: &str,
        line: usize,
        msg: impl Into<String>,
    ) {
        let d = MDiag {
            code,
            severity,
            path: path.to_string(),
            line,
            message: msg.into(),
        };
        if !self.diags.contains(&d) {
            self.diags.push(d);
        }
    }

    pub fn note(&mut self, code: &'static str, path: &str, line: usize, msg: impl Into<String>) {
        self.diag(Severity::Note, code, path, line, msg);
    }

    pub fn warn(&mut self, code: &'static str, path: &str, line: usize, msg: impl Into<String>) {
        self.diag(Severity::Warning, code, path, line, msg);
    }

    pub fn fatal<T>(
        &mut self,
        code: &'static str,
        path: &str,
        line: usize,
        msg: impl Into<String>,
    ) -> R<T> {
        self.diag(Severity::Error, code, path, line, msg);
        Err(Fatal)
    }

    /// A free protocol name close to `wanted`.
    pub fn fresh(&mut self, wanted: &str) -> String {
        let mut base: String = wanted
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '_' {
                    c
                } else {
                    '_'
                }
            })
            .collect();
        if base.is_empty() || base.as_bytes()[0].is_ascii_digit() {
            base.insert(0, '_');
        }
        if is_reserved(&base) {
            base.push('_');
        }
        let mut name = base.clone();
        let mut n = 2;
        while self.names.contains(&name) {
            name = format!("{base}_{n}");
            n += 1;
        }
        self.names.insert(name.clone());
        name
    }

    /// `fresh`, with a note when a user-visible name had to change.
    pub fn fresh_named(&mut self, wanted: &str, path: &str, line: usize) -> String {
        let name = self.fresh(wanted);
        if name != wanted {
            self.note(
                "M0033",
                path,
                line,
                format!("`{wanted}` is written `{name}`: UPL names are identifiers, unique in the protocol and not keywords"),
            );
        }
        name
    }

    /// A sequence literal: upper-case IUPAC DNA. Lower case and `U` are converted with a
    /// warning; anything else is not a sequence.
    pub fn seq_text(&mut self, s: &str, path: &str, line: usize) -> Result<String, String> {
        let upper = s.trim().to_ascii_uppercase().replace('U', "T");
        if let Some(bad) = upper.chars().find(|c| !IUPAC.contains(*c)) {
            return Err(format!("`{bad}` is not a nucleotide code"));
        }
        if upper != s {
            self.warn(
                "M0026",
                path,
                line,
                "sequence written in upper-case DNA letters (0.7.0 keeps lower case, `U` and surrounding spaces in the output)",
            );
        }
        Ok(upper)
    }

    // ---- top level ----------------------------------------------------------------------

    fn top_level(&mut self) -> R<()> {
        let root = self.root;
        if root.as_map().is_none() {
            return self.fatal(
                "M0002",
                "",
                root.line,
                "the protocol must be a YAML mapping",
            );
        }
        let missing: Vec<&str> = REQUIRED_KEYS
            .iter()
            .copied()
            .filter(|k| root.get(k).is_none())
            .collect();
        if !missing.is_empty() {
            return self.fatal(
                "M0002",
                "",
                root.line,
                format!(
                    "the protocol is missing required keys: {}",
                    missing.join(", ")
                ),
            );
        }
        for (key, k, _) in root.entries() {
            let key = key.as_str();
            if key == "genome" || REQUIRED_KEYS.contains(&key) || OPTIONAL_KEYS.contains(&key) {
                continue;
            }
            self.warn(
                "M0003",
                key,
                k.line,
                format!("unknown top-level key `{key}` is ignored by 0.7.0 and is not translated"),
            );
        }
        if let Some(b) = root.get("barcode_generation") {
            let line = root.key_line("barcode_generation");
            if !b.is_null() {
                let name = self.fresh("barcodes");
                match crate::barcodes::declaration(b, &name) {
                    Ok(text) => self
                        .codebook_decls
                        .push(Decl::new("barcode_generation", text)),
                    Err(e) => self.warn(
                        "M0032",
                        "barcode_generation",
                        line,
                        format!("cannot translate barcode_generation: {e}"),
                    ),
                }
            }
        }
        for key in ["species", "probe_type", "probe_name", "probetype"] {
            if root.get(key).is_some() {
                let line = root.key_line(key);
                self.note(
                    "M0032",
                    key,
                    line,
                    format!("`{key}` is read only by the HTTP task API and is dropped"),
                );
            }
        }
        let name = match root.get("name").and_then(Node::as_str) {
            Some(n) if !n.trim().is_empty() => {
                let line = root.key_line("name");
                self.fresh_named(n.trim(), "name", line)
            }
            _ => {
                self.note(
                    "M0033",
                    "name",
                    0,
                    "the protocol has no `name`; it is called `protocol_1`",
                );
                self.fresh("protocol_1")
            }
        };
        // The protocol name is not in the protocol namespace.
        self.names.remove(&name);
        let meta_description = root
            .get("meta")
            .and_then(|m| m.get("description"))
            .and_then(Node::as_str);
        let description = root
            .get("description")
            .and_then(Node::as_str)
            .or(meta_description)
            .map(|d| d.split_whitespace().collect::<Vec<_>>().join(" "))
            .filter(|d| !d.is_empty());
        self.protocol = match description {
            Some(d) => format!("protocol {name} {}", quote(&d)),
            None => format!("protocol {name}"),
        };
        let Some(genome) = root.get("genome") else {
            return Ok(());
        };
        let genome_name = genome.key_text();
        if genome_name.is_empty() || genome.as_map().is_some() || genome.as_seq().is_some() {
            return self.fatal(
                "M0002",
                "genome",
                genome.line,
                "`genome` must be a name of genomes.yaml",
            );
        }
        self.reference = Decl::new("genome", format!("reference {}", name_tok(&genome_name)));
        Ok(())
    }

    // ---- extracts and targets -----------------------------------------------------------

    fn region(&mut self) -> R<&'a Node> {
        let root = self.root;
        match root.get("extracts").and_then(|e| e.get("target_region")) {
            Some(r) if r.as_map().is_some() => Ok(r),
            _ => {
                let line = root.key_line("extracts");
                self.fatal(
                    "M0002",
                    "extracts",
                    line,
                    "the protocol must define `extracts.target_region`",
                )
            }
        }
    }

    fn read_targets(&mut self) -> R<()> {
        let root = self.root;
        let targets = root.get("targets").unwrap();
        let mut items: Vec<(String, Option<&Node>, usize)> = Vec::new();
        match &targets.val {
            Val::Map(_) => {
                for (name, k, v) in targets.entries() {
                    items.push((name, Some(v), k.line));
                }
            }
            Val::Seq(list) => {
                for item in list {
                    match &item.val {
                        Val::Str(s) => items.push((s.clone(), None, item.line)),
                        Val::Map(_) => {
                            for (name, k, v) in item.entries() {
                                items.push((name, Some(v), k.line));
                            }
                        }
                        _ => {
                            self.warn(
                                "M0002",
                                "targets",
                                item.line,
                                format!("target entry `{}` is not a string or `name: SEQUENCE`; 0.7.0 ignores it", item.raw),
                            );
                        }
                    }
                }
            }
            _ => {}
        }
        if items.is_empty() {
            return self.fatal(
                "M0002",
                "targets",
                targets.line,
                "`targets` lists no target",
            );
        }
        let region_re = |s: &str| -> bool {
            let Some((chrom, range)) = s.rsplit_once(':') else {
                return false;
            };
            let Some((a, b)) = range.split_once('-') else {
                return false;
            };
            let digits = |x: &str| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit());
            !chrom.is_empty() && !chrom.contains(char::is_whitespace) && digits(a) && digits(b)
        };
        for (name, seq, line) in items {
            if self.targets.iter().any(|t| t.name == name) {
                self.note(
                    "M0002",
                    "targets",
                    line,
                    format!("duplicate target `{name}` is listed once"),
                );
                continue;
            }
            let path = format!("targets.{name}");
            let kind = match seq {
                Some(node) if node.truthy() => {
                    let Some(text) = node.as_str() else {
                        return self.fatal(
                            "M0002",
                            &path,
                            line,
                            "the sequence of a target must be a string",
                        );
                    };
                    self.py_literals
                        .push((name.clone(), text.trim().to_string()));
                    match self.seq_text(text, &path, line) {
                        Ok(s) => TargetKind::Literal(s),
                        Err(why) => {
                            return self.fatal(
                                "M0026",
                                &path,
                                line,
                                format!("the target sequence is not a DNA sequence: {why}"),
                            );
                        }
                    }
                }
                _ if self.is_dna => {
                    if !region_re(&name) {
                        return self.fatal(
                            "M0002",
                            &path,
                            line,
                            format!("target `{name}` is not a region; `source: genome` needs chrom:start-end"),
                        );
                    }
                    TargetKind::Region
                }
                _ => TargetKind::Gene,
            };
            self.targets.push(Target { name, kind });
        }
        self.all_literal = self
            .targets
            .iter()
            .all(|t| matches!(t.kind, TargetKind::Literal(_)));
        Ok(())
    }

    fn read_site(&mut self, region: &'a Node) -> R<()> {
        let p = "extracts.target_region";
        for (key, k, _) in region.entries() {
            if !REGION_KEYS.contains(&key.as_str()) {
                self.warn(
                    "M0003",
                    &format!("{p}.{key}"),
                    k.line,
                    format!("unknown key `{key}` is ignored by 0.7.0"),
                );
            }
        }
        // Window length.
        let length = region.get("length");
        let lline = region.key_line("length");
        let (lower, upper) = match length.map(|n| &n.val) {
            Some(Val::Int(n)) => (*n, *n),
            Some(Val::Seq(pair))
                if pair.len() == 2 && pair.iter().all(|x| x.as_int().is_some()) =>
            {
                (pair[0].as_int().unwrap(), pair[1].as_int().unwrap())
            }
            _ => {
                return self.fatal(
                    "M0002",
                    &format!("{p}.length"),
                    lline,
                    "length must be a positive integer or [min, max]",
                )
            }
        };
        if lower <= 0 || lower > upper {
            return self.fatal(
                "M0002",
                &format!("{p}.length"),
                lline,
                "length bounds must be positive integers with min <= max",
            );
        }
        // Step, or the legacy overlap.
        let step = match (
            region.get("step").filter(|n| !n.is_null()),
            region.get("overlap").filter(|n| !n.is_null()),
        ) {
            (Some(s), overlap) => {
                if overlap.is_some() {
                    let line = region.key_line("overlap");
                    self.note(
                        "M0036",
                        &format!("{p}.overlap"),
                        line,
                        "`overlap` is ignored by 0.7.0 when `step` is set",
                    );
                }
                match s.as_int() {
                    Some(v) if v > 0 => v,
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{p}.step"),
                            s.line,
                            "step must be a positive integer",
                        )
                    }
                }
            }
            (None, Some(o)) => {
                let line = region.key_line("overlap");
                match o.as_int() {
                    Some(v) if lower == upper && (0..lower).contains(&v) => {
                        self.note(
                            "M0036",
                            &format!("{p}.overlap"),
                            line,
                            format!("legacy `overlap: {v}` is written as `step: {} nt` (length - overlap)", lower - v),
                        );
                        lower - v
                    }
                    _ => return self.fatal("M0002", &format!("{p}.overlap"), line, "overlap must be an integer with 0 <= overlap < length, and needs a fixed length"),
                }
            }
            (None, None) => 1,
        };
        // Source.
        let source_line = region.key_line("source");
        let transcripts = region.get("transcripts").filter(|n| !n.is_null());
        if let Some(m) = region.get("masked").filter(|n| !n.is_null()) {
            if m.as_str().is_none() {
                return self.fatal(
                    "M0002",
                    &format!("{p}.masked"),
                    region.key_line("masked"),
                    "masked must be one of keep, drop",
                );
            }
        }
        let masked = region
            .get("masked")
            .and_then(Node::as_str)
            .map(str::to_string);
        let mask = region
            .get("mask")
            .and_then(Node::as_str)
            .map(str::to_string);
        let mut tr_arg = String::new();
        if let Some(t) = transcripts {
            let line = region.key_line("transcripts");
            let setting = match &t.val {
                Val::Str(s)
                    if ["all", "canonical", "mane"].contains(&s.to_lowercase().as_str()) =>
                {
                    s.to_lowercase()
                }
                Val::Str(s) => format!("[{}]", quote(s)),
                Val::Seq(ids) if !ids.is_empty() && ids.iter().all(|i| i.as_str().is_some()) => {
                    format!(
                        "[{}]",
                        ids.iter()
                            .map(|i| quote(i.as_str().unwrap()))
                            .collect::<Vec<_>>()
                            .join(", ")
                    )
                }
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{p}.transcripts"),
                        line,
                        "transcripts must be all, canonical, mane or a list of transcript ids",
                    )
                }
            };
            if self.is_dna {
                if setting != "all" {
                    self.note(
                        "M0016",
                        &format!("{p}.transcripts"),
                        line,
                        "`transcripts` is ignored by 0.7.0 for `source: genome` and is dropped",
                    );
                }
            } else if setting != "all" {
                tr_arg = format!("transcripts: {setting}");
            }
        }
        if let Some(m) = &masked {
            let line = region.key_line("masked");
            if !["keep", "drop"].contains(&m.as_str()) {
                return self.fatal(
                    "M0002",
                    &format!("{p}.masked"),
                    line,
                    "masked must be one of keep, drop",
                );
            }
            if !self.is_dna && m != "keep" {
                self.note(
                    "M0016",
                    &format!("{p}.masked"),
                    line,
                    "`masked` is ignored by 0.7.0 for gene targets and is dropped",
                );
            }
        }
        let source_text = if self.all_literal {
            if region.get("source").is_some() {
                self.note(
                    "M0016",
                    &format!("{p}.source"),
                    source_line,
                    "all targets are literal sequences: the source is written `literal()`",
                );
            }
            "literal()".to_string()
        } else {
            match self.source.as_str() {
                "genome" => {
                    let mut args = Vec::new();
                    let drop = masked.as_deref() == Some("drop");
                    if drop {
                        args.push("masked: drop".to_string());
                    }
                    match &mask {
                        Some(file) if drop => args.push(format!("mask: {}", quote(file))),
                        Some(_) => self.warn(
                            "M0039",
                            &format!("{p}.mask"),
                            region.key_line("mask"),
                            "`mask` only has an effect with `masked: drop`; 0.7.0 does not read it here and it is dropped",
                        ),
                        None => {}
                    }
                    format!("genome({})", args.join(", "))
                }
                "mRNA" => format!("mrna({tr_arg})"),
                "CDS" => format!("cds({tr_arg})"),
                "UTR" => format!("utr({tr_arg})"),
                "exon" => {
                    self.note(
                        "M0015",
                        &format!("{p}.source"),
                        source_line,
                        "`source: exon` means the CDS in 0.7.0 and is written `cds`",
                    );
                    format!("cds({tr_arg})")
                }
                other => {
                    return self.fatal(
                        "M0002",
                        &format!("{p}.source"),
                        source_line,
                        format!(
                            "unknown source `{other}`; 0.7.0 knows genome, mRNA, exon, CDS, UTR"
                        ),
                    );
                }
            }
        };
        self.site_args
            .push(Decl::new(format!("{p}.source"), source_text));
        let length_text = if lower == upper {
            format!("length: {lower} nt")
        } else {
            format!("length: {lower} nt .. {upper} nt")
        };
        self.site_args
            .push(Decl::new(format!("{p}.length"), length_text));
        if step != 1 {
            self.site_args
                .push(Decl::new(format!("{p}.step"), format!("step: {step} nt")));
        }
        // Layout.
        if let Some(layout) = region.get("layout").filter(|n| !n.is_null()) {
            let line = region.key_line("layout");
            let lp = format!("{p}.layout");
            let template = layout.get("template").and_then(Node::as_str).unwrap_or("");
            let parts = layout.get("parts");
            let Some(segs) = parse_template(template) else {
                return self.fatal(
                    "M0002",
                    &lp,
                    line,
                    "layout.template must contain only named parts, e.g. {left}{gap}{right}",
                );
            };
            let mut specs = Vec::new();
            let mut total = (0, 0);
            for seg in segs {
                let Seg::Field(name) = seg else {
                    return self.fatal(
                        "M0002",
                        &lp,
                        line,
                        "layout.template must contain only named parts, e.g. {left}{gap}{right}",
                    );
                };
                let len = parts
                    .and_then(|ps| ps.get(&name))
                    .and_then(|part| part.get("length"));
                let (a, b) = match len.map(|n| &n.val) {
                    Some(Val::Int(n)) => (*n, *n),
                    Some(Val::Seq(pair))
                        if pair.len() == 2 && pair.iter().all(|x| x.as_int().is_some()) =>
                    {
                        (pair[0].as_int().unwrap(), pair[1].as_int().unwrap())
                    }
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{lp}.parts.{name}"),
                            line,
                            "a layout part needs `length`: an integer or [min, max]",
                        )
                    }
                };
                if a < 0 || a > b || self.layout.iter().any(|(y, _)| *y == name) {
                    return self.fatal(
                        "M0002",
                        &format!("{lp}.parts.{name}"),
                        line,
                        "layout part lengths must be non-negative with min <= max, each part once",
                    );
                }
                let mut upl = name.clone();
                if !is_ident(&upl) || is_reserved(&upl) {
                    upl = format!(
                        "{}_",
                        upl.replace(|c: char| !c.is_ascii_alphanumeric() && c != '_', "_")
                    );
                    self.note(
                        "M0033",
                        &format!("{lp}.parts.{name}"),
                        line,
                        format!("layout part `{name}` is written `{upl}`"),
                    );
                }
                specs.push(if a == b {
                    format!("{upl} {a} nt")
                } else {
                    format!("{upl} {a} nt .. {b} nt")
                });
                total = (total.0 + a, total.1 + b);
                self.layout.push((name, upl));
            }
            let declared = parts.map(|ps| ps.entries().len()).unwrap_or(0);
            if declared != self.layout.len() || total.0 > upper || total.1 < lower {
                return self.fatal("M0002", &lp, line, "layout.template must reference every part exactly once and the part lengths must be able to sum to the window length");
            }
            self.site_args
                .push(Decl::new(lp, format!("parts: [{}]", specs.join(", "))));
        }
        self.site = Decl::new(p, "");
        Ok(())
    }

    // ---- encoding -----------------------------------------------------------------------

    fn read_encoding(&mut self) -> R<()> {
        let root = self.root;
        let enc = root.get("encoding").unwrap();
        if enc.is_null() {
            return Ok(());
        }
        if enc.as_map().is_none() {
            return self.fatal(
                "M0002",
                "encoding",
                enc.line,
                "`encoding` must be a mapping of target -> values",
            );
        }
        let mut table = Table::default();
        let entries = enc.entries();
        for (key, k, _) in &entries {
            if !self.targets.iter().any(|t| t.name == *key) {
                self.note(
                    "M0013",
                    &format!("encoding.{key}"),
                    k.line,
                    format!("`encoding.{key}` belongs to no target and is dropped"),
                );
            }
        }
        // Column keys in order of first appearance over the targets.
        let mut keys: Vec<(String, usize)> = Vec::new();
        let mut rows: Vec<Option<&Node>> = Vec::new();
        for t in &self.targets {
            let row = entries
                .iter()
                .find(|(k, _, _)| *k == t.name)
                .map(|(_, _, v)| *v);
            if let Some(row) = row {
                for (key, k, _) in row.entries() {
                    if !keys.iter().any(|(x, _)| *x == key) {
                        keys.push((key, k.line));
                    }
                }
            }
            rows.push(row);
        }
        let mut used = HashSet::new();
        for (key, line) in keys {
            let path = format!("encoding.*.{key}");
            let mut ty: Option<ColTy> = None;
            let mut cells = Vec::new();
            let mut lists: Vec<Vec<String>> = Vec::new();
            let mut problem: Option<String> = None;
            for (t, row) in self.targets.clone().iter().zip(&rows) {
                let Some(cell) = row.and_then(|r| r.get(&key)) else {
                    problem = Some(format!("target `{}` has no `{key}`", t.name));
                    break;
                };
                let cpath = format!("encoding.{}.{key}", t.name);
                let (cty, text) = match &cell.val {
                    Val::Int(i) => (ColTy::Int, i.to_string()),
                    Val::Float(_) => (ColTy::Float, cell.number_text()),
                    Val::Str(s) => match self.seq_text(s, &cpath, cell.line) {
                        Ok(seq) => (ColTy::Seq, quote(&seq)),
                        Err(why) => {
                            problem = Some(format!(
                                "the value `{s}` of target `{}` is not a sequence ({why})",
                                t.name
                            ));
                            break;
                        }
                    },
                    Val::Seq(items) => {
                        let mut seqs = Vec::new();
                        let mut raw = Vec::new();
                        for item in items {
                            match item.as_str().map(|s| self.seq_text(s, &cpath, item.line)) {
                                Some(Ok(seq)) => {
                                    seqs.push(quote(&seq));
                                    raw.push(seq);
                                }
                                _ => {
                                    problem = Some(format!("the list of target `{}` holds a value that is not a sequence", t.name));
                                    break;
                                }
                            }
                        }
                        if problem.is_some() {
                            break;
                        }
                        lists.push(raw);
                        (ColTy::SeqList(seqs.len()), format!("[{}]", seqs.join(", ")))
                    }
                    _ => {
                        problem = Some(format!("the value of target `{}` is not a sequence, a list of sequences or a number", t.name));
                        break;
                    }
                };
                match &ty {
                    None => ty = Some(cty),
                    Some(ColTy::Int) if cty == ColTy::Float => ty = Some(ColTy::Float),
                    Some(ColTy::Float) if cty == ColTy::Int => {}
                    Some(prev) if *prev != cty => {
                        problem = Some(match (prev, &cty) {
                            (ColTy::SeqList(a), ColTy::SeqList(b)) => format!("the lists have {a} and {b} elements; a table column holds lists of one length"),
                            _ => "the targets hold values of different types".to_string(),
                        });
                        break;
                    }
                    _ => {}
                }
                cells.push(text);
            }
            match (problem, ty) {
                (None, Some(ty)) => {
                    let mut upl = key.clone();
                    if !is_ident(&upl) || is_reserved(&upl) || used.contains(&upl) {
                        let mut base: String = upl
                            .chars()
                            .map(|c| {
                                if c.is_ascii_alphanumeric() || c == '_' {
                                    c
                                } else {
                                    '_'
                                }
                            })
                            .collect();
                        if base.is_empty() || base.as_bytes()[0].is_ascii_digit() {
                            base.insert(0, '_');
                        }
                        upl = base.clone();
                        let mut n = 2;
                        while is_reserved(&upl) || used.contains(&upl) {
                            upl = format!("{base}_{n}");
                            n += 1;
                        }
                        self.note(
                            "M0033",
                            &path,
                            line,
                            format!("encoding key `{key}` is written as column `{upl}`"),
                        );
                    }
                    used.insert(upl.clone());
                    table.cols.push(Col {
                        yaml: key,
                        upl,
                        ty,
                        cells,
                        lists,
                    });
                }
                (problem, _) => {
                    table.dropped.insert(key, problem.unwrap_or_default());
                }
            }
        }
        if !table.cols.is_empty() || !table.dropped.is_empty() {
            table.name = self.fresh("encoding");
            self.table = Some(table);
        }
        Ok(())
    }

    /// `migrate --codebook` (`spec/encoding.md` 11): the readouts of all targets' lists,
    /// deduplicated in first-seen order, are the readout set; each list is a word over it (bit
    /// `i` set when readout `i` is in the list). Written when every target has a list of one
    /// length without repeats and the words differ; otherwise a note says why and nothing is
    /// added. The probes keep reading the encoding table.
    fn written_codebook(&mut self, table: &Table) {
        const PATH: &str = "encoding.*.readouts";
        let line = self.root.key_line("encoding");
        let col = table
            .cols
            .iter()
            .find(|c| c.yaml == "readouts" && matches!(c.ty, ColTy::SeqList(_)));
        let Some(col) = col else {
            let why = match table.dropped.get("readouts") {
                Some(why) => why.clone(),
                None => "the encoding table has no `readouts` lists".to_string(),
            };
            self.note(
                "M0040",
                PATH,
                line,
                format!("--codebook: no codebook is written: {why}"),
            );
            return;
        };
        let mut set: Vec<String> = Vec::new();
        for list in &col.lists {
            for r in list {
                if !set.contains(r) {
                    set.push(r.clone());
                }
            }
        }
        let mut words: Vec<Vec<u8>> = Vec::new();
        for (t, list) in self.targets.iter().zip(&col.lists) {
            let mut bits = vec![0u8; set.len()];
            for r in list {
                let i = set.iter().position(|s| s == r).expect("in the set");
                bits[i] += 1;
            }
            if bits.iter().any(|&b| b > 1) {
                let why = format!(
                    "the readouts of target `{}` repeat a readout, so its list is not a set of on-bits (placeholders?)",
                    t.name
                );
                self.note(
                    "M0040",
                    PATH,
                    line,
                    format!("--codebook: no codebook is written: {why}"),
                );
                return;
            }
            words.push(bits);
        }
        let mut distance: Option<usize> = None;
        for i in 0..words.len() {
            for j in i + 1..words.len() {
                let d = words[i]
                    .iter()
                    .zip(&words[j])
                    .filter(|(a, b)| a != b)
                    .count();
                if d == 0 {
                    let why = format!(
                        "targets `{}` and `{}` have the same readouts",
                        self.targets[i].name, self.targets[j].name
                    );
                    self.note(
                        "M0040",
                        PATH,
                        line,
                        format!("--codebook: no codebook is written: {why}"),
                    );
                    return;
                }
                distance = Some(distance.map_or(d, |m: usize| m.min(d)));
            }
        }
        // One word: any two distinct words of one weight are at distance 2 at least.
        let distance = distance.unwrap_or(2);
        let source = "U-Probe 0.7.0 protocol, encoding.*.readouts";
        let words_name = self.fresh("words");
        let readouts_name = self.fresh("readouts");
        let code_name = self.fresh("code");
        let mut text = format!("table {words_name}(bits: int[{}]) {{\n", set.len());
        for (t, w) in self.targets.iter().zip(&words) {
            let bits: Vec<String> = w.iter().map(u8::to_string).collect();
            text.push_str(&format!(
                "  {} = [[{}]]\n",
                name_tok(&t.name),
                bits.join(", ")
            ));
        }
        text.push('}');
        let mut decl = Decl::new(PATH, text);
        decl.from.push(source.to_string());
        self.codebook_decls.push(decl);
        let mut text = format!("table {readouts_name}(probe: readout) {{\n");
        for (i, r) in set.iter().enumerate() {
            text.push_str(&format!("  R{} = [{}]\n", i + 1, quote(r)));
        }
        text.push('}');
        let mut decl = Decl::new(PATH, text);
        decl.from.push(source.to_string());
        self.codebook_decls.push(decl);
        self.codebook_decls.push(Decl::new(
            PATH,
            format!(
                "codebook {code_name}(words: {words_name}, distance: {distance}, readouts: {readouts_name})"
            ),
        ));
        self.note(
            "M0040",
            PATH,
            line,
            format!(
                "--codebook: the {} readouts of the lists are table `{readouts_name}`, the lists the words of codebook `{code_name}` (distance {distance}); the probes keep reading `{}`",
                set.len(),
                table.name
            ),
        );
    }

    /// Writes the table and the target list once it is known which columns are read.
    pub fn finish_tables(&mut self) {
        let table = self.table.clone().unwrap_or_default();
        let mut dropped: Vec<(&String, &String)> = table.dropped.iter().collect();
        dropped.sort();
        for (key, why) in dropped {
            self.note(
                "M0013",
                &format!("encoding.*.{key}"),
                self.root.key_line("encoding"),
                format!("`{key}` is not read by any expression and a typed table cannot hold it ({why}); it is dropped"),
            );
        }
        let with = if table.cols.is_empty() {
            None
        } else {
            Some(table.name.clone())
        };
        if let Some(name) = &with {
            let cols: Vec<String> = table
                .cols
                .iter()
                .map(|c| {
                    let ty = match c.ty {
                        ColTy::Seq => "seq".to_string(),
                        ColTy::SeqList(n) => format!("seq[{n}]"),
                        ColTy::Int => "int".to_string(),
                        ColTy::Float => "float".to_string(),
                    };
                    format!("{}: {ty}", c.upl)
                })
                .collect();
            let mut text = format!("table {name}({}) {{\n", cols.join(", "));
            for (i, t) in self.targets.iter().enumerate() {
                let cells: Vec<&str> = table.cols.iter().map(|c| c.cells[i].as_str()).collect();
                text.push_str(&format!(
                    "  {} = [{}]\n",
                    name_tok(&t.name),
                    cells.join(", ")
                ));
            }
            text.push('}');
            self.table_decl = Some(Decl::new("encoding", text));
        }
        if self.codebook {
            self.written_codebook(&table);
        }
        for t in self.targets.clone() {
            let mut text = match &t.kind {
                TargetKind::Gene => format!("gene {}", name_tok(&t.name)),
                TargetKind::Region => format!("region {}", quote(&t.name)),
                TargetKind::Literal(seq) => {
                    format!("sequence {} = {}", name_tok(&t.name), quote(seq))
                }
            };
            if let Some(name) = &with {
                text.push_str(&format!(" with {name} {}", name_tok(&t.name)));
            }
            self.target_decls
                .push(Decl::new(format!("targets.{}", t.name), text));
        }
        // 0.7.0 extracts gene and region targets first, then the literal sequences, whatever
        // the order of `targets`; UPL extracts in declaration order.
        let literal = |d: &Decl| d.text.starts_with("sequence ");
        let first_literal = self.target_decls.iter().position(literal);
        let last_other = self.target_decls.iter().rposition(|d| !literal(d));
        if let (Some(a), Some(b)) = (first_literal, last_other) {
            if a < b {
                self.target_decls.sort_by_key(literal);
                self.note(
                    "M0038",
                    "targets",
                    0,
                    "gene and region targets are written before the literal sequences: the order 0.7.0 extracts them in",
                );
            }
        }
    }

    // ---- probes -------------------------------------------------------------------------

    fn read_probes(&mut self) -> R<()> {
        let root = self.root;
        let probes = root.get("probes").unwrap();
        if probes.as_map().is_none_or(|m| m.is_empty()) {
            return self.fatal(
                "M0002",
                "probes",
                probes.line,
                "`probes` must be a non-empty mapping of probe name -> {template, parts}",
            );
        }
        if !self.layout.is_empty() && probes.get("target_parts").is_some() {
            return self.fatal(
                "M0002",
                "probes.target_parts",
                probes.key_line("target_parts"),
                "target_parts is reserved for layout references",
            );
        }
        let mut lengths = 0;
        let mut first_length = 0;
        for (name, k, config) in probes.entries() {
            self.walk_probe(&name, config, k.line, true, &mut lengths, &mut first_length)?;
        }
        if lengths > 0 {
            self.note(
                "M0028",
                "probes",
                first_length,
                format!("{lengths} declared part `length` value(s) are dropped: UPL derives every length (see `uprobe-upl explain`)"),
            );
        }
        Ok(())
    }

    fn walk_probe(
        &mut self,
        path: &str,
        config: &Node,
        line: usize,
        top: bool,
        lengths: &mut usize,
        first: &mut usize,
    ) -> R<()> {
        let ypath = format!("probes.{}", path.replace('.', ".parts."));
        if config.as_map().is_none() {
            return self.fatal(
                "M0002",
                &ypath,
                line,
                "a probe or part must be a mapping with `template` and `parts`, or `expr`",
            );
        }
        for (key, k, _) in config.entries() {
            let known = PART_KEYS.contains(&key.as_str()) || (top && key == "modifications");
            if !known {
                self.warn(
                    "M0003",
                    &format!("{ypath}.{key}"),
                    k.line,
                    format!("unknown key `{key}` is ignored by 0.7.0"),
                );
            }
        }
        if config.get("length").is_some_and(|n| !n.is_null()) {
            if *lengths == 0 {
                *first = config.key_line("length");
            }
            *lengths += 1;
        }
        let kind = if let Some(t) = config.get("template") {
            let Some(text) = t.as_str() else {
                return self.fatal(
                    "M0002",
                    &format!("{ypath}.template"),
                    t.line,
                    "template must be a string",
                );
            };
            let Some(segs) = parse_template(text) else {
                return self.fatal(
                    "M0002",
                    &format!("{ypath}.template"),
                    t.line,
                    "template fields must be `{part}` names",
                );
            };
            NodeKind::Template(segs)
        } else if let Some(e) = config.get("expr") {
            let Some(text) = e.as_str() else {
                return self.fatal(
                    "M0002",
                    &format!("{ypath}.expr"),
                    e.line,
                    "expression must be a string",
                );
            };
            NodeKind::Expr(text.to_string())
        } else {
            return self.fatal(
                "M0002",
                &ypath,
                line,
                "a probe or part needs `template` or `expr`",
            );
        };
        let is_template = matches!(kind, NodeKind::Template(_));
        self.node_ix.insert(path.to_string(), self.nodes.len());
        self.nodes.push(PNode {
            path: path.to_string(),
            line,
            kind,
            top,
            declared: top,
            upl: String::new(),
            done: None,
            busy: false,
        });
        if is_template {
            if let Some(parts) = config.get("parts").filter(|n| !n.is_null()) {
                if parts.as_map().is_none() {
                    return self.fatal(
                        "M0002",
                        &format!("{ypath}.parts"),
                        parts.line,
                        "`parts` must be a mapping; do not use list-style parts",
                    );
                }
                for (name, k, part) in parts.entries() {
                    self.walk_probe(
                        &format!("{path}.{name}"),
                        part,
                        k.line,
                        false,
                        lengths,
                        first,
                    )?;
                }
            }
        }
        Ok(())
    }

    /// Marks a probe or part (0.7.0 name, `:` or `.` separated) as read from outside.
    pub fn mark_read(&mut self, name: &str) {
        if let Some(&i) = self.node_ix.get(&name.replace(':', ".")) {
            self.nodes[i].declared = true;
        }
    }

    /// Decides which parts get a name, names them and translates every probe.
    pub fn build_probes(&mut self) -> R<()> {
        // Parts read by another expression, and parts their parent's template leaves out.
        for i in 0..self.nodes.len() {
            match self.nodes[i].kind.clone() {
                NodeKind::Expr(text) => {
                    if let Ok(py) = pyexpr::parse(&text) {
                        let mut names = Vec::new();
                        pyexpr::names(&py, &mut names);
                        for n in names {
                            self.mark_read(&n);
                        }
                    }
                }
                NodeKind::Template(segs) => {
                    let prefix = format!("{}.", self.nodes[i].path);
                    for j in 0..self.nodes.len() {
                        let child = self.nodes[j].path.clone();
                        let Some(rest) = child.strip_prefix(&prefix) else {
                            continue;
                        };
                        if rest.contains('.') {
                            continue;
                        }
                        let in_template =
                            segs.iter().any(|s| matches!(s, Seg::Field(f) if f == rest));
                        if !in_template {
                            self.nodes[j].declared = true;
                        }
                    }
                }
            }
        }
        if self.uprobe {
            for node in &mut self.nodes {
                node.declared = true;
            }
        }
        // Oligos take their names first, then the parts.
        for top in [true, false] {
            for i in 0..self.nodes.len() {
                if self.nodes[i].top == top && self.nodes[i].declared {
                    let path = self.nodes[i].path.clone();
                    let wanted = path.replace('.', "_");
                    let name = self.fresh(&wanted);
                    if name != wanted {
                        let line = self.nodes[i].line;
                        self.note("M0033", &format!("probes.{path}"), line, format!("`{path}` is written `{name}`: UPL names are identifiers, unique in the protocol and not keywords"));
                    }
                    if !top {
                        self.renamed_columns.push(format!("`{path}` -> `{name}`"));
                    }
                    self.nodes[i].upl = name;
                }
            }
        }
        for i in 0..self.nodes.len() {
            let (text, _, _) = self.node_expr(i)?;
            let node = &self.nodes[i];
            if !node.declared {
                continue;
            }
            let key = format!("probes.{}", node.path);
            if node.top {
                self.emit.push(node.upl.clone());
                self.oligos
                    .push(Decl::new(key, format!("oligo {} = {text}", node.upl)));
            } else {
                self.parts
                    .push(Decl::new(key, format!("part {} = {text}", node.upl)));
            }
        }
        self.read_modifications()
    }

    /// The defining expression of a node.
    fn node_expr(&mut self, i: usize) -> R<(String, bool, bool)> {
        if let Some(done) = &self.nodes[i].done {
            return Ok(done.clone());
        }
        let path = self.nodes[i].path.clone();
        let line = self.nodes[i].line;
        let ypath = format!("probes.{}", path.replace('.', ".parts."));
        if self.nodes[i].busy {
            return self.fatal(
                "M0002",
                &ypath,
                line,
                format!("`{path}` reads itself through other parts (a cycle)"),
            );
        }
        self.nodes[i].busy = true;
        let result = match self.nodes[i].kind.clone() {
            NodeKind::Template(segs) => {
                let mut operands = Vec::new();
                let mut dep = false;
                let mut single_sum = false;
                for seg in &segs {
                    match seg {
                        Seg::Lit(text) => {
                            match self.seq_text(text, &format!("{ypath}.template"), line) {
                                Ok(seq) => operands.push(quote(&seq)),
                                Err(why) => {
                                    return self.fatal(
                                    "M0026",
                                    &format!("{ypath}.template"),
                                    line,
                                    format!("the template text `{text}` is not a DNA sequence ({why}); synthesis notation belongs in `modifications` (UPL `modify`)"),
                                );
                                }
                            }
                        }
                        Seg::Field(field) => {
                            let Some(&child) = self.node_ix.get(&format!("{path}.{field}")) else {
                                return self.fatal(
                                    "M0002",
                                    &format!("{ypath}.template"),
                                    line,
                                    format!(
                                        "the template names `{{{field}}}`, which is not in `parts`"
                                    ),
                                );
                            };
                            let (text, sum, d) = self.node_ref(child)?;
                            dep |= d;
                            single_sum = sum;
                            operands.push(text);
                        }
                    }
                }
                match operands.len() {
                    0 => {
                        return self.fatal("M0034", &format!("{ypath}.template"), line, "not expressible: an empty template (an empty sequence) has no UPL form");
                    }
                    1 => (operands.remove(0), single_sum, dep),
                    _ => (operands.join(" + "), true, dep),
                }
            }
            NodeKind::Expr(text) => {
                let epath = format!("{ypath}.expr");
                let py = match pyexpr::parse(&text) {
                    Ok(py) => py,
                    Err(why) => {
                        return self.fatal(
                            "M0002",
                            &epath,
                            line,
                            format!("0.7.0 rejects the expression `{text}`: {why}"),
                        )
                    }
                };
                let mut dep = false;
                match self.eval(&py, &mut dep) {
                    Ok(Tv::Seq(t, sum)) => (t, sum, dep),
                    Ok(_) => {
                        return self.fatal(
                            "M0025",
                            &epath,
                            line,
                            format!("cannot translate `{text}`: the expression is not a sequence"),
                        )
                    }
                    Err(Some((code, why))) => {
                        return self.fatal(
                            code,
                            &epath,
                            line,
                            format!("cannot translate `{text}`: {why}"),
                        )
                    }
                    Err(None) => return Err(Fatal),
                }
            }
        };
        self.nodes[i].busy = false;
        self.nodes[i].done = Some(result.clone());
        Ok(result)
    }

    /// How another expression refers to a node: its name, or its expression when it has none.
    fn node_ref(&mut self, i: usize) -> R<(String, bool, bool)> {
        let (text, sum, dep) = self.node_expr(i)?;
        if self.nodes[i].declared {
            Ok((self.nodes[i].upl.clone(), false, dep))
        } else {
            Ok((text, sum, dep))
        }
    }

    /// The UPL expression of an attribute or filter target: (text, index-dependent, sense).
    pub fn seq_ref(&mut self, target: &str) -> R<Option<(String, bool, bool)>> {
        let target = target.replace(':', ".");
        if target == "target_region" {
            return Ok(Some(("site".into(), false, true)));
        }
        if let Some(part) = target.strip_prefix("target_parts.") {
            return Ok(self
                .layout
                .iter()
                .find(|(y, _)| y == part)
                .map(|(_, u)| (format!("site.{u}"), false, true)));
        }
        match self.node_ix.get(&target).copied() {
            Some(i) => {
                let (text, _, dep) = self.node_ref(i)?;
                Ok(Some((text, dep, false)))
            }
            None => Ok(None),
        }
    }

    fn eval(&mut self, py: &Py, dep: &mut bool) -> Result<Tv, Option<ExprErr>> {
        let e = |code: &'static str, msg: String| -> Result<Tv, Option<ExprErr>> {
            Err(Some((code, msg)))
        };
        match py {
            Py::Int(i) => Ok(Tv::Int(*i)),
            Py::Str(s) => {
                if s.is_empty() {
                    return e("M0034", "not expressible: an empty string literal".into());
                }
                let upper = s.to_ascii_uppercase().replace('U', "T");
                if upper.chars().any(|c| !IUPAC.contains(c)) {
                    return e("M0026", format!("the literal '{s}' is not a DNA sequence"));
                }
                if upper != *s {
                    return e("M0026", format!("the literal '{s}' holds lower case or `U`; UPL sequences are upper-case DNA, write '{upper}'"));
                }
                Ok(Tv::Seq(quote(&upper), false))
            }
            Py::Name(name) => match name.as_str() {
                "target_region" => Ok(Tv::Seq("site".into(), false)),
                "target" => Ok(Tv::Target),
                "encoding" => Ok(Tv::Enc),
                "target_parts" => Ok(Tv::Parts),
                "probe_index" => {
                    *dep = true;
                    Ok(Tv::Idx(0))
                }
                other => match self.node_ix.get(other).copied() {
                    Some(i) => {
                        let (text, sum, d) = self.node_ref(i).map_err(|_| None)?;
                        *dep |= d;
                        Ok(Tv::Seq(text, sum))
                    }
                    None => e("M0002", format!("unknown name '{other}' (0.7.0 rejects it)")),
                },
            },
            Py::Neg(a) => match self.eval(a, dep)? {
                Tv::Int(i) => Ok(Tv::Int(-i)),
                _ => e("M0025", "unary `-` applies to integer constants only".into()),
            },
            Py::Add(a, b) => match (self.eval(a, dep)?, self.eval(b, dep)?) {
                (Tv::Int(x), Tv::Int(y)) => Ok(Tv::Int(x + y)),
                (Tv::Idx(c), Tv::Int(y)) | (Tv::Int(y), Tv::Idx(c)) => Ok(Tv::Idx(c + y)),
                (Tv::Seq(x, _), Tv::Seq(y, _)) => Ok(Tv::Seq(format!("{x} + {y}"), true)),
                (Tv::Target, _) | (_, Tv::Target) => e("M0025", "`target` (the target's name) is usable only as the `encoding` key".into()),
                _ => e("M0025", "`+` joins two sequences or adds integer constants".into()),
            },
            Py::Mod(a, b) => match (self.eval(a, dep)?, self.eval(b, dep)?) {
                (Tv::Int(_), Tv::Int(0)) | (Tv::Idx(_), Tv::Int(0)) => e("M0012", "remainder by zero".into()),
                (Tv::Int(x), Tv::Int(n)) => Ok(Tv::Int(((x % n) + n) % n)),
                (Tv::Idx(c), Tv::Int(n)) if n > 0 => Ok(Tv::IdxMod(c, n)),
                _ => e("M0025", "`%` is translated only as `(probe_index + c) % n` inside a list index (UPL `cycle`)".into()),
            },
            Py::Call(_, a) => match self.eval(a, dep)? {
                Tv::Seq(x, _) => Ok(Tv::Seq(format!("rc({x})"), false)),
                _ => e("M0025", "rc() expects a sequence".into()),
            },
            Py::Index(base, key) => {
                let base = self.eval(base, dep)?;
                match base {
                    Tv::Enc => match self.eval(key, dep)? {
                        Tv::Target => Ok(Tv::EncRow(None)),
                        Tv::Seq(lit, _) => {
                            let name = lit.trim_matches('"').to_string();
                            match self.targets.iter().position(|t| t.name == name) {
                                Some(i) => Ok(Tv::EncRow(Some(i))),
                                None => e("M0012", format!("`encoding` has no row for the target named {lit}")),
                            }
                        }
                        _ => e("M0025", "`encoding` is indexed by `target` or a target name".into()),
                    },
                    Tv::EncRow(row) => {
                        let Py::Str(k) = &**key else {
                            return e("M0025", "an encoding value is selected by a string key".into());
                        };
                        let Some(table) = &self.table else {
                            return e("M0012", format!("`encoding` has no key '{k}': 0.7.0 builds an empty probe for every candidate"));
                        };
                        if let Some(why) = table.dropped.get(k) {
                            return e("M0013", format!("the encoding key '{k}' cannot be a table column: {why}"));
                        }
                        let Some(ci) = table.cols.iter().position(|c| c.yaml == *k) else {
                            return e("M0012", format!("`encoding` has no key '{k}': 0.7.0 builds an empty probe for every candidate"));
                        };
                        let col = &table.cols[ci];
                        match (&col.ty, row) {
                            (ColTy::Seq, None) => {
                                self.table_read = true;
                                Ok(Tv::Seq(format!("{}.{}", table.name, col.upl), false))
                            }
                            (ColTy::Seq, Some(r)) => Ok(Tv::Seq(col.cells[r].clone(), false)),
                            (ColTy::SeqList(_), _) => Ok(Tv::List(ci, row)),
                            (ColTy::Int, Some(r)) => match col.cells[r].parse() {
                                Ok(v) => Ok(Tv::Int(v)),
                                Err(_) => e("M0025", format!("the number `{k}` of the encoding table is not an integer")),
                            },
                            (ColTy::Int, None) => match col.cells.iter().map(|c| c.parse()).collect::<Result<Vec<i64>, _>>() {
                                Ok(values) => {
                                    self.table_read = true;
                                    Ok(Tv::Col(format!("{}.{}", table.name, col.upl), values))
                                }
                                Err(_) => e("M0025", format!("the number `{k}` of the encoding table is not an integer")),
                            },
                            _ => e("M0025", format!("the number `{k}` of the encoding table is not an integer: only `int` columns can be a slice bound or a list index")),
                        }
                    }
                    Tv::List(ci, row) => {
                        let table = self.table.clone().unwrap();
                        let col = &table.cols[ci];
                        let ColTy::SeqList(n) = col.ty else { unreachable!() };
                        let n = n as i64;
                        match (self.eval(key, dep)?, row) {
                            (Tv::Int(i), row) => {
                                let j = if i < 0 { i + n } else { i };
                                if !(0..n).contains(&j) {
                                    return e("M0012", format!("index {i} is out of range for the {n} elements of `{}`: 0.7.0 builds an empty probe", col.yaml));
                                }
                                match row {
                                    None => {
                                        self.table_read = true;
                                        Ok(Tv::Seq(format!("{}.{}[{}]", table.name, col.upl, j + 1), false))
                                    }
                                    Some(r) => {
                                        let cell = col.cells[r].trim_matches(['[', ']']).split(", ").nth(j as usize).unwrap_or("").to_string();
                                        Ok(Tv::Seq(cell, false))
                                    }
                                }
                            }
                            // 0-based `list[k]` is `cycle(list, k + 1)`, also for a negative `k`
                            // (`cycle(list, 0)` is the last element), as long as Python accepts
                            // the index in every row.
                            (Tv::Col(text, values), None) => {
                                if let Some(bad) = values.iter().find(|v| !(-n..n).contains(v)) {
                                    return e("M0012", format!("index {bad} (`{text}`) is out of range for the {n} elements of `{}`: 0.7.0 builds an empty probe", col.yaml));
                                }
                                self.table_read = true;
                                Ok(Tv::Seq(format!("cycle({}.{}, {text} + 1)", table.name, col.upl), false))
                            }
                            (Tv::IdxMod(c, m), None) if m == n => {
                                self.table_read = true;
                                let k = match c {
                                    0 => "index".to_string(),
                                    c if c > 0 => format!("index + {c}"),
                                    c => format!("index + -{}", -c),
                                };
                                Ok(Tv::Seq(format!("cycle({}.{}, {k})", table.name, col.upl), false))
                            }
                            (Tv::IdxMod(_, m), None) => e(
                                "M0025",
                                format!("`probe_index % {m}` on the {n} elements of `{}` has no UPL form (`cycle` runs over the whole list); shorten the list or repeat its elements", col.yaml),
                            ),
                            (Tv::Idx(_), _) => e("M0025", format!("a list index that grows with `probe_index` without `% {n}` fails for later probes in 0.7.0 and has no UPL form; use `% {n}`")),
                            _ => e("M0025", "a list element is selected by an integer constant or `(probe_index + c) % n`".into()),
                        }
                    }
                    Tv::Parts => {
                        let Py::Str(k) = &**key else {
                            return e("M0025", "`target_parts` is indexed by a part name".into());
                        };
                        match self.layout.iter().find(|(y, _)| y == k) {
                            Some((_, u)) => Ok(Tv::Seq(format!("site.{u}"), false)),
                            None => e("M0002", format!("target part '{k}' is not in extracts.target_region.layout (0.7.0 rejects it)")),
                        }
                    }
                    Tv::Seq(x, sum) => match self.eval(key, dep)? {
                        Tv::Int(i) => {
                            let p = if i >= 0 { i + 1 } else { i };
                            let x = if sum { format!("({x})") } else { x };
                            Ok(Tv::Seq(format!("{x}[{p} .. {p}]"), false))
                        }
                        _ => e("M0024", "one base of a sequence is selected by an integer constant".into()),
                    },
                    _ => e("M0025", "this value cannot be indexed".into()),
                }
            }
            Py::Slice(base, bounds) => {
                let Tv::Seq(x, sum) = self.eval(base, dep)? else {
                    return e("M0024", "only sequences can be sliced (a slice of a list has no UPL form)".into());
                };
                // A bound read from an `int` column keeps its value in UPL when the 0-based,
                // end-exclusive Python position and the 1-based, inclusive UPL position are
                // the same number: a positive end, a negative start.
                let mut b = [None, None, None];
                let mut cols: [Option<String>; 2] = [None, None];
                for (slot, bound) in bounds.iter().enumerate() {
                    if let Some(bound) = bound {
                        match self.eval(bound, dep)? {
                            Tv::Int(i) => b[slot] = Some(i),
                            Tv::Col(text, values) if slot == 1 => {
                                if values.iter().any(|v| *v <= 0) {
                                    return e("M0024", format!("the slice end `{text}` is 0 or negative in some row: only a positive end read from the table has a UPL form (a negative Python end `-k` is the UPL position `-(k + 1)`)"));
                                }
                                cols[1] = Some(text);
                            }
                            Tv::Col(text, values) if slot == 0 => {
                                if values.iter().any(|v| *v >= 0) {
                                    return e("M0024", format!("the slice start `{text}` is 0 or positive in some row: a 0-based start read from the table would be the UPL position `{text} + 1`, which a slice cannot compute; store the 1-based position in the table"));
                                }
                                cols[0] = Some(text);
                            }
                            _ => return e("M0024", "slice bounds must be integer constants or an integer of the encoding table (a bound that reads `probe_index` has no UPL form)".into()),
                        }
                    }
                }
                let xp = if sum { format!("({x})") } else { x.clone() };
                match b {
                    [None, None, Some(-1)] if cols.iter().all(Option::is_none) => {
                        return Ok(Tv::Seq(format!("reverse({x})"), false))
                    }
                    [_, _, Some(s)] if s != 1 => {
                        return e("M0024", format!("slice step {s}: only `[::-1]` (UPL `reverse`) has a UPL form"));
                    }
                    _ => {}
                }
                let lo = b[0].unwrap_or(0);
                let start = if lo >= 0 { lo + 1 } else { lo };
                let end = match b[1] {
                    None => -1,
                    Some(0) => return e("M0024", "the slice ends at 0 and is always empty".into()),
                    Some(h) if h > 0 => h,
                    Some(h) => h - 1,
                };
                if cols.iter().any(Option::is_some) {
                    let start = cols[0].clone().unwrap_or_else(|| start.to_string());
                    let end = cols[1].clone().unwrap_or_else(|| end.to_string());
                    return Ok(Tv::Seq(format!("{xp}[{start} .. {end}]"), false));
                }
                if start == 1 && end == -1 {
                    return Ok(Tv::Seq(x, sum));
                }
                if (start > 0) == (end > 0) && start > end {
                    return e("M0024", "the slice is always empty".into());
                }
                Ok(Tv::Seq(format!("{xp}[{start} .. {end}]"), false))
            }
        }
    }

    fn read_modifications(&mut self) -> R<()> {
        let root = self.root;
        let probes = root.get("probes").unwrap();
        for (name, _, config) in probes.entries() {
            let Some(mods) = config.get("modifications").filter(|n| !n.is_null()) else {
                continue;
            };
            let path = format!("probes.{name}.modifications");
            let line = config.key_line("modifications");
            let upl = self.nodes[self.node_ix[&name]].upl.clone();
            let mut args = Vec::new();
            let one = |item: &Node| -> Option<String> {
                let kind = item
                    .as_str()
                    .or_else(|| item.get("type").and_then(Node::as_str))?;
                match kind {
                    "phosphate" | "hydroxyl" => Some(kind.to_string()),
                    "fluorophore" => Some(format!(
                        "fluorophore({})",
                        quote(item.get("name")?.as_str()?)
                    )),
                    _ => None,
                }
            };
            for (pos, k, value) in mods.entries() {
                match pos.as_str() {
                    "5prime" | "3prime" => match one(value) {
                        Some(text) => args.push(format!("{}: {text}", if pos == "5prime" { "five_prime" } else { "three_prime" })),
                        None => return self.fatal("M0002", &format!("{path}.{pos}"), k.line, "unsupported modification; 0.7.0 accepts phosphate, hydroxyl or {type: fluorophore, name: ...} at an end"),
                    },
                    "internal" => {
                        let mut items = Vec::new();
                        for item in value.as_seq().unwrap_or(&[]) {
                            let kind = item.get("type").and_then(Node::as_str);
                            let after = item.get("after_base").and_then(Node::as_int);
                            match (kind, after) {
                                (Some(k @ ("disulfide" | "phosphorothioate")), Some(n)) if n >= 1 => items.push(format!("{k}(after: {n})")),
                                _ => return self.fatal("M0002", &format!("{path}.internal"), item.line, "an internal modification is {type: disulfide | phosphorothioate, after_base: N}"),
                            }
                        }
                        if !items.is_empty() {
                            args.push(format!("internal: [{}]", items.join(", ")));
                        }
                    }
                    _ => return self.fatal("M0002", &format!("{path}.{pos}"), k.line, "unknown position; 0.7.0 accepts 5prime, 3prime or internal"),
                }
            }
            // UPL order: five_prime, three_prime, internal.
            args.sort_by_key(|a| match a.split(':').next() {
                Some("five_prime") => 0,
                Some("three_prime") => 1,
                _ => 2,
            });
            if !args.is_empty() {
                self.modifies.push(Decl::new(
                    path,
                    format!("modify {upl}({})", args.join(", ")),
                ));
            } else {
                self.note("M0008", &path, line, "empty `modifications` dropped");
            }
        }
        Ok(())
    }

    /// The 0.7.0 columns with their UPL counterparts (`PyColumns`).
    fn py_columns(&self) -> crate::PyColumns {
        // Children before their parent, siblings and probes in YAML order.
        fn visit(nodes: &[PNode], at: usize, out: &mut Vec<(String, String)>) {
            let prefix = format!("{}.", nodes[at].path);
            for (i, n) in nodes.iter().enumerate() {
                if n.path
                    .strip_prefix(&prefix)
                    .is_some_and(|r| !r.contains('.'))
                {
                    visit(nodes, i, out);
                }
            }
            if nodes[at].declared {
                out.push((nodes[at].path.clone(), nodes[at].upl.clone()));
            }
        }
        let mut probes = Vec::new();
        for i in 0..self.nodes.len() {
            if self.nodes[i].top {
                visit(&self.nodes, i, &mut probes);
            }
        }
        crate::PyColumns {
            layout: self.layout.clone(),
            probes,
            attributes: self.py_attributes.clone(),
            mapped_sites: self.py_mapped_sites.clone(),
            probe_index: self
                .nodes
                .iter()
                .any(|n| n.done.as_ref().is_some_and(|d| d.2)),
            literals: self.py_literals.clone(),
        }
    }

    fn run(&mut self) -> R<String> {
        // A standalone generate-barcodes configuration has no targets or probe design.
        if let Some(b) = self
            .root
            .get("barcode_generation")
            .filter(|_| self.root.entries().len() == 1)
        {
            return match crate::barcodes::declaration(b, "barcodes") {
                Ok(table) => Ok(format!("library generated_readouts\n\n{table}\n")),
                Err(e) => self.fatal("M0002", "barcode_generation", b.line, e),
            };
        }
        self.top_level()?;
        let region = self.region()?;
        self.source = match region.get("source") {
            None => "genome".to_string(),
            Some(s) => s.key_text(),
        };
        self.is_dna = self.source == "genome";
        self.read_targets()?;
        self.read_site(region)?;
        self.read_encoding()?;
        self.read_probes()?;
        self.post()
    }
}

/// Splits a 0.7.0 template (`str.format` syntax) into literal text and `{field}` names.
pub(crate) fn parse_template(template: &str) -> Option<Vec<Seg>> {
    let chars: Vec<char> = template.chars().collect();
    let mut segs = Vec::new();
    let mut lit = String::new();
    let mut i = 0;
    while i < chars.len() {
        match chars[i] {
            '{' if chars.get(i + 1) == Some(&'{') => {
                lit.push('{');
                i += 2;
            }
            '}' if chars.get(i + 1) == Some(&'}') => {
                lit.push('}');
                i += 2;
            }
            '{' => {
                let close = chars[i..].iter().position(|c| *c == '}')?;
                let name: String = chars[i + 1..i + close].iter().collect();
                if !is_ident(&name) {
                    return None;
                }
                if !lit.is_empty() {
                    segs.push(Seg::Lit(std::mem::take(&mut lit)));
                }
                segs.push(Seg::Field(name));
                i += close + 1;
            }
            '}' => return None,
            c => {
                lit.push(c);
                i += 1;
            }
        }
    }
    if !lit.is_empty() {
        segs.push(Seg::Lit(lit));
    }
    Some(segs)
}

/// Translates a 0.7.0 protocol (YAML text) into UPL.
pub fn migrate(yaml_text: &str, options: &Options) -> Migration {
    let fail = |diags: Vec<MDiag>| Migration {
        output: None,
        diagnostics: diags,
        exact: false,
        origins: Vec::new(),
        columns: crate::PyColumns::default(),
    };
    let root = match yaml::parse(yaml_text) {
        Ok(root) => root,
        Err(e) => {
            return fail(vec![MDiag {
                code: "M0001",
                severity: Severity::Error,
                path: String::new(),
                line: e.line,
                message: format!("the YAML cannot be read: {}", e.message),
            }]);
        }
    };
    let genomes = options.genomes.as_deref().and_then(|g| yaml::parse(g).ok());
    let mut mig = Mig {
        root: &root,
        genomes,
        diags: Vec::new(),
        names: HashSet::new(),
        targets: Vec::new(),
        source: String::new(),
        is_dna: false,
        all_literal: false,
        layout: Vec::new(),
        table: None,
        table_read: false,
        nodes: Vec::new(),
        node_ix: HashMap::new(),
        measures: Vec::new(),
        columns: HashMap::new(),
        sample: None,
        header: Vec::new(),
        meta_block: Vec::new(),
        protocol: String::new(),
        reference: Decl::default(),
        target_decls: Vec::new(),
        table_decl: None,
        codebook_decls: Vec::new(),
        conditions: Vec::new(),
        sample_decl: None,
        experiment_decl: None,
        site_args: Vec::new(),
        site: Decl::default(),
        parts: Vec::new(),
        oligos: Vec::new(),
        modifies: Vec::new(),
        measure_decls: Vec::new(),
        requires: Vec::new(),
        steps: Vec::new(),
        emit: Vec::new(),
        summary: None,
        renamed_columns: Vec::new(),
        uprobe: options.uprobe,
        codebook: options.codebook,
        py_attributes: Vec::new(),
        py_mapped_sites: Vec::new(),
        py_literals: Vec::new(),
    };
    let text = mig.run();
    let mut diags = std::mem::take(&mut mig.diags);
    let Ok(text) = text else {
        return fail(diags);
    };
    let columns = mig.py_columns();
    let mut origins: Vec<(usize, String)> = Vec::new();
    // The safety net: canonical form, and nothing is returned that does not check.
    let formatted = match upl_syntax::format(&text) {
        Ok(f) => {
            let (clean, found) = split_origins(&f);
            // The marks must not change the canonical form; if they would, go without a map.
            match upl_syntax::format(&clean) {
                Ok(again) if again == clean => {
                    origins = found;
                    clean
                }
                _ => match upl_syntax::format(&split_origins(&text).0) {
                    Ok(plain) => plain,
                    Err(_) => clean,
                },
            }
        }
        Err(errors) => {
            let first = errors
                .first()
                .map(|d| d.message.clone())
                .unwrap_or_default();
            diags.push(MDiag {
                code: "M0099",
                severity: Severity::Error,
                path: String::new(),
                line: 0,
                message: format!(
                    "the generated UPL does not parse ({first}); please report this protocol"
                ),
            });
            return fail(diags);
        }
    };
    let analysis = upl_check::analyze_dialect(&formatted, options.uprobe);
    if analysis.has_errors() {
        for d in analysis.diagnostics.iter().filter(|d| d.is_error()).take(5) {
            let line = formatted[..d.span.start.min(formatted.len())]
                .lines()
                .count()
                .max(1);
            let source_line = formatted.lines().nth(line - 1).unwrap_or("").trim();
            let origin = origins
                .iter()
                .rev()
                .find(|(offset, _)| *offset <= d.span.start)
                .map_or(String::new(), |(_, path)| path.clone());
            diags.push(MDiag {
                code: "M0099",
                severity: Severity::Error,
                path: origin,
                line: 0,
                message: format!(
                    "the translation is rejected by the UPL checker: {} [{}] at `{source_line}`",
                    d.message, d.code
                ),
            });
        }
        return fail(diags);
    }
    let exact = diags.iter().all(|d| d.severity == Severity::Note);
    Migration {
        output: Some(formatted),
        diagnostics: diags,
        exact,
        origins,
        columns,
    }
}

/// Removes the origin marks from formatted UPL: the text without them, and for each mark the
/// offset (in that text) of the line that followed it with the YAML path it names.
fn split_origins(marked: &str) -> (String, Vec<(usize, String)>) {
    let mut clean = String::with_capacity(marked.len());
    let mut origins = Vec::new();
    for line in marked.split_inclusive('\n') {
        match line.trim().strip_prefix(crate::ORIGIN_MARK.trim_end()) {
            Some(path) => origins.push((clean.len(), path.trim().to_string())),
            None => clean.push_str(line),
        }
    }
    // Each entry points at the first character of its declaration, past the indentation.
    for (offset, _) in &mut origins {
        let rest = &clean[*offset..];
        *offset += rest.len() - rest.trim_start_matches(' ').len();
    }
    (clean, origins)
}
