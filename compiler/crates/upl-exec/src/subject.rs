//! The measurements of a probe against named subjects, `subject_mismatches`, `subject_dg`
//! and `subject_bound` (`compiler/spec/upl.md` 9.1, `compiler/spec/thermo.md` 15).
//!
//! **Subjects** are sequences known when the plan is bound, one list per measurement and
//! target ([`Subjects`], resolved by [`crate::bind::bind`]): a given sequence (`rna`, `dna`,
//! `dsdna`; a literal or the target's value of a table column), the sequence of another
//! target (`target`, `sibling_targets`), or a transcript of the reference (`transcript`,
//! `sibling_transcripts`). A subject is a sequence, never a set of candidates, so the
//! subjects of every target exist before any window is cut and two targets may name each
//! other. A candidate's own target is never among its subjects.
//!
//! **Strands.** The measured sequence `s` is the oligo as synthesised, 5'->3'. A subject is
//! a molecule 5'->3': an RNA or a single DNA strand is read as written, a double-stranded
//! DNA on both strands. The oligo binds where it pairs, antiparallel: where the subject holds
//! the reverse complement of the oligo.
//!
//! **Values**, over the subjects of the candidate's target (the strongest binding wins):
//!
//! - `subject_mismatches`: the fewest mismatching positions when the reverse complement of
//!   `s` and a subject strand are laid on each other without gaps, the shorter over its
//!   whole length on the longer; the length of `s` when the target has no subject. A letter
//!   outside `ACGT` on either side is a mismatch.
//! - `subject_dg`: the free energy of the most stable duplex of `s` anywhere on a subject
//!   strand ([`crate::offtarget::scan`]) at `at`, at most 0; 0 when there is no subject or no
//!   duplex is more stable than the free strands.
//! - `subject_bound`: the bound fraction of that most stable site, with the probe's DNA
//!   hairpin as competitor and, with a wash, the smaller of the fractions at the
//!   hybridisation and at the wash ([`crate::align::recall::Folds::theta`]); 0 without a
//!   subject.
//!
//! The duplex model, its loop limit, its salt correction and the bound fraction are those of
//! the off-target recall ([`crate::align::recall::model_spec`]): for a probe and a transcript
//! on which both apply, `subject_dg` equals the energy `offtarget_dg` reports for the most
//! stable site of the probe on that transcript. The recall finds a site only from a seed
//! and above `min_bound`; this search has neither.
//!
//! A sequence `s` with a letter outside `ACGT` has no thermodynamic value (NaN).

use crate::align::recall::{model_spec, At, Folds};
use crate::bind::{Binder, Isoforms};
use crate::eval::arg;
use crate::offtarget::scan;
use crate::table::{Cells, Seq, Table};
use crate::thermo::{conditions, par_map, PROGRAM};
use crate::{RunError, RUNTIME};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, HashMap};
use upl_plan::{Measure, ParamValue, Plan, Value};
use upl_ref::{Annotation, Fasta, Gene};
use upl_syntax::Diagnostic;
use upl_thermo::{Conditions, Model, Spec, Target};

/// The measurements answered here.
pub const MEASURES: &[&str] = &["subject_mismatches", "subject_dg", "subject_bound"];

/// A transcript subject that the annotation does not have, or has more than once.
pub const SUBJECT_TRANSCRIPT: &str = "E0620";
/// A transcript subject that belongs to another gene than the one stated.
pub const SUBJECT_GENE: &str = "E0621";
/// A subject whose sequence cannot be read.
pub const SUBJECT_UNRESOLVED: &str = "E0622";

/// Every code of this module with its one-line title.
pub const CODES: &[(&str, &str)] = &[
    (
        SUBJECT_TRANSCRIPT,
        "transcript subject not found in the annotation",
    ),
    (
        SUBJECT_GENE,
        "transcript subject of another gene than the one stated",
    ),
    (SUBJECT_UNRESOLVED, "subject without a readable sequence"),
];

/// The built-in subject measurements of a plan.
pub fn measures(plan: &Plan) -> Vec<&Measure> {
    plan.measures()
        .into_iter()
        .filter(|m| m.external.is_none() && MEASURES.contains(&m.function.as_str()))
        .collect()
}

/// Whether the plan has anything for this module.
pub fn wanted(plan: &Plan) -> bool {
    !measures(plan).is_empty()
}

fn word<'a>(args: &'a [(String, Value)], name: &str) -> Option<&'a str> {
    match arg(args, name) {
        Some(Value::Word(w)) => Some(w),
        _ => None,
    }
}

fn text<'a>(args: &'a [(String, Value)], name: &str) -> Option<&'a str> {
    match arg(args, name) {
        Some(Value::Str(s)) => Some(s),
        _ => None,
    }
}

/// The subject constructors of a measurement: `(function, fields)`.
fn constructors(m: &Measure) -> Vec<(&str, &[(String, Value)])> {
    fn one(v: &Value) -> Option<(&str, &[(String, Value)])> {
        match v {
            Value::Record {
                function, fields, ..
            } => Some((function.as_str(), fields.as_slice())),
            _ => None,
        }
    }
    match arg(&m.args, "on") {
        Some(Value::List(items)) => items.iter().filter_map(one).collect(),
        Some(v) => one(v).into_iter().collect(),
        None => Vec::new(),
    }
}

/// Whether a subject of the plan is read from the annotation of the reference.
pub fn needs_annotation(plan: &Plan) -> bool {
    measures(plan).iter().any(|m| {
        constructors(m)
            .iter()
            .any(|(f, _)| matches!(*f, "transcript" | "sibling_transcripts"))
    })
}

/// The targets that subjects name, by name: an audit keeps them although no probe states
/// them (`audit.md` 3).
pub fn named_targets(plan: &Plan) -> Vec<String> {
    let mut out = Vec::new();
    for m in measures(plan) {
        for (function, fields) in constructors(m) {
            match function {
                "target" => out.extend(text(fields, "name").map(str::to_string)),
                "sibling_targets" => out.extend(
                    plan.targets
                        .iter()
                        .filter(|t| t.kind == "transcript")
                        .map(|t| t.name.clone()),
                ),
                _ => {}
            }
        }
    }
    out.sort();
    out.dedup();
    out
}

/// One subject: a molecule a probe may bind.
#[derive(Debug, Clone, PartialEq)]
pub struct Subject {
    /// What it is, for the lock file and the summary: `target RAC1_skip (ENST00000348035.9)`,
    /// `transcript ENST00000348035.9`, `rna "ACGT..."`, `dna relatives.avoid`.
    pub label: String,
    /// The constructor that named it.
    pub kind: String,
    /// The parameter set of the duplex: an RNA/DNA hybrid or a DNA/DNA duplex.
    pub molecule: Target,
    /// Both strands are subjects (double-stranded DNA); otherwise the strand as written.
    pub both: bool,
    /// 5'->3', upper case.
    pub seq: Vec<u8>,
    pub sha256: String,
}

impl Subject {
    fn json(&self) -> Json {
        json!({
            "subject": self.label,
            "kind": self.kind,
            "molecule": match self.molecule { Target::Rna => "rna", Target::Dna => "dna" },
            "strands": if self.both { "both" } else { "as_written" },
            "length": self.seq.len(),
            "sha256": self.sha256,
        })
    }
}

/// The subjects of a bound plan.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Subjects {
    pub all: Vec<Subject>,
    /// By measurement name, per target of the plan: indexes into `all`, in the order of
    /// `on:`, each sequence once.
    pub of: BTreeMap<String, Vec<Vec<usize>>>,
}

impl Subjects {
    pub fn is_empty(&self) -> bool {
        self.of.is_empty()
    }

    /// The `subjects` object of the lock file and of `summary.json`: per measurement and
    /// target, what each subject is and the checksum of its sequence (`lock.md` 1).
    pub fn json(&self, plan: &Plan) -> Json {
        let mut out = Map::new();
        for (measure, per_target) in &self.of {
            let mut targets = Map::new();
            for (t, ids) in per_target.iter().enumerate() {
                let Some(target) = plan.targets.get(t) else {
                    continue;
                };
                let list: Vec<Json> = ids.iter().map(|i| self.all[*i].json()).collect();
                targets.insert(target.name.clone(), Json::Array(list));
            }
            out.insert(measure.clone(), Json::Object(targets));
        }
        Json::Object(out)
    }

    fn intern(&mut self, subject: Subject) -> usize {
        match self.all.iter().position(|s| *s == subject) {
            Some(i) => i,
            None => {
                self.all.push(subject);
                self.all.len() - 1
            }
        }
    }
}

fn molecule_name(t: Target) -> &'static str {
    match t {
        Target::Rna => "rna",
        Target::Dna => "dna",
    }
}

/// A sequence as a label shows it: whole up to 24 letters, else its ends and its length.
fn shown(seq: &str) -> String {
    if seq.len() <= 24 {
        format!("\"{seq}\"")
    } else {
        format!(
            "\"{}...{}\" ({} nt)",
            &seq[..10],
            &seq[seq.len() - 10..],
            seq.len()
        )
    }
}

fn without_version(id: &str) -> &str {
    upl_ref::gtf::split_version(id).0
}

/// The reference as the subject resolution reads it.
pub(crate) struct Reference<'r> {
    pub fasta: &'r Fasta,
    pub annotation: Option<&'r Annotation>,
}

/// Transcripts of the annotation by id, built once per binding.
pub(crate) struct Ids<'r> {
    by_id: BTreeMap<&'r str, Vec<&'r Gene>>,
    by_base: BTreeMap<&'r str, Vec<&'r str>>,
    version_of: BTreeMap<&'r str, Option<&'r str>>,
}

impl<'r> Ids<'r> {
    pub(crate) fn new(annotation: &'r Annotation) -> Ids<'r> {
        let mut by_id: BTreeMap<&str, Vec<&Gene>> = BTreeMap::new();
        let mut by_base: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
        let mut version_of: BTreeMap<&str, Option<&str>> = BTreeMap::new();
        for gene in &annotation.genes {
            for t in gene.transcripts.iter().filter(|t| !t.id.is_empty()) {
                version_of.entry(t.id.as_str()).or_insert(t.version());
                let genes = by_id.entry(t.id.as_str()).or_default();
                if genes.is_empty() {
                    by_base
                        .entry(without_version(&t.id))
                        .or_default()
                        .push(t.id.as_str());
                }
                if !genes.iter().any(|g| std::ptr::eq(*g, gene)) {
                    genes.push(gene);
                }
            }
        }
        Ids {
            by_id,
            by_base,
            version_of,
        }
    }

    /// The transcript `written` (as written, or without its version) of the gene `stated`:
    /// its id in the annotation and its gene.
    pub(crate) fn find(
        &self,
        written: &'r str,
        stated: &str,
    ) -> Result<(&'r str, &'r Gene), (&'static str, String)> {
        let matched = upl_ref::gtf::match_id(
            written,
            |id| self.by_id.get_key_value(id).map(|(k, _)| *k),
            |base| self.by_base.get(base).cloned().unwrap_or_default(),
            |id| self.version_of.get(id).copied().flatten(),
        );
        let ids: Vec<&'r str> = match matched {
            upl_ref::gtf::IdMatch::Ids(ids) => ids,
            upl_ref::gtf::IdMatch::OtherVersion(found) => {
                return Err((
                    crate::bind::TRANSCRIPT_VERSION,
                    upl_ref::gtf::IdMatch::other_version(
                        &format!("transcript `{written}`"),
                        written,
                        &found,
                    ),
                ))
            }
        };
        match ids.as_slice() {
            [] => Err((
                SUBJECT_TRANSCRIPT,
                format!(
                    "transcript `{written}` is not in the annotation (matched against the GTF \
                     `transcript_id`, as written or without its `.N` version)"
                ),
            )),
            [id] => match self.by_id[id].as_slice() {
                [gene] if gene.name == stated => Ok((*id, *gene)),
                [gene] => Err((
                    SUBJECT_GENE,
                    format!(
                        "transcript `{id}` belongs to gene `{}` in the annotation, not to \
                         `{stated}` as the subject states: correct the id or write `of: {}`",
                        gene.name, gene.name
                    ),
                )),
                genes => Err((
                    SUBJECT_TRANSCRIPT,
                    format!(
                        "transcript `{id}` is annotated under {} gene names; it does not name \
                         one transcript",
                        genes.len()
                    ),
                )),
            },
            many => Err((
                SUBJECT_TRANSCRIPT,
                format!(
                    "transcript `{written}` matches {} in the annotation; give the version",
                    many.join(", ")
                ),
            )),
        }
    }
}

impl Binder<'_> {
    /// Resolves the subjects of every `subject_*` measurement for every target
    /// (`upl.md` 9.1), after the targets and their transcripts are bound. `reference`:
    /// `None` for a protocol that binds no reference.
    pub(crate) fn resolve_subjects(
        &mut self,
        reference: Option<&Reference>,
    ) -> Result<(), Vec<Diagnostic>> {
        let plan = self.plan;
        let n = plan.targets.len();
        let mut subjects = Subjects::default();
        let mut problems: Vec<Diagnostic> = Vec::new();
        let annotation = reference.and_then(|r| r.annotation);
        let ids = annotation.map(Ids::new);
        // The spliced transcripts of a gene, read once.
        let mut spliced: HashMap<String, Isoforms> = HashMap::new();
        for m in measures(plan) {
            let name = plan.columns[m.out].name.clone();
            if subjects.of.contains_key(&name) {
                continue;
            }
            let span = plan.spans.column(&name);
            let mut problem = |code: &'static str, message: String| {
                let d = Diagnostic::error(code, span, format!("`{name}`: {message}"));
                if !problems.contains(&d) {
                    problems.push(d);
                }
            };
            // The molecule of a subject taken from the reference or from a target.
            // `cdna`: the first-strand cDNA of the transcript, one DNA strand, the reverse
            // complement of the spliced sequence.
            let cdna = word(&m.args, "target") == Some("cdna");
            let of_reference = match word(&m.args, "target") {
                Some("dna" | "cdna") => Target::Dna,
                _ => Target::Rna,
            };
            let both_strands = of_reference == Target::Dna && !cdna;
            let read = move |label: String, seq: Vec<u8>| -> (String, Vec<u8>) {
                if cdna {
                    (format!("first-strand cDNA of {label}"), revcomp(&seq))
                } else {
                    (label, seq)
                }
            };
            let mut isoforms = |gene: &str, t: usize| -> Isoforms {
                if let Some(known) = spliced.get(gene) {
                    return known.clone();
                }
                let read = match (reference, annotation.and_then(|a| a.gene(gene))) {
                    (Some(r), Some(g)) => {
                        self.isoforms(r.fasta, annotation.expect("has the gene"), g, t)
                    }
                    _ => Err(format!("gene `{gene}` is not in the annotation")),
                };
                spliced.insert(gene.to_string(), read.clone());
                read
            };
            let mut per_target: Vec<Vec<usize>> = vec![Vec::new(); n];
            for (t, list) in per_target.iter_mut().enumerate() {
                if self.bound.invalid.get(t).copied().unwrap_or(false) {
                    continue;
                }
                let target = &plan.targets[t];
                let own_id: Option<&str> = (target.kind == "transcript")
                    .then(|| self.bound.transcripts[t].as_ref())
                    .flatten()
                    .and_then(|c| c.ids.first())
                    .map(String::as_str);
                // (label, kind, molecule, both strands, sequence)
                let mut found: Vec<(String, &str, Target, bool, Vec<u8>)> = Vec::new();
                // The sequences of another target of the protocol.
                let of_target =
                    |x: usize,
                     kind: &'static str,
                     found: &mut Vec<(String, &str, Target, bool, Vec<u8>)>,
                     isoforms: &mut dyn FnMut(&str, usize) -> Isoforms,
                     problem: &mut dyn FnMut(&'static str, String)| {
                        let other = &plan.targets[x];
                        let both = both_strands;
                        if self.bound.invalid.get(x).copied().unwrap_or(false) {
                            problem(
                                SUBJECT_UNRESOLVED,
                                format!(
                                    "the subject `target({})` is an invalid target: its sequence \
                                 cannot be read",
                                    other.name
                                ),
                            );
                            return;
                        }
                        if !other.annotated() {
                            for tile in &self.bound.tiles[x] {
                                let (label, seq) =
                                    read(format!("target {}", other.name), tile.seq.clone());
                                found.push((label, kind, of_reference, both, seq));
                            }
                            return;
                        }
                        let chosen: Vec<String> = self.bound.transcripts[x]
                            .as_ref()
                            .map(|c| c.ids.clone())
                            .unwrap_or_default();
                        match isoforms(other.gene_name(), x) {
                            Ok(all) => {
                                for (id, seq) in all {
                                    if chosen.is_empty() || chosen.contains(&id) {
                                        let (label, seq) =
                                            read(format!("target {} ({id})", other.name), seq);
                                        found.push((label, kind, of_reference, both, seq));
                                    }
                                }
                            }
                            Err(why) => problem(
                                SUBJECT_UNRESOLVED,
                                format!(
                                    "the transcripts of the subject `target({})` cannot be read: \
                                 {why}",
                                    other.name
                                ),
                            ),
                        }
                    };
                for (function, fields) in constructors(m) {
                    match function {
                        "rna" | "dna" | "dsdna" => {
                            let molecule = if function == "rna" {
                                Target::Rna
                            } else {
                                Target::Dna
                            };
                            let mut given = |label: String, seq: &str| {
                                if !seq.is_empty() {
                                    found.push((
                                        label,
                                        function,
                                        molecule,
                                        function == "dsdna",
                                        seq.to_ascii_uppercase().into_bytes(),
                                    ));
                                }
                            };
                            match arg(fields, "s") {
                                Some(Value::Str(s)) => given(format!("{function} {}", shown(s)), s),
                                Some(Value::Param(p)) => {
                                    let column = &plan.params[*p].name;
                                    match &target.values[*p] {
                                        ParamValue::Seq(s) => {
                                            given(format!("{function} {column}"), s)
                                        }
                                        ParamValue::List(items) => {
                                            for (i, item) in items.iter().enumerate() {
                                                if let Some(s) = item.seq() {
                                                    given(
                                                        format!("{function} {column}[{}]", i + 1),
                                                        s,
                                                    );
                                                }
                                            }
                                        }
                                        _ => {}
                                    }
                                }
                                _ => {}
                            }
                        }
                        "target" => {
                            let wanted = text(fields, "name").unwrap_or_default();
                            match plan.targets.iter().position(|x| x.name == wanted) {
                                // A target is never its own subject.
                                Some(x) if x == t => {}
                                Some(x) => {
                                    of_target(x, "target", &mut found, &mut isoforms, &mut problem)
                                }
                                None => problem(
                                    SUBJECT_UNRESOLVED,
                                    format!("the subject `target({wanted})` is not a target"),
                                ),
                            }
                        }
                        "sibling_targets" => {
                            if target.kind != "transcript" {
                                continue;
                            }
                            for (x, other) in plan.targets.iter().enumerate() {
                                if x != t
                                    && other.kind == "transcript"
                                    && other.gene_name() == target.gene_name()
                                {
                                    of_target(
                                        x,
                                        "sibling_targets",
                                        &mut found,
                                        &mut isoforms,
                                        &mut problem,
                                    );
                                }
                            }
                        }
                        "transcript" => {
                            let written = text(fields, "id").unwrap_or_default().trim();
                            let stated = text(fields, "of").unwrap_or_default();
                            let Some(ids) = &ids else {
                                problem(
                                    SUBJECT_UNRESOLVED,
                                    format!(
                                        "the subject `transcript(\"{written}\", of: {stated})` \
                                         needs a reference with an annotation (`gtf`)"
                                    ),
                                );
                                continue;
                            };
                            match ids.find(written, stated) {
                                // The transcript of the candidate's own target is left out.
                                Ok((id, _)) if own_id == Some(id) => {}
                                Ok((id, gene)) => match isoforms(&gene.name, t) {
                                    Ok(all) => {
                                        if let Some((_, seq)) =
                                            all.into_iter().find(|(i, _)| i == id)
                                        {
                                            let (label, seq) =
                                                read(format!("transcript {id}"), seq);
                                            found.push((
                                                label,
                                                "transcript",
                                                of_reference,
                                                both_strands,
                                                seq,
                                            ));
                                        }
                                    }
                                    Err(why) => problem(
                                        SUBJECT_UNRESOLVED,
                                        format!(
                                            "the subject transcript `{id}` cannot be read: {why}"
                                        ),
                                    ),
                                },
                                Err((code, message)) => problem(code, message),
                            }
                        }
                        "sibling_transcripts" => {
                            if !target.annotated() {
                                continue;
                            }
                            let chosen: Vec<String> = self.bound.transcripts[t]
                                .as_ref()
                                .map(|c| c.ids.clone())
                                .unwrap_or_default();
                            match isoforms(target.gene_name(), t) {
                                Ok(all) => {
                                    for (id, seq) in all {
                                        if !chosen.contains(&id) {
                                            let (label, seq) =
                                                read(format!("transcript {id}"), seq);
                                            found.push((
                                                label,
                                                "sibling_transcripts",
                                                of_reference,
                                                both_strands,
                                                seq,
                                            ));
                                        }
                                    }
                                }
                                Err(why) => problem(
                                    SUBJECT_UNRESOLVED,
                                    format!(
                                        "the other transcripts of gene `{}` (target `{}`) \
                                         cannot be read: {why}",
                                        target.gene_name(),
                                        target.name
                                    ),
                                ),
                            }
                        }
                        _ => {}
                    }
                }
                // Each sequence once per target: the first constructor that names it.
                let mut seen: Vec<(Vec<u8>, &str, bool)> = Vec::new();
                for (label, kind, molecule, both, seq) in found {
                    let key = (seq.clone(), molecule_name(molecule), both);
                    if seen.contains(&key) {
                        continue;
                    }
                    seen.push(key);
                    let sha256 = crate::sha256_hex(&seq);
                    list.push(subjects.intern(Subject {
                        label,
                        kind: kind.to_string(),
                        molecule,
                        both,
                        seq,
                        sha256,
                    }));
                }
            }
            subjects.of.insert(name, per_target);
        }
        self.bound.subjects = subjects;
        if problems.is_empty() {
            Ok(())
        } else {
            Err(problems)
        }
    }
}

fn runtime(message: impl Into<String>) -> RunError {
    RunError::new(RUNTIME, message)
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|b| complement(*b)).collect()
}

/// The fewest mismatching positions of `a` and `b` laid on each other without gaps, the
/// shorter over its whole length on the longer; `None` when one is empty. A letter outside
/// `ACGT` matches nothing.
pub fn fewest_mismatches(a: &[u8], b: &[u8]) -> Option<usize> {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if short.is_empty() {
        return None;
    }
    let mut best = short.len();
    for window in long.windows(short.len()) {
        let mut count = 0;
        for (x, y) in short.iter().zip(window) {
            if x != y || !b"ACGT".contains(x) {
                count += 1;
                if count >= best {
                    break;
                }
            }
        }
        best = best.min(count);
        if best == 0 {
            break;
        }
    }
    Some(best)
}

/// The strands of a subject a probe may pair with, 5'->3'.
fn strands(s: &Subject) -> Vec<Vec<u8>> {
    let mut out = vec![s.seq.clone()];
    if s.both {
        out.push(revcomp(&s.seq));
    }
    out
}

/// The duplex of a probe on one subject: free energies at the hybridisation and, when the
/// measurement has a wash, at the wash, of the most stable site per strand.
type Sites = Vec<Vec<f64>>;

/// The state of the subject measurements of a run: the subjects, and what each measurement
/// read (for the lock file).
pub struct State {
    subjects: Subjects,
    threads: usize,
    measures: Vec<String>,
    /// The measurements that read an oligo with LNA and score it as DNA (`upl.md` 7.2).
    lna_as_dna: BTreeMap<String, String>,
}

impl State {
    pub fn new(plan: &Plan, threads: usize) -> State {
        State {
            subjects: Subjects::default(),
            threads: threads.max(1),
            lna_as_dna: crate::thermo::lna_as_dna(plan, MEASURES),
            measures: measures(plan)
                .iter()
                .map(|m| plan.columns[m.out].name.clone())
                .collect(),
        }
    }

    /// The subjects of the bound plan ([`crate::bind::Bound::subjects`]).
    pub fn bind(&mut self, subjects: &Subjects) {
        self.subjects = subjects.clone();
    }

    /// The `backends` entry of the lock file: the model of `subject_dg` and
    /// `subject_bound`. Nothing in it depends on the run.
    pub fn lock(&self) -> Json {
        let spec = |s: Spec| {
            json!({
                "sets": s.set_ids(),
                "dna_watson_crick": format!("{:?}", s.dna),
                "rna_dna_watson_crick": format!("{:?}", s.hybrid),
                "rna_dna_mismatches": format!("{:?}", s.hybrid_mismatches),
                "bulge1": format!("{:?}", s.bulge1),
                "salt": format!("{:?}", s.salt),
                "formamide": format!("{:?}", s.formamide),
                "max_loop": s.max_loop,
            })
        };
        let mut entry = json!({
            "backend": "subject",
            "measures": self.measures,
            "program": PROGRAM,
            "version": env!("CARGO_PKG_VERSION"),
            "index": null,
            "index_verified": null,
            "parameters": {
                "dna": spec(model_spec(Target::Dna)),
                "rna": spec(model_spec(Target::Rna)),
                "hairpin": spec(Spec {salt: upl_thermo::SaltModel::SantaLucia1998, ..Spec::dna()}),
                "site": "the most stable duplex of the oligo on a subject strand (one intermolecular helix), no seed and no threshold",
                "bound_fraction": "theta = K[P]/(1+K[P]), K = exp(-(dG_site - min(dG_hairpin, 0))/RT), probe excess at `probe`",
                "wash": "bound = min(theta at hybridisation, theta at wash), the wash scored on the same site",
                "aggregate": "over the subjects of the candidate's target: fewest mismatches, lowest dG, highest bound fraction",
                "mismatches": "ungapped, the shorter of the oligo's reverse complement and the subject strand over its whole length",
            },
        });
        if !self.lna_as_dna.is_empty() {
            entry["parameters"]["lna_scored_as_dna"] = json!(self.lna_as_dna);
        }
        entry
    }

    /// Evaluates one subject measurement into its column (module documentation).
    pub fn measure(&mut self, plan: &Plan, table: &mut Table, m: &Measure) -> Result<(), RunError> {
        let name = plan.columns[m.out].name.clone();
        let function = m.function.as_str();
        let per_target = self
            .subjects
            .of
            .get(&name)
            .ok_or_else(|| runtime(format!("the subjects of `{name}` are not bound")))?;
        let seqs: &[Seq] = match arg(&m.args, "s") {
            Some(Value::Column(c)) => match table.col(*c) {
                Some(Cells::Seq(cells)) => cells.as_slice(),
                _ => {
                    return Err(runtime(format!(
                        "column `{}` is read before it is built",
                        plan.columns[*c].name
                    )))
                }
            },
            _ => return Err(runtime(format!("`{function}` has no sequence argument"))),
        };
        // Distinct (sequence, subject list) pairs: targets with equal lists share them.
        let mut lists: Vec<&[usize]> = Vec::new();
        let list_of: Vec<usize> = per_target
            .iter()
            .map(
                |ids| match lists.iter().position(|l| *l == ids.as_slice()) {
                    Some(i) => i,
                    None => {
                        lists.push(ids);
                        lists.len() - 1
                    }
                },
            )
            .collect();
        let mut index: HashMap<(&[u8], usize), usize> = HashMap::new();
        let mut keys: Vec<(&[u8], usize)> = Vec::new();
        let rows: Vec<usize> = (0..seqs.len())
            .map(|r| {
                let list = list_of.get(table.target[r]).copied().unwrap_or(usize::MAX);
                let key = (&seqs[r][..], list);
                *index.entry(key).or_insert_with(|| {
                    keys.push(key);
                    keys.len() - 1
                })
            })
            .collect();
        let subjects = &self.subjects.all;
        let ids_of = |list: usize| -> &[usize] { lists.get(list).copied().unwrap_or(&[]) };

        if function == "subject_mismatches" {
            let values: Vec<i64> = par_map(&keys, self.threads, |(s, list)| {
                let query = revcomp(s);
                let mut best = s.len();
                for id in ids_of(*list) {
                    for strand in strands(&subjects[*id]) {
                        if let Some(v) = fewest_mismatches(&query, &strand) {
                            best = best.min(v);
                        }
                    }
                }
                best as i64
            });
            table.cols[m.out] = Some(Cells::Int(rows.iter().map(|k| Some(values[*k])).collect()));
            return Ok(());
        }

        let at = conditions(arg(&m.args, "at"), function)?;
        let wash = match arg(&m.args, "wash") {
            Some(v) => Some(conditions(Some(v), function)?),
            None => None,
        };
        let rna = Model::new(model_spec(Target::Rna));
        let dna = Model::new(model_spec(Target::Dna));
        let hairpin = Model::new(Spec::dna());
        fn engines<'m>(
            model: &'m Model,
            hairpin: &'m Model,
            c: Conditions,
            name: &str,
        ) -> Result<At<'m>, RunError> {
            Ok(At {
                duplex: model.at(c).map_err(|e| runtime(format!("`{name}`: {e}")))?,
                hairpin: hairpin
                    .at(c)
                    .map_err(|e| runtime(format!("`{name}`: {e}")))?,
                cond: c,
            })
        }
        // [RNA, DNA] subjects at the hybridisation and at the wash.
        let hyb = [
            engines(&rna, &hairpin, at, &name)?,
            engines(&dna, &hairpin, at, &name)?,
        ];
        let washed = match wash {
            Some(w) => Some([
                engines(&rna, &hairpin, w, &name)?,
                engines(&dna, &hairpin, w, &name)?,
            ]),
            None => None,
        };
        let which = |t: Target| usize::from(t == Target::Dna);
        let scored: Vec<f64> = par_map(&keys, self.threads, |(s, list)| {
            if s.is_empty() || upl_thermo::encode(s).is_err() {
                return f64::NAN;
            }
            // The most stable site on every strand of every subject.
            let mut sites: Vec<(usize, Sites)> = Vec::new();
            for id in ids_of(*list) {
                let subject = &subjects[*id];
                let k = which(subject.molecule);
                let mut engines = vec![&hyb[k].duplex];
                if let Some(w) = &washed {
                    engines.push(&w[k].duplex);
                }
                let per_strand: Sites = strands(subject)
                    .iter()
                    .filter_map(|strand| scan(&engines, strand, s).map(|p| p.dg))
                    .collect();
                sites.push((k, per_strand));
            }
            if function == "subject_dg" {
                return sites
                    .iter()
                    .flat_map(|(_, per_strand)| per_strand.iter().map(|dg| dg[0]))
                    .fold(0.0, f64::min);
            }
            let mut bound = 0.0f64;
            for (k, per_strand) in &sites {
                let wash = washed.as_ref().map(|w| &w[*k]);
                let folds = Folds::of(&hyb[*k], wash, s);
                for dg in per_strand {
                    bound = bound.max(folds.theta(&hyb[*k], wash, dg));
                }
            }
            bound
        });
        table.cols[m.out] = Some(Cells::Num(rows.iter().map(|k| scored[*k]).collect()));
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::fewest_mismatches;

    #[test]
    fn mismatches_slide_the_shorter_over_the_longer() {
        assert_eq!(fewest_mismatches(b"ACGT", b"TTACGTTT"), Some(0));
        assert_eq!(fewest_mismatches(b"TTACGTTT", b"ACGT"), Some(0));
        assert_eq!(fewest_mismatches(b"ACGT", b"TTACCTTT"), Some(1));
        assert_eq!(fewest_mismatches(b"AAAA", b"CCCCCC"), Some(4));
        assert_eq!(fewest_mismatches(b"ACGT", b""), None);
        // A letter outside ACGT matches nothing, itself included.
        assert_eq!(fewest_mismatches(b"ANGT", b"ANGT"), Some(1));
    }
}
