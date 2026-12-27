//! `uprobe-upl conditions`: sweeps hybridisation conditions over a probe set and recommends
//! the conditions with the widest margin (`compiler/spec/conditions.md`). The input is read
//! as `audit` reads it; the measurements are the executor's ([`upl_exec::conditions`]).
//!
//! Exit codes: 0 a recommendation; 1 no grid point meets the criteria; 2 usage error,
//! unreadable input, an invalid grid, or a missing reference or index.

use crate::audit::{self as cli_audit, AuditArgs};
use serde_json::{json, Value};
use std::collections::{BTreeSet, HashMap};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_exec::conditions::{
    self as sweep, Abundance, Axis, Criteria, Dimers, Grid, OffTargets, Point, Settings, Stage,
    Sweep, SweepError, SweepProbe,
};
use upl_exec::offtarget::Seeds;
use upl_thermo::{Conditions, Target};

#[derive(clap::Args)]
pub struct ConditionsArgs {
    /// The probes: FASTA (`>name target=GENE`), or a TSV/CSV table with a header and a
    /// sequence column, as `audit` reads them (a design table carries the binding region)
    pub probes: PathBuf,
    /// The protocol: its binding region, oligos, target type and declared conditions
    #[arg(short, long)]
    pub protocol: Option<PathBuf>,
    /// The language of the protocol, instead of the file extension
    #[arg(long, value_parser = ["upl", "yaml"])]
    pub protocol_format: Option<String>,
    /// The reference (a key of the registry): its native index is the off-target reference,
    /// and with a protocol it places probes whose binding region is not given
    #[arg(short, long)]
    pub reference: Option<String>,
    /// A native index (`.uplidx`) as the off-target reference, instead of a registry entry
    #[arg(long, conflicts_with = "reference")]
    pub index: Option<PathBuf>,
    /// With --index: a TSV of record (transcript) and gene, with a header (`transcript_id`,
    /// then `gene_symbol`, `gene_name` or `gene_id`; else the first two columns)
    #[arg(long, requires = "index")]
    pub genes: Option<PathBuf>,
    /// The target(s) of the probes that do not name one
    #[arg(long, num_args = 1..)]
    pub target: Vec<String>,
    /// The reference registry [default: $UPL_GENOMES, ./genomes.yaml, the user's registry]
    #[arg(short, long)]
    pub genomes: Option<PathBuf>,
    /// Write conditions.txt, conditions.json, conditions.tsv, conditions_probes.tsv and
    /// conditions.html (the curves) here
    #[arg(short, long)]
    pub output: Option<PathBuf>,
    /// Output format. TSV fails lists on, off and dimer (set-wide) criteria that failed
    #[arg(long, value_parser = ["text", "json", "tsv"], default_value = "text")]
    pub format: String,
    /// The column of the sequences (as `audit`)
    #[arg(long)]
    pub seq_column: Option<String>,
    /// The column of the probe names (as `audit`)
    #[arg(long)]
    pub name_column: Option<String>,
    /// The column of the targets (as `audit`)
    #[arg(long)]
    pub target_column: Option<String>,
    /// The protocol column the given sequences are (as `audit`)
    #[arg(long = "as", value_name = "COLUMN")]
    pub as_column: Option<String>,
    /// The table column of the binding region [default: the protocol's part built from the
    /// site alone, e.g. `rc(site)`]
    #[arg(long)]
    pub binding_column: Option<String>,
    /// The probe/target duplex [default: the protocol's (experiment block, source); rna]
    #[arg(long, value_parser = ["rna", "dna"])]
    pub target_type: Option<String>,
    /// Temperatures, C: FROM:TO:STEP, a list A,B,C, or one value
    #[arg(long, default_value = "30:60:2")]
    pub temperature: String,
    /// Formamide, % (v/v)
    #[arg(long, default_value = "0:50:5")]
    pub formamide: String,
    /// Na+, mM [default: the declared conditions', else 390]
    #[arg(long)]
    pub sodium: Option<String>,
    /// Probe concentration per oligo, nM [default: the declared conditions', else 2.6]
    #[arg(long)]
    pub probe_conc: Option<String>,
    /// Mg2+, mM, fixed
    #[arg(long, default_value_t = 0.0)]
    pub magnesium: f64,
    /// Which stage the grid varies: `hyb` (the hybridisation, the wash fixed) or `wash` (the
    /// wash, the hybridisation fixed at the declared conditions)
    #[arg(long, value_parser = ["hyb", "wash"], default_value = "hyb")]
    pub sweep: String,
    /// The wash, as the fields of a UPL `conditions` declaration [default: the protocol's
    /// `wash`]: fixed while the hybridisation varies; with `--sweep wash`, the wash placed on
    /// the curves
    #[arg(long)]
    pub wash: Option<String>,
    /// Ignore the protocol's wash
    #[arg(long, conflicts_with = "wash")]
    pub no_wash: bool,
    /// The conditions to place on the curves, as UPL `conditions` fields [default: the
    /// protocol's hybridisation conditions]
    #[arg(long)]
    pub declared: Option<String>,
    /// The occupancy floor of an off-target site, %
    #[arg(long, default_value_t = 1.0)]
    pub min_bound: f64,
    /// A probe counts as bound on target at this bound fraction, %
    #[arg(long, default_value_t = 50.0)]
    pub on_bound: f64,
    /// The fraction of each target's probes that must be bound, %
    #[arg(long, default_value_t = 80.0)]
    pub on_fraction: f64,
    /// The largest off-target ratio (worst off-target gene over the on-target signal), %
    #[arg(long, default_value_t = 10.0)]
    pub max_off_ratio: f64,
    /// The largest dimer bound fraction of a pair of oligos, %
    #[arg(long, default_value_t = 10.0)]
    pub max_dimer: f64,
    /// Seeds of the off-target recall (`thermo.md` 12.4)
    #[arg(long, value_parser = ["exact", "one_mismatch"], default_value = "exact")]
    pub seed: String,
    /// The shortest seed of the recall, nt
    #[arg(long, default_value_t = 12)]
    pub seed_floor: usize,
    /// Recall every grid point at its own threshold (slower; `conditions.md` 4)
    #[arg(long)]
    pub exact_recall: bool,
    /// Off-target genes whose sites are not counted (copies accepted as harmless, e.g.
    /// unexpressed pseudogenes); a trailing `*` matches a prefix (`GAPDHP*`). Matched
    /// against the gene name and the gene key
    #[arg(long, num_args = 1..)]
    pub exempt: Vec<String>,
    /// Leave out the copies of a target: the off-target genes on which at least this share of
    /// its probes have a site with at most 2 unpaired probe bases (pseudogenes, haplotype
    /// copies), %. 0 (the default) counts them; they are reported either way (detected at 50
    /// %), with the off-target ratio without them
    #[arg(long, default_value_t = 0.0)]
    pub copies: f64,
    /// Which strands the dimer criterion pairs: the binding regions, the whole oligos
    /// (readouts and flanks included), or none
    #[arg(long, value_parser = ["binding", "whole", "none"], default_value = "binding")]
    pub dimers: String,
    /// Do not measure dimers (`--dimers none`)
    #[arg(long)]
    pub no_dimers: bool,
    /// The expression sample that weights the off-target genes by their abundance relative
    /// to the target's: the name of a protocol `sample`, or an expression table (TSV/CSV,
    /// gzip; per transcript with a `transcript_id` or `Name` column, else per gene by
    /// `gene_id`/`gene_symbol`/`gene_name`) [default: the sample of the protocol's
    /// off-target measurement]
    #[arg(long, value_name = "NAME|FILE")]
    pub sample: Option<String>,
    /// The value column of a `--sample` table [default: `tpm`, `TPM`, `value`]
    #[arg(long, requires = "sample")]
    pub sample_value: Option<String>,
    /// Ignore the protocol's sample: every off-target gene at the target's abundance
    #[arg(long, conflicts_with = "sample")]
    pub no_sample: bool,
    /// Threads
    #[arg(short, long, default_value_t = 1)]
    pub threads: usize,
    /// Build the native index the reference lacks
    #[arg(long)]
    pub build_missing: bool,
    /// Keep the cache of the parsed annotation here (placement with a protocol)
    #[arg(long)]
    pub cache_dir: Option<PathBuf>,
}

fn usage(message: impl std::fmt::Display) -> ExitCode {
    cli_audit::usage(message)
}

fn sweep_error(e: SweepError) -> ExitCode {
    eprintln!("error[{}]: {}", e.code, e.message);
    ExitCode::from(2)
}

/// Parses UPL `conditions` fields (`temperature: 42 C, sodium: 30 mM, probe: 2 nM,
/// formamide: 10 %`). A missing `probe` is NaN (the grid's is used).
pub fn parse_fields(text: &str, what: &str) -> Result<Conditions, SweepError> {
    let bad = |m: String| SweepError {
        code: sweep::BAD_WASH,
        message: format!("{what}: {m}"),
    };
    let mut c = Conditions {
        temperature_c: f64::NAN,
        monovalent_m: f64::NAN,
        magnesium_m: 0.0,
        dntp_m: 0.0,
        formamide_pct: 0.0,
        strand_m: f64::NAN,
    };
    for field in text.split(',').map(str::trim).filter(|f| !f.is_empty()) {
        let (key, value) = field
            .split_once(':')
            .ok_or_else(|| bad(format!("`{field}` is not `name: value unit`")))?;
        let value = value.trim();
        let split = value
            .find(|ch: char| !(ch.is_ascii_digit() || ch == '.' || ch == '-' || ch == 'e'))
            .unwrap_or(value.len());
        let number: f64 = value[..split]
            .trim()
            .parse()
            .map_err(|_| bad(format!("`{value}` is not a number")))?;
        let unit = value[split..].trim();
        let molar = |unit: &str| -> Result<f64, SweepError> {
            Ok(number
                * match unit {
                    "M" => 1.0,
                    "mM" => 1e-3,
                    "uM" => 1e-6,
                    "nM" => 1e-9,
                    "pM" => 1e-12,
                    _ => return Err(bad(format!("`{key}`: unit `{unit}` (M, mM, uM, nM, pM)"))),
                })
        };
        match key.trim() {
            "temperature" if unit == "C" || unit.is_empty() => c.temperature_c = number,
            "formamide" if unit == "%" || unit.is_empty() => c.formamide_pct = number,
            "sodium" => c.monovalent_m = molar(unit)?,
            "magnesium" => c.magnesium_m = molar(unit)?,
            "dntp" => c.dntp_m = molar(unit)?,
            "probe" => c.strand_m = molar(unit)?,
            k => return Err(bad(format!("unknown field or unit `{k}: {value}`"))),
        }
    }
    if c.temperature_c.is_nan() || c.monovalent_m.is_nan() {
        return Err(bad("`temperature` and `sodium` are required".into()));
    }
    Ok(c)
}

fn percent(v: f64) -> f64 {
    v / 100.0
}

/// What the gene TSV of `--genes` says: record -> gene.
fn read_genes(path: &Path) -> Result<std::collections::HashMap<String, String>, ExitCode> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| usage(format!("cannot read {}: {e}", path.display())))?;
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
    let find = |names: &[&str]| header.iter().position(|h| names.contains(h));
    let record = find(&["transcript_id", "record", "name"]).unwrap_or(0);
    let gene = find(&["gene_symbol", "gene_name"])
        .or_else(|| find(&["gene_id", "gene"]))
        .unwrap_or(1);
    Ok(lines
        .filter_map(|l| {
            let cells: Vec<&str> = l.split('\t').collect();
            let r = cells.get(record)?;
            let g = cells.get(gene).filter(|g| !g.is_empty()).unwrap_or(r);
            Some((r.to_string(), g.to_string()))
        })
        .collect())
}

/// The expression sample of the sweep and how it is named: `--sample NAME` (a protocol
/// `sample`) or `--sample FILE` (columns detected from the header), else the sample of the
/// protocol's off-target measurement (`expression:`), else the protocol's only `sample`. The
/// table is read as the executor reads a protocol's (`upl_exec::align::Expression`).
fn load_sample(
    args: &ConditionsArgs,
    info: &sweep::FromPlan,
    declared: &[upl_plan::Value],
    protocol_dir: Option<&Path>,
) -> Result<Option<(upl_exec::align::Expression, String)>, ExitCode> {
    use upl_plan::Value;
    let bad = |m: String| {
        sweep_error(SweepError {
            code: sweep::BAD_SAMPLE,
            message: m,
        })
    };
    let named = |name: &str| {
        declared.iter().find_map(|v| match v {
            Value::Record {
                name: Some(n),
                fields,
                ..
            } if n == name => Some(fields.clone()),
            _ => None,
        })
    };
    let (fields, base, shown) = match &args.sample {
        Some(text) => match named(text) {
            Some(fields) => (
                fields,
                protocol_dir,
                format!("sample `{text}` of the protocol"),
            ),
            None => {
                let path = Path::new(text);
                if !path.exists() {
                    return Err(bad(format!(
                        "--sample {text}: neither a sample of the protocol nor a file"
                    )));
                }
                let content = upl_ref::read_table_text(path)
                    .map_err(|e| bad(format!("--sample {text}: {e}")))?;
                let header: Vec<String> = content
                    .lines()
                    .find(|l| !l.starts_with('#'))
                    .unwrap_or("")
                    .split(if text.to_lowercase().contains(".csv") {
                        ','
                    } else {
                        '\t'
                    })
                    .map(|c| c.trim().trim_matches('"').to_string())
                    .collect();
                let has = |c: &str| header.iter().any(|h| h == c);
                let value = match &args.sample_value {
                    Some(v) => v.clone(),
                    None => ["tpm", "TPM", "value", "Value"]
                        .into_iter()
                        .find(|c| has(c))
                        .map(String::from)
                        .ok_or_else(|| {
                            bad(format!(
                                "--sample {text}: no `tpm` or `value` column (--sample-value); \
                                 columns: {}",
                                header.join(", ")
                            ))
                        })?,
                };
                let transcript = ["transcript_id", "Name", "transcript"]
                    .into_iter()
                    .find(|c| has(c));
                let ids: Vec<Value> = match transcript {
                    Some(c) => vec![Value::Str(c.into())],
                    None => {
                        let genes: Vec<Value> = ["gene_id", "gene_symbol", "gene_name", "gene"]
                            .into_iter()
                            .filter(|c| has(c))
                            .map(|c| Value::Str(c.into()))
                            .collect();
                        if genes.is_empty() {
                            vec![Value::Str(header.first().cloned().unwrap_or_default())]
                        } else {
                            genes
                        }
                    }
                };
                let mut fields = vec![
                    ("file".to_string(), Value::Str(text.clone())),
                    ("ids".to_string(), Value::List(ids)),
                    ("value".to_string(), Value::Str(value)),
                ];
                if transcript.is_some() {
                    fields.push(("level".into(), Value::Word("transcripts".into())));
                }
                (fields, None, format!("file {text}"))
            }
        },
        None => match &info.sample {
            Some((name, fields)) => (
                fields.clone(),
                protocol_dir,
                format!("sample `{name}` of the protocol"),
            ),
            // The protocol's only `sample`, read by a count measurement or by none.
            None => match declared {
                [Value::Record {
                    name: Some(name),
                    fields,
                    ..
                }] => (
                    fields.clone(),
                    protocol_dir,
                    format!("sample `{name}` of the protocol"),
                ),
                _ => return Ok(None),
            },
        },
    };
    let table = upl_exec::align::Expression::load(&fields, base)
        .map_err(|e| bad(format!("{shown}: {}", e.message)))?;
    let level = if table.per_transcript() {
        "transcripts"
    } else {
        "genes"
    };
    let shown = format!("{shown} ({level}, {} identifiers)", table.identifiers());
    Ok(Some((table, shown)))
}

pub fn run(args: &ConditionsArgs) -> Result<ExitCode, ExitCode> {
    let started = std::time::Instant::now();
    let input = cli_audit::read_input(&args.probes)?;
    let located = upl_ref::registry::locate(args.genomes.as_deref());
    let genomes: Option<&Path> = located.as_ref().map(|l| l.path.as_path());
    let audit_args = AuditArgs {
        probes: args.probes.clone(),
        protocol: args.protocol.clone(),
        protocol_format: args.protocol_format.clone(),
        reference: args.reference.clone(),
        target: args.target.clone(),
        genomes: args.genomes.clone(),
        output: args.output.clone(),
        format: "text".into(),
        seq_column: args.seq_column.clone(),
        name_column: args.name_column.clone(),
        target_column: args.target_column.clone(),
        as_column: args.as_column.clone(),
        conditions: upl_exec::audit::DEFAULT_CONDITIONS.into(),
        show_protocol: false,
        strict: false,
        backend: "native".into(),
        threads: args.threads,
        build_missing: args.build_missing,
        cache_dir: args.cache_dir.clone(),
    };
    let mut notes: Vec<(&'static str, String)> = Vec::new();
    // The protocol, when given.
    let front = crate::FrontArgs {
        format: args.protocol_format.clone(),
        ..crate::FrontArgs::default()
    };
    let mut info = sweep::FromPlan::default();
    let mut protocol_name: Option<String> = None;
    let mut plan_and_source = None;
    let mut protocol_samples: Vec<upl_plan::Value> = Vec::new();
    let mut protocol_dir: Option<PathBuf> = None;
    let (mut emitted, mut parts): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    if let Some(path) = &args.protocol {
        let source = crate::load(path, &front, Some("upl"), genomes)?;
        let Some(protocol) = source.protocol() else {
            crate::report_unusable(&source, &front);
            return Err(ExitCode::from(2));
        };
        crate::report_front(&source, &front);
        let mut plan =
            upl_plan::compile(protocol, Some(&["cse", "finalize", "batch"])).map_err(usage)?;
        crate::design_note(&plan, "conditions");
        crate::complex_note(&plan);
        crate::lna_note(&plan);
        crate::strands_note(protocol);
        if let Some(r) = &args.reference {
            plan.reference = Some(r.clone());
            plan.reference_files = None;
        }
        info = sweep::from_plan(&plan, &upl_plan::declared_conditions(protocol));
        // The sweep places the probes on the transcripts as RNA (or on the genome as DNA).
        // First-strand cDNA is neither: refuse rather than report RNA numbers for it.
        if protocol.cdna.is_some() || info.cdna {
            return Err(usage(
                "`conditions` is not yet supported for cDNA targets: the protocol states \
                 `target cdna`, and the sweep models probes on RNA transcripts or on genomic \
                 DNA only. The thermodynamic measurements of `run` (`duplex_dg`, \
                 `bound_fraction`, `offtarget_*`, `subject_*`) do model first-strand cDNA",
            ));
        }
        protocol_samples = upl_plan::declared_samples(protocol);
        protocol_dir = path.parent().map(Path::to_path_buf);
        emitted = info.oligos.clone();
        parts = plan
            .columns
            .iter()
            .filter(|c| matches!(c.origin, upl_plan::Origin::Part | upl_plan::Origin::Oligo))
            .flat_map(|c| std::iter::once(c.name.clone()).chain(c.aliases.iter().cloned()))
            .filter(|n| !emitted.contains(n))
            .collect();
        protocol_name = Some(plan.protocol.clone());
        plan_and_source = Some((plan, source));
    }
    let given = cli_audit::probes(&input, &audit_args, &emitted, &parts)?;
    if given.is_empty() {
        return Err(usage(format!("{}: no probes", args.probes.display())));
    }
    // The binding region of each probe: a given column, else placed by the audit, else the
    // whole sequence.
    let binding_name = args.binding_column.clone().or(info.binding.clone());
    let clean = |s: &str| -> Vec<u8> {
        s.chars()
            .filter(|c| !c.is_whitespace())
            .map(|c| match c.to_ascii_uppercase() {
                'U' => b'T',
                c => c as u8,
            })
            .collect()
    };
    let column_of = |p: &upl_exec::audit::Probe, name: &str| -> Option<String> {
        if p.column.as_deref() == Some(name) {
            return Some(p.seq.clone());
        }
        p.parts
            .iter()
            .find(|(c, _)| c == name)
            .map(|(_, s)| s.clone())
    };
    // A table column outside the protocol (`--binding-column` without a protocol).
    let table_column = |row: usize, name: &str| -> Option<String> {
        let at = input.header.iter().position(|h| h == name)?;
        input.rows.get(row)?.get(at).cloned()
    };
    let mut bindings: Vec<Option<String>> = given
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let given = binding_name
                .as_deref()
                .and_then(|b| column_of(p, b).or_else(|| table_column(i, b)));
            // An smFISH-like protocol: the given oligo is the binding region.
            let own = info.oligo_is_binding
                && args.binding_column.is_none()
                && p.column
                    .as_ref()
                    .is_none_or(|c| info.oligos.first() == Some(c));
            given.or_else(|| own.then(|| p.seq.clone()))
        })
        .collect();
    let missing = bindings.iter().filter(|b| b.is_none()).count();
    let can_place = plan_and_source
        .as_ref()
        .is_some_and(|(plan, _)| plan.reference.as_deref().is_some_and(|r| r != "none"));
    if missing > 0 && binding_name.is_some() && can_place {
        let (plan, source) = plan_and_source.as_ref().expect("can_place");
        eprintln!(
            "placing {missing} probe(s) with the protocol to find their binding region \
             (`{}`)",
            binding_name.as_deref().unwrap_or("")
        );
        let report = cli_audit::execute(
            &audit_args,
            source,
            plan,
            &given,
            &upl_exec::audit::Settings::default(),
            genomes,
            upl_align::Backend::Native,
        )?;
        let b = binding_name.as_deref().unwrap_or("");
        for (slot, r) in bindings.iter_mut().zip(&report.probes) {
            if slot.is_none() && r.placement.measured {
                *slot = r
                    .sequences
                    .iter()
                    .find(|(c, _)| c == b)
                    .map(|(_, s)| s.clone());
            }
        }
    }
    let whole = bindings.iter().filter(|b| b.is_none()).count();
    if whole > 0 {
        notes.push((
            sweep::WHOLE_SEQUENCE,
            format!(
                "{whole} of {} probe(s): the binding region is the whole given sequence ({})",
                given.len(),
                match &binding_name {
                    Some(b) => format!("no `{b}` column and not placed"),
                    None => "no binding column (--binding-column, or a protocol)".into(),
                }
            ),
        ));
    }
    let probes: Vec<SweepProbe> = given
        .iter()
        .zip(&bindings)
        .map(|(p, b)| SweepProbe {
            name: p.name.clone(),
            target: p
                .targets
                .first()
                .cloned()
                .or_else(|| args.target.first().cloned())
                .unwrap_or_default(),
            binding: clean(b.as_deref().unwrap_or(&p.seq)),
            oligo: clean(&p.seq),
        })
        .collect();

    // Target type, declared conditions, wash.
    let target = match args.target_type.as_deref() {
        Some("dna") => Target::Dna,
        Some(_) => Target::Rna,
        None => info.target.unwrap_or(Target::Rna),
    };
    let hyb = match &args.declared {
        Some(text) => Some(parse_fields(text, "--declared").map_err(sweep_error)?),
        None => info.hyb,
    };
    let hyb_from = match &args.declared {
        Some(_) => Some("--declared".to_string()),
        None => info.hyb_from.clone(),
    };
    let wash = if args.no_wash {
        None
    } else {
        match &args.wash {
            Some(text) => Some(parse_fields(text, "--wash").map_err(sweep_error)?),
            None => info.wash,
        }
    };
    let wash_from = match &args.wash {
        Some(_) => Some("--wash".to_string()),
        None => Some("measurement".to_string()),
    };
    // The varying stage's declared conditions (on the curves) and the fixed stage.
    let stage = if args.sweep == "wash" {
        Stage::Wash
    } else {
        Stage::Hybridisation
    };
    let (mut declared, declared_from, mut fixed) = match stage {
        Stage::Hybridisation => (hyb, hyb_from, wash),
        Stage::Wash => (wash, wash.and(wash_from), hyb),
    };
    if stage == Stage::Wash && fixed.is_none() {
        return Err(sweep_error(SweepError {
            code: sweep::BAD_MODE,
            message: "--sweep wash holds the hybridisation fixed: give it (--declared, or a \
                      protocol with hybridisation conditions)"
                .into(),
        }));
    }
    // The grid.
    let axis = |text: &str, a: Axis| sweep::parse_axis(text, a).map_err(sweep_error);
    let default_of = |c: &[Option<&Conditions>], a: Axis, fallback: f64| -> String {
        c.iter()
            .flatten()
            .map(|c| sweep::axis_value(c, a))
            .find(|v: &f64| v.is_finite())
            .unwrap_or(fallback)
            .to_string()
    };
    // The probe concentration is the hybridisation's in both stages.
    let probe_from = [hyb.as_ref()];
    let grid = Grid {
        temperature: axis(&args.temperature, Axis::Temperature)?,
        formamide: axis(&args.formamide, Axis::Formamide)?,
        sodium: axis(
            &args.sodium.clone().unwrap_or_else(|| {
                default_of(&[declared.as_ref(), hyb.as_ref()], Axis::Sodium, 390.0)
            }),
            Axis::Sodium,
        )?,
        probe: axis(
            &args
                .probe_conc
                .clone()
                .unwrap_or_else(|| default_of(&probe_from, Axis::Probe, 2.6)),
            Axis::Probe,
        )?,
        magnesium_m: args.magnesium * 1e-3,
        dntp_m: 0.0,
    };
    grid.check().map_err(sweep_error)?;
    // A declaration without a probe concentration takes the grid's first.
    let fill = |c: &mut Conditions| {
        if c.strand_m.is_nan() {
            c.strand_m = grid.probe[0] * 1e-9;
        }
    };
    if let Some(c) = declared.as_mut() {
        fill(c);
    }
    if let Some(c) = fixed.as_mut() {
        fill(c);
    }
    let settings = Settings {
        dna_salt: if plan_and_source.as_ref().is_some_and(|(p, _)| p.legacy_salt) {
            upl_thermo::SaltModel::SantaLucia1998
        } else {
            upl_thermo::SaltModel::Auto
        },
        target,
        stage,
        fixed,
        min_bound: percent(args.min_bound),
        seeds: match args.seed.as_str() {
            "one_mismatch" => Seeds::one_mismatch(args.seed_floor),
            _ => Seeds::exact(args.seed_floor),
        },
        criteria: Criteria {
            on_bound: percent(args.on_bound),
            on_fraction: percent(args.on_fraction),
            max_off_ratio: percent(args.max_off_ratio),
            max_dimer: percent(args.max_dimer),
        },
        dimers: match (args.no_dimers, args.dimers.as_str()) {
            (true, _) | (_, "none") => Dimers::None,
            (_, "whole") => Dimers::Whole,
            _ => Dimers::Binding,
        },
        copies: (args.copies > 0.0).then(|| percent(args.copies)),
        threads: args.threads,
        exact_recall: args.exact_recall,
    };
    if !(settings.min_bound > 0.0 && settings.min_bound < 1.0) {
        return Err(sweep_error(SweepError {
            code: sweep::BAD_CRITERION,
            message: format!("--min-bound: {} % is outside (0, 100 %)", args.min_bound),
        }));
    }

    // The off-target reference.
    let genome = target == Target::Dna;
    let (native, genes_table, genes_tsv, reference_text) = if let Some(path) = &args.index {
        let native = upl_align::native::Native::open(path)
            .map_err(|e| usage(format!("{}: {}", path.display(), e.message)))?;
        let map = match &args.genes {
            Some(g) => Some(read_genes(g)?),
            None => None,
        };
        (Some(native), None, map, Some(path.display().to_string()))
    } else if let Some(name) = args
        .reference
        .clone()
        .or_else(|| {
            plan_and_source
                .as_ref()
                .and_then(|(p, _)| p.reference.clone())
        })
        .filter(|r| r != "none")
    {
        let registry_path = genomes.ok_or_else(|| {
            usage(format!(
                "reference `{name}`: no registry ({})",
                upl_ref::registry::searched()
            ))
        })?;
        let registry = upl_ref::Registry::load(registry_path)
            .map_err(|e| usage(format!("{}: {e}", registry_path.display())))?;
        let entry = registry.resolve(&name).map_err(usage)?;
        let reference =
            upl_align::index::Reference::from_entry(entry).map_err(|e| usage(e.message))?;
        let kind = if genome {
            upl_align::index::Kind::NativeGenome
        } else {
            upl_align::index::Kind::NativeTranscript
        };
        let path = reference.path(kind);
        if !path.exists() {
            if args.build_missing {
                upl_align::index::build(
                    &reference,
                    kind,
                    &upl_align::tools::Tools::from_env(),
                    args.threads,
                )
                .map_err(|e| usage(e.message))?;
            } else {
                return Err(usage(format!(
                    "reference `{name}` has no native {} index ({}): --build-missing builds it",
                    if genome { "genome" } else { "transcriptome" },
                    path.display()
                )));
            }
        }
        let native = upl_align::native::Native::open(&path)
            .map_err(|e| usage(format!("{}: {}", path.display(), e.message)))?;
        let table = match (&reference.gtf, genome) {
            (Some(gtf), false) => {
                Some(upl_align::gtf::GeneTable::read(gtf).map_err(|e| usage(e.message))?)
            }
            _ => None,
        };
        (
            Some(native),
            table,
            None,
            Some(format!("{name} ({})", path.display())),
        )
    } else {
        (None, None, None, None)
    };
    let index = native.as_ref().map(|n| n.index());
    let gene_of = |r: u32| -> String {
        let Some(index) = index else {
            return String::new();
        };
        let name = index.record_name(r);
        if let Some(t) = &genes_table {
            return t.gene_of(&name).to_string();
        }
        if let Some(m) = &genes_tsv {
            if let Some(g) = m.get(name.as_ref()) {
                return g.clone();
            }
        }
        name.into_owned()
    };
    // A `transcript` target of the protocol counts as its stated gene (`upl.md` 5): the
    // table names the target, the annotation and the sample know the gene.
    let target_gene: HashMap<String, String> = plan_and_source
        .as_ref()
        .map(|(plan, _)| {
            plan.targets
                .iter()
                .filter(|t| t.gene.is_some())
                .map(|t| (t.name.clone(), t.gene_name().to_string()))
                .collect()
        })
        .unwrap_or_default();
    let own_keys = |t: &str| -> BTreeSet<String> {
        let t = target_gene.get(t).map_or(t, String::as_str);
        match &genes_table {
            Some(table) => table.target_keys(t),
            None => [t.to_string()].into_iter().collect(),
        }
    };
    let exempt = |key: &str| -> bool {
        let label = genes_table.as_ref().map(|t| t.label(key));
        args.exempt.iter().any(|pattern| {
            let hit = |name: &str| match pattern.strip_suffix('*') {
                Some(prefix) => name.starts_with(prefix),
                None => name == pattern,
            };
            hit(key) || label.as_deref().is_some_and(hit)
        })
    };
    // The expression sample (`conditions.md` 3.1).
    let sample = if args.no_sample || index.is_none() {
        None
    } else {
        load_sample(args, &info, &protocol_samples, protocol_dir.as_deref())?
    };
    let record_value = |r: u32| -> Option<f64> {
        let (e, index) = (&sample.as_ref()?.0, index?);
        let name = index.record_name(r);
        let id = match &genes_table {
            Some(t) => t.transcript_id(&name),
            None => name.into_owned(),
        };
        e.transcript_value(&id)
    };
    let gene_value = |key: &str| -> Option<f64> {
        let e = &sample.as_ref()?.0;
        let name = genes_table
            .as_ref()
            .and_then(|t| t.names.get(key).cloned().flatten());
        e.value(key, name.as_deref())
    };
    // A target's abundance: its gene keys' values (per transcript: summed over their
    // transcripts); `None` when the sample lists none of them.
    let target_value = |t: &str| -> Option<f64> {
        let t = target_gene.get(t).map_or(t, String::as_str);
        let e = &sample.as_ref()?.0;
        let values: Vec<f64> = match (&genes_table, &genes_tsv) {
            (Some(table), _) => {
                let keys: Vec<String> = table
                    .target_keys(t)
                    .into_iter()
                    .filter(|k| table.names.contains_key(k))
                    .collect();
                if e.per_transcript() {
                    keys.iter()
                        .flat_map(|k| table.gene_transcripts(k))
                        .filter_map(|id| e.transcript_value(id))
                        .collect()
                } else {
                    keys.iter().filter_map(|k| gene_value(k)).collect()
                }
            }
            (None, Some(map)) if e.per_transcript() => {
                let mut ids: Vec<&String> = map
                    .iter()
                    .filter(|(_, g)| g.as_str() == t)
                    .map(|(r, _)| r)
                    .collect();
                ids.sort();
                ids.iter().filter_map(|id| e.transcript_value(id)).collect()
            }
            _ if e.per_transcript() => Vec::new(),
            _ => gene_value(t).into_iter().collect(),
        };
        (!values.is_empty()).then(|| values.iter().sum())
    };
    let off = index.map(|index| OffTargets {
        index,
        genome,
        gene_of: &gene_of,
        own_keys: &own_keys,
        exempt: &exempt,
        abundance: sample.as_ref().map(|(e, _)| Abundance {
            transcripts: e.per_transcript(),
            record: &record_value,
            gene: &gene_value,
            target: &target_value,
        }),
    });
    if off.is_some() && probes.iter().any(|p| p.target.is_empty()) {
        notes.push((
            sweep::NO_OFFTARGET,
            "probes without a target: every site they bind counts as off-target (--target, a \
             target column, or `target=` in the FASTA header)"
                .into(),
        ));
    }
    let mut result =
        sweep::sweep(&probes, &grid, declared, &settings, off.as_ref()).map_err(sweep_error)?;
    // Gene keys as the annotation names them (`GAPDH` for `ENSG...`).
    if let Some(table) = &genes_table {
        for (_, genes) in result.copies.iter_mut() {
            for g in genes.iter_mut() {
                *g = table.label(g);
            }
        }
        let points = result.points.iter_mut().chain(result.declared.iter_mut());
        for t in points.flat_map(|p| p.targets.iter_mut()) {
            for g in [
                t.off_worst_gene.as_mut(),
                t.off_worst_gene_no_copies.as_mut(),
            ]
            .into_iter()
            .flatten()
            {
                *g = table.label(g);
            }
        }
    }
    let mut all_notes = notes;
    all_notes.append(&mut result.notes);
    result.notes = all_notes;
    let what = Described {
        probes_file: args.probes.display().to_string(),
        protocol: protocol_name,
        reference: reference_text,
        target,
        declared_from,
        settings: settings.clone(),
        exempt: args.exempt.clone(),
        sample: sample.as_ref().map(|(_, shown)| shown.clone()),
    };
    let text = render_text(&result, &probes, &what);
    let json = render_json(&result, &probes, &what);
    let tsv = render_tsv(&result, settings.criteria);
    if let Some(dir) = &args.output {
        std::fs::create_dir_all(dir)
            .map_err(|e| usage(format!("cannot create {}: {e}", dir.display())))?;
        let write = |name: &str, content: &str| -> Result<(), ExitCode> {
            let path = dir.join(name);
            std::fs::write(&path, content).map_err(|e| {
                eprintln!("error: cannot write {}: {e}", path.display());
                ExitCode::from(2)
            })?;
            eprintln!("wrote {}", path.display());
            Ok(())
        };
        write("conditions.txt", &text)?;
        write("conditions.json", &format!("{json:#}\n"))?;
        write("conditions.tsv", &tsv)?;
        write(
            "conditions_probes.tsv",
            &render_probes_tsv(&result, &probes),
        )?;
        write("conditions.html", &render_html(&result, &what))?;
    }
    match args.format.as_str() {
        "json" => println!("{json:#}"),
        "tsv" => print!("{tsv}"),
        _ => print!("{text}"),
    }
    if let Some(r) = &result.recall {
        eprintln!(
            "recall: {:.1} s ({} probes, {} temperature/salt keys); sweep {:.1} s; total {:.1} s",
            r.seconds,
            r.probes,
            r.energy_keys,
            result.seconds,
            started.elapsed().as_secs_f64()
        );
    }
    Ok(ExitCode::from(u8::from(result.recommended.is_none())))
}

// ---------------------------------------------------------------------------------------------
// Rendering

struct Described {
    probes_file: String,
    protocol: Option<String>,
    reference: Option<String>,
    target: Target,
    declared_from: Option<String>,
    settings: Settings,
    exempt: Vec<String>,
    /// The expression sample, described; `None`: equal abundance.
    sample: Option<String>,
}

fn stage_name(stage: Stage) -> &'static str {
    match stage {
        Stage::Hybridisation => "hybridisation",
        Stage::Wash => "wash",
    }
}

fn dimers_name(d: Dimers) -> &'static str {
    match d {
        Dimers::None => "none",
        Dimers::Binding => "binding",
        Dimers::Whole => "whole",
    }
}

/// A margin of `r` C-equivalents per axis of several values, in the axis' units.
fn margin_text(r: f64, grid: &Grid) -> String {
    let parts: Vec<String> = Axis::ALL
        .iter()
        .filter(|a| grid.values(**a).len() > 1)
        .map(|a| match a {
            Axis::Temperature => format!("+/-{} C", num(a.extent(r), 1)),
            Axis::Formamide => format!("+/-{} % formamide", num(a.extent(r), 1)),
            Axis::Sodium => format!("x/{} Na+", num(a.extent(r), 2)),
            Axis::Probe => format!("x/{} probe", num(a.extent(r), 2)),
        })
        .collect();
    format!(
        "{} C-equivalents ({})",
        num(r, 2),
        if parts.is_empty() {
            "no axis varies".into()
        } else {
            parts.join(", ")
        }
    )
}

/// What the scale of the margin is (`conditions.md` 5).
const MARGIN_RULE: &str = "margin: the distance to the nearest infeasible grid cell or the \
grid's edge in C-equivalents (1 C; 0.4 C per % formamide; 11 C per tenfold Na+; 3 C per \
tenfold probe); recommended: among the margins within the grid's resolution (half its widest \
step) of the largest, the point nearest the declared conditions, else the middle";

/// What the off-target recall shares (`conditions.md` 4).
const RECALL_NOTE: &str = "one recall per temperature and Na+ at the loosest threshold of their \
points (a lower bound of each point's own recall); the declared conditions at their own; \
--exact-recall recalls every point at its own";

/// A number for text: up to `d` decimals, trailing zeros dropped.
fn num(v: f64, d: usize) -> String {
    if v.is_nan() {
        return "-".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let s = format!("{v:.d$}");
    let s = if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    if s == "-0" {
        "0".into()
    } else {
        s
    }
}

fn pct(v: f64) -> String {
    if v.is_nan() {
        "-".into()
    } else {
        format!("{} %", num(v * 100.0, 1))
    }
}

/// A JSON number, `null` when not finite; rounded to 9 significant digits for stable output.
fn jnum(v: f64) -> Value {
    if v.is_finite() {
        let r: f64 = format!("{v:.9e}").parse().unwrap_or(v);
        json!(r)
    } else {
        Value::Null
    }
}

fn conditions_text(c: &Conditions) -> String {
    format!(
        "{} C, {} % formamide, {} mM Na+, {} nM probe",
        num(c.temperature_c, 2),
        num(c.formamide_pct, 2),
        num(c.monovalent_m * 1e3, 3),
        num(c.strand_m * 1e9, 4)
    )
}

fn axis_text(grid: &Grid, a: Axis) -> String {
    let v = grid.values(a);
    if v.len() == 1 {
        return format!("{} {}", num(v[0], 4), a.unit());
    }
    format!(
        "{}..{} {} ({} values)",
        num(v[0], 4),
        num(v[v.len() - 1], 4),
        a.unit(),
        v.len()
    )
}

fn criteria_text(s: &Settings, off: bool, exempt: &[String]) -> String {
    let c = s.criteria;
    let mut out = format!(
        "on-target: at least {} of each target's probes bound at {} or more",
        pct(c.on_fraction),
        pct(c.on_bound)
    );
    if off {
        let _ = write!(
            out,
            "; off-target: the worst off-target gene holds at most {} of the on-target signal \
             (sites bound at {} or more)",
            pct(c.max_off_ratio),
            pct(s.min_bound)
        );
        if !exempt.is_empty() {
            let _ = write!(out, ", not counting {}", exempt.join(", "));
        }
        if s.copies.is_some() {
            let _ = write!(out, ", not counting the copies of the target");
        }
    }
    match s.dimers {
        Dimers::None => {}
        d => {
            let _ = write!(
                out,
                "; dimers: no pair of {} bound above {}",
                if d == Dimers::Binding {
                    "binding regions"
                } else {
                    "whole oligos"
                },
                pct(c.max_dimer)
            );
        }
    }
    out
}

const CAVEAT: &str = "Model-based (nearest-neighbour two-state model, no target structure or \
accessibility): the thresholds are uncalibrated defaults. Use the range to plan a pilot \
experiment; it does not replace one.";

fn point_lines(out: &mut String, p: &Point, indent: &str, weighted: bool) {
    for t in &p.targets {
        let name = if t.target.is_empty() {
            "(no target)"
        } else {
            &t.target
        };
        let _ = write!(
            out,
            "{indent}{name}: {} probes, on-target median {}, {} bound",
            t.probes,
            pct(t.on_median),
            pct(t.on_fraction)
        );
        if !t.off_ratio.is_nan() {
            let _ = write!(
                out,
                "; off-target ratio {} (worst {}{}: {} probes per {}; signal {})",
                pct(t.off_ratio),
                t.off_worst_gene.as_deref().unwrap_or("-"),
                if t.off_worst_copy { " [copy]" } else { "" },
                num(t.off_worst, 2),
                if weighted {
                    "target molecule"
                } else {
                    "molecule"
                },
                num(t.signal, 1)
            );
            if t.off_ratio_copies != t.off_ratio_no_copies {
                let _ = write!(
                    out,
                    "; with copies {}, without {} (worst {})",
                    pct(t.off_ratio_copies),
                    pct(t.off_ratio_no_copies),
                    t.off_worst_gene_no_copies.as_deref().unwrap_or("-")
                );
            }
        }
        if !t.fails.is_empty() {
            let _ = write!(out, "; fails: {}", t.fails.join(", "));
        }
        out.push('\n');
    }
    let _ = writeln!(
        out,
        "{indent}dimers: largest {}, {} pair(s) at 1 % or more",
        pct(p.dimer_max),
        p.dimer_pairs
    );
}

fn render_text(s: &Sweep, probes: &[SweepProbe], what: &Described) -> String {
    let mut out = String::new();
    let _ = writeln!(
        out,
        "uprobe-upl conditions: {} probe(s) of {}, {} target(s), {} targets{}",
        probes.len(),
        what.probes_file,
        s.targets.len(),
        match what.target {
            Target::Rna => "RNA",
            Target::Dna => "DNA",
        },
        what.protocol
            .as_ref()
            .map(|p| format!(", protocol `{p}`"))
            .unwrap_or_default()
    );
    let g = &s.grid;
    let _ = writeln!(
        out,
        "grid: temperature {} x formamide {} x sodium {} x probe {} = {} points",
        axis_text(g, Axis::Temperature),
        axis_text(g, Axis::Formamide),
        axis_text(g, Axis::Sodium),
        axis_text(g, Axis::Probe),
        g.len()
    );
    let weighted = s.abundance.iter().any(|(_, x)| x.is_some_and(|x| x > 0.0));
    let st = what.settings.stage;
    let _ = writeln!(
        out,
        "varies: the {}{}",
        stage_name(st),
        match (st, &what.settings.fixed) {
            (Stage::Hybridisation, Some(w)) => format!("; wash fixed: {}", conditions_text(w)),
            (Stage::Hybridisation, None) => "; no wash".into(),
            (Stage::Wash, Some(h)) => format!("; hybridisation fixed: {}", conditions_text(h)),
            (Stage::Wash, None) => String::new(),
        }
    );
    match (&what.reference, &s.recall) {
        (Some(r), Some(stats)) => {
            let _ = writeln!(
                out,
                "off-targets: {r}; recall of {} probe(s), {} truncated by the seed floor; {}",
                stats.probes,
                stats.truncated,
                match (st, what.settings.exact_recall) {
                    (Stage::Wash, _) => "one recall at the fixed hybridisation, scored at \
                                         every wash"
                        .to_string(),
                    (_, true) => "every point recalled at its own threshold".to_string(),
                    _ => RECALL_NOTE.to_string(),
                }
            );
            match &what.sample {
                Some(sample) => {
                    let values: Vec<String> = s
                        .abundance
                        .iter()
                        .map(|(t, x)| {
                            format!("{t} {}", x.map_or("not listed".into(), |x| num(x, 3)))
                        })
                        .collect();
                    let _ = writeln!(
                        out,
                        "abundance: {sample}; off-target genes weighted by their value over \
                         the target's ({})",
                        values.join(", ")
                    );
                }
                None => {
                    let _ = writeln!(
                        out,
                        "abundance: no sample: every off-target gene counts as abundant as the \
                         target (--sample weights them)"
                    );
                }
            }
        }
        _ => {
            let _ = writeln!(out, "off-targets: not measured (no reference)");
        }
    }
    for (t, genes) in &s.copies {
        let _ = writeln!(
            out,
            "copies of {t} ({}): {}",
            if what.settings.copies.is_some() {
                "not counted; --copies"
            } else {
                "counted; --copies leaves them out"
            },
            genes.join(", ")
        );
    }
    let _ = writeln!(
        out,
        "criteria (uncalibrated defaults): {}",
        criteria_text(&what.settings, s.recall.is_some(), &what.exempt)
    );
    out.push('\n');
    match &s.recommended {
        Some(r) => {
            let p = &s.points[r.point];
            let _ = writeln!(
                out,
                "recommended: {} (margin {}{}; {} of {} points feasible{})",
                conditions_text(&p.conditions),
                margin_text(r.radius, &s.grid),
                if r.widest > r.radius + 1e-9 {
                    format!(
                        "; the largest, {}, is within the resolution {}",
                        num(r.widest, 2),
                        num(r.resolution, 2)
                    )
                } else {
                    String::new()
                },
                r.feasible_points,
                s.points.len(),
                if what.settings.copies.is_none() && !s.copies.is_empty() {
                    format!(", {} without the copies", r.feasible_points_no_copies)
                } else {
                    String::new()
                }
            );
            let room: Vec<String> = r
                .room
                .iter()
                .map(|(a, d)| match a {
                    Axis::Sodium | Axis::Probe => {
                        format!("{} x/{}", a.name(), num(a.extent(*d), 2))
                    }
                    _ => format!("{} +/-{} {}", a.name(), num(a.extent(*d), 1), a.unit()),
                })
                .collect();
            if !room.is_empty() {
                let _ = writeln!(out, "  room along each axis alone: {}", room.join(", "));
            }
            for range in &r.ranges {
                let _ = writeln!(
                    out,
                    "  {} range at the other recommended values: {}..{} {}{}",
                    range.axis.name(),
                    num(range.low, 4),
                    num(range.high, 4),
                    range.axis.unit(),
                    if range.at_low_edge || range.at_high_edge {
                        " (reaches the grid edge)"
                    } else {
                        ""
                    }
                );
            }
            point_lines(&mut out, p, "  ", weighted);
        }
        None => {
            let _ = writeln!(out, "recommended: none (no grid point meets the criteria)");
        }
    }
    if let Some(d) = &s.declared {
        let _ = writeln!(
            out,
            "declared{}: {}: {}{}",
            what.declared_from
                .as_ref()
                .map(|f| format!(" ({f})"))
                .unwrap_or_default(),
            conditions_text(&d.conditions),
            if d.feasible {
                "meets the criteria"
            } else {
                "does not meet the criteria"
            },
            match s.declared_in_ranges {
                Some(true) => ", inside the recommended ranges",
                Some(false) => ", outside the recommended ranges",
                None => "",
            }
        );
        point_lines(&mut out, d, "  ", weighted);
    }
    if !s.notes.is_empty() {
        out.push('\n');
        for (code, m) in &s.notes {
            let _ = writeln!(out, "note[{code}]: {m}");
        }
    }
    out.push('\n');
    let _ = writeln!(out, "{MARGIN_RULE}.");
    let _ = writeln!(out, "{CAVEAT}");
    out
}

fn conditions_json(c: &Conditions) -> Value {
    json!({
        "temperature_c": jnum(c.temperature_c),
        "formamide_pct": jnum(c.formamide_pct),
        "sodium_mm": jnum(c.monovalent_m * 1e3),
        "probe_nm": jnum(c.strand_m * 1e9),
        "magnesium_mm": jnum(c.magnesium_m * 1e3),
    })
}

fn point_json(p: &Point) -> Value {
    json!({
        "conditions": conditions_json(&p.conditions),
        "feasible": p.feasible,
        "radius": p.radius.map(jnum),
        "feasible_no_copies": p.feasible_no_copies,
        "dimer_max": jnum(p.dimer_max),
        "dimer_pairs": p.dimer_pairs,
        "targets": p.targets.iter().map(|t| json!({
            "target": t.target,
            "probes": t.probes,
            "on_median": jnum(t.on_median),
            "on_fraction": jnum(t.on_fraction),
            "signal": jnum(t.signal),
            "off_load": jnum(t.off_load),
            "off_worst": jnum(t.off_worst),
            "off_worst_gene": t.off_worst_gene,
            "off_worst_copy": t.off_worst_copy,
            "off_ratio": jnum(t.off_ratio),
            "off_ratio_copies": jnum(t.off_ratio_copies),
            "off_ratio_no_copies": jnum(t.off_ratio_no_copies),
            "off_worst_gene_no_copies": t.off_worst_gene_no_copies,
            "fails": t.fails,
        })).collect::<Vec<_>>(),
    })
}

fn probes_json(p: &Point, probes: &[SweepProbe]) -> Value {
    Value::Array(
        p.probes
            .iter()
            .zip(probes)
            .map(|(m, q)| {
                json!({
                    "name": q.name, "target": q.target,
                    "on": jnum(m.on), "off_load": jnum(m.off_load), "off_max": jnum(m.off_max),
                    "dimer_max": jnum(m.dimer_max), "hairpin_dg": jnum(m.hairpin_dg),
                })
            })
            .collect(),
    )
}

fn render_json(s: &Sweep, probes: &[SweepProbe], what: &Described) -> Value {
    let c = what.settings.criteria;
    let salts = |mg| {
        let dna = upl_thermo::Spec {
            salt: what.settings.dna_salt,
            ..upl_thermo::Spec::dna()
        }
        .duplex_salt(mg);
        let target = if what.target == Target::Dna {
            dna
        } else {
            upl_thermo::SaltModel::SantaLucia1998
        };
        json!({"target": format!("{target:?}"), "off_target": "SantaLucia1998", "dimer": format!("{dna:?}"), "hairpin": "SantaLucia1998"})
    };
    json!({
        "salt_model": {"grid": salts(s.grid.magnesium_m), "fixed": what.settings.fixed.map(|c| salts(c.magnesium_m))},
        "conditions_version": 2,
        "probes_file": what.probes_file,
        "protocol": what.protocol,
        "reference": what.reference,
        "target_type": match what.target { Target::Rna => "rna", Target::Dna => "dna" },
        "probes": probes.len(),
        "targets": s.targets,
        "copies": s.copies.iter().map(|(t, g)| json!({"target": t, "genes": g})).collect::<Vec<_>>(),
        "copies_counted": what.settings.copies.is_none(),
        "stage": stage_name(what.settings.stage),
        "sample": what.sample,
        "abundance": s.abundance.iter().map(|(t, x)| json!({"target": t, "value": x.map(jnum)})).collect::<Vec<_>>(),
        "grid": {
            "temperature_c": s.grid.temperature,
            "formamide_pct": s.grid.formamide,
            "sodium_mm": s.grid.sodium,
            "probe_nm": s.grid.probe,
            "magnesium_mm": s.grid.magnesium_m * 1e3,
        },
        "fixed": what.settings.fixed.as_ref().map(conditions_json),
        "criteria": {
            "calibrated": false,
            "on_bound": c.on_bound,
            "on_fraction": c.on_fraction,
            "max_off_ratio": c.max_off_ratio,
            "max_dimer": c.max_dimer,
            "min_bound": what.settings.min_bound,
            "exempt": what.exempt,
            "copies": what.settings.copies,
            "off_target_applied": s.recall.is_some(),
            "dimers_applied": what.settings.dimers != Dimers::None,
            "dimers": dimers_name(what.settings.dimers),
        },
        "recall": s.recall.as_ref().map(|r| json!({
            "probes": r.probes, "truncated": r.truncated, "energy_keys": r.energy_keys,
            "diagonals": r.diagonals, "windows": r.windows, "sites": r.sites,
            "seed": match what.settings.seeds.mismatches { 0 => "exact", _ => "one_mismatch" },
            "seed_floor": what.settings.seeds.floor,
            "exact": what.settings.exact_recall,
            "shared": what.settings.stage == Stage::Hybridisation && !what.settings.exact_recall,
        })),
        "recommended": s.recommended.as_ref().map(|r| json!({
            "conditions": conditions_json(&s.points[r.point].conditions),
            "point": r.point,
            "radius": jnum(r.radius),
            "widest": jnum(r.widest),
            "resolution": jnum(r.resolution),
            "margin": Axis::ALL.iter().filter(|a| s.grid.values(**a).len() > 1)
                .map(|a| (a.name().to_string(), jnum(a.extent(r.radius))))
                .collect::<serde_json::Map<String, Value>>(),
            "room": r.room.iter()
                .map(|(a, d)| (a.name().to_string(), jnum(a.extent(*d))))
                .collect::<serde_json::Map<String, Value>>(),
            "margin_scale": Axis::ALL.iter()
                .map(|a| (a.name().to_string(), json!(a.scale())))
                .collect::<serde_json::Map<String, Value>>(),
            "feasible_points": r.feasible_points,
            "feasible_points_no_copies": r.feasible_points_no_copies,
            "ranges": r.ranges.iter().map(|x| json!({
                "axis": x.axis.name(), "unit": x.axis.unit(),
                "low": jnum(x.low), "high": jnum(x.high),
                "at_low_edge": x.at_low_edge, "at_high_edge": x.at_high_edge,
            })).collect::<Vec<_>>(),
            "measured": point_json(&s.points[r.point]),
            "probes": probes_json(&s.points[r.point], probes),
        })),
        "declared": s.declared.as_ref().map(|d| json!({
            "from": what.declared_from,
            "measured": point_json(d),
            "nearest_point": s.declared_nearest,
            "in_recommended_ranges": s.declared_in_ranges,
            "probes": probes_json(d, probes),
        })),
        "notes": s.notes.iter().map(|(code, m)| json!({"code": code, "message": m})).collect::<Vec<_>>(),
        "caveat": CAVEAT,
        "points": s.points.iter().map(point_json).collect::<Vec<_>>(),
    })
}

fn tsv_cell(v: f64) -> String {
    if v.is_nan() {
        String::new()
    } else {
        num(v, 6)
    }
}

/// One line per grid point and target (and the declared conditions, `point` `declared`).
fn render_tsv(s: &Sweep, criteria: Criteria) -> String {
    let mut out = String::from(
        "point\ttemperature_c\tformamide_pct\tsodium_mm\tprobe_nm\ttarget\tprobes\ton_median\t\
         on_fraction\tsignal\toff_load\toff_worst\toff_worst_gene\toff_worst_copy\toff_ratio\t\
         off_ratio_copies\toff_ratio_no_copies\tdimer_max\tdimer_pairs\tfeasible\t\
         feasible_no_copies\tradius\tfails\trecommended\n",
    );
    let rec = s.recommended.as_ref().map(|r| r.point);
    let rows = s
        .points
        .iter()
        .enumerate()
        .map(|(i, p)| (i.to_string(), p, rec == Some(i)))
        .chain(
            s.declared
                .iter()
                .map(|d| ("declared".to_string(), d, false)),
        );
    for (label, p, recommended) in rows {
        let c = &p.conditions;
        for t in &p.targets {
            let mut fails = t.fails.clone();
            if !criteria.dimers_pass(p.dimer_max) {
                fails.push("dimer");
            }
            let _ = writeln!(
                out,
                "{label}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                num(c.temperature_c, 4),
                num(c.formamide_pct, 4),
                num(c.monovalent_m * 1e3, 4),
                num(c.strand_m * 1e9, 4),
                t.target,
                t.probes,
                tsv_cell(t.on_median),
                tsv_cell(t.on_fraction),
                tsv_cell(t.signal),
                tsv_cell(t.off_load),
                tsv_cell(t.off_worst),
                t.off_worst_gene.as_deref().unwrap_or(""),
                t.off_worst_copy,
                tsv_cell(t.off_ratio),
                tsv_cell(t.off_ratio_copies),
                tsv_cell(t.off_ratio_no_copies),
                tsv_cell(p.dimer_max),
                p.dimer_pairs,
                p.feasible,
                p.feasible_no_copies,
                p.radius.map(tsv_cell).unwrap_or_default(),
                fails.join(","),
                recommended
            );
        }
    }
    out
}

/// Per probe at the recommended and the declared conditions.
fn render_probes_tsv(s: &Sweep, probes: &[SweepProbe]) -> String {
    let mut out =
        String::from("at\tname\ttarget\tbinding\ton\toff_load\toff_max\tdimer_max\thairpin_dg\n");
    let rows = s
        .recommended
        .as_ref()
        .map(|r| ("recommended", &s.points[r.point]))
        .into_iter()
        .chain(s.declared.iter().map(|d| ("declared", d)));
    for (label, p) in rows {
        for (m, q) in p.probes.iter().zip(probes) {
            let _ = writeln!(
                out,
                "{label}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                q.name,
                q.target,
                String::from_utf8_lossy(&q.binding),
                tsv_cell(m.on),
                tsv_cell(m.off_load),
                tsv_cell(m.off_max),
                tsv_cell(m.dimer_max),
                tsv_cell(m.hairpin_dg)
            );
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// The curves: one HTML page with inline SVG

/// The sequential blue ramp (light to dark) of the charts.
const RAMP: [&str; 10] = [
    "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac",
    "#0f4a96", "#0e3d7e",
];

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// The color of the k-th of n ordered series.
fn ramp(k: usize, n: usize) -> &'static str {
    if n <= 1 {
        return RAMP[6];
    }
    RAMP[k * (RAMP.len() - 1) / (n - 1)]
}

/// The points of the slice shown: the sodium and probe values of the recommended point,
/// else of the declared conditions' nearest point, else the first.
fn slice(s: &Sweep) -> (usize, usize) {
    let at = s
        .recommended
        .as_ref()
        .map(|r| r.point)
        .or(s.declared_nearest)
        .unwrap_or(0);
    let p = s.grid.position(at);
    (p[2], p[3])
}

/// A line chart of `metric` against temperature, one line per formamide value.
fn line_chart(
    s: &Sweep,
    title: &str,
    metric: &dyn Fn(&Point) -> f64,
    threshold: Option<(f64, &str)>,
    declared_t: Option<f64>,
) -> String {
    let (w, h, l, r, t, b) = (560.0, 260.0, 56.0, 110.0, 30.0, 40.0);
    let g = &s.grid;
    let (na, pr) = slice(s);
    let temps = &g.temperature;
    let (tmin, tmax) = (temps[0], temps[temps.len() - 1]);
    let x = |v: f64| {
        if tmax > tmin {
            l + (v - tmin) / (tmax - tmin) * (w - l - r)
        } else {
            l + (w - l - r) / 2.0
        }
    };
    let y = |v: f64| t + (1.0 - v.clamp(0.0, 1.0)) * (h - t - b);
    let mut svg = format!(
        "<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" role=\"img\" \
         aria-label=\"{}\"><text x=\"{l}\" y=\"18\" class=\"title\">{}</text>",
        esc(title),
        esc(title)
    );
    for k in 0..=4 {
        let v = k as f64 / 4.0;
        let _ = write!(
            svg,
            "<line x1=\"{l}\" x2=\"{}\" y1=\"{y0}\" y2=\"{y0}\" class=\"grid\"/>\
             <text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"end\">{} %</text>",
            w - r,
            l - 6.0,
            y(v) + 4.0,
            num(v * 100.0, 0),
            y0 = y(v)
        );
    }
    for (k, tv) in temps.iter().enumerate() {
        if temps.len() > 8 && k % (temps.len() / 6).max(1) != 0 && k != temps.len() - 1 {
            continue;
        }
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"middle\">{}</text>",
            x(*tv),
            h - b + 16.0,
            num(*tv, 1)
        );
    }
    let _ = write!(
        svg,
        "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"middle\">temperature (C)</text>",
        (l + w - r) / 2.0,
        h - 6.0
    );
    if let Some((v, label)) = threshold {
        let _ = write!(
            svg,
            "<line x1=\"{l}\" x2=\"{}\" y1=\"{y0}\" y2=\"{y0}\" class=\"limit\"/>\
             <text x=\"{}\" y=\"{}\" class=\"tick\">{}</text>",
            w - r,
            l + 4.0,
            if v > 0.9 { y(v) + 12.0 } else { y(v) - 4.0 },
            esc(label),
            y0 = y(v)
        );
    }
    if let Some(dt) = declared_t {
        if dt >= tmin && dt <= tmax {
            let _ = write!(
                svg,
                "<line x1=\"{x0}\" x2=\"{x0}\" y1=\"{t}\" y2=\"{}\" class=\"declared\"/>\
                 <text x=\"{}\" y=\"{}\" class=\"tick\">declared</text>",
                h - b,
                x(dt) + 3.0,
                h - b - 6.0,
                x0 = x(dt)
            );
        }
    }
    let nf = g.formamide.len();
    for (fi, fa) in g.formamide.iter().enumerate() {
        let color = ramp(fi, nf);
        let pts: Vec<(f64, f64, &Point)> = temps
            .iter()
            .enumerate()
            .map(|(ti, tv)| {
                let p = &s.points[g.point([ti, fi, na, pr])];
                (*tv, metric(p), p)
            })
            .collect();
        let path: Vec<String> = pts
            .iter()
            .filter(|(_, v, _)| v.is_finite())
            .map(|(tv, v, _)| format!("{:.1},{:.1}", x(*tv), y(*v)))
            .collect();
        if path.len() > 1 {
            let _ = write!(
                svg,
                "<polyline points=\"{}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"2\"/>",
                path.join(" ")
            );
        }
        for (tv, v, p) in &pts {
            if !v.is_finite() {
                continue;
            }
            let _ = write!(
                svg,
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"6\" fill=\"transparent\" class=\"hit\">\
                 <title>{} C, {} % formamide: {}{}</title></circle>",
                x(*tv),
                y(*v),
                num(*tv, 2),
                num(*fa, 2),
                pct(*v),
                if p.feasible { " (feasible)" } else { "" }
            );
        }
        // Legend at the right, in formamide order.
        let ly = t + 12.0 + fi as f64 * 15.0;
        if ly < h - b {
            let _ = write!(
                svg,
                "<line x1=\"{}\" x2=\"{}\" y1=\"{ly}\" y2=\"{ly}\" stroke=\"{color}\" \
                 stroke-width=\"2\"/><text x=\"{}\" y=\"{}\" class=\"tick\">{} %</text>",
                w - r + 44.0,
                w - r + 60.0,
                w - r + 64.0,
                ly + 4.0,
                num(*fa, 2)
            );
        }
    }
    svg.push_str("</svg>");
    svg
}

/// The feasibility map: temperature x formamide; feasible cells shaded by their radius.
fn map_chart(s: &Sweep, max_dimer: f64) -> String {
    let g = &s.grid;
    let (na, pr) = slice(s);
    let (nt, nf) = (g.temperature.len(), g.formamide.len());
    let (l, t, cw, ch) = (70.0, 30.0, (480.0 / nt as f64).clamp(8.0, 40.0), 18.0);
    let (w, h) = (l + cw * nt as f64 + 20.0, t + ch * nf as f64 + 50.0);
    let max_r = s
        .points
        .iter()
        .filter_map(|p| p.radius)
        .fold(0.0, f64::max)
        .max(1e-9);
    let mut svg = format!(
        "<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" height=\"{h}\" role=\"img\" \
         aria-label=\"feasible region\"><text x=\"{l}\" y=\"18\" class=\"title\">Feasible \
         region: temperature x formamide (darker: wider margin)</text>"
    );
    let rec = s.recommended.as_ref().map(|r| g.position(r.point));
    for fi in 0..nf {
        let yy = t + ch * (nf - 1 - fi) as f64;
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"end\">{} %</text>",
            l - 6.0,
            yy + ch / 2.0 + 4.0,
            num(g.formamide[fi], 2)
        );
        for ti in 0..nt {
            let p = &s.points[g.point([ti, fi, na, pr])];
            let xx = l + cw * ti as f64;
            let fill = match p.radius {
                Some(r) => {
                    RAMP[((r / max_r * (RAMP.len() - 1) as f64).round() as usize)
                        .min(RAMP.len() - 1)]
                }
                None => "#efefef",
            };
            let fails: Vec<&str> = p
                .targets
                .iter()
                .flat_map(|t| t.fails.iter().copied())
                .chain((p.dimer_max > max_dimer).then_some("dimer"))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect();
            let _ = write!(
                svg,
                "<rect x=\"{:.1}\" y=\"{yy:.1}\" width=\"{:.1}\" height=\"{:.1}\" \
                 fill=\"{fill}\"><title>{} C, {} %: {}</title></rect>",
                xx + 1.0,
                cw - 2.0,
                ch - 2.0,
                num(g.temperature[ti], 2),
                num(g.formamide[fi], 2),
                match p.radius {
                    Some(r) => format!("feasible, margin {} C-eq", num(r, 2)),
                    None => format!("fails {}", fails.join(", ")),
                }
            );
            if rec == Some([ti, fi, na, pr]) {
                let _ = write!(
                    svg,
                    "<rect x=\"{:.1}\" y=\"{yy:.1}\" width=\"{:.1}\" height=\"{:.1}\" \
                     fill=\"none\" stroke=\"#191919\" stroke-width=\"2\"/>",
                    xx + 1.0,
                    cw - 2.0,
                    ch - 2.0
                );
            }
        }
    }
    for (ti, tv) in g.temperature.iter().enumerate() {
        if nt > 8 && ti % (nt / 6).max(1) != 0 && ti != nt - 1 {
            continue;
        }
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"middle\">{}</text>",
            l + cw * (ti as f64 + 0.5),
            t + ch * nf as f64 + 14.0,
            num(*tv, 1)
        );
    }
    let _ = write!(
        svg,
        "<text x=\"{}\" y=\"{}\" class=\"tick\" text-anchor=\"middle\">temperature (C)</text>",
        l + cw * nt as f64 / 2.0,
        t + ch * nf as f64 + 32.0
    );
    if let Some(d) = &s.declared {
        let c = &d.conditions;
        let tx = |v: f64, vals: &[f64]| -> Option<f64> {
            if vals.len() < 2 {
                return Some(0.0);
            }
            let step = (vals[vals.len() - 1] - vals[0]) / (vals.len() - 1) as f64;
            let k = (v - vals[0]) / step;
            (-0.5..=vals.len() as f64 - 0.5).contains(&k).then_some(k)
        };
        if let (Some(kt), Some(kf)) = (
            tx(c.temperature_c, &g.temperature),
            tx(c.formamide_pct, &g.formamide),
        ) {
            let cx = l + cw * (kt + 0.5);
            let cy = t + ch * (nf as f64 - 1.0 - kf + 0.5);
            let _ = write!(
                svg,
                "<g class=\"mark\"><line x1=\"{}\" x2=\"{}\" y1=\"{}\" y2=\"{}\"/>\
                 <line x1=\"{}\" x2=\"{}\" y1=\"{}\" y2=\"{}\"/><title>declared: {}</title></g>",
                cx - 5.0,
                cx + 5.0,
                cy - 5.0,
                cy + 5.0,
                cx - 5.0,
                cx + 5.0,
                cy + 5.0,
                cy - 5.0,
                esc(&conditions_text(c))
            );
        }
    }
    svg.push_str("</svg>");
    svg
}

fn render_html(s: &Sweep, what: &Described) -> String {
    let c = what.settings.criteria;
    let declared_t = s.declared.as_ref().map(|d| d.conditions.temperature_c);
    let min_over = |p: &Point, f: &dyn Fn(&upl_exec::conditions::TargetAt) -> f64| {
        p.targets.iter().map(f).fold(f64::INFINITY, f64::min)
    };
    let max_over = |p: &Point, f: &dyn Fn(&upl_exec::conditions::TargetAt) -> f64| {
        p.targets
            .iter()
            .map(f)
            .filter(|v| !v.is_nan())
            .fold(f64::NAN, |a, b| if a.is_nan() { b } else { a.max(b) })
    };
    let (na, pr) = slice(s);
    let mut charts = vec![
        map_chart(s, c.max_dimer),
        line_chart(
            s,
            "Probes bound on target (fewest over targets)",
            &|p| min_over(p, &|t| t.on_fraction),
            Some((c.on_fraction, "required")),
            declared_t,
        ),
    ];
    if s.recall.is_some() {
        charts.push(line_chart(
            s,
            "Off-target ratio: worst off-target gene / on-target signal",
            &|p| max_over(p, &|t| t.off_ratio),
            Some((c.max_off_ratio, "limit")),
            declared_t,
        ));
    }
    if what.settings.dimers != Dimers::None {
        charts.push(line_chart(
            s,
            "Largest dimer bound fraction",
            &|p| p.dimer_max,
            Some((c.max_dimer, "limit")),
            declared_t,
        ));
    }
    let mut table = String::from(
        "<table><tr><th></th><th>conditions</th><th>target</th><th>on-target median</th>\
         <th>bound</th><th>off-target ratio</th><th>worst off-target gene</th>\
         <th>ratio with copies / without</th><th>dimer max</th><th>meets criteria</th></tr>",
    );
    let rows = s
        .recommended
        .as_ref()
        .map(|r| ("recommended", &s.points[r.point]))
        .into_iter()
        .chain(s.declared.iter().map(|d| ("declared", d)));
    for (label, p) in rows {
        for t in &p.targets {
            let _ = write!(
                table,
                "<tr><td>{label}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td><td>{}</td>\
                 <td>{}{}</td><td>{} / {}</td><td>{}</td><td>{}</td></tr>",
                esc(&conditions_text(&p.conditions)),
                esc(&t.target),
                pct(t.on_median),
                pct(t.on_fraction),
                pct(t.off_ratio),
                esc(t.off_worst_gene.as_deref().unwrap_or("-")),
                if t.off_worst_copy { " (copy)" } else { "" },
                pct(t.off_ratio_copies),
                pct(t.off_ratio_no_copies),
                pct(p.dimer_max),
                if p.feasible { "yes" } else { "no" }
            );
        }
    }
    table.push_str("</table>");
    let notes: String = s
        .notes
        .iter()
        .map(|(code, m)| format!("<li><code>{code}</code> {}</li>", esc(m)))
        .collect();
    let ranges: String = s
        .recommended
        .as_ref()
        .map(|r| {
            r.ranges
                .iter()
                .map(|x| {
                    format!(
                        "{} {}..{} {}",
                        x.axis.name(),
                        num(x.low, 4),
                        num(x.high, 4),
                        x.axis.unit()
                    )
                })
                .collect::<Vec<_>>()
                .join("; ")
        })
        .unwrap_or_else(|| "none".into());
    format!(
        "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\
         <title>Hybridisation conditions</title><style>\
         body{{font-family:system-ui,sans-serif;color:#191919;background:#fff;margin:24px;max-width:1200px}}\
         .charts{{display:flex;flex-wrap:wrap;gap:16px}}\
         .title{{font-size:13px;font-weight:600;fill:#191919}}\
         .tick{{font-size:11px;fill:#666}}\
         .grid{{stroke:#e5e5e5;stroke-width:1}}\
         .limit{{stroke:#666;stroke-width:1;stroke-dasharray:4 3}}\
         .declared{{stroke:#191919;stroke-width:1;stroke-dasharray:2 2}}\
         .mark line{{stroke:#191919;stroke-width:2}}\
         .hit:hover{{stroke:#191919;stroke-width:1}}\
         table{{border-collapse:collapse;font-size:13px}}td,th{{border-bottom:1px solid #e5e5e5;padding:4px 8px;text-align:left}}\
         .caveat{{background:#f6f6f6;padding:8px 12px;border-left:3px solid #666}}\
         </style></head><body>\
         <h1>{} conditions of {}</h1>\
         <p class=\"caveat\">{}</p>\
         <p>Criteria: {}. Curves at {} mM Na+ and {} nM probe; one line per formamide \
         value (lighter: less formamide). The square outline marks the recommended point, \
         the cross the declared conditions. Hover a point or cell for its values.</p>\
         <p>Varies: the {}. {}. Recommended ranges: {}</p>\
         <div class=\"charts\">{}</div><h2>Recommended and declared</h2>{}\
         <h2>Notes</h2><ul>{}</ul><p>Every grid point: conditions.tsv.</p></body></html>\n",
        match what.settings.stage {
            Stage::Hybridisation => "Hybridisation",
            Stage::Wash => "Wash",
        },
        esc(&what.probes_file),
        esc(CAVEAT),
        esc(&criteria_text(&what.settings, s.recall.is_some(), &what.exempt)),
        num(s.grid.sodium[na], 4),
        num(s.grid.probe[pr], 4),
        stage_name(what.settings.stage),
        esc(&match &s.recommended {
            Some(r) => format!("Margin {}", margin_text(r.radius, &s.grid)),
            None => "No recommendation".into(),
        }),
        esc(&ranges),
        charts.join(""),
        table,
        notes
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields_parse() {
        let c = parse_fields(
            "temperature: 42 C, sodium: 30 mM, probe: 2.6 nM, formamide: 10 %",
            "--wash",
        )
        .unwrap();
        assert_eq!(c.temperature_c, 42.0);
        assert!((c.monovalent_m - 0.03).abs() < 1e-12);
        assert!((c.strand_m - 2.6e-9).abs() < 1e-18);
        assert_eq!(c.formamide_pct, 10.0);
        let c = parse_fields("temperature: 37 C, sodium: 0.39 M", "x").unwrap();
        assert!(c.strand_m.is_nan() && c.formamide_pct == 0.0);
        for bad in [
            "temperature: 37 C",
            "temperature 37",
            "temperature: 37 C, sodium: 30 mg",
            "temperature: 37 C, sodium: 30 mM, salt: 3 mM",
        ] {
            assert_eq!(
                parse_fields(bad, "x").unwrap_err().code,
                sweep::BAD_WASH,
                "{bad}"
            );
        }
    }
}
