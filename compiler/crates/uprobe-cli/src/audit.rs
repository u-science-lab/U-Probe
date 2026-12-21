//! `uprobe-upl audit`: checks a given probe set with the measurements of a protocol (or the
//! default checks) and reports what fails, where, by how much, with a suggestion
//! (`compiler/spec/audit.md`).
//!
//! Exit codes: 0 no finding of level error (with `--strict`: no error or warning); 1 at least
//! one; 2 usage error, unreadable input, or the audit could not run (protocol errors, a
//! missing reference or index).

use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_exec::audit::{self, Finding, Level, Probe, Report, Settings};
use upl_syntax::{Diagnostic, Span};

#[derive(clap::Args)]
pub struct AuditArgs {
    /// The probes: FASTA (`>name target=GENE`), or a TSV/CSV table with a header and a
    /// sequence column (and optional name, target, index and start columns, and columns named
    /// after the protocol's parts and oligos)
    pub probes: PathBuf,
    /// The protocol whose measurements, requirements and select steps are checked: UPL
    /// (`.upl`) or U-Probe YAML (`.yaml`, `.yml`). Without it: the default checks
    /// (`--show-protocol` prints them)
    #[arg(short, long)]
    pub protocol: Option<PathBuf>,
    /// The language of the protocol, instead of the file extension
    #[arg(long, value_parser = ["upl", "yaml"])]
    pub protocol_format: Option<String>,
    /// The reference (a key of the registry): with a protocol, replaces its `reference`;
    /// without one, the reference of the default checks (none: only the sequence checks run)
    #[arg(short, long)]
    pub reference: Option<String>,
    /// The target(s) of the probes that do not name one (a target column, `target=` in a
    /// FASTA header); several: each probe is searched on all of them
    #[arg(long, num_args = 1..)]
    pub target: Vec<String>,
    /// The reference registry [default: $UPL_GENOMES, ./genomes.yaml, the user's registry]
    #[arg(short, long)]
    pub genomes: Option<PathBuf>,
    /// Write audit.txt, audit.json, audit.tsv and the measured probe table here
    #[arg(short, long)]
    pub output: Option<PathBuf>,
    /// What standard output gets: the report (`text`), one JSON object (`json`) or one line
    /// per finding and probe (`tsv`)
    #[arg(long, value_parser = ["text", "json", "tsv"], default_value = "text")]
    pub format: String,
    /// The column of the sequences [default: sequence, seq, oligo, probe_sequence, or an
    /// emitted oligo of the protocol]
    #[arg(long)]
    pub seq_column: Option<String>,
    /// The column of the probe names [default: name, probe_id, probe_name, id; a design
    /// table: target and index]
    #[arg(long)]
    pub name_column: Option<String>,
    /// The column of the targets [default: target, gene, gene_name, target_gene]
    #[arg(long)]
    pub target_column: Option<String>,
    /// The protocol column (an oligo or a part) the given sequences are [default: an
    /// emitted oligo, else a part built from the site, whichever matches]
    #[arg(long = "as", value_name = "COLUMN")]
    pub as_column: Option<String>,
    /// The hybridization conditions of the default checks, as the fields of a UPL
    /// `conditions` declaration
    #[arg(long, default_value = audit::DEFAULT_CONDITIONS)]
    pub conditions: String,
    /// Print the protocol of the default checks (UPL) and exit
    #[arg(long)]
    pub show_protocol: bool,
    /// Warnings count as errors for the exit code
    #[arg(long)]
    pub strict: bool,
    /// Which implementation answers the searches (as `run --backend`)
    #[arg(long, value_parser = ["external", "native", "auto"], default_value = "native")]
    pub backend: String,
    /// Threads of the alignment back ends
    #[arg(short, long, default_value_t = 1)]
    pub threads: usize,
    /// Build an index the checks need and the reference lacks instead of stopping with E0751
    #[arg(long)]
    pub build_missing: bool,
    /// Keep the cache of the parsed annotation (and of plugin results, in DIR/plugins) here
    #[arg(long)]
    pub cache_dir: Option<PathBuf>,
}

pub(crate) fn usage(message: impl std::fmt::Display) -> ExitCode {
    eprintln!("error: {message}");
    ExitCode::from(2)
}

// ---------------------------------------------------------------------------------------------
// Reading the probes

/// A probe file before the protocol is known: records and, for a table, the columns.
pub(crate) struct Input {
    pub(crate) header: Vec<String>,
    pub(crate) rows: Vec<Vec<String>>,
    /// FASTA: `(name, sequence, target)`.
    fasta: Option<Vec<(String, String, Option<String>)>>,
}

pub(crate) fn read_input(path: &Path) -> Result<Input, ExitCode> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| usage(format!("cannot read {}: {e}", path.display())))?;
    let first = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
    if first.starts_with('>') {
        let mut records: Vec<(String, String, Option<String>)> = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if let Some(header) = line.strip_prefix('>') {
                let mut words = header.split_whitespace();
                let name = words.next().unwrap_or("").to_string();
                let target = header.split_whitespace().find_map(|w| {
                    w.strip_prefix("target=")
                        .or_else(|| w.strip_prefix("gene="))
                        .map(str::to_string)
                });
                let name = if name.is_empty() {
                    format!("record{}", records.len() + 1)
                } else {
                    name
                };
                records.push((name, String::new(), target));
            } else if !line.is_empty() && !line.starts_with(';') {
                match records.last_mut() {
                    Some(r) => r.1.push_str(line),
                    None => {
                        return Err(usage(format!(
                            "{}: sequence before the first `>`",
                            path.display()
                        )))
                    }
                }
            }
        }
        return Ok(Input {
            header: Vec::new(),
            rows: Vec::new(),
            fasta: Some(records),
        });
    }
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let delimiter =
        if ext == "csv" || (ext != "tsv" && !first.contains('\t') && first.contains(',')) {
            ','
        } else {
            '\t'
        };
    let split = |line: &str| -> Vec<String> {
        line.split(delimiter)
            .map(|c| c.trim().trim_matches('"').to_string())
            .collect()
    };
    let mut lines = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let header = lines.next().map(split).unwrap_or_default();
    if header.is_empty() {
        return Err(usage(format!("{}: no header line", path.display())));
    }
    let rows = lines.map(split).collect();
    Ok(Input {
        header,
        rows,
        fasta: None,
    })
}

fn find_column(
    header: &[String],
    given: Option<&str>,
    names: &[&str],
) -> Result<Option<usize>, ExitCode> {
    if let Some(g) = given {
        return header
            .iter()
            .position(|h| h == g)
            .map(Some)
            .ok_or_else(|| usage(format!("no column `{g}` (columns: {})", header.join(", "))));
    }
    Ok(names
        .iter()
        .find_map(|n| header.iter().position(|h| h.eq_ignore_ascii_case(n))))
}

/// The probes of the input; `protocol_columns`: the names of the protocol's oligos (emitted
/// first) and parts, which a table may carry.
pub(crate) fn probes(
    input: &Input,
    args: &AuditArgs,
    emitted: &[String],
    parts: &[String],
) -> Result<Vec<Probe>, ExitCode> {
    let stated = |t: Option<String>| -> Vec<String> {
        match t.filter(|t| !t.is_empty()) {
            Some(t) => vec![t],
            None => args.target.clone(),
        }
    };
    if let Some(records) = &input.fasta {
        return Ok(records
            .iter()
            .map(|(name, seq, target)| Probe {
                name: name.clone(),
                seq: seq.clone(),
                targets: stated(target.clone()),
                index: None,
                start: None,
                column: args.as_column.clone(),
                parts: Vec::new(),
            })
            .collect());
    }
    let h = &input.header;
    let mut seq = find_column(
        h,
        args.seq_column.as_deref(),
        &[
            "sequence",
            "seq",
            "oligo",
            "probe_sequence",
            "oligo_sequence",
            "probe_seq",
        ],
    )?;
    let mut column = args.as_column.clone();
    if seq.is_none() {
        // A design table: the emitted oligo, else a part.
        if let Some((i, name)) = emitted
            .iter()
            .chain(parts)
            .find_map(|n| h.iter().position(|c| c == n).map(|i| (i, n.clone())))
        {
            seq = Some(i);
            column = column.or(Some(name));
        }
    }
    let Some(seq) = seq else {
        return Err(usage(format!(
            "{}: no sequence column (columns: {}); name it with --seq-column",
            args.probes.display(),
            h.join(", ")
        )));
    };
    let name = find_column(
        h,
        args.name_column.as_deref(),
        &["name", "probe_id", "probe_name", "id"],
    )?;
    let target = find_column(
        h,
        args.target_column.as_deref(),
        &["target", "gene", "gene_name", "target_gene"],
    )?;
    let index = h.iter().position(|c| c == "index");
    let start = h.iter().position(|c| c == "start");
    let extra: Vec<(usize, String)> = h
        .iter()
        .enumerate()
        .filter(|(i, c)| *i != seq && (emitted.contains(c) || parts.contains(c)))
        .map(|(i, c)| (i, c.clone()))
        .collect();
    let cell = |row: &[String], i: usize| row.get(i).cloned().unwrap_or_default();
    Ok(input
        .rows
        .iter()
        .enumerate()
        .map(|(k, row)| {
            let target_value = target.map(|i| cell(row, i));
            let index_value = index.and_then(|i| cell(row, i).parse::<i64>().ok());
            let name = match (name, &target_value, index_value) {
                (Some(i), _, _) if !cell(row, i).is_empty() => cell(row, i),
                (_, Some(t), Some(n)) if !t.is_empty() => format!("{t}_{n}"),
                _ => format!("row{}", k + 1),
            };
            Probe {
                name,
                seq: cell(row, seq),
                targets: stated(target_value),
                index: index_value,
                start: start.and_then(|i| cell(row, i).parse::<i64>().ok()),
                column: column.clone(),
                parts: extra
                    .iter()
                    .map(|(i, c)| (c.clone(), cell(row, *i)))
                    .filter(|(_, s)| !s.is_empty())
                    .collect(),
            }
        })
        .collect())
}

// ---------------------------------------------------------------------------------------------
// The command

pub fn run(args: &AuditArgs) -> Result<ExitCode, ExitCode> {
    let input = read_input(&args.probes)?;
    let lengths: Vec<usize> = match &input.fasta {
        Some(records) => records.iter().map(|r| r.1.trim().len()).collect(),
        None => Vec::new(),
    };
    let located = upl_ref::registry::locate(args.genomes.as_deref());
    let genomes: Option<&Path> = located.as_ref().map(|l| l.path.as_path());
    let backend = upl_align::Backend::parse(&args.backend).expect("clap: one of the three");
    let front = crate::FrontArgs {
        format: args.protocol_format.clone(),
        ..crate::FrontArgs::default()
    };
    // The protocol, or the default checks.
    let (source, settings, default) = match &args.protocol {
        Some(path) => {
            let source = crate::load(path, &front, Some("upl"), genomes)?;
            (source, Settings::default(), false)
        }
        None => {
            // The probes are read once more below, with the protocol's column names.
            let pre = probes(&input, args, &[], &[])?;
            let lengths: Vec<usize> = if lengths.is_empty() {
                pre.iter().map(|p| p.seq.trim().len()).collect()
            } else {
                lengths
            };
            let mut targets: Vec<String> = Vec::new();
            for p in &pre {
                for t in &p.targets {
                    if !targets.contains(t) {
                        targets.push(t.clone());
                    }
                }
            }
            if args.reference.is_some() && targets.is_empty() {
                return Err(usage(
                    "the default checks need the probes' targets: --target GENE, a target \
                     column, or `target=GENE` in the FASTA headers",
                ));
            }
            let defaults = audit::Defaults {
                reference: args.reference.clone(),
                targets,
                min_len: lengths
                    .iter()
                    .copied()
                    .filter(|l| *l > 0)
                    .min()
                    .unwrap_or(20),
                max_len: lengths.iter().copied().max().unwrap_or(30),
                conditions: args.conditions.clone(),
                cross_search: if backend == upl_align::Backend::External {
                    "seeded".into()
                } else {
                    "exhaustive".into()
                },
            };
            let text = audit::default_protocol(&defaults);
            if args.show_protocol {
                print!("{text}");
                return Ok(ExitCode::SUCCESS);
            }
            let source = upl_front::load_text(
                "<default checks>",
                &text,
                upl_front::Format::Upl,
                &upl_front::Options::default(),
            );
            let settings = Settings {
                levels: audit::default_levels(),
                no_reference: args.reference.is_none(),
                by_alignment: true,
            };
            (source, settings, true)
        }
    };
    let Some(protocol) = source.protocol() else {
        crate::report_unusable(&source, &front);
        return Err(ExitCode::from(2));
    };
    if !default {
        crate::report_front(&source, &front);
    }
    if args.show_protocol {
        eprintln!("note: --show-protocol prints the default checks; a protocol was given");
    }
    let mut plan =
        upl_plan::compile(protocol, Some(&["cse", "finalize", "batch"])).map_err(usage)?;
    crate::design_note(&plan, "audit");
    if let (Some(r), false) = (&args.reference, default) {
        plan.reference = Some(r.clone());
        plan.reference_files = None;
    }
    // Column names a probe table may use.
    let emitted: Vec<String> = plan
        .emit()
        .map(|e| e.oligos.iter().map(|o| o.name.clone()).collect())
        .unwrap_or_default();
    let parts: Vec<String> = plan
        .columns
        .iter()
        .filter(|c| matches!(c.origin, upl_plan::Origin::Part | upl_plan::Origin::Oligo))
        .flat_map(|c| std::iter::once(c.name.clone()).chain(c.aliases.iter().cloned()))
        .filter(|n| !emitted.contains(n))
        .collect();
    let given = probes(&input, args, &emitted, &parts)?;
    if given.is_empty() {
        return Err(usage(format!("{}: no probes", args.probes.display())));
    }
    if let (Some(found), Some(_)) = (&located, &plan.reference) {
        eprintln!("{}", found.note());
    }
    let report = match execute(args, &source, &plan, &given, &settings, genomes, backend) {
        Ok(r) => r,
        Err(code) => return Ok(code),
    };
    if !report.notes.is_empty() {
        eprint!("{}", source.render(&source.later(&report.notes)));
    }
    let what = Described {
        probes_file: args.probes.display().to_string(),
        protocol: if default {
            "the default checks".to_string()
        } else {
            format!("protocol `{}` ({})", report.protocol, source.name)
        },
        default,
        reference: plan.reference.clone().filter(|r| r != "none"),
    };
    let text = render_text(&report, &source, &what);
    let json = render_json(&report, &source, &what);
    let tsv = render_tsv(&report, &source);
    if let Some(dir) = &args.output {
        let write = |name: &str, content: &str| -> Result<(), ExitCode> {
            let path = dir.join(name);
            std::fs::write(&path, content).map_err(|e| {
                eprintln!("error: cannot write {}: {e}", path.display());
                ExitCode::from(2)
            })?;
            eprintln!("wrote {}", path.display());
            Ok(())
        };
        std::fs::create_dir_all(dir)
            .map_err(|e| usage(format!("cannot create {}: {e}", dir.display())))?;
        write("audit.txt", &text)?;
        write("audit.json", &format!("{json:#}\n"))?;
        write("audit.tsv", &tsv)?;
        if let Some(table) = &report.table {
            write(
                &format!("{}_audit_probes.tsv", upl_exec::file_stem(&report.protocol)),
                table,
            )?;
        }
    }
    match args.format.as_str() {
        "json" => println!("{json:#}"),
        "tsv" => print!("{tsv}"),
        _ => print!("{text}"),
    }
    let failing =
        report.count(Level::Error) > 0 || (args.strict && report.count(Level::Warning) > 0);
    Ok(ExitCode::from(u8::from(failing)))
}

/// Runs the audit of `given` against `plan` (the executor's options from `args`). `Err`: the
/// audit could not run (diagnostics printed; exit 2).
pub(crate) fn execute(
    args: &AuditArgs,
    source: &upl_front::Source,
    plan: &upl_plan::Plan,
    given: &[Probe],
    settings: &Settings,
    genomes: Option<&Path>,
    backend: upl_align::Backend,
) -> Result<Report, ExitCode> {
    let log = |line: &str| eprintln!("{line}");
    let target_spans = source.target_spans();
    let plugin_cache = crate::cache::for_run(args.cache_dir.as_deref(), false);
    let work = args.output.clone().unwrap_or_else(std::env::temp_dir);
    let options = upl_exec::Options {
        registry: None,
        batch_size: 0,
        log: Some(&log),
        genomes,
        continue_invalid: true,
        base_dir: args.protocol.as_deref().and_then(Path::parent),
        gtf_cache: match &args.cache_dir {
            Some(dir) => upl_ref::CacheMode::Dir(dir.clone()),
            None => upl_ref::CacheMode::NextToGtf,
        },
        target_spans: &target_spans,
        threads: args.threads,
        tools_dir: None,
        raw: false,
        build_missing: args.build_missing,
        work_dir: Some(&work),
        plugin_cache: plugin_cache.as_deref(),
        verify: None,
        backend,
    };
    audit::audit(plan, &options, given, settings).map_err(|diagnostics| {
        eprint!("{}", source.render(&source.later(&diagnostics)));
        eprintln!("error: the audit could not run");
        ExitCode::from(2)
    })
}

// ---------------------------------------------------------------------------------------------
// Rendering

struct Described {
    probes_file: String,
    protocol: String,
    default: bool,
    reference: Option<String>,
}

/// `file:line:column` of a span of the protocol, in the file the user wrote.
fn location(source: &upl_front::Source, code: &'static str, span: Span) -> Option<String> {
    if span == Span::default() {
        return None;
    }
    if source.format == upl_front::Format::Upl {
        // A span past the file's own text is in an imported file: named by the excerpt only.
        if span.end > source.text.len() {
            return None;
        }
        let (line, column) = upl_syntax::span::LineIndex::new(&source.text).line_col(span.start);
        return Some(format!("{}:{line}:{column}", source.name));
    }
    let shown = source.later(&[Diagnostic::warning(code, span, "")]);
    let s = shown.first()?;
    let (line, column) = s.line_column()?;
    Some(if s.path.is_empty() {
        format!("{}:{line}:{column}", source.name)
    } else {
        format!("{}:{line}:{column} ({})", source.name, s.path)
    })
}

fn counts(report: &Report) -> (usize, usize, usize, usize) {
    let mut failing = std::collections::BTreeSet::new();
    for f in &report.findings {
        if f.level != Level::Note {
            failing.extend(f.probes.iter().copied());
        }
    }
    (
        report.count(Level::Error),
        report.count(Level::Warning),
        report.count(Level::Note),
        failing.len(),
    )
}

fn site_text(r: &audit::ProbeResult) -> String {
    let p = &r.placement;
    match (&p.target, p.start, p.end) {
        (Some(t), Some(s), Some(e)) => format!("{t}:{s}-{e}"),
        (Some(t), _, _) => t.clone(),
        _ => match p.status {
            "unplaced" => "not placed (no reference)".into(),
            "no_target" => "no target".into(),
            _ => "not on a target".into(),
        },
    }
}

fn render_text(report: &Report, source: &upl_front::Source, what: &Described) -> String {
    let mut out = String::new();
    let (errors, warnings, notes, failing) = counts(report);
    let n = report.probes.len();
    out.push_str(&format!(
        "audit of {n} probe(s) from {} with {}{}\n",
        what.probes_file,
        what.protocol,
        what.reference
            .as_ref()
            .map_or(String::new(), |r| format!(", reference {r}"))
    ));
    out.push_str(&format!(
        "result: {errors} error(s), {warnings} warning(s), {notes} note(s); {} of {n} probe(s) \
         without errors or warnings\n",
        n - failing
    ));
    // By probe.
    let mut by_probe: BTreeMap<usize, Vec<&Finding>> = BTreeMap::new();
    for f in &report.findings {
        for p in &f.probes {
            by_probe.entry(*p).or_default().push(f);
        }
    }
    if !by_probe.is_empty() {
        out.push_str("\nby probe\n");
    }
    for (p, list) in &mut by_probe {
        list.sort_by_key(|f| f.level);
        let r = &report.probes[*p];
        let matched = r
            .placement
            .matched_as
            .as_ref()
            .map_or(String::new(), |m| format!(" as `{m}`"));
        out.push_str(&format!("  {}  {}{matched}\n", r.name, site_text(r)));
        for f in list.iter() {
            let at = location(source, f.code, f.span).map_or(String::new(), |l| format!("  [{l}]"));
            out.push_str(&format!(
                "    {}[{}] {}{at}\n",
                f.level.as_str(),
                f.code,
                f.message
            ));
            if let Some(s) = &f.suggestion {
                out.push_str(&format!("      suggestion: {s}\n"));
            }
        }
    }
    // By issue: one group per code and rule, with the declaration it comes from.
    // A finding about no probe (a target's count) is a group of its own.
    type Group = (
        &'static str,
        Level,
        String,
        Span,
        Vec<usize>,
        Option<String>,
    );
    let mut groups: Vec<Group> = Vec::new();
    for f in &report.findings {
        let rule = f.rule.clone().unwrap_or_else(|| f.check.clone());
        if f.probes.is_empty() {
            groups.push((
                f.code,
                f.level,
                rule,
                f.span,
                Vec::new(),
                Some(f.message.clone()),
            ));
            continue;
        }
        match groups
            .iter_mut()
            .find(|g| g.0 == f.code && g.2 == rule && g.3 == f.span && g.5.is_none())
        {
            Some(g) => {
                for p in &f.probes {
                    if !g.4.contains(p) {
                        g.4.push(*p);
                    }
                }
            }
            None => groups.push((f.code, f.level, rule, f.span, f.probes.clone(), None)),
        }
    }
    groups.sort_by_key(|g| (g.1, g.0));
    if !groups.is_empty() {
        out.push_str("\nby issue\n");
    }
    for (code, level, rule, span, probes, own) in &groups {
        let names: Vec<&str> = probes
            .iter()
            .take(20)
            .map(|p| report.probes[*p].name.as_str())
            .collect();
        let more = probes.len().saturating_sub(20);
        let list = if more > 0 {
            format!("{} and {more} more", names.join(", "))
        } else {
            names.join(", ")
        };
        let message = match own {
            Some(m) => format!("{rule}: {m}"),
            None => format!("{rule}: {} probe(s): {list}", probes.len()),
        };
        if *span == Span::default() {
            out.push_str(&format!("{}[{code}]: {message}\n", level.as_str()));
        } else {
            let d = match level {
                Level::Error => Diagnostic::error(code, *span, message),
                _ => Diagnostic::warning(code, *span, message),
            };
            let rendered = source.render(&source.later(&[d]));
            out.push_str(&match level {
                Level::Note => rendered.replacen("warning[", "note[", 1),
                _ => rendered,
            });
        }
    }
    out
}

fn finding_json(f: &Finding, report: &Report, source: &upl_front::Source) -> Value {
    json!({
        "code": f.code,
        "severity": f.level.as_str(),
        "check": f.check,
        "rule": f.rule,
        "probes": f.probes.iter().map(|p| report.probes[*p].name.clone()).collect::<Vec<_>>(),
        "message": f.message,
        "value": f.value,
        "bound": f.bound,
        "margin": f.margin,
        "unit": f.unit,
        "suggestion": f.suggestion,
        "source": location(source, f.code, f.span),
    })
}

fn render_json(report: &Report, source: &upl_front::Source, what: &Described) -> Value {
    let (errors, warnings, notes, failing) = counts(report);
    let probes: Vec<Value> = report
        .probes
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let p = &r.placement;
            let findings: Vec<usize> = report
                .findings
                .iter()
                .enumerate()
                .filter(|(_, f)| f.probes.contains(&i))
                .map(|(k, _)| k)
                .collect();
            json!({
                "name": r.name,
                "sequence": r.sequence,
                "stated_targets": r.targets,
                "placement": {
                    "status": p.status,
                    "target": p.target,
                    "start": p.start,
                    "end": p.end,
                    "matched_as": p.matched_as,
                    "index": p.index,
                    "mismatches": p.mismatches,
                    "differences": p.differences,
                    "measured": p.measured,
                },
                "values": Value::Object(r.values.iter().cloned().collect()),
                "findings": findings,
            })
        })
        .collect();
    json!({
        "audit_version": 1,
        "probes_file": what.probes_file,
        "protocol": report.protocol,
        "checks": if what.default { "default" } else { "protocol" },
        "described": what.protocol,
        "reference": what.reference,
        "summary": {
            "probes": report.probes.len(),
            "errors": errors,
            "warnings": warnings,
            "notes": notes,
            "probes_with_findings": failing,
            "passed": report.count(Level::Error) == 0,
        },
        "findings": report.findings.iter().map(|f| finding_json(f, report, source)).collect::<Vec<_>>(),
        "probes": probes,
        "optimizer": report.optimizer,
        "notes": source.json(&source.later(&report.notes)),
    })
}

fn render_tsv(report: &Report, source: &upl_front::Source) -> String {
    let clean = |s: &str| s.replace(['\t', '\n', '\r'], " ");
    let mut out = String::from(
        "probe\tsite\tseverity\tcode\tcheck\trule\tvalue\tbound\tmargin\tunit\tmessage\tsuggestion\tsource\n",
    );
    for f in &report.findings {
        for p in &f.probes {
            let r = &report.probes[*p];
            let num = |v: Option<f64>| v.map_or(String::new(), audit::number_text);
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                clean(&r.name),
                site_text(r),
                f.level.as_str(),
                f.code,
                f.check,
                clean(f.rule.as_deref().unwrap_or("")),
                num(f.value),
                clean(f.bound.as_deref().unwrap_or("")),
                num(f.margin),
                f.unit.as_deref().unwrap_or(""),
                clean(&f.message),
                clean(f.suggestion.as_deref().unwrap_or("")),
                location(source, f.code, f.span).unwrap_or_default(),
            ));
        }
    }
    out
}
