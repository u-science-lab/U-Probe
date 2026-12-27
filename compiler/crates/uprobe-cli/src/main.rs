//! `uprobe-upl`: the command line of the UPL front end (parse, format, check, explain, plan, migrate),
//! of the probe audit (`audit`), the condition sweep (`conditions`)
//! and of the plugin registry (`plugin add | list | remove | describe | check`).
//!
//! Exit codes: 0 success (warnings included); 1 the input has errors (or, with `fmt --check`,
//! is not in canonical form); 2 usage error or unreadable file. `run` has those of
//! `uprobe run` 0.7.0: 0 probes designed (status `ok` or `partial`), 1 error, 2 usage,
//! 3 no probes.

mod audit;
mod cache;
mod conditions;
mod encoding;
mod genome;
mod lock;
mod plugin;
mod readouts;
mod report;
mod transcriptome;

use clap::{Parser, Subcommand};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_syntax::diagnostic::{has_errors, render_text, to_json};

#[derive(Parser)]
#[command(
    name = "uprobe-upl",
    version,
    about = "UPL tools: parse, format, check, explain, migrate, and the plugin registry"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Parse a file: print the syntax tree as JSON, or the diagnostics
    Parse {
        file: PathBuf,
        /// Print one JSON object with the tree and the diagnostics
        #[arg(long)]
        json: bool,
    },
    /// Print files in canonical form (to standard output unless --write or --check is given)
    Fmt {
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Do not print; exit with 1 if a file is not in canonical form
        #[arg(long, conflicts_with = "write")]
        check: bool,
        /// Rewrite the files in place
        #[arg(long)]
        write: bool,
        /// Write out every defaulted argument (the files must check without errors)
        #[arg(long)]
        explicit: bool,
    },
    /// Check files against the static rules of the language (no reference data needed)
    Check {
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Print one JSON object: {"files": [{"path", "valid", "diagnostics"}]}
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        front: FrontArgs,
    },
    /// Print the resolved protocol: declarations in dependency order, every argument with its
    /// value and whether it was written or defaulted, static lengths, and what only binding to
    /// a reference can check
    Explain {
        file: PathBuf,
        /// Print JSON (schema: compiler/spec/explain.md)
        #[arg(long)]
        json: bool,
        #[command(flatten)]
        front: FrontArgs,
    },
    /// Print the design plan: the dataflow over the candidate table after optimisation, one
    /// node per line (text) or as JSON with the execution schedule
    Plan {
        file: PathBuf,
        /// Print JSON (schema: compiler/spec/plan.md)
        #[arg(long)]
        json: bool,
        /// Print the unoptimised plan, which follows the source literally
        #[arg(long, conflicts_with = "passes")]
        no_opt: bool,
        /// Apply only these passes (comma-separated: fold, dead, cse, finalize, filters, batch)
        #[arg(long, value_delimiter = ',')]
        passes: Option<Vec<String>>,
        #[command(flatten)]
        front: FrontArgs,
    },
    /// Run a protocol: binds it to its reference (gene and region targets need --genomes),
    /// writes NAME_probes.tsv, summary.json and NAME.lock.json, and NAME_design_oligos.tsv
    /// when the protocol declares design-level oligos (exit 0 probes designed, 1 error,
    /// 2 usage, 3 no probes)
    Run {
        /// The protocol: UPL (`.upl`) or U-Probe YAML (`.yaml`, `.yml`)
        #[arg(required_unless_present = "protocol", conflicts_with = "protocol")]
        file: Option<PathBuf>,
        /// The protocol, as `uprobe run -p` takes it (the same as the positional argument)
        #[arg(short, long)]
        protocol: Option<PathBuf>,
        /// The reference registry: a genomes.yaml as U-Probe 0.7.0 reads it
        /// (`NAME: {fasta: PATH, gtf: PATH}`); the `genome` of a YAML protocol and
        /// `reference NAME` of UPL are looked up there. Without it: the file named by
        /// $UPL_GENOMES, else `genomes.yaml` of the current directory, else the user's
        /// registry ($XDG_CONFIG_HOME/uprobe/genomes.yaml or ~/.config/uprobe/genomes.yaml)
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// What to write: `uprobe` (the table of `uprobe run`; default for YAML) or `upl`
        /// (default for UPL)
        #[arg(long, value_parser = ["upl", "uprobe"])]
        profile: Option<String>,
        /// Name the table `<name>_<YYYYmmdd_HHMMSS>_probes.tsv` as `uprobe run` does, instead
        /// of the reproducible `<name>_probes.tsv`
        #[arg(long)]
        python_names: bool,
        /// Also write the candidates before post-processing (`uprobe run --raw`):
        /// `<name>_raw.xlsx` and `<name>_raw.tsv` (`uprobe` profile; costs a second pass)
        #[arg(long)]
        raw: bool,
        /// Also write the workbook `<name>.xlsx` and the HTML report `<name>_report.html`
        /// (on by default for a YAML protocol with the `uprobe` profile, as `uprobe run`;
        /// the report costs a second pass over the candidates)
        #[arg(long, conflicts_with = "no_report")]
        report: bool,
        /// Write neither the workbooks nor the HTML report
        #[arg(long)]
        no_report: bool,
        #[command(flatten)]
        front: FrontArgs,
        /// Skip targets that are not in the reference instead of stopping
        #[arg(long)]
        continue_invalid: bool,
        /// Keep the cache of the parsed annotation here instead of next to the GTF, and the
        /// cache of plugin results in `DIR/plugins` instead of the per-user cache directory
        /// (`$UPL_CACHE_DIR`)
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        /// Neither read nor write the cache of plugin results: every external measurement is
        /// computed by its plugin
        #[arg(long)]
        no_cache: bool,
        /// Output directory (created if missing) [default: `.` for UPL, `./results` for YAML
        /// as `uprobe run`]
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Print summary.json to standard output; the log goes to standard error
        #[arg(long)]
        json: bool,
        /// Run the plan as lowered, without the optimisation passes
        #[arg(long)]
        no_opt: bool,
        /// Threads of the alignment back ends (Bowtie, Bowtie 2, Jellyfish); the results do
        /// not depend on it
        #[arg(short, long, default_value_t = 1)]
        threads: usize,
        /// Write `timings.json` into the output directory: wall-clock seconds of every
        /// schedule step and, for alignment measurements, of their parts (the run log shows
        /// the same times; they are never part of summary.json or the lock file)
        #[arg(long)]
        timings: bool,
        /// Build an index the protocol needs and the reference lacks (where `uprobe run`
        /// builds it) instead of stopping with E0751. Always on for the `uprobe` profile,
        /// as `uprobe run` builds its indexes during a run
        #[arg(long)]
        build_missing: bool,
        /// Verify the run against its lock file (`--lock FILE`, else `<name>.lock.json` in
        /// the output directory) before anything is computed, and the probe table after:
        /// on a difference nothing is run or written, exit 1 (`spec/lock.md`)
        #[arg(long)]
        locked: bool,
        /// The lock file of `--locked`
        #[arg(long, requires = "locked")]
        lock: Option<PathBuf>,
        /// Which implementation answers the searches (`mapped_genes`, `mapped_sites`,
        /// `kmer_count`, `fold`): `native` (the FM-index, k-mer scan and folder built into this
        /// program, the default), `external` (Bowtie 1, Bowtie 2, Jellyfish and RNAfold, the
        /// behaviour of `uprobe run`), or `auto` (per search, whichever is ready: the native
        /// index when it exists, else the external one, else the native one is built).
        /// End-to-end searches, k-mer counts and folding give the same tables; the native local
        /// alignment is exhaustive, so `mapped_genes(method: local)` and `mapped_sites` find
        /// every site Bowtie 2 reports and those its heuristics miss. `cross_hybridization`
        /// runs blastn under every back end unless the step says `search: exhaustive`
        #[arg(long, value_parser = ["external", "native", "auto"], default_value = "native")]
        backend: String,
    },
    /// Audit a given probe set (FASTA or table): check it with the measurements,
    /// requirements and select steps of a protocol, or with the default checks, and report
    /// what fails, where, by how much, with a suggestion (exit 0 no error, 1 errors found,
    /// 2 usage error or the audit could not run; `spec/audit.md`)
    Audit(audit::AuditArgs),
    /// Sweep hybridisation conditions (temperature, formamide, sodium, probe concentration)
    /// over a probe set or a design table: on-target bound fraction against off-target load
    /// and dimers, and the conditions with the widest margin (model-based, uncalibrated;
    /// exit 0 a recommendation, 1 none, 2 usage error; `spec/conditions.md`)
    Conditions(Box<conditions::ConditionsArgs>),
    /// The HTML design report of a result table, as `uprobe generate-report` writes it
    /// (`spec/report.md`): `<name>_report.html` in the output directory
    Report {
        /// The protocol (YAML or UPL) the table was designed with
        #[arg(short, long)]
        protocol: PathBuf,
        /// The result table: a `*_probes.tsv` (or a `.csv`)
        #[arg(long)]
        probes: PathBuf,
        /// Output directory [default: ./results]
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// Name the report `<name>_report_<YYYYmmdd_HHMMSS>.html` as `uprobe` does
        #[arg(long)]
        python_names: bool,
    },
    /// Translate a U-Probe 0.7.0 protocol YAML into UPL; the migration report goes to standard
    /// error (exit 0 when translated, exactly or with warnings; 1 when it could not be)
    Migrate {
        protocol: PathBuf,
        /// Write the UPL to this file instead of standard output
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// The genomes.yaml of the run: resolves defaults that depend on the genome entry
        /// [default: as `run` finds it: $UPL_GENOMES, ./genomes.yaml, the user's registry]
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// Print one JSON object: {"output", "diagnostics", "exact"}
        #[arg(long)]
        json: bool,
        /// When the per-gene readout lists (`encoding.*.readouts`) are drawn from one readout
        /// set, also write a written codebook: a `readouts` table, the lists as words and a
        /// `codebook` (`spec/encoding.md` 4.5, 11); a note says when they are not
        #[arg(long)]
        codebook: bool,
    },
    /// Orthogonal readout or barcode sequences, no two sharing a k-mer in either orientation
    /// (`spec/encoding.md` 4.6, 11; replaces `uprobe generate-barcodes` of 0.7.0): a UPL table
    /// of type `readout` (or TSV), deterministic for a seed (exit 0; 1 fewer sequences than
    /// asked exist; 2 usage error)
    GenerateReadouts(Box<readouts::ReadoutsArgs>),
    /// `reference NAME`: show a reference of the registry (indexes its FASTA, loads its
    /// annotation, prints sizes and timings). `reference build NAME`: build the transcriptome
    /// FASTA and the indexes of the alignment back ends where U-Probe 0.7.0 keeps them
    /// (next to the FASTA, or in the `index_dir` of the registry entry). Instead of NAME:
    /// `--fasta F [--gtf G] [--index-dir D]`, or (`build`) `--protocol P` whose reference is
    /// inline (`reference NAME(fasta: ..., gtf: ...)`)
    Reference {
        /// NAME, `build NAME`, or `build` with --fasta or --protocol
        #[arg(num_args = 0..=2)]
        name: Vec<String>,
        /// The reference registry [default: $UPL_GENOMES, ./genomes.yaml, the user's registry]
        #[arg(short, long)]
        genomes: Option<PathBuf>,
        /// The genome FASTA of a reference that is not in a registry (instead of NAME)
        #[arg(long, conflicts_with = "genomes")]
        fasta: Option<PathBuf>,
        /// With --fasta: the annotation
        #[arg(long, requires = "fasta")]
        gtf: Option<PathBuf>,
        /// With --fasta: where the indexes are [default: next to the FASTA]
        #[arg(long, requires = "fasta")]
        index_dir: Option<PathBuf>,
        /// Keep the cache of the parsed annotation here instead of next to the GTF
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        /// `build`: the indexes, comma-separated: bowtie, bowtie2 (transcriptome),
        /// bowtie2-genome, jellyfish[:K[:stranded]], native[:transcriptome|genome] (the
        /// in-process FM-index) [default: native,native:genome; with `--backend
        /// external`: bowtie,bowtie2,bowtie2-genome]
        #[arg(long, value_delimiter = ',')]
        index: Vec<String>,
        /// `build`: the indexes this protocol's measurements search, instead of --index
        #[arg(long)]
        protocol: Option<PathBuf>,
        /// `build`: threads of the index builders
        #[arg(short, long, default_value_t = 1)]
        threads: usize,
        /// `build`: the memory the native index builder may take (e.g. `8G`, `512M`). Above
        /// what the fast in-memory build needs (about 6 bytes per base up to 2.1 Gb, 10
        /// above: 31 GB for hg38), the suffixes are sorted in parts within it: the same
        /// index, in more time (use --threads) [default: $UPL_INDEX_MEMORY, or half of the
        /// machine's memory]
        #[arg(long, value_parser = upl_align::index::parse_memory)]
        memory: Option<u64>,
        /// `build`: the back end the indexes are for: with `native` or `auto` the in-process
        /// indexes replace those of Bowtie 1 and Bowtie 2 (`native` for the transcriptome,
        /// `native:genome` for the genome), and k-mer counts need none
        #[arg(long, value_parser = ["external", "native", "auto"], default_value = "native")]
        backend: String,
    },
    /// Download reference genomes and manage the registry (`uprobe genome` of U-Probe 0.7.0):
    /// `genome fetch`, `genome add`, `genome list`, `genome search`
    Genome {
        #[command(subcommand)]
        command: genome::GenomeCommand,
    },
    /// Manage the plugins that implement external measurements and selection steps
    Plugin {
        #[command(subcommand)]
        command: plugin::PluginCommand,
    },
    /// Inspect or empty the cache of plugin (external measurement) results
    Cache {
        #[command(subcommand)]
        command: cache::CacheCommand,
    },
    /// Lock files: `lock diff A B` compares two, `lock verify DIR` hashes the probe table of
    /// a run, and its table of design-level oligos, again (`spec/lock.md`)
    Lock {
        #[command(subcommand)]
        command: lock::LockCommand,
    },
}

/// How a protocol file is read; shared by `check`, `explain`, `plan` and `run`.
#[derive(clap::Args, Clone, Default)]
struct FrontArgs {
    /// The language of the protocol, instead of the file extension (`.upl`; `.yaml`, `.yml`)
    #[arg(long, value_parser = ["upl", "yaml"])]
    format: Option<String>,
    /// YAML input: print the UPL the protocol was translated to (standard error)
    #[arg(long)]
    show_upl: bool,
    /// YAML input: also print the informational notes of the translation
    #[arg(long)]
    notes: bool,
}

/// Reads a protocol through the front end. `profile`: the `--profile` of `run`; the other
/// commands read a YAML protocol as it is run (profile `uprobe`).
fn load(
    path: &Path,
    front: &FrontArgs,
    profile: Option<&str>,
    genomes: Option<&Path>,
) -> Result<upl_front::Source, ExitCode> {
    let options = upl_front::Options {
        format: front.format.as_deref().and_then(upl_front::Format::parse),
        profile: profile.and_then(upl_front::Profile::parse),
        genomes: genomes.and_then(|g| std::fs::read_to_string(g).ok()),
    };
    let source = upl_front::load(path, &options).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(2)
    })?;
    if source.detected == upl_front::Detected::Content {
        eprintln!(
            "note: {}: the extension is neither .upl nor .yaml/.yml; read as {} by its content \
             (--format upl|yaml decides)",
            source.name,
            source.format.as_str()
        );
    }
    if front.show_upl {
        match (&source.format, &source.upl) {
            (upl_front::Format::Yaml, Some(upl)) => {
                eprintln!("// {}: the UPL this protocol is translated to", source.name);
                eprint!("{upl}");
                eprintln!("// end of the translation");
            }
            (upl_front::Format::Yaml, None) => {}
            (upl_front::Format::Upl, _) => {
                eprintln!("note: --show-upl: {} is UPL already", source.name);
            }
        }
    }
    Ok(source)
}

/// The front end's diagnostics on standard error, and the count of hidden notes.
fn report_front(source: &upl_front::Source, front: &FrontArgs) {
    eprint!("{}", source.render(&source.front(front.notes)));
    let hidden = source.hidden_notes();
    if hidden > 0 && !front.notes && source.has_errors() {
        eprintln!(
            "note: {hidden} informational note(s) of the YAML translation not shown (--notes)"
        );
    }
}

/// [`report_front`] for a file that has no checked protocol: a valid library has no
/// diagnostics, and says why it cannot be explained, planned or run.
fn report_unusable(source: &upl_front::Source, front: &FrontArgs) {
    report_front(source, front);
    if source.is_library() && !source.has_errors() {
        eprintln!(
            "error: {} is a library (`library NAME`): it holds declarations to import and has \
             no protocol to explain, plan or run",
            source.name
        );
    }
}

/// `YYYYmmdd_HHMMSS` in local time, as 0.7.0 stamps its file names.
fn time_stamp() -> String {
    std::process::Command::new("date")
        .arg("+%Y%m%d_%H%M%S")
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| {
            let seconds = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |d| d.as_secs());
            format!("t{seconds}")
        })
}

/// Writes to standard output; a closed pipe is not an error.
fn emit(text: &str) {
    let _ = std::io::stdout().write_all(text.as_bytes());
}

fn read(path: &Path) -> Result<String, ExitCode> {
    std::fs::read_to_string(path).map_err(|e| {
        eprintln!("error: cannot read {}: {e}", path.display());
        ExitCode::from(2)
    })
}

fn parse(path: &Path, json: bool) -> Result<ExitCode, ExitCode> {
    let src = read(path)?;
    let name = path.display().to_string();
    let parsed = upl_syntax::parse(&src);
    let mut diagnostics = parsed.diagnostics;
    if !has_errors(&diagnostics) {
        diagnostics.extend(upl_syntax::check_structure(&parsed.file));
    }
    let failed = has_errors(&diagnostics);
    if json {
        let out = serde_json::json!({
            "file": name,
            "ast": parsed.file,
            "diagnostics": to_json(&diagnostics, &name, &src),
        });
        emit(&format!("{out:#}\n"));
    } else if failed {
        eprint!("{}", render_text(&diagnostics, &name, &src));
    } else {
        emit(&format!("{:#}\n", serde_json::json!(parsed.file)));
    }
    Ok(ExitCode::from(u8::from(failed)))
}

fn check(files: &[PathBuf], json: bool, front: &FrontArgs) -> Result<ExitCode, ExitCode> {
    let mut failed = false;
    let mut reports = Vec::new();
    for path in files {
        let source = load(path, front, None, None)?;
        let name = source.name.clone();
        let shown = source.front(front.notes);
        failed |= source.has_errors();
        if json {
            reports.push(serde_json::json!({
                "path": name,
                "format": source.format.as_str(),
                "valid": !source.has_errors(),
                "diagnostics": source.json(&shown),
            }));
        } else {
            report_front(&source, front);
            let errors = shown.iter().filter(|d| d.is_error()).count();
            let warnings = shown
                .iter()
                .filter(|d| d.severity == upl_syntax::diagnostic::Severity::Warning && !d.is_note())
                .count();
            let verdict = match (errors, warnings) {
                (0, 0) => "ok".to_string(),
                (0, w) => format!("ok, {w} warning(s)"),
                (e, w) => format!("{e} error(s), {w} warning(s)"),
            };
            emit(&format!("{name}: {verdict}\n"));
        }
    }
    if json {
        emit(&format!("{:#}\n", serde_json::json!({ "files": reports })));
    }
    Ok(ExitCode::from(u8::from(failed)))
}

fn explain(path: &Path, json: bool, front: &FrontArgs) -> Result<ExitCode, ExitCode> {
    let source = load(path, front, None, None)?;
    let Some(protocol) = source.protocol() else {
        report_unusable(&source, front);
        return Ok(ExitCode::from(1));
    };
    let imports = source.imported();
    if json {
        let out = upl_check::import::explain_json(protocol, &imports);
        emit(&format!("{out:#}\n"));
    } else {
        emit(&upl_check::import::explain_text(protocol, &imports));
    }
    Ok(ExitCode::SUCCESS)
}

fn plan(
    path: &Path,
    json: bool,
    no_opt: bool,
    passes: Option<&[String]>,
    front: &FrontArgs,
) -> Result<ExitCode, ExitCode> {
    let source = load(path, front, None, None)?;
    let name = source.name.clone();
    let Some(protocol) = source.protocol() else {
        report_unusable(&source, front);
        return Ok(ExitCode::from(1));
    };
    let profile_passes = source.passes(no_opt);
    let names: Option<Vec<&str>> = match passes {
        Some(list) if !no_opt => Some(list.iter().map(String::as_str).collect()),
        _ => profile_passes,
    };
    let plan = upl_plan::compile(protocol, names.as_deref()).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(2)
    })?;
    let notes = source.later(&plan.notes);
    if json {
        let mut out = plan.to_json();
        out["file"] = serde_json::json!(name);
        // What a run of this plan writes as `plan.sha256` of its lock file (`lock.md` 2).
        out["sha256"] = serde_json::json!(upl_exec::plan_sha256(&plan));
        out["diagnostics"] = source.json(&notes);
        emit(&format!("{out:#}\n"));
    } else {
        eprint!("{}", source.render(&notes));
        emit(&plan.to_text());
    }
    Ok(ExitCode::SUCCESS)
}

/// The registry of a command (`-g`, `$UPL_GENOMES`, `./genomes.yaml`, the user's registry),
/// with a note on standard error saying which file it is; an error listing the places
/// searched when there is none.
pub(crate) fn registry_for(flag: Option<&Path>) -> Result<upl_ref::registry::Located, ExitCode> {
    match upl_ref::registry::locate(flag) {
        Some(found) => {
            eprintln!("{}", found.note());
            Ok(found)
        }
        None => {
            eprintln!(
                "error: no reference registry found (searched: {}); pass --genomes FILE, set \
                 UPL_GENOMES, or register a genome with `uprobe-upl genome fetch` or `genome add`",
                upl_ref::registry::searched()
            );
            Err(ExitCode::from(1))
        }
    }
}

/// What `reference` and `reference build` work on.
pub(crate) struct RefTarget {
    pub(crate) entry: upl_ref::Entry,
    /// The registry the entry is from; `None` for files given with `--fasta` or named in the
    /// protocol.
    pub(crate) registry: Option<PathBuf>,
    /// Where the entry comes from, for the first line of the output.
    pub(crate) origin: String,
}

/// The files of `--fasta`, `--gtf`, `--index-dir`.
#[derive(Default)]
struct RefFiles<'a> {
    fasta: Option<&'a Path>,
    gtf: Option<&'a Path>,
    index_dir: Option<&'a Path>,
}

/// The reference named by NAME (in the registry), by `--fasta`, or, without either, by the
/// `reference` of `protocol`.
fn ref_target(
    name: Option<&str>,
    genomes: Option<&Path>,
    files: &RefFiles,
    protocol: Option<&Path>,
) -> Result<RefTarget, ExitCode> {
    let fail = |e: String| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    };
    let from_registry = |name: &str| -> Result<RefTarget, ExitCode> {
        let found = registry_for(genomes)?;
        let registry = upl_ref::Registry::load(&found.path).map_err(|e| fail(e.to_string()))?;
        let entry = registry.resolve(name).map_err(|e| fail(e.to_string()))?;
        Ok(RefTarget {
            entry: entry.clone(),
            origin: registry.path.display().to_string(),
            registry: Some(registry.path.clone()),
        })
    };
    if let Some(fasta) = files.fasta {
        let stem = fasta
            .file_stem()
            .map_or("reference".into(), |s| s.to_string_lossy().into_owned());
        return Ok(RefTarget {
            entry: upl_ref::Entry {
                fasta: Some(fasta.to_path_buf()),
                gtf: files.gtf.map(Path::to_path_buf),
                index_dir: files.index_dir.map(Path::to_path_buf),
                ..upl_ref::Entry::new(name.unwrap_or(&stem))
            },
            registry: None,
            origin: "files given with --fasta".into(),
        });
    }
    if let Some(name) = name {
        return from_registry(name);
    }
    let Some(path) = protocol else {
        eprintln!(
            "error: expected `reference NAME`, `reference build NAME`, `--fasta FILE`, or \
             `reference build --protocol FILE`"
        );
        return Err(ExitCode::from(2));
    };
    let front = FrontArgs::default();
    let genomes_for_yaml = upl_ref::registry::locate(genomes).map(|l| l.path);
    let source = load(path, &front, None, genomes_for_yaml.as_deref())?;
    let Some(checked) = source.protocol() else {
        report_unusable(&source, &front);
        return Err(ExitCode::from(1));
    };
    let plan = upl_plan::compile(checked, None).map_err(|e| fail(e.to_string()))?;
    match (&plan.reference, &plan.reference_files) {
        (Some(name), Some(files)) => Ok(RefTarget {
            entry: upl_exec::bind::inline_entry(name, files, path.parent()),
            registry: None,
            origin: format!("named in {}", path.display()),
        }),
        (Some(name), None) => from_registry(name),
        (None, _) => Err(fail(format!(
            "{} declares no reference: name one (`reference build NAME`)",
            path.display()
        ))),
    }
}

/// `reference NAME`: resolves a reference, indexes its FASTA, loads its annotation (parsing it
/// and writing the cache when there is none) and prints what it holds.
fn reference(target: &RefTarget, cache_dir: Option<&Path>) -> Result<ExitCode, ExitCode> {
    let fail = |e: upl_ref::RefError| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    };
    let entry = &target.entry;
    println!("reference {} ({})", entry.name, target.origin);
    if !entry.ignored.is_empty() {
        println!("  keys not read: {}", entry.ignored.join(", "));
    }
    if let Some(path) = &entry.fasta {
        let started = std::time::Instant::now();
        let fasta = upl_ref::Fasta::open(path).map_err(fail)?;
        let bases: u64 = fasta.contigs().iter().map(|c| c.len).sum();
        println!(
            "  fasta {}: {} sequence(s), {bases} bases; index {} in {:.3} s",
            path.display(),
            fasta.contigs().len(),
            if fasta.index_built { "built" } else { "read" },
            started.elapsed().as_secs_f64()
        );
    }
    if let Some(path) = &entry.gtf {
        let mode = match cache_dir {
            Some(dir) => upl_ref::CacheMode::Dir(dir.to_path_buf()),
            None => upl_ref::CacheMode::NextToGtf,
        };
        let (annotation, report) = upl_ref::Annotation::load(path, &mode).map_err(fail)?;
        println!(
            "  gtf {}: {} line(s), {} gene name(s), {} transcript(s), {} exon/CDS/UTR feature(s)",
            path.display(),
            annotation.lines,
            annotation.genes.len(),
            annotation.transcript_count(),
            annotation.feature_count()
        );
        let cache = report
            .cache
            .as_ref()
            .map_or("none".to_string(), |p| p.display().to_string());
        if report.from_cache {
            println!(
                "  annotation read from the cache {cache} in {:.3} s",
                report.cache_seconds
            );
        } else {
            println!(
                "  annotation parsed in {:.3} s; cache {cache} {}",
                report.parse_seconds,
                if report.cache_written {
                    "written"
                } else {
                    "not written"
                }
            );
        }
    }
    Ok(ExitCode::SUCCESS)
}

/// `reference build NAME`: the transcriptome FASTA and the requested indexes, in the layout
/// of 0.7.0. Complete indexes are left alone; an index of `indexes:` is never built.
pub(crate) fn reference_build(
    target: &RefTarget,
    index: &[String],
    protocol: Option<&Path>,
    threads: usize,
    memory: Option<u64>,
    backend: upl_align::Backend,
) -> Result<ExitCode, ExitCode> {
    use upl_align::index::{self, Kind};
    let fail = |e: String| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    };
    let name = target.entry.name.as_str();
    let reference = index::Reference::from_entry(&target.entry).map_err(|e| fail(e.message))?;
    let mut kinds: Vec<Kind> = Vec::new();
    if let Some(path) = protocol {
        let front = FrontArgs::default();
        let source = load(path, &front, None, target.registry.as_deref())?;
        let Some(checked) = source.protocol() else {
            report_unusable(&source, &front);
            return Ok(ExitCode::from(1));
        };
        let plan = upl_plan::compile(checked, None).map_err(|e| fail(e.to_string()))?;
        kinds.extend(
            plan.measures()
                .into_iter()
                .filter_map(upl_exec::align::kind_of),
        );
    } else if index.is_empty() {
        kinds = vec![
            Kind::BowtieTranscript,
            Kind::Bowtie2Transcript,
            Kind::Bowtie2Genome,
        ];
    }
    if backend != upl_align::Backend::External {
        // The in-process indexes stand in for those of Bowtie 1 and Bowtie 2; k-mers are
        // counted without one.
        for kind in &mut kinds {
            match *kind {
                Kind::BowtieTranscript | Kind::Bowtie2Transcript => *kind = Kind::NativeTranscript,
                Kind::Bowtie2Genome => *kind = Kind::NativeGenome,
                _ => {}
            }
        }
        if kinds.iter().any(|k| matches!(k, Kind::Jellyfish { .. })) {
            eprintln!(
                "note: `kmer_count` is counted in process with --backend {}: no Jellyfish \
                 table is built",
                backend.as_str()
            );
            kinds.retain(|k| !matches!(k, Kind::Jellyfish { .. }));
        }
    }
    for word in index {
        kinds.push(Kind::parse(word).map_err(fail)?);
    }
    kinds.sort();
    kinds.dedup();
    let tools = upl_align::tools::Tools::from_env();
    println!(
        "reference {name} ({}): indexes in {}",
        target.origin,
        reference.root().display()
    );
    for kind in kinds {
        let built = index::build_with_memory(&reference, kind, &tools, threads, memory)
            .map_err(|e| fail(e.message))?;
        if let Some(t) = built.transcripts {
            println!(
                "  transcript.fa: {} record(s), {} bases{}",
                t.records,
                t.bases,
                if t.skipped_exons > 0 {
                    format!(
                        "; {} exon(s) on sequences the FASTA lacks left out",
                        t.skipped_exons
                    )
                } else {
                    String::new()
                }
            );
        }
        println!(
            "  {:<24} {} {}",
            kind.word(),
            built.path.display(),
            if built.built {
                format!("built in {:.2} s", built.seconds)
            } else {
                "already there".to_string()
            }
        );
    }
    Ok(ExitCode::SUCCESS)
}

struct RunArgs<'a> {
    backend: upl_align::Backend,
    build_missing: bool,
    threads: usize,
    timings: bool,
    output: Option<&'a Path>,
    json: bool,
    no_opt: bool,
    genomes: Option<&'a Path>,
    continue_invalid: bool,
    cache_dir: Option<&'a Path>,
    no_cache: bool,
    profile: Option<&'a str>,
    python_names: bool,
    raw: bool,
    report: bool,
    no_report: bool,
    front: &'a FrontArgs,
    locked: bool,
    lock: Option<&'a Path>,
}

fn run(path: &Path, args: &RunArgs) -> Result<ExitCode, ExitCode> {
    let (json, no_opt) = (args.json, args.no_opt);
    // `uprobe run` takes -g; without it: $UPL_GENOMES, the genomes.yaml of the current
    // directory (where `uprobe genome` writes it), the user's registry.
    let located = upl_ref::registry::locate(args.genomes);
    let genomes: Option<&Path> = located.as_ref().map(|l| l.path.as_path());
    let source = load(path, args.front, args.profile, genomes)?;
    let yaml = source.format == upl_front::Format::Yaml;
    let Some(protocol) = source.protocol() else {
        report_unusable(&source, args.front);
        return Ok(ExitCode::from(1));
    };
    report_front(&source, args.front);
    if args.raw && source.profile != upl_front::Profile::Uprobe {
        eprintln!("warning: --raw: the raw table belongs to the `uprobe` profile; none is written");
    }
    let passes = source.passes(no_opt);
    let plan = upl_plan::compile(protocol, passes.as_deref()).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    })?;
    eprint!("{}", source.render(&source.later(&plan.notes)));
    if let (Some(found), Some(_), None) = (&located, &plan.reference, &plan.reference_files) {
        // Which registry `reference NAME` is looked up in (also `reference.registry` of the
        // lock file).
        eprintln!("{}", found.note());
    }
    let log = |line: &str| eprintln!("{line}");
    let target_spans = source.target_spans();
    let output: PathBuf = match (args.output, yaml) {
        (Some(dir), _) => dir.to_path_buf(),
        (None, true) => PathBuf::from("results"),
        (None, false) => PathBuf::from("."),
    };
    let plugin_cache = cache::for_run(args.cache_dir, args.no_cache);
    // The lock file's `source`: the protocol file and every file it imports from.
    let mut source_record = lock::source(path, &source.imports).map_err(|e| {
        eprintln!("error: cannot read {}: {e}", path.display());
        ExitCode::from(2)
    })?;
    if let Some(enc) = source.analysis.as_ref().and_then(|a| a.encoding.as_ref()) {
        if !enc.generated.is_empty() {
            source_record["generated_tables"] = serde_json::json!(enc.generated);
        }
    }
    // What the protocol accepts of the reference check (`upl.md` 21.8): declared, so locked.
    let accepted = encoding::acceptances(source.protocol());
    if !accepted.is_empty() {
        source_record["accepted_reference_hits"] = encoding::acceptances_json(&accepted);
    }
    let profile_name = match source.profile {
        upl_front::Profile::Upl => "upl",
        upl_front::Profile::Uprobe => "uprobe",
    };
    let session = if args.locked {
        let file = lock::locate(args.lock, &output, &plan.protocol);
        match lock::Session::open(file, source_record.clone(), profile_name, json) {
            Ok(session) => Some(session),
            Err(code) => return Ok(code),
        }
    } else {
        None
    };
    let verify = |stage: &str, current: &serde_json::Value| match &session {
        Some(session) => session.check(stage, current),
        None => Ok(()),
    };
    let options = upl_exec::Options {
        verify: session.is_some().then_some(&verify),
        plugin_cache: plugin_cache.as_deref(),
        registry: None,
        batch_size: 0,
        log: Some(&log),
        genomes,
        continue_invalid: args.continue_invalid,
        base_dir: path.parent(),
        gtf_cache: match args.cache_dir {
            Some(dir) => upl_ref::CacheMode::Dir(dir.to_path_buf()),
            None => upl_ref::CacheMode::NextToGtf,
        },
        target_spans: &target_spans,
        threads: args.threads,
        tools_dir: None,
        raw: false,
        build_missing: args.build_missing || source.profile == upl_front::Profile::Uprobe,
        work_dir: Some(&output),
        backend: args.backend,
    };
    let outcome = match upl_exec::run(&plan, &options) {
        Ok(outcome) => outcome,
        Err(_) if session.as_ref().is_some_and(|s| s.refused(json)) => {
            return Ok(ExitCode::from(1));
        }
        Err(diagnostics) => {
            // Nothing ran: unsupported nodes or plugins that do not bind.
            eprint!("{}", source.render(&source.later(&diagnostics)));
            return Ok(ExitCode::from(1));
        }
    };
    eprint!("{}", source.render(&source.later(&outcome.notes)));
    let stamp = args.python_names.then(time_stamp);
    let name = outcome.table_name(stamp.as_deref());
    if let Some(enc) = source.analysis.as_ref().and_then(|a| a.encoding.as_ref()) {
        for generated in &enc.generated {
            if name.eq_ignore_ascii_case(&format!("{}.tsv", generated.name)) {
                eprintln!(
                    "error: generated table and probe output both use {name}. Rename the table."
                );
                return Ok(ExitCode::from(1));
            }
        }
    }
    let table = match source.profile {
        upl_front::Profile::Upl => outcome.tsv.clone(),
        // A UPL file has no 0.7.0 column list: its columns keep their UPL names next to
        // the columns `uprobe run` always writes (`spec/yaml.md` 3a).
        upl_front::Profile::Uprobe if !yaml => upl_exec::uprobe::table_upl(&plan, &outcome, false),
        upl_front::Profile::Uprobe => {
            upl_exec::uprobe::table(&plan, &outcome, &source.uprobe_spec())
        }
    };
    // The workbooks and the HTML report (`spec/report.md`). 0.7.0 writes them once the run
    // reached post-processing; with no passing candidate it saves the raw table unasked.
    let wanted = report::wanted(&source, args.report, args.no_report);
    let reached = matches!(
        outcome.status,
        upl_exec::Status::Ok | upl_exec::Status::Partial | upl_exec::Status::NoProbes
    );
    let uprobe_profile = source.profile == upl_front::Profile::Uprobe;
    let unasked_raw = wanted.xlsx
        && uprobe_profile
        && table.is_none()
        && outcome.summary["flags"]["no_filtered_probes"] == serde_json::json!(true);
    // The raw table: the candidates before post-processing, from a second pass over the
    // plan (also for the report, which shows them).
    let raw_run = if (args.raw && uprobe_profile) || (reached && (wanted.html || unasked_raw)) {
        let raw_options = upl_exec::Options {
            raw: true,
            log: None,
            verify: None,
            ..options
        };
        let spec = upl_exec::uprobe::Spec {
            raw: true,
            ..source.uprobe_spec()
        };
        upl_exec::run(&plan, &raw_options).ok().and_then(|raw| {
            let text = match source.profile {
                upl_front::Profile::Upl => raw.tsv.clone(),
                upl_front::Profile::Uprobe if yaml => upl_exec::uprobe::table(&plan, &raw, &spec),
                upl_front::Profile::Uprobe => upl_exec::uprobe::table_upl(&plan, &raw, true),
            };
            text.map(|text| (raw, text))
        })
    } else {
        None
    };
    let mut outcome = outcome;
    outcome.lock["source"] = source_record;
    outcome.lock["output"] = lock::output(table.as_deref(), &name, profile_name);
    if let Some(session) = &session {
        let failed = outcome.status == upl_exec::Status::Error;
        if !session.finish(&outcome.lock, failed, json) {
            return Ok(ExitCode::from(1));
        }
    }
    if let Some(files) = outcome.summary["output_files"].as_object_mut() {
        if table.is_some() {
            files.insert("tsv".into(), serde_json::json!(name));
        }
        if uprobe_profile {
            for key in ["xlsx", "html", "raw_tsv", "raw_xlsx"] {
                files.insert(key.into(), serde_json::Value::Null);
            }
        }
    }
    if uprobe_profile {
        source.python_summary(&mut outcome.summary, table.is_some());
        if let Some(flags) = outcome.summary["flags"].as_object_mut() {
            flags.insert("raw_file".into(), serde_json::Value::Null);
        }
    }
    // The directory, for the workbooks and the report (else `write_table` makes it).
    if raw_run.is_some() || (wanted.xlsx && table.is_some()) {
        std::fs::create_dir_all(&output).map_err(|e| {
            eprintln!(
                "error[{}]: cannot write {}: {e}",
                upl_exec::OUTPUT,
                output.display()
            );
            ExitCode::from(1)
        })?;
    }
    let set_file = |summary: &mut serde_json::Value, key: &str, value: &str| {
        if let Some(files) = summary["output_files"].as_object_mut() {
            files.insert(key.into(), serde_json::json!(value));
        }
    };
    let fail = |e: String| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    };
    // As `uprobe run` names them (the time stamp only with --python-names).
    let raw_name = name.replace("_probes.tsv", "_raw.tsv");
    let xlsx_name = name.replace("_probes.tsv", ".xlsx");
    let raw_xlsx_name = name.replace("_probes.tsv", "_raw.xlsx");
    let mut protocol_json = report::protocol_json(&source, Some(&plan));
    let mut excel_limits = Vec::new();
    let mut raw_files: Vec<String> = Vec::new();
    let mut raw_frame = None;
    if let Some((_, raw)) = &raw_run {
        let frame = upl_report::Frame::from_tsv(raw, report::hint(&source));
        let workbook = if wanted.xlsx && (args.raw || unasked_raw) {
            let written = report::write_workbook(
                &frame,
                &protocol_json,
                &output.join(&raw_xlsx_name),
                &raw_name,
            )
            .map_err(fail)?;
            excel_limits.extend(report::excel_limit(
                "raw",
                frame.len(),
                &written,
                &raw_xlsx_name,
                &raw_name,
            ));
            Some(written)
        } else {
            None
        };
        // The TSV, as 0.7.0: when the workbook could not hold every row or value; also for
        // --raw with --no-report, where it stands in for the workbook.
        let with_tsv = (args.raw && uprobe_profile && !wanted.xlsx)
            || matches!(
                workbook,
                Some(report::Workbook::TooLong | report::Workbook::Truncated(..))
            );
        if with_tsv {
            let path = output.join(&raw_name);
            std::fs::write(&path, raw)
                .map_err(|e| fail(format!("cannot write {}: {e}", path.display())))?;
            eprintln!("wrote {}", path.display());
            set_file(&mut outcome.summary, "raw_tsv", &raw_name);
            raw_files.push(raw_name.clone());
        }
        if let Some(report::Workbook::Written(path) | report::Workbook::Truncated(path, _)) =
            &workbook
        {
            eprintln!("wrote {}", path.display());
            set_file(&mut outcome.summary, "raw_xlsx", &raw_xlsx_name);
            raw_files.push(raw_xlsx_name.clone());
        }
        if table.is_none() && uprobe_profile {
            // 0.7.0 `raw_file`: the raw workbook, else the raw TSV.
            let file = if raw_files.contains(&raw_xlsx_name) {
                Some(&raw_xlsx_name)
            } else if raw_files.contains(&raw_name) {
                Some(&raw_name)
            } else {
                None
            };
            if let (Some(file), Some(flags)) = (file, outcome.summary["flags"].as_object_mut()) {
                flags.insert("raw_file".into(), serde_json::json!(file));
            }
        }
        raw_frame = Some(frame);
    }
    // The codebook and imaging, for the final workbook and the report (`spec/encoding.md` 8);
    // the raw workbook is written without them.
    if let (Some(enc), true) = (
        source.analysis.as_ref().and_then(|a| a.encoding.as_ref()),
        reached,
    ) {
        for (key, value) in encoding::report(&plan.protocol, enc, &outcome.summary) {
            protocol_json.set(key, upl_report::J::from_serde(&value));
        }
    }
    let final_frame = table
        .as_deref()
        .map(|t| upl_report::Frame::from_tsv(t, report::hint(&source)));
    if let (true, Some(frame)) = (wanted.xlsx, &final_frame) {
        let path = output.join(&xlsx_name);
        let written = report::write_workbook(frame, &protocol_json, &path, &name).map_err(fail)?;
        excel_limits.extend(report::excel_limit(
            "final",
            frame.len(),
            &written,
            &xlsx_name,
            &name,
        ));
        if let report::Workbook::Written(path) | report::Workbook::Truncated(path, _) = &written {
            eprintln!("wrote {}", path.display());
            set_file(&mut outcome.summary, "xlsx", &xlsx_name);
        }
    } else {
        let _ = std::fs::remove_file(output.join(&xlsx_name));
    }
    if wanted.html && reached {
        let empty = raw_frame.as_ref().map(upl_report::Frame::header_only);
        if let Some(frame) = final_frame.as_ref().or(empty.as_ref()) {
            let (diagnostics, filter_count, configured) =
                report::diagnostics(&source, &protocol_json, raw_run.as_ref().map(|r| &r.0));
            let optimizer = upl_report::J::from_serde(&outcome.summary["optimizer"]);
            let data = upl_report::report_data(&upl_report::Input {
                protocol: &protocol_json,
                table: frame,
                raw: raw_frame.as_ref(),
                diagnostics,
                filter_count,
                filters_configured: configured,
                stages: report::stages(&outcome.summary),
                optimizer: optimizer.is_obj().then_some(&optimizer),
                generated: report::generated(),
                csv_filename: Some(xlsx_name.clone()),
                raw_files: raw_files.clone(),
            })
            .map_err(fail)?;
            let stem = outcome.tsv_name();
            let stem = stem.trim_end_matches("_probes.tsv");
            let html_name = match &stamp {
                Some(t) => format!("{stem}_report_{t}.html"),
                None => format!("{stem}_report.html"),
            };
            let path = output.join(&html_name);
            std::fs::write(&path, upl_report::page(&data))
                .map_err(|e| fail(format!("cannot write {}: {e}", path.display())))?;
            eprintln!("wrote {}", path.display());
            set_file(&mut outcome.summary, "html", &html_name);
        }
    }
    if !excel_limits.is_empty() {
        if let Some(warnings) = outcome.summary["warnings"].as_array_mut() {
            warnings.push(report::excel_warning(excel_limits));
        }
    }
    let mut checks: Vec<encoding::Checked> = Vec::new();
    // The codebook files and the encoding sections of summary.json (`spec/encoding.md` 8).
    if let (Some(enc), true) = (
        source.analysis.as_ref().and_then(|a| a.encoding.as_ref()),
        reached,
    ) {
        let (files, log) =
            encoding::write(&output, &plan.protocol, enc, &mut outcome.summary).map_err(fail)?;
        for line in log {
            eprintln!("{line}");
        }
        let checked = encoding::reference_check(
            &plan,
            genomes,
            path.parent(),
            enc,
            &accepted,
            &mut outcome.summary,
        );
        for line in &checked.log {
            eprintln!("{line}");
        }
        for file in files {
            eprintln!("wrote {}", file.display());
        }
        checks.push(checked);
    }
    // A check that had nothing to search read everything there was; one that could not run
    // (its `note:` line) read nothing.
    let read = |checks: &[encoding::Checked]| checks.iter().all(|c| c.ran || c.log.is_empty());
    let tables_read = reached && plan.reference.is_some() && read(&checks);
    let mut oligos_read = false;
    // The design-level oligos against the reference (`W0610`, `upl.md` 21.5).
    if let (Some(design), true, true) = (&outcome.design, reached, plan.reference.is_some()) {
        let design = design.clone();
        let skip = source
            .analysis
            .as_ref()
            .and_then(|a| a.encoding.as_ref())
            .map_or(Vec::new(), |enc| enc.auxiliary.clone());
        let checked = encoding::reference_check_design(
            &plan,
            genomes,
            path.parent(),
            &design,
            &skip,
            &accepted,
            &mut outcome.summary,
        );
        for line in &checked.log {
            eprintln!("{line}");
        }
        oligos_read = read(std::slice::from_ref(&checked));
        checks.push(checked);
    }
    // `accept reference_hits` that accepted nothing (`W0611`, `upl.md` 21.8).
    for line in encoding::unnecessary_acceptances(
        plan.reference.as_deref().unwrap_or(""),
        &accepted,
        &checks.iter().collect::<Vec<_>>(),
        tables_read,
        oligos_read,
        &mut outcome.summary,
    ) {
        eprintln!("{line}");
    }
    let written = outcome
        .write_table(&output, table.as_deref(), &name)
        .map_err(|e| {
            eprintln!("{e}");
            ExitCode::from(1)
        })?;
    let run_failed = outcome.status == upl_exec::Status::Error;
    for file in &written {
        if run_failed {
            // Only `summary.json`: said to be the record of a failure, so that the line
            // does not read as the output of a run that worked.
            eprintln!(
                "wrote {} (status `error`: the record of the failed run; no table and no lock file)",
                file.display()
            );
        } else {
            eprintln!("wrote {}", file.display());
        }
    }
    if args.timings {
        encoding::add_timings(&mut outcome.timings, &checks);
        let path = output.join("timings.json");
        std::fs::write(&path, format!("{:#}\n", outcome.timings)).map_err(|e| {
            eprintln!("error: cannot write {}: {e}", path.display());
            ExitCode::from(1)
        })?;
        eprintln!("wrote {}", path.display());
    }
    let message = outcome.summary["message"].as_str().unwrap_or("");
    eprintln!("{}: {message}", outcome.status.as_str());
    if json {
        emit(&outcome.summary_text());
    }
    Ok(ExitCode::from(outcome.status.exit_code()))
}

/// `W0032`: `audit` and `conditions` work on the probes of the candidates; the design-level
/// oligos of the protocol (`upl.md` 21.6) are not built, measured or checked by them.
pub(crate) fn design_note(plan: &upl_plan::Plan, command: &str) {
    let names: Vec<&str> = plan
        .design
        .iter()
        .flat_map(|g| g.oligos.iter().map(|o| o.name.as_str()))
        .collect();
    if !names.is_empty() {
        eprintln!(
            "warning[{}]: `{command}` does not build or check the design-level oligos of the \
             protocol ({}): it works on the probes of the candidates; `uprobe-upl run` builds \
             them and checks their requirements",
            upl_check::codes::DESIGN_NOT_AUDITED,
            names.join(", ")
        );
    }
}

/// `W0026` of `uprobe-upl conditions`: its sweep (bound fraction, off-target load, dimers)
/// scores every oligo as unmodified DNA, also where `run` scores LNA (`upl.md` 7.2).
pub(crate) fn lna_note(plan: &upl_plan::Plan) {
    let mut names: Vec<&str> = plan
        .measures()
        .into_iter()
        .filter(|m| !m.lna.is_empty() || m.lna_as_dna.is_some())
        .map(|m| plan.columns[m.out].name.as_str())
        .collect();
    for n in &plan.nodes {
        if let upl_plan::Op::Select(s) = &n.op {
            if !s.lna.is_empty() {
                names.push(s.function.as_str());
            }
        }
    }
    if !names.is_empty() {
        eprintln!(
            "warning[{}]: `conditions` scores every oligo as unmodified DNA: the protocol \
             reads oligos with `nucleotide(\"LNA\")` ({}), and the sweep has no LNA terms \
             (its off-target recall bound holds for DNA-scored energies only); its \
             recommendation is that of the unmodified oligos, while `uprobe-upl run` and \
             `audit` score the LNA where `upl.md` 7.2 says they do",
            upl_check::codes::MODIFIED_AS_DNA,
            names.join(", ")
        );
    }
}

/// `W0037`: `conditions` sweeps the two-strand quantities (on-target bound fraction,
/// off-target load, dimers); the complex measurements of the protocol (`upl.md` 23) keep
/// the conditions they were declared at and are not part of the sweep.
pub(crate) fn complex_note(plan: &upl_plan::Plan) {
    let names: Vec<&str> = plan
        .measures()
        .into_iter()
        .filter(|m| {
            m.external.is_none()
                && matches!(
                    m.function.as_str(),
                    "complex_fraction" | "complex_dg" | "complex_occupancy"
                )
        })
        .map(|m| plan.columns[m.out].name.as_str())
        .collect();
    if !names.is_empty() {
        eprintln!(
            "warning[{}]: `conditions` does not sweep the complex measurements of the protocol \
             ({}): it varies the conditions of the two-strand quantities (on-target bound \
             fraction, off-target load, dimers) and recommends from those alone; a complex is \
             evaluated by `uprobe-upl run` and `audit` at the conditions its measurement names",
            upl_check::codes::COMPLEX_NOT_SWEPT,
            names.join(", ")
        );
    }
}

/// `W0039`: `strands:` of a `conditions` declaration (`upl.md` 23.5) is read by the complex
/// measurements alone, which `conditions` does not sweep; the sweep varies `probe`.
pub(crate) fn strands_note(protocol: &upl_check::hir::Protocol) {
    let names: Vec<&str> = protocol
        .conditions
        .iter()
        .filter(|c| c.call.arg("strands").is_some())
        .map(|c| c.name.as_str())
        .collect();
    if !names.is_empty() {
        eprintln!(
            "warning[{}]: `conditions` ignores `strands:` of the conditions {}: a concentration \
             per strand is read only by the complex measurements, which are not swept; the \
             sweep and its recommendation use `probe`",
            upl_check::codes::CONDITIONS_STRANDS_IGNORED,
            names.join(", ")
        );
    }
}

fn fmt(files: &[PathBuf], check: bool, write: bool, explicit: bool) -> Result<ExitCode, ExitCode> {
    let mut failed = false;
    for path in files {
        let src = read(path)?;
        let name = path.display().to_string();
        if upl_front::detect(path, &src, None).0 == upl_front::Format::Yaml {
            eprintln!(
                "error: {name}: `fmt` formats UPL only, and this is a YAML protocol; \
                 `uprobe-upl migrate {name}` writes its UPL translation"
            );
            return Err(ExitCode::from(2));
        }
        let formatted = if explicit {
            // Through the front end: the imports of the file are read.
            upl_front::format_explicit(path, &src)
        } else {
            upl_syntax::format(&src).map_err(|d| render_text(&d, &name, &src))
        };
        match formatted {
            Err(rendered) => {
                eprint!("{rendered}");
                failed = true;
            }
            Ok(formatted) if check => {
                if formatted != src {
                    eprintln!("{name}: not in canonical form");
                    failed = true;
                }
            }
            Ok(formatted) if write => {
                if formatted != src {
                    std::fs::write(path, formatted).map_err(|e| {
                        eprintln!("error: cannot write {name}: {e}");
                        ExitCode::from(2)
                    })?;
                }
            }
            Ok(formatted) => emit(&formatted),
        }
    }
    Ok(ExitCode::from(u8::from(failed)))
}

fn migrate(
    protocol: &Path,
    output: Option<&Path>,
    genomes: Option<&Path>,
    json: bool,
    codebook: bool,
) -> Result<ExitCode, ExitCode> {
    let src = read(protocol)?;
    // The registry of `run`, when there is one: defaults that depend on the genome entry.
    let located = upl_ref::registry::locate(genomes);
    if let Some(found) = &located {
        eprintln!("{}", found.note());
    }
    let options = upl_migrate::Options {
        genomes: located.as_ref().map(|l| read(&l.path)).transpose()?,
        uprobe: false,
        codebook,
    };
    let migration = upl_migrate::migrate(&src, &options);
    let name = protocol.display().to_string();
    if json {
        emit(&format!("{:#}\n", migration.to_json()));
    } else {
        eprint!("{}", migration.render(&name));
    }
    let Some(upl) = &migration.output else {
        if !json {
            eprintln!("{name}: not translated");
        }
        return Ok(ExitCode::from(1));
    };
    match output {
        Some(path) => std::fs::write(path, upl).map_err(|e| {
            eprintln!("error: cannot write {}: {e}", path.display());
            ExitCode::from(2)
        })?,
        None if !json => emit(upl),
        None => {}
    }
    if !json {
        let verdict = if migration.exact {
            "exact"
        } else {
            "translated with warnings"
        };
        eprintln!("{name}: {verdict}");
    }
    Ok(ExitCode::SUCCESS)
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let result = match &cli.command {
        Command::Parse { file, json } => parse(file, *json),
        Command::Fmt {
            files,
            check,
            write,
            explicit,
        } => fmt(files, *check, *write, *explicit),
        Command::Check { files, json, front } => check(files, *json, front),
        Command::Explain { file, json, front } => explain(file, *json, front),
        Command::Plan {
            file,
            json,
            no_opt,
            passes,
            front,
        } => plan(file, *json, *no_opt, passes.as_deref(), front),
        Command::Run {
            file,
            protocol,
            profile,
            python_names,
            raw,
            report,
            no_report,
            front,
            genomes,
            continue_invalid,
            cache_dir,
            no_cache,
            output,
            json,
            no_opt,
            threads,
            timings,
            build_missing,
            locked,
            lock,
            backend,
        } => run(
            file.as_deref()
                .or(protocol.as_deref())
                .expect("clap: one of them"),
            &RunArgs {
                backend: upl_align::Backend::parse(backend).expect("clap: one of the three"),
                build_missing: *build_missing,
                locked: *locked,
                lock: lock.as_deref(),
                profile: profile.as_deref(),
                python_names: *python_names,
                raw: *raw,
                report: *report,
                no_report: *no_report,
                front,
                threads: *threads,
                timings: *timings,
                output: output.as_deref(),
                json: *json,
                no_opt: *no_opt,
                genomes: genomes.as_deref(),
                continue_invalid: *continue_invalid,
                cache_dir: cache_dir.as_deref(),
                no_cache: *no_cache,
            },
        ),
        Command::Reference {
            name,
            genomes,
            fasta,
            gtf,
            index_dir,
            cache_dir,
            index,
            protocol,
            threads,
            memory,
            backend,
        } => {
            let files = RefFiles {
                fasta: fasta.as_deref(),
                gtf: gtf.as_deref(),
                index_dir: index_dir.as_deref(),
            };
            let words: Vec<&str> = name.iter().map(String::as_str).collect();
            let (build, name) = match words.as_slice() {
                ["build", name] => (true, Some(*name)),
                ["build"] => (true, None),
                [name] => (false, Some(*name)),
                [] => (false, None),
                _ => (false, None),
            };
            if words.len() == 2 && !build {
                eprintln!("error: expected `reference NAME` or `reference build NAME`");
                Err(ExitCode::from(2))
            } else if !build && name.is_none() && files.fasta.is_none() {
                eprintln!("error: expected `reference NAME`, or `reference --fasta FILE`");
                Err(ExitCode::from(2))
            } else {
                let given = build.then_some(protocol.as_deref()).flatten();
                ref_target(name, genomes.as_deref(), &files, given).and_then(|target| {
                    if build {
                        reference_build(
                            &target,
                            index,
                            protocol.as_deref(),
                            *threads,
                            *memory,
                            upl_align::Backend::parse(backend).expect("clap: one of the three"),
                        )
                    } else {
                        reference(&target, cache_dir.as_deref())
                    }
                })
            }
        }
        Command::Audit(args) => audit::run(args),
        Command::Conditions(args) => conditions::run(args),
        Command::Report {
            protocol,
            probes,
            output,
            python_names,
        } => report::command(
            protocol,
            probes,
            output.as_deref(),
            *python_names,
            time_stamp,
        ),
        Command::Genome { command } => genome::run(command),
        Command::Migrate {
            protocol,
            output,
            genomes,
            json,
            codebook,
        } => migrate(
            protocol,
            output.as_deref(),
            genomes.as_deref(),
            *json,
            *codebook,
        ),
        Command::GenerateReadouts(args) => readouts::run(args),
        Command::Plugin { command } => plugin::run(command),
        Command::Cache { command } => cache::run(command),
        Command::Lock { command } => lock::run(command),
    };
    result.unwrap_or_else(|code| code)
}
