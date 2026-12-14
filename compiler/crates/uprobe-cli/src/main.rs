//! `uprobe-upl`: the command line of the UPL front end (parse, format, check, explain, plan, migrate)
//! and of the plugin registry (`plugin add | list | remove | describe | check`).
//!
//! Exit codes: 0 success (warnings included); 1 the input has errors (or, with `fmt --check`,
//! is not in canonical form); 2 usage error or unreadable file. `run` has those of
//! `uprobe run` 0.7.0: 0 probes designed (status `ok` or `partial`), 1 error, 2 usage,
//! 3 no probes.

mod plugin;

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
    },
    /// Print the resolved protocol: declarations in dependency order, every argument with its
    /// value and whether it was written or defaulted, static lengths, and what only binding to
    /// a reference can check
    Explain {
        file: PathBuf,
        /// Print JSON (schema: compiler/spec/explain.md)
        #[arg(long)]
        json: bool,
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
    },
    /// Run a protocol whose targets are literal sequences: writes NAME_probes.tsv and
    /// summary.json (exit 0 probes designed, 1 error, 2 usage, 3 no probes)
    Run {
        file: PathBuf,
        /// Output directory (created if missing)
        #[arg(short, long, default_value = ".")]
        output: PathBuf,
        /// Print summary.json to standard output; the log goes to standard error
        #[arg(long)]
        json: bool,
        /// Run the plan as lowered, without the optimisation passes
        #[arg(long)]
        no_opt: bool,
    },
    /// Translate a U-Probe 0.7.0 protocol YAML into UPL; the migration report goes to standard
    /// error (exit 0 when translated, exactly or with warnings; 1 when it could not be)
    Migrate {
        protocol: PathBuf,
        /// Write the UPL to this file instead of standard output
        #[arg(short, long)]
        output: Option<PathBuf>,
        /// The genomes.yaml of the run: resolves defaults that depend on the genome entry
        #[arg(long)]
        genomes: Option<PathBuf>,
        /// Print one JSON object: {"output", "diagnostics", "exact"}
        #[arg(long)]
        json: bool,
    },
    /// Manage the plugins that implement external measurements and selection steps
    Plugin {
        #[command(subcommand)]
        command: plugin::PluginCommand,
    },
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

fn check(files: &[PathBuf], json: bool) -> Result<ExitCode, ExitCode> {
    let mut failed = false;
    let mut reports = Vec::new();
    for path in files {
        let src = read(path)?;
        let name = path.display().to_string();
        let analysis = upl_check::analyze(&src);
        failed |= analysis.has_errors();
        if json {
            reports.push(serde_json::json!({
                "path": name,
                "valid": !analysis.has_errors(),
                "diagnostics": to_json(&analysis.diagnostics, &name, &src),
            }));
        } else {
            eprint!("{}", render_text(&analysis.diagnostics, &name, &src));
            let errors = analysis.diagnostics.iter().filter(|d| d.is_error()).count();
            let warnings = analysis.diagnostics.len() - errors;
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

fn explain(path: &Path, json: bool) -> Result<ExitCode, ExitCode> {
    let src = read(path)?;
    let name = path.display().to_string();
    let analysis = upl_check::analyze(&src);
    let Some(protocol) = &analysis.protocol else {
        eprint!("{}", render_text(&analysis.diagnostics, &name, &src));
        return Ok(ExitCode::from(1));
    };
    if json {
        emit(&format!("{:#}\n", upl_check::explain::to_json(protocol)));
    } else {
        emit(&upl_check::explain::to_text(protocol));
    }
    Ok(ExitCode::SUCCESS)
}

fn plan(
    path: &Path,
    json: bool,
    no_opt: bool,
    passes: Option<&[String]>,
) -> Result<ExitCode, ExitCode> {
    let src = read(path)?;
    let name = path.display().to_string();
    let analysis = upl_check::analyze(&src);
    let Some(protocol) = &analysis.protocol else {
        eprint!("{}", render_text(&analysis.diagnostics, &name, &src));
        return Ok(ExitCode::from(1));
    };
    let names: Option<Vec<&str>> = match (no_opt, passes) {
        (true, _) => Some(Vec::new()),
        (false, Some(list)) => Some(list.iter().map(String::as_str).collect()),
        (false, None) => None,
    };
    let plan = upl_plan::compile(protocol, names.as_deref()).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(2)
    })?;
    if json {
        let mut out = plan.to_json();
        out["file"] = serde_json::json!(name);
        out["diagnostics"] = to_json(&plan.notes, &name, &src);
        emit(&format!("{out:#}\n"));
    } else {
        eprint!("{}", render_text(&plan.notes, &name, &src));
        emit(&plan.to_text());
    }
    Ok(ExitCode::SUCCESS)
}

fn run(path: &Path, output: &Path, json: bool, no_opt: bool) -> Result<ExitCode, ExitCode> {
    let src = read(path)?;
    let name = path.display().to_string();
    let analysis = upl_check::analyze(&src);
    let Some(protocol) = &analysis.protocol else {
        eprint!("{}", render_text(&analysis.diagnostics, &name, &src));
        return Ok(ExitCode::from(1));
    };
    let passes: Option<&[&str]> = if no_opt { Some(&[]) } else { None };
    let plan = upl_plan::compile(protocol, passes).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(1)
    })?;
    eprint!("{}", render_text(&plan.notes, &name, &src));
    let log = |line: &str| eprintln!("{line}");
    let options = upl_exec::Options {
        registry: None,
        batch_size: 0,
        log: Some(&log),
    };
    let outcome = match upl_exec::run(&plan, &options) {
        Ok(outcome) => outcome,
        Err(diagnostics) => {
            // Nothing ran: unsupported nodes or plugins that do not bind.
            eprint!("{}", render_text(&diagnostics, &name, &src));
            return Ok(ExitCode::from(1));
        }
    };
    eprint!("{}", render_text(&outcome.notes, &name, &src));
    let written = outcome.write(output).map_err(|e| {
        eprintln!("{e}");
        ExitCode::from(1)
    })?;
    for file in &written {
        eprintln!("wrote {}", file.display());
    }
    let message = outcome.summary["message"].as_str().unwrap_or("");
    eprintln!("{}: {message}", outcome.status.as_str());
    if json {
        emit(&outcome.summary_text());
    }
    Ok(ExitCode::from(outcome.status.exit_code()))
}

fn fmt(files: &[PathBuf], check: bool, write: bool, explicit: bool) -> Result<ExitCode, ExitCode> {
    let mut failed = false;
    for path in files {
        let src = read(path)?;
        let name = path.display().to_string();
        let formatted = if explicit {
            upl_check::format_explicit(&src)
        } else {
            upl_syntax::format(&src)
        };
        match formatted {
            Err(diagnostics) => {
                eprint!("{}", render_text(&diagnostics, &name, &src));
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
) -> Result<ExitCode, ExitCode> {
    let src = read(protocol)?;
    let options = upl_migrate::Options {
        genomes: genomes.map(read).transpose()?,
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
        Command::Check { files, json } => check(files, *json),
        Command::Explain { file, json } => explain(file, *json),
        Command::Plan {
            file,
            json,
            no_opt,
            passes,
        } => plan(file, *json, *no_opt, passes.as_deref()),
        Command::Run {
            file,
            output,
            json,
            no_opt,
        } => run(file, output, *json, *no_opt),
        Command::Migrate {
            protocol,
            output,
            genomes,
            json,
        } => migrate(protocol, output.as_deref(), genomes.as_deref(), *json),
        Command::Plugin { command } => plugin::run(command),
    };
    result.unwrap_or_else(|code| code)
}
