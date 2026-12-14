//! `uprobe-upl`: the command line of the UPL syntax layer.
//!
//! Exit codes: 0 success; 1 the input has errors (or, with `fmt --check`, is not in canonical
//! form); 2 usage error or unreadable file.

use clap::{Parser, Subcommand};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_syntax::diagnostic::{has_errors, render_text, to_json};

#[derive(Parser)]
#[command(
    name = "uprobe-upl",
    version,
    about = "UPL syntax tools: parse and format"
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

fn fmt(files: &[PathBuf], check: bool, write: bool) -> Result<ExitCode, ExitCode> {
    let mut failed = false;
    for path in files {
        let src = read(path)?;
        let name = path.display().to_string();
        match upl_syntax::format(&src) {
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

fn main() -> ExitCode {
    let cli = Cli::parse();
    let result = match &cli.command {
        Command::Parse { file, json } => parse(file, *json),
        Command::Fmt {
            files,
            check,
            write,
        } => fmt(files, *check, *write),
    };
    result.unwrap_or_else(|code| code)
}
