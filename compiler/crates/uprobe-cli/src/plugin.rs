//! `uprobe-upl plugin`: the registry of external plugins and the binding of `extern` blocks
//! against the installed plugins (`compiler/spec/extern.md` sections 4.1 and 6).

use clap::Subcommand;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_check::codes::binding;
use upl_plugin::{Client, PluginError, Registry};
use upl_syntax::ast::{DeclKind, Extern};
use upl_syntax::diagnostic::{has_errors, render_text, to_json};
use upl_syntax::{extern_sig_text, Diagnostic};

#[derive(Subcommand)]
pub enum PluginCommand {
    /// Register a plugin for this user: NAME is the namespace that UPL files use
    /// (`extern NAME { ... }`); the executable path and its content hash are recorded.
    /// Registering is the trust decision: a UPL file can only run registered plugins
    Add {
        name: String,
        /// Seconds the plugin may take to answer one request (default 600)
        #[arg(long, value_name = "SECS")]
        timeout: Option<u64>,
        /// The command that starts the plugin, after `--`
        #[arg(last = true, required = true, value_name = "COMMAND")]
        command: Vec<String>,
    },
    /// List the registered plugins
    List {
        /// Print one JSON object: {"config", "plugins": [{"name", "command", "args", ...}]}
        #[arg(long)]
        json: bool,
    },
    /// Remove a plugin from the registry
    Remove { name: String },
    /// Start a registered plugin and print its interface as an `extern NAME { ... }` block
    Describe { name: String },
    /// Bind every `extern` block of a UPL file against the registry: the plugin must be
    /// registered and implement each declared signature
    Check {
        file: PathBuf,
        /// Print one JSON object: {"files": [{"path", "valid", "diagnostics"}]}
        #[arg(long)]
        json: bool,
    },
}

fn fail(e: &PluginError) -> ExitCode {
    eprintln!("error: {e}");
    ExitCode::from(1)
}

fn registry() -> Result<Registry, ExitCode> {
    Registry::load().map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(2)
    })
}

/// The `extern` block of the signatures a plugin reports, in canonical form.
fn extern_block(name: &str, signatures: &[String]) -> Result<String, String> {
    let mut src = format!("protocol p\nextern {name} {{\n");
    for signature in signatures {
        src.push_str(signature);
        src.push('\n');
    }
    src.push_str("}\n");
    let formatted = upl_syntax::format(&src).map_err(|diagnostics| {
        format!(
            "plugin `{name}` reports a signature that is not valid UPL:\n{}",
            render_text(&diagnostics, "<handshake>", &src)
        )
    })?;
    Ok(formatted
        .strip_prefix("protocol p\n\n")
        .unwrap_or(&formatted)
        .to_string())
}

/// The diagnostics of binding one `extern` block.
fn bind(block: &Extern, registry: &Registry, out: &mut Vec<Diagnostic>) {
    let name = &block.name.name;
    let Some(entry) = registry.get(name) else {
        out.push(Diagnostic::error(
            binding::NOT_REGISTERED,
            block.name.span,
            format!(
                "plugin `{name}` is not registered on this machine; register it with `uprobe-upl plugin add {name} -- COMMAND [ARGS...]`"
            ),
        ));
        return;
    };
    let client = match Client::start(entry) {
        Ok(client) => client,
        Err(e) => {
            out.push(Diagnostic::error(
                binding::PLUGIN_FAILED,
                block.name.span,
                format!("plugin `{name}` could not be started: {e}"),
            ));
            return;
        }
    };
    let declared: Vec<String> = block.sigs.iter().map(extern_sig_text).collect();
    for mismatch in client.bind(&declared) {
        let Some(sig) = block
            .sigs
            .iter()
            .zip(&declared)
            .find(|(_, text)| **text == mismatch.declared)
            .map(|(sig, _)| sig)
        else {
            continue;
        };
        let function = format!("{name}.{}", sig.name.name);
        out.push(match &mismatch.installed {
            None => Diagnostic::error(
                binding::MISSING_FUNCTION,
                sig.name.span,
                format!(
                    "the installed plugin `{name}` (version {}) has no {} `{}`; declared: `{}`",
                    client.hello().version,
                    sig.kind.as_str(),
                    sig.name.name,
                    mismatch.declared
                ),
            ),
            Some(installed) => Diagnostic::error(
                binding::SIGNATURE_MISMATCH,
                sig.span,
                format!(
                    "the signature of `{function}` differs from the installed plugin (version {}); declared: `{}`; installed: `{installed}`",
                    client.hello().version,
                    mismatch.declared
                ),
            )
            .with_fix(sig.span, installed.clone()),
        });
    }
    client.shutdown();
}

fn check(path: &Path, json: bool) -> Result<ExitCode, ExitCode> {
    let src = std::fs::read_to_string(path).map_err(|e| {
        eprintln!("error: cannot read {}: {e}", path.display());
        ExitCode::from(2)
    })?;
    let name = path.display().to_string();
    let parsed = upl_syntax::parse(&src);
    let mut diagnostics = parsed.diagnostics;
    let mut blocks = 0;
    if !has_errors(&diagnostics) {
        let registry = registry()?;
        for decl in &parsed.file.decls {
            if let DeclKind::Extern(block) = &decl.kind {
                blocks += 1;
                bind(block, &registry, &mut diagnostics);
            }
        }
    }
    let failed = has_errors(&diagnostics);
    if json {
        let report = serde_json::json!({ "files": [{
            "path": name,
            "valid": !failed,
            "diagnostics": to_json(&diagnostics, &name, &src),
        }] });
        println!("{report:#}");
    } else {
        eprint!("{}", render_text(&diagnostics, &name, &src));
        let errors = diagnostics.iter().filter(|d| d.is_error()).count();
        let verdict = match (errors, blocks) {
            (0, 0) => "ok, no extern blocks".to_string(),
            (0, n) => format!("ok, {n} plugin(s) bound"),
            (e, _) => format!("{e} error(s)"),
        };
        println!("{name}: {verdict}");
    }
    Ok(ExitCode::from(u8::from(failed)))
}

pub fn run(command: &PluginCommand) -> Result<ExitCode, ExitCode> {
    match command {
        PluginCommand::Add {
            name,
            timeout,
            command,
        } => {
            let mut registry = registry()?;
            let (program, args) = command.split_first().ok_or(ExitCode::from(2))?;
            let entry = match registry.add(name, program, args, *timeout) {
                Ok(entry) => entry.clone(),
                Err(e) => return Ok(fail(&e)),
            };
            if let Err(e) = registry.save() {
                return Ok(fail(&e));
            }
            println!(
                "registered plugin `{}`: {} (sha256 {}), timeout {} s",
                entry.name, entry.command, entry.sha256, entry.timeout_secs
            );
            for file in &entry.files {
                println!("  file {} (sha256 {})", file.path, file.sha256);
            }
            Ok(ExitCode::SUCCESS)
        }
        PluginCommand::List { json } => {
            let registry = registry()?;
            if *json {
                let plugins: Vec<&upl_plugin::Entry> = registry.iter().collect();
                let out = serde_json::json!({
                    "config": registry.path().display().to_string(),
                    "plugins": plugins,
                });
                println!("{out:#}");
            } else if registry.is_empty() {
                println!("no plugins registered ({})", registry.path().display());
            } else {
                for entry in registry.iter() {
                    let mut command = vec![entry.command.clone()];
                    command.extend(entry.args.iter().cloned());
                    println!(
                        "{}\t{}\ttimeout {} s\tsha256 {}",
                        entry.name,
                        command.join(" "),
                        entry.timeout_secs,
                        entry.sha256
                    );
                }
            }
            Ok(ExitCode::SUCCESS)
        }
        PluginCommand::Remove { name } => {
            let mut registry = registry()?;
            if !registry.remove(name) {
                eprintln!("error: no plugin `{name}` is registered");
                return Ok(ExitCode::from(1));
            }
            if let Err(e) = registry.save() {
                return Ok(fail(&e));
            }
            println!("removed plugin `{name}`");
            Ok(ExitCode::SUCCESS)
        }
        PluginCommand::Describe { name } => {
            let registry = registry()?;
            let entry = match registry.require(name) {
                Ok(entry) => entry,
                Err(e) => return Ok(fail(&e)),
            };
            let client = match Client::start(entry) {
                Ok(client) => client,
                Err(e) => return Ok(fail(&e)),
            };
            let block = extern_block(name, &client.hello().signatures);
            client.shutdown();
            match block {
                Ok(block) => {
                    print!("{block}");
                    Ok(ExitCode::SUCCESS)
                }
                Err(message) => {
                    eprintln!("error: {message}");
                    Ok(ExitCode::from(1))
                }
            }
        }
        PluginCommand::Check { file, json } => check(file, *json),
    }
}
