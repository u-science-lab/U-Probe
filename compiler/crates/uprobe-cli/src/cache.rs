//! `uprobe-upl cache`: the cache of plugin (external measurement) results
//! (`compiler/spec/extern.md` section 7), and where `run` keeps it.

use clap::Subcommand;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_plugin::cache::{plugin_cache_dir, Stats, Store, CACHE_DIR_VAR};

/// The cache directory cannot be determined, read or emptied (`cache stats`, `cache clear`).
const CACHE_COMMAND: &str = "E0770";

#[derive(Subcommand)]
pub enum CacheCommand {
    /// Show what the cache holds: entries, files and bytes per plugin and function
    Stats {
        /// The cache directory given to `run --cache-dir` [default: the per-user cache
        /// directory, or `$UPL_CACHE_DIR`]
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        /// Print one JSON object: {"dir", "entries", "bytes", "files", "functions": [...]}
        #[arg(long)]
        json: bool,
    },
    /// Remove cached plugin results (all of them, or those of one plugin)
    Clear {
        /// The cache directory given to `run --cache-dir` [default: the per-user cache
        /// directory, or `$UPL_CACHE_DIR`]
        #[arg(long)]
        cache_dir: Option<PathBuf>,
        /// Remove only the results of this plugin
        #[arg(long, value_name = "NAME")]
        plugin: Option<String>,
    },
}

/// The plugin cache directory of a run: `None` with `--no-cache`. Without a per-user cache
/// directory the path given is one that cannot be opened, so that the run warns (`W0770`)
/// only when it has an external measurement.
pub fn for_run(cache_dir: Option<&Path>, no_cache: bool) -> Option<PathBuf> {
    if no_cache {
        return None;
    }
    Some(plugin_cache_dir(cache_dir).unwrap_or_default())
}

fn store(cache_dir: Option<&Path>) -> Result<Store, ExitCode> {
    plugin_cache_dir(cache_dir).map(Store::at).ok_or_else(|| {
        eprintln!(
            "error[{CACHE_COMMAND}]: cannot find the user cache directory; set {CACHE_DIR_VAR} \
             or give --cache-dir"
        );
        ExitCode::from(1)
    })
}

fn totals(stats: &[Stats]) -> (usize, usize, u64) {
    (
        stats.iter().map(|s| s.entries).sum(),
        stats.iter().map(|s| s.files).sum(),
        stats.iter().map(|s| s.bytes).sum(),
    )
}

pub fn run(command: &CacheCommand) -> Result<ExitCode, ExitCode> {
    match command {
        CacheCommand::Stats { cache_dir, json } => {
            let store = store(cache_dir.as_deref())?;
            let stats = store.stats();
            let (entries, files, bytes) = totals(&stats);
            if *json {
                let out = serde_json::json!({
                    "dir": store.root().display().to_string(),
                    "entries": entries, "files": files, "bytes": bytes,
                    "functions": stats.iter().map(|s| serde_json::json!({
                        "plugin": s.plugin, "function": s.function, "scopes": s.scopes,
                        "entries": s.entries, "files": s.files, "bytes": s.bytes,
                    })).collect::<Vec<_>>(),
                });
                println!("{out:#}");
            } else {
                println!("plugin result cache {}", store.root().display());
                for s in &stats {
                    println!(
                        "  {}.{}: {} entr{}, {} argument set(s), {} file(s), {} bytes",
                        s.plugin,
                        s.function,
                        s.entries,
                        if s.entries == 1 { "y" } else { "ies" },
                        s.scopes,
                        s.files,
                        s.bytes
                    );
                }
                println!("total: {entries} entries, {files} file(s), {bytes} bytes");
            }
            Ok(ExitCode::SUCCESS)
        }
        CacheCommand::Clear { cache_dir, plugin } => {
            let store = store(cache_dir.as_deref())?;
            let removed = store.clear(plugin.as_deref()).map_err(|e| {
                eprintln!(
                    "error[{CACHE_COMMAND}]: cannot clear the plugin result cache `{}`: {e}",
                    store.root().display()
                );
                ExitCode::from(1)
            })?;
            let (entries, files, bytes) = totals(&removed);
            println!(
                "removed {entries} entries ({files} file(s), {bytes} bytes) from {}{}",
                store.root().display(),
                plugin
                    .as_ref()
                    .map_or(String::new(), |p| format!(" (plugin `{p}`)"))
            );
            Ok(ExitCode::SUCCESS)
        }
    }
}
