//! Finding the external programs, their versions, and what to tell the user when one is
//! missing.

use crate::{AlignError, ErrorKind};
use std::path::{Path, PathBuf};
use std::process::Command;

/// The environment variable naming the directory that holds the programs (searched before
/// `PATH`).
pub const TOOLS_DIR_VAR: &str = "UPL_TOOLS_DIR";

/// Where programs are looked up: an explicit directory, then `PATH`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Tools {
    pub dir: Option<PathBuf>,
}

/// The package that provides a program, for the install hint.
fn package(program: &str) -> &'static str {
    match program {
        "bowtie" | "bowtie-build" | "bowtie-inspect" => "bowtie",
        "bowtie2" | "bowtie2-build" | "bowtie2-inspect" => "bowtie2",
        "jellyfish" => "kmer-jellyfish",
        "RNAfold" => "viennarna",
        "blastn" => "blast",
        _ => "the package of the program",
    }
}

fn is_executable(path: &Path) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        path.metadata()
            .is_ok_and(|m| m.is_file() && m.permissions().mode() & 0o111 != 0)
    }
    #[cfg(not(unix))]
    {
        path.is_file()
    }
}

impl Tools {
    /// `UPL_TOOLS_DIR` if set, else `PATH` only.
    pub fn from_env() -> Tools {
        Tools {
            dir: std::env::var_os(TOOLS_DIR_VAR)
                .filter(|v| !v.is_empty())
                .map(PathBuf::from),
        }
    }

    pub fn with_dir(dir: Option<&Path>) -> Tools {
        match dir {
            Some(d) => Tools {
                dir: Some(d.to_path_buf()),
            },
            None => Tools::from_env(),
        }
    }

    /// The full path of a program, or `None` when it is not installed.
    pub fn find(&self, program: &str) -> Option<PathBuf> {
        if let Some(dir) = &self.dir {
            let candidate = dir.join(program);
            if is_executable(&candidate) {
                return Some(candidate);
            }
        }
        let path = std::env::var_os("PATH")?;
        std::env::split_paths(&path)
            .map(|d| d.join(program))
            .find(|p| is_executable(p))
    }

    /// The program, or an error that says which program is missing, what needs it and how
    /// to get it.
    pub fn require(&self, program: &str, needed_by: &str) -> Result<PathBuf, AlignError> {
        self.find(program).ok_or_else(|| {
            let searched = match &self.dir {
                Some(d) => format!("{} and PATH", d.display()),
                None => "PATH".to_string(),
            };
            AlignError::new(
                ErrorKind::MissingProgram,
                format!(
                    "the program `{program}` is not installed (searched {searched}); {needed_by} \
                     needs it. Install it, e.g. `conda install -c bioconda {}`, or set \
                     {TOOLS_DIR_VAR} to the directory that holds it",
                    package(program)
                ),
            )
        })
    }

    /// A command for a program found by [`Tools::require`]. The tools directory is put in
    /// front of `PATH`: `bowtie` and `bowtie2` are wrapper scripts that start interpreters
    /// and sibling binaries.
    pub fn command(&self, program: &Path) -> Command {
        let mut command = Command::new(program);
        let mut dirs: Vec<PathBuf> = Vec::new();
        if let Some(parent) = program.parent().filter(|p| !p.as_os_str().is_empty()) {
            dirs.push(parent.to_path_buf());
        }
        if let Some(path) = std::env::var_os("PATH") {
            dirs.extend(std::env::split_paths(&path));
        }
        if let Ok(joined) = std::env::join_paths(dirs) {
            command.env("PATH", joined);
        }
        command
    }

    /// The version a program reports (`--version`; `-version` for BLAST+): the first
    /// `N.N[.N]` in its output.
    pub fn version(&self, program: &str) -> Result<String, AlignError> {
        let path = self.require(program, "version detection")?;
        // BLAST+ programs take `-version`.
        let flag = if program == "blastn" {
            "-version"
        } else {
            "--version"
        };
        let out = self
            .command(&path)
            .arg(flag)
            .output()
            .map_err(|e| AlignError::failed(format!("`{program} {flag}` cannot run: {e}")))?;
        let text = format!(
            "{}\n{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        parse_version(&text).ok_or_else(|| {
            AlignError::failed(format!(
                "`{program} --version` printed no version: {}",
                text.lines().next().unwrap_or("")
            ))
        })
    }
}

/// The first token of the form `digits.digits[.digits...]` that follows the word `version`
/// or stands at the end of the first line (`bowtie-align-s version 1.3.1`, `jellyfish 2.3.1`).
pub fn parse_version(text: &str) -> Option<String> {
    let is_version = |t: &str| {
        let parts: Vec<&str> = t.split('.').collect();
        parts.len() >= 2
            && parts
                .iter()
                .all(|p| !p.is_empty() && p.bytes().all(|b| b.is_ascii_alphanumeric()))
            && parts[0].bytes().all(|b| b.is_ascii_digit())
    };
    let first = text.lines().find(|l| !l.trim().is_empty())?;
    // `blastn: 2.17.0+`: the `+` of the BLAST+ suite is not part of the number.
    let tokens: Vec<&str> = first
        .split_whitespace()
        .map(|t| t.trim_end_matches('+'))
        .collect();
    if let Some(i) = tokens.iter().position(|t| *t == "version") {
        if let Some(t) = tokens.get(i + 1).filter(|t| is_version(t)) {
            return Some(t.to_string());
        }
    }
    tokens
        .iter()
        .rev()
        .find(|t| is_version(t))
        .map(|t| t.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn versions_are_read_from_the_first_line() {
        assert_eq!(
            parse_version("/x/bin/bowtie-align-s version 1.3.1\n64-bit\n").as_deref(),
            Some("1.3.1")
        );
        assert_eq!(
            parse_version("/x/bin/bowtie2-align-s version 2.5.5\n").as_deref(),
            Some("2.5.5")
        );
        assert_eq!(parse_version("jellyfish 2.3.1\n").as_deref(), Some("2.3.1"));
        assert_eq!(parse_version("RNAfold 2.8.0\n").as_deref(), Some("2.8.0"));
        assert_eq!(
            parse_version("blastn: 2.17.0+\n Package: blast 2.17.0\n").as_deref(),
            Some("2.17.0")
        );
        assert_eq!(parse_version("no numbers here\n"), None);
    }

    #[test]
    fn a_missing_program_names_itself_its_user_and_the_remedy() {
        let tools = Tools {
            dir: Some(PathBuf::from("/nonexistent-upl-tools")),
        };
        let e = tools
            .require(
                "bowtie-upl-test-missing",
                "`mapped_genes(method: end_to_end)`",
            )
            .unwrap_err();
        assert_eq!(e.kind, ErrorKind::MissingProgram);
        for part in [
            "bowtie-upl-test-missing",
            "mapped_genes",
            "conda install",
            TOOLS_DIR_VAR,
        ] {
            assert!(e.message.contains(part), "{}", e.message);
        }
    }
}
