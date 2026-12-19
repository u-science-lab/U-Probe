//! `generate-readouts`: orthogonal readout or barcode sequences outside a protocol
//! (`spec/encoding.md` 4.6, 11), the replacement of `uprobe generate-barcodes` (0.7.0). The
//! sequences come from `upl_code::orthogonal`; the output is a UPL table of type `readout`
//! (or TSV) whose `from` holds the flags that make it again.
//!
//! Exit codes: 0 the sequences; 1 fewer sequences than asked exist (with these limits, the
//! search budget); 2 usage error or unreadable file.

use crate::{emit, read};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_code::orthogonal::{self, OrthoError};
use upl_code::orthogonal::{preset, Request};
use upl_migrate::barcodes::from_config;

#[derive(clap::Args)]
pub struct ReadoutsArgs {
    /// Number of sequences; without it, `--k` must be given and as many sequences are made as
    /// fit (0.7.0 strategy `max_size`)
    #[arg(long)]
    count: Option<usize>,
    /// Length of each sequence (nt) [default with --preset: pcr 8, sequencing 12]
    #[arg(long)]
    length: Option<usize>,
    /// Bases to use, from ACGT [default: ACGT]
    #[arg(long, conflicts_with = "preset")]
    alphabet: Option<String>,
    /// No two sequences share a k-mer (in either orientation with --rc-free); without it, the
    /// smallest k for which --count sequences exist is searched (0.7.0 `max_orthogonality`)
    #[arg(long)]
    k: Option<usize>,
    /// GC fraction of each sequence, `LOW..HIGH` (e.g. `0.4..0.6`); the base counts are
    /// floor(LOW * length) to ceil(HIGH * length)
    #[arg(long, conflicts_with = "preset")]
    gc: Option<String>,
    /// A pattern that must not occur in a sequence or its reverse complement (repeatable)
    #[arg(long, conflicts_with = "preset")]
    forbid: Vec<String>,
    /// FASTA or one-sequence-per-line file whose k-mers are taken already (existing readouts,
    /// primers); repeatable
    #[arg(long)]
    avoid: Vec<PathBuf>,
    /// Seed of the base order; the output is deterministic for a seed
    #[arg(long, default_value_t = 0)]
    seed: u64,
    /// 0.7.0 strategies `pcr` (8 nt, ACGT, GC 25-75 %, no 4-base runs) and `sequencing`
    /// (12 nt, ACGT, GC 33-67 %, no 3-base runs), GC rescaled with --length as 0.7.0 did
    #[arg(long, value_parser = ["pcr", "sequencing"])]
    preset: Option<String>,
    /// No k-mer may be the reverse complement of another or of itself (default)
    #[arg(long, overrides_with = "no_rc_free")]
    rc_free: bool,
    /// Allow reverse-complementary k-mers between the sequences
    #[arg(long, overrides_with = "rc_free")]
    no_rc_free: bool,
    /// A U-Probe 0.7.0 YAML with a `barcode_generation` block (strategy, num_barcodes, length,
    /// alphabet, gc_limits in percent, prevent_patterns, k_constraint)
    #[arg(long, conflicts_with_all = ["count", "length", "alphabet", "k", "gc", "forbid", "preset"])]
    config: Option<PathBuf>,
    /// Name of the table (`upl`) [default: readouts]
    #[arg(long, default_value = "readouts")]
    name: String,
    /// Output format
    #[arg(long, value_parser = ["upl", "tsv"], default_value = "upl")]
    format: String,
    /// Write to this file instead of standard output
    #[arg(short, long)]
    output: Option<PathBuf>,
}

fn usage(msg: impl std::fmt::Display) -> ExitCode {
    eprintln!("error: {msg}");
    ExitCode::from(2)
}

fn parse_gc(text: &str) -> Result<(f64, f64), String> {
    let bad = || format!("--gc `{text}`: expected LOW..HIGH, fractions from 0 to 1 (`0.4..0.6`)");
    let (lo, hi) = text.split_once("..").ok_or_else(bad)?;
    let lo: f64 = lo.trim().parse().map_err(|_| bad())?;
    let hi: f64 = hi.trim().parse().map_err(|_| bad())?;
    if !(0.0..=1.0).contains(&lo) || !(0.0..=1.0).contains(&hi) || lo > hi {
        return Err(bad());
    }
    Ok((lo, hi))
}

/// Sequences of a FASTA (records with `>` headers) or of one sequence per line (`#` comments).
fn read_sequences(text: &str) -> Vec<Vec<u8>> {
    let norm =
        |s: &str| -> Vec<u8> { s.trim().to_ascii_uppercase().replace('U', "T").into_bytes() };
    let mut out = Vec::new();
    if text.lines().any(|l| l.starts_with('>')) {
        let mut cur: Option<Vec<u8>> = None;
        for line in text.lines() {
            if line.starts_with('>') {
                out.extend(cur.take().filter(|s| !s.is_empty()));
                cur = Some(Vec::new());
            } else if let Some(c) = cur.as_mut() {
                c.extend(norm(line));
            }
        }
        out.extend(cur.filter(|s| !s.is_empty()));
    } else {
        for line in text.lines() {
            let l = line.trim();
            if !l.is_empty() && !l.starts_with('#') {
                out.push(norm(l));
            }
        }
    }
    out
}

fn fmt_frac(f: f64) -> String {
    let s = format!("{f}");
    if s.contains('.') {
        s
    } else {
        format!("{s}.0")
    }
}

/// The flags that make the same sequences again.
fn command_line(req: &Request, avoid: &[PathBuf], seed: u64) -> String {
    let mut out = String::from("uprobe-upl generate-readouts");
    if let Some(c) = req.count {
        out.push_str(&format!(" --count {c}"));
    }
    out.push_str(&format!(
        " --length {} --alphabet {}",
        req.length, req.alphabet
    ));
    if let Some(k) = req.k {
        out.push_str(&format!(" --k {k}"));
    }
    if let Some((lo, hi)) = req.gc {
        out.push_str(&format!(" --gc {}..{}", fmt_frac(lo), fmt_frac(hi)));
    }
    for f in &req.forbid {
        out.push_str(&format!(" --forbid {f}"));
    }
    for a in avoid {
        // A string literal of UPL: no quotes or backslashes inside.
        let path = a.display().to_string().replace(['"', '\\'], "/");
        out.push_str(&format!(" --avoid {path}"));
    }
    if !req.rc_free {
        out.push_str(" --no-rc-free");
    }
    out.push_str(&format!(" --seed {seed}"));
    out
}

fn is_ident(s: &str) -> bool {
    let mut c = s.chars();
    matches!(c.next(), Some(x) if x.is_ascii_alphabetic() || x == '_')
        && c.all(|x| x.is_ascii_alphanumeric() || x == '_')
}

pub fn run(args: &ReadoutsArgs) -> Result<ExitCode, ExitCode> {
    if args.format == "upl"
        && (!is_ident(&args.name) || upl_check::KEYWORDS.contains(&args.name.as_str()))
    {
        return Err(usage(format!(
            "--name `{}` is not a UPL identifier",
            args.name
        )));
    }
    let mut req = if let Some(path) = &args.config {
        let text = read(path)?;
        from_config(&text).map_err(|e| usage(format!("{}: {e}", path.display())))?
    } else if let Some(p) = &args.preset {
        let mut r = preset(p, args.count, args.length).map_err(usage)?;
        r.k = args.k;
        r
    } else {
        let Some(length) = args.length else {
            return Err(usage("--length is required (or --preset, --config)"));
        };
        Request {
            count: args.count,
            length,
            alphabet: args.alphabet.clone().unwrap_or_else(|| "ACGT".into()),
            k: args.k,
            gc: args
                .gc
                .as_deref()
                .map(parse_gc)
                .transpose()
                .map_err(usage)?,
            forbid: args.forbid.iter().map(|f| f.to_ascii_uppercase()).collect(),
            rc_free: true,
        }
    };
    if args.no_rc_free {
        req.rc_free = false;
    }
    if req.count.is_none() && req.k.is_none() {
        return Err(usage(
            "give --count (the smallest k is searched), --k (as many sequences as fit), or both",
        ));
    }
    let mut avoid = Vec::new();
    for a in &args.avoid {
        avoid.extend(read_sequences(&read(a)?));
    }
    let (k, seqs) = match orthogonal::resolve(&req, avoid, args.seed) {
        Ok(r) => r,
        Err(e @ OrthoError::Arguments(_)) => return Err(usage(e)),
        Err(e) => {
            eprintln!("error: {e}");
            return Err(ExitCode::from(1));
        }
    };
    let cmd = command_line(&req, &args.avoid, args.seed);
    let text = if args.format == "tsv" {
        orthogonal::tsv(&seqs)
    } else {
        let mut t = format!("table {}(probe: readout) {{\n", args.name);
        for (i, s) in seqs.iter().enumerate() {
            t.push_str(&format!(
                "  R{} = [\"{}\"]\n",
                i + 1,
                String::from_utf8_lossy(s)
            ));
        }
        t.push_str(&format!("}} from \"{cmd} (k = {k})\"\n"));
        // Canonical form, as the table appears in a protocol.
        const HEAD: &str = "protocol generated\n\n";
        match upl_syntax::format(&format!("{HEAD}{t}")) {
            Ok(f) if f.starts_with(HEAD) => f[HEAD.len()..].to_string(),
            _ => t,
        }
    };
    eprintln!(
        "{} sequences of {} nt, no shared {k}-mer{} (seed {})",
        seqs.len(),
        req.length,
        if req.rc_free {
            " in either orientation"
        } else {
            ""
        },
        args.seed
    );
    write_out(args.output.as_deref(), &text)?;
    Ok(ExitCode::SUCCESS)
}

fn write_out(path: Option<&Path>, text: &str) -> Result<(), ExitCode> {
    match path {
        Some(p) => std::fs::write(p, text).map_err(|e| {
            eprintln!("error: cannot write {}: {e}", p.display());
            ExitCode::from(2)
        }),
        None => {
            emit(text);
            Ok(())
        }
    }
}
