//! The outputs of a codebook after `run` (`spec/encoding.md` 8): the MERlin codebook, the
//! starfish (SpaceTx) codebook, the readouts of each round, U-Probe's own codebook table, and
//! the `encoding` and `notices` sections of `summary.json`. `W0853` (a target with fewer
//! probes than `min_probes`) is reported here, after the design.

use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use upl_check::encoding::{Codebook, Encoding, ImagingPlan};
use upl_code::{Imaging, Kind};

/// The version of the SpaceTx codebook format written (starfish `Codebook`, format 0.0.0).
pub const SPACETX_VERSION: &str = "0.0.0";

/// The imaging plan of the codebook: the declared one, else the default of the code (binary:
/// one bit per round in one channel; pseudocolour: one hybridisation per colour).
pub fn plan(cb: &Codebook) -> Imaging {
    match &cb.imaging {
        Some(p) => p.map.clone(),
        None => {
            let flat = cb.flat_code();
            match cb.code.kind {
                Kind::Binary { .. } => Imaging::sequential(flat.slots(), 1),
                Kind::Pseudocolour { .. } => Imaging {
                    rounds: flat.slots() as u32,
                    channels: 1,
                    map: (0..flat.slots() as u32).map(|s| Some((s + 1, 1))).collect(),
                },
            }
        }
    }
}

fn channel_names(cb: &Codebook, im: &Imaging) -> Vec<String> {
    match &cb.imaging {
        Some(ImagingPlan { channels, .. }) => channels.clone(),
        None => (1..=im.channels).map(|c| c.to_string()).collect(),
    }
}

/// Every word written to the codebooks: the targets, then the blanks, `(name, channel, word)`.
fn entries(cb: &Codebook) -> Vec<(String, u32, usize)> {
    cb.targets
        .iter()
        .map(|t| (t.name.clone(), t.channel, t.word))
        .chain(
            cb.blanks
                .iter()
                .map(|b| (b.name.clone(), b.channel, b.word)),
        )
        .collect()
}

/// The MERlin codebook (binary codes only): `version`, `codebook_name`, `bit_names`, then
/// `name,id,barcode` rows; the id is the target's name (U-Probe designs against the target,
/// not one transcript).
pub fn merlin(cb: &Codebook, name: &str) -> Option<String> {
    if !matches!(cb.code.kind, Kind::Binary { .. }) {
        return None;
    }
    let total = cb.slots() * cb.channels as usize;
    let mut out = format!("version,1.0\ncodebook_name,{name}\nbit_names");
    for b in 0..total {
        out.push_str(&format!(",bit{}", b + 1));
    }
    out.push_str("\nname,id,barcode\n");
    for (n, ch, w) in entries(cb) {
        let on = cb.global_slots(ch, w);
        let barcode: String = (0..total as u32)
            .map(|s| if on.contains(&s) { '1' } else { '0' })
            .collect();
        out.push_str(&format!("{n},{n},{barcode}\n"));
    }
    Some(out)
}

/// The SpaceTx codebook of starfish: rounds and channels 0-based, from the imaging plan.
pub fn starfish(cb: &Codebook) -> Value {
    let im = plan(cb);
    let mappings: Vec<Value> = entries(cb)
        .into_iter()
        .map(|(n, ch, w)| {
            let mut codeword: Vec<(u32, u32)> = cb
                .global_slots(ch, w)
                .into_iter()
                .filter_map(|s| im.map.get(s as usize).copied().flatten())
                .map(|(r, c)| (r - 1, c - 1))
                .collect();
            codeword.sort_unstable();
            json!({
                "codeword": codeword
                    .iter()
                    .map(|(r, c)| json!({"r": r, "c": c, "v": 1}))
                    .collect::<Vec<_>>(),
                "target": n,
            })
        })
        .collect();
    json!({"version": SPACETX_VERSION, "mappings": mappings})
}

/// Per round and channel: the slot, its readout and the targets it lights up.
pub fn rounds(cb: &Codebook) -> String {
    let im = plan(cb);
    let names = channel_names(cb, &im);
    let mut rows: Vec<(u32, u32, u32)> = im
        .map
        .iter()
        .enumerate()
        .filter_map(|(s, rc)| rc.map(|(r, c)| (r, c, s as u32)))
        .collect();
    rows.sort_unstable();
    let mut out = String::from("round\tchannel\tslot\treadout\treadout_probe\ttargets\n");
    for (r, c, s) in rows {
        let targets: Vec<&str> = cb
            .targets
            .iter()
            .filter(|t| cb.global_slots(t.channel, t.word).contains(&s))
            .map(|t| t.name.as_str())
            .collect();
        let (readout, probe) = cb
            .readouts
            .get(s as usize)
            .map_or(("", ""), |x| (x.name.as_str(), x.sequence.as_str()));
        out.push_str(&format!(
            "{r}\t{}\t{}\t{readout}\t{probe}\t{}\n",
            names
                .get(c as usize - 1)
                .cloned()
                .unwrap_or_else(|| c.to_string()),
            cb.slot_name(s),
            targets.join(",")
        ));
    }
    out
}

/// U-Probe's codebook table: one row per target and blank.
pub fn table(cb: &Codebook, probes: &HashMap<String, usize>) -> String {
    let mut out =
        String::from("target\tchannel\tword\tslots\treadouts\texpression\tprobes\tflags\n");
    let under: Vec<String> = cb.under_probed(probes).into_iter().map(|u| u.0).collect();
    for (n, ch, w) in entries(cb) {
        let slots = cb.global_slots(ch, w);
        let target = cb
            .targets
            .iter()
            .find(|t| t.name == n && t.channel == ch && t.word == w);
        let readouts: Vec<&str> = slots
            .iter()
            .filter_map(|&s| cb.readouts.get(s as usize).map(|r| r.name.as_str()))
            .collect();
        let flag = match target {
            None => "blank",
            Some(_) if under.contains(&n) => "under_probed",
            Some(_) => "",
        };
        out.push_str(&format!(
            "{n}\t{}\t{}\t{}\t{}\t{}\t{}\t{flag}\n",
            ch + 1,
            cb.word_string(w),
            slots
                .iter()
                .map(|s| (s + 1).to_string())
                .collect::<Vec<_>>()
                .join(","),
            readouts.join(","),
            target
                .and_then(|t| t.expression)
                .map_or(String::new(), |e| format!("{e}")),
            target.map_or(String::new(), |_| probes
                .get(&n)
                .copied()
                .unwrap_or(0)
                .to_string()),
        ));
    }
    out
}

/// The `encoding` section of `summary.json`.
pub fn section(cb: &Codebook, probes: &HashMap<String, usize>, files: &[String]) -> Value {
    let loads = cb.loads();
    let max_load = loads
        .as_ref()
        .and_then(|l| l.iter().copied().reduce(f64::max));
    let im = plan(cb);
    json!({
        "codebook": cb.name,
        "kind": match cb.code.kind {
            Kind::Binary { bits, weight } => json!({"type": "binary", "bits": bits, "weight": weight}),
            Kind::Pseudocolour { rounds, colours, parity } =>
                json!({"type": "pseudocolour", "rounds": rounds, "colours": colours, "parity": parity}),
        },
        "construction": cb.construction,
        "size": cb.code.len(),
        "optimal": cb.optimal,
        "johnson_bound": cb.upper_bound,
        "distance": cb.code.distance,
        "channels": cb.channels,
        "assignment": cb.assign.describe(),
        "assignment_applied": !matches!(cb.assign, upl_check::encoding::Assign::Balanced { applied: false, .. }),
        "objective": cb.objective,
        "loads": loads,
        "max_load": max_load,
        "spots_per_round": cb.spots_per_round(),
        "min_probes": cb.min_probes,
        "max_shared": cb.max_shared,
        "readouts": cb.readouts_table,
        "targets": cb.targets.iter().map(|t| json!({
            "name": t.name,
            "channel": t.channel + 1,
            "word": cb.word_string(t.word),
            "expression": t.expression,
            "probes": probes.get(&t.name).copied().unwrap_or(0),
        })).collect::<Vec<_>>(),
        "blanks": cb.blanks.iter().map(|b| json!({"name": b.name, "channel": b.channel + 1, "word": cb.word_string(b.word)})).collect::<Vec<_>>(),
        "under_probed": cb.under_probed(probes).iter().map(|(n, p, m)| json!({"target": n, "probes": p, "min_probes": m})).collect::<Vec<_>>(),
        "imaging": {
            "plan": cb.imaging.as_ref().map(|p| p.name.clone()),
            "rounds": im.rounds,
            "channels": channel_names(cb, &im),
            "max_spots": cb.imaging.as_ref().and_then(|p| p.max_spots),
        },
        "files": files,
    })
}

/// The amplifier imaging plans (`image TABLE with PLAN`), for `summary.json`.
pub fn amplifiers(enc: &Encoding) -> Vec<Value> {
    enc.amplifiers
        .iter()
        .map(|a| {
            json!({
                "table": a.table,
                "plan": a.plan.name,
                "rounds": a.plan.map.rounds,
                "channels": a.plan.channels,
                "targets": a.bound.iter().map(|(t, row)| {
                    let at = a.rows.iter().position(|r| r == row).and_then(|i| a.plan.map.map.get(i).copied().flatten());
                    json!({
                        "target": t,
                        "amplifier": row,
                        "round": at.map(|x| x.0),
                        "channel": at.and_then(|x| a.plan.channels.get(x.1 as usize - 1).cloned()),
                    })
                }).collect::<Vec<_>>(),
            })
        })
        .collect()
}

/// Final probes per target, from `summary.json`.
pub fn probes(summary: &Value) -> HashMap<String, usize> {
    summary["targets"]
        .as_object()
        .map(|m| {
            m.iter()
                .map(|(k, v)| (k.clone(), v["final"].as_u64().unwrap_or(0) as usize))
                .collect()
        })
        .unwrap_or_default()
}

/// The notices (`W0850`) of `summary.json`.
fn notices(enc: &Encoding) -> Value {
    json!(enc
        .notices
        .iter()
        .map(|(family, text)| json!({"code": "W0850", "family": family, "text": text}))
        .collect::<Vec<_>>())
}

/// The codebook files, `(name, content)`, in the order they are written.
fn files(cb: &Codebook, protocol: &str, probes: &HashMap<String, usize>) -> Vec<(String, String)> {
    let mut files: Vec<(String, String)> = Vec::new();
    if let Some(text) = merlin(cb, protocol) {
        files.push((format!("{protocol}.codebook.merlin.csv"), text));
    }
    files.push((
        format!("{protocol}.codebook.starfish.json"),
        format!("{:#}\n", starfish(cb)),
    ));
    files.push((format!("{protocol}.rounds.tsv"), rounds(cb)));
    files.push((format!("{protocol}.codebook.tsv"), table(cb, probes)));
    files
}

/// A TSV table as `{"columns": [...], "rows": [[...], ...]}`, every cell a string.
fn tsv_json(text: &str) -> Value {
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let columns = lines.next().unwrap_or_default();
    json!({"columns": columns, "rows": lines.collect::<Vec<_>>()})
}

/// What the workbook and the HTML report show of the encoding, as entries of the protocol
/// they read: `upl_encoding` (the `summary.json` section `encoding`, plus the tables of
/// `PROTOCOL.codebook.tsv` and `PROTOCOL.rounds.tsv` under `tables`), `upl_notices` and
/// `upl_amplifiers`, each when the run has it (prefixed: a 0.7.0 YAML protocol has an
/// `encoding` of its own). `summary` gives the final probes per target.
pub fn report(protocol: &str, enc: &Encoding, summary: &Value) -> Vec<(&'static str, Value)> {
    let mut out = Vec::new();
    if let Some(cb) = &enc.codebook {
        let probes = probes(summary);
        let names: Vec<String> = files(cb, protocol, &probes)
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        let mut section = section(cb, &probes, &names);
        section["tables"] = json!({
            "codebook": tsv_json(&table(cb, &probes)),
            "rounds": tsv_json(&rounds(cb)),
        });
        out.push(("upl_encoding", section));
    }
    if !enc.notices.is_empty() {
        out.push(("upl_notices", notices(enc)));
    }
    if !enc.amplifiers.is_empty() {
        out.push(("upl_amplifiers", json!(amplifiers(enc))));
    }
    out
}

/// Writes the codebook files next to the probe table and fills `summary["encoding"]`,
/// `summary["notices"]`; returns the files written and the `W0853` lines for the log.
pub fn write(
    dir: &Path,
    protocol: &str,
    enc: &Encoding,
    summary: &mut Value,
) -> Result<(Vec<PathBuf>, Vec<String>), String> {
    let probes = probes(summary);
    let mut written = Vec::new();
    let mut log = Vec::new();
    if !enc.generated.is_empty() {
        std::fs::create_dir_all(dir).map_err(|e| format!("cannot write {}: {e}", dir.display()))?;
        summary["generated_tables"] = json!(enc.generated);
        for table in &enc.generated {
            let path = dir.join(format!("{}.tsv", table.name));
            std::fs::write(&path, &table.tsv)
                .map_err(|e| format!("cannot write {}: {e}", path.display()))?;
            written.push(path);
        }
    }
    if !enc.notices.is_empty() {
        summary["notices"] = notices(enc);
    }
    if !enc.amplifiers.is_empty() {
        summary["amplifiers"] = json!(amplifiers(enc));
    }
    let Some(cb) = &enc.codebook else {
        return Ok((written, log));
    };
    std::fs::create_dir_all(dir).map_err(|e| format!("cannot write {}: {e}", dir.display()))?;
    let files = files(cb, protocol, &probes);
    for (name, text) in &files {
        let path = dir.join(name);
        std::fs::write(&path, text).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
        written.push(path);
    }
    for (t, n, min) in cb.under_probed(&probes) {
        log.push(format!(
            "warning[W0853]: `{t}` has {n} probes (fewer than {min}): it keeps word {} but will be detected less often",
            cb.targets
                .iter()
                .find(|x| x.name == t)
                .map_or(String::new(), |x| cb.word_string(x.word))
        ));
    }
    let names: Vec<String> = files.into_iter().map(|(n, _)| n).collect();
    summary["encoding"] = section(cb, &probes, &names);
    if let Some(out) = summary["output_files"].as_object_mut() {
        out.insert("codebook".into(), json!(names));
    }
    if let Some(warnings) = summary["warnings"].as_array_mut() {
        for (t, n, min) in cb.under_probed(&probes) {
            warnings.push(json!({"code": "W0853", "target": t, "probes": n, "min_probes": min}));
        }
    }
    Ok((written, log))
}

pub use upl_check::hir::Acceptance;

/// The acceptances a protocol declares (`accept reference_hits`, `upl.md` 21.8), in
/// declaration order, imported declarations included.
pub fn acceptances(protocol: Option<&upl_check::hir::Protocol>) -> Vec<Acceptance> {
    protocol.map_or(Vec::new(), |p| p.accepted_reference_hits.clone())
}

/// `source.accepted_reference_hits` of the lock file (`lock.md` 1).
pub fn acceptances_json(list: &[Acceptance]) -> Value {
    list.iter()
        .map(|a| json!({"declaration": a.declaration, "name": a.name, "reason": a.reason}))
        .collect()
}

/// One sequence of the reference check.
struct Query {
    name: String,
    sequence: String,
    /// What the message calls it.
    what: &'static str,
    /// The index of the acceptance that covers it.
    accept: Option<usize>,
}

/// One sequence of an acceptance, as the reference check found it.
#[derive(Debug, Clone)]
pub struct Accepted {
    /// The index of the acceptance.
    pub accept: usize,
    /// The sequence as `W0610` names it.
    pub name: String,
    /// Its length, nt.
    pub length: usize,
    /// The threshold applied to it.
    pub threshold: usize,
    /// Its longest shared run (`None`: under 14 nt).
    pub longest: Option<usize>,
}

/// What a reference check found.
#[derive(Debug, Default)]
pub struct Checked {
    /// The lines for the log.
    pub log: Vec<String>,
    /// The search ran (`false`: nothing to search, or a `note:` line says why it could not).
    pub ran: bool,
    /// The sequences searched for an acceptance.
    pub searched: Vec<Accepted>,
    /// The transcript bases read: the size of the reference the thresholds come from.
    pub transcript_bases: u64,
    /// What the search cost, for `timings.json` (`spec/summary.md`, "Timings"); `None` when
    /// it did not run.
    pub timing: Option<Value>,
}

/// Adds the reference checks of a run to its `timings.json` object: the list
/// `reference_check`, their sum as the phase `reference_check`, and the sum to `total`.
pub fn add_timings(timings: &mut Value, checks: &[Checked]) {
    let entries: Vec<Value> = checks.iter().filter_map(|c| c.timing.clone()).collect();
    if entries.is_empty() || !timings.is_object() {
        return;
    }
    let millis = |s: f64| (s * 1000.0).round() / 1000.0;
    let seconds: f64 = entries.iter().filter_map(|e| e["seconds"].as_f64()).sum();
    if let Some(total) = timings["total"].as_f64() {
        timings["total"] = json!(millis(total + seconds));
    }
    if timings["phases"].is_object() {
        timings["phases"]["reference_check"] = json!(millis(seconds));
    }
    timings["reference_check"] = Value::Array(entries);
}

/// `W0610` (`spec/encoding.md` 7): the auxiliary sequences of the protocol sharing a run with
/// a transcript of the reference, in either orientation
/// (`upl_exec::reference_check::auxiliary_hits`), that reaches the threshold of the sequence
/// (`upl_exec::reference_check::threshold`: from its length and the transcript bases of the
/// reference, at least 14 nt). Appends one entry per such sequence to `summary["warnings"]`,
/// or to `summary["accepted_reference_hits"]` when its table carries `accept reference_hits`,
/// and one entry for the check, with every sequence, to `summary["reference_check"]`; returns
/// the lines for the log; never fails the run (a check that cannot run gives a `note:` line).
/// Nothing when the protocol has no auxiliary sequence.
pub fn reference_check(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    enc: &Encoding,
    accepted: &[Acceptance],
    summary: &mut Value,
) -> Checked {
    let what = |name: &str| match &enc.codebook {
        Some(cb) if cb.readouts.iter().any(|r| r.name == *name) => "readout",
        _ => "auxiliary sequence",
    };
    let queries: Vec<Query> = enc
        .auxiliary
        .iter()
        .enumerate()
        .map(|(i, (name, sequence))| Query {
            name: name.clone(),
            sequence: sequence.clone(),
            what: what(name),
            accept: enc.auxiliary_tables.get(i).and_then(|table| {
                accepted
                    .iter()
                    .position(|a| a.declaration == "table" && a.name == *table)
            }),
        })
        .collect();
    reference_check_of(
        plan,
        genomes,
        base_dir,
        "auxiliary sequences",
        &queries,
        accepted,
        summary,
    )
}

/// [`reference_check`] for the design-level oligos of a run (`upl.md` 21.5): each distinct
/// sequence once, under the name of its oligo and instance; `skip` holds the sequences the
/// encoding check has reported already. The instances of an oligo with `accept
/// reference_hits` are searched under that oligo whatever else holds their sequence: the
/// clause is about this declaration (`upl.md` 21.8).
pub fn reference_check_design(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    design: &upl_exec::design::Built,
    skip: &[(String, String)],
    accepted: &[Acceptance],
    summary: &mut Value,
) -> Checked {
    let mut queries: Vec<Query> = Vec::new();
    for row in &design.rows {
        if row.sequence.is_empty() {
            continue;
        }
        let accept = accepted
            .iter()
            .position(|a| a.declaration == "oligo" && a.name == row.oligo);
        let known = match accept {
            Some(_) => queries
                .iter()
                .any(|q| q.accept == accept && q.sequence == row.sequence),
            None => {
                skip.iter().any(|(_, s)| *s == row.sequence)
                    || queries
                        .iter()
                        .any(|q| q.accept.is_none() && q.sequence == row.sequence)
            }
        };
        if known {
            continue;
        }
        let instance = match (row.level, row.targets.first()) {
            ("row", _) => format!(" ({} {})", row.table, row.row),
            ("target", Some(target)) => format!(" ({target})"),
            _ => String::new(),
        };
        queries.push(Query {
            name: format!("{}{instance}", row.oligo),
            sequence: row.sequence.clone(),
            what: "design-level oligo",
            accept,
        });
    }
    reference_check_of(
        plan,
        genomes,
        base_dir,
        "design-level oligos",
        &queries,
        accepted,
        summary,
    )
}

fn reference_check_of(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    what: &'static str,
    queries: &[Query],
    accepted: &[Acceptance],
    summary: &mut Value,
) -> Checked {
    use crate::transcriptome::thousands;
    use upl_exec::reference_check::{expected_runs, threshold, CHANCE_LEVEL, MIN_RUN};
    let mut out = Checked::default();
    if queries.is_empty() {
        return out;
    }
    let auxiliary: Vec<(String, String)> = queries
        .iter()
        .map(|q| (q.name.clone(), q.sequence.clone()))
        .collect();
    let started = std::time::Instant::now();
    let searched = match upl_exec::reference_check::auxiliary_hits(
        plan, genomes, base_dir, &auxiliary, MIN_RUN,
    ) {
        Ok(searched) => searched,
        Err(e) => {
            out.log.push(format!(
                "note: the auxiliary sequences were not checked against the reference (W0610): {e}"
            ));
            return out;
        }
    };
    // The step line of the run log and the entry of `timings.json` (`spec/summary.md`,
    // "Timings"): the check reads every transcript, which on a full annotation is the
    // slowest thing a small run does.
    let seconds = started.elapsed().as_secs_f64();
    let millis = |s: f64| (s * 1000.0).round() / 1000.0;
    out.log.push(format!(
        "{:>3} {:<12} {:<28} {} sequence(s) against {} transcript(s)  {seconds:.3} s",
        "",
        "reference",
        what,
        queries.len(),
        searched.transcripts,
    ));
    let listed: Vec<String> = searched
        .parts
        .iter()
        .map(|(name, s)| format!("{name} {s:.3}"))
        .collect();
    out.log.push(format!("{:17}({} s)", "", listed.join(", ")));
    out.timing = Some(json!({
        "step": format!("reference check of the {what} (W0610)"),
        "sequences": queries.len(),
        "transcripts": searched.transcripts,
        "seconds": millis(seconds),
        "parts": searched
            .parts
            .iter()
            .map(|(name, s)| (name.to_string(), json!(millis(*s))))
            .collect::<serde_json::Map<String, Value>>(),
    }));
    let bases = searched.transcript_bases;
    out.transcript_bases = bases;
    out.ran = true;
    let reference = plan.reference.as_deref().unwrap_or("");
    let orientation = |rc: bool| {
        if rc {
            "reverse complement"
        } else {
            "as written"
        }
    };
    // Per sequence: its threshold (from its length and the size of the reference), its
    // longest run (the first hit; `None` under 14 nt) and the hits that reach the threshold.
    let found: Vec<(usize, Vec<upl_exec::reference_check::ReferenceHit>, usize)> = queries
        .iter()
        .zip(searched.hits)
        .map(|(query, hits)| {
            let k = threshold(query.sequence.len(), bases);
            let reaching = hits.iter().take_while(|h| h.shared >= k).count();
            (k, hits, reaching)
        })
        .collect();
    // One line for the check, whatever it found, and its entry of `summary.json`.
    let reaching = found.iter().filter(|f| f.2 > 0).count();
    let (low, high) = found.iter().fold((usize::MAX, 0), |(low, high), f| {
        (low.min(f.0), high.max(f.0))
    });
    let thresholds = if low == high {
        format!("{low} nt")
    } else {
        format!("{low} to {high} nt, by sequence length")
    };
    let largest = queries
        .iter()
        .zip(&found)
        .filter_map(|(query, f)| f.1.first().map(|hit| (query, hit)))
        .reduce(|best, next| {
            if next.1.shared > best.1.shared {
                next
            } else {
                best
            }
        });
    let largest_text = match largest {
        Some((query, hit)) => format!(
            "largest shared run {} nt ({} `{}`: transcript {}, gene {}, {})",
            hit.shared,
            query.what,
            query.name,
            hit.transcript,
            hit.gene,
            orientation(hit.reverse_complement)
        ),
        None => format!("no shared run of {MIN_RUN} nt or more"),
    };
    out.log.push(format!(
        "note: reference check of the {what}: {} sequence(s) against reference `{reference}` ({} transcript(s), {} bases); threshold {thresholds} (the shortest run, of {MIN_RUN} nt at least and of the whole sequence at most, that a random sequence of that length is expected to share with a reference of this size at most {CHANCE_LEVEL} times); {reaching} at or above it; {largest_text}",
        queries.len(),
        thousands(searched.transcripts),
        thousands(bases as usize),
    ));
    let sequences: Vec<Value> = queries
        .iter()
        .zip(&found)
        .map(|(query, (k, hits, reaching))| {
            let mut entry = json!({
                "name": query.name,
                "length": query.sequence.len(),
                "threshold": k,
                "longest_run": hits.first().map(|h| h.shared),
                "hits": reaching,
                "result": match (reaching, query.accept) {
                    (0, _) => "below_threshold",
                    (_, Some(_)) => "accepted",
                    (_, None) => "warned",
                },
            });
            if let Some(hit) = hits.first() {
                entry["transcript"] = json!(hit.transcript);
                entry["gene"] = json!(hit.gene);
                entry["orientation"] = json!(orientation(hit.reverse_complement));
            }
            entry
        })
        .collect();
    let entry = json!({
        "checked": what,
        "reference": reference,
        "transcripts": searched.transcripts,
        "transcript_bases": bases,
        "min_run": MIN_RUN,
        "chance_level": CHANCE_LEVEL,
        "at_or_above_threshold": reaching,
        "largest_run": largest.map(|(_, hit)| hit.shared),
        "sequences": sequences,
    });
    match summary["reference_check"].as_array_mut() {
        Some(list) => list.push(entry),
        None => summary["reference_check"] = json!([entry]),
    }
    for (query, (k, hits, reaching)) in queries.iter().zip(found) {
        let (name, what) = (&query.name, query.what);
        let length = query.sequence.len();
        if let Some(a) = query.accept {
            out.searched.push(Accepted {
                accept: a,
                name: name.clone(),
                length,
                threshold: k,
                longest: hits.first().map(|h| h.shared),
            });
        }
        if reaching == 0 {
            continue;
        }
        let (first, hits) = (&hits[0], &hits[..reaching]);
        if let Some(a) = query.accept.map(|a| &accepted[a]) {
            // `accept reference_hits` on the declaration (`upl.md` 21.8): searched all the
            // same, reported with the reason and the count, and recorded. The count is of
            // the transcripts that reach the threshold of the sequence.
            let raised = if k > MIN_RUN {
                format!(
                    "; the threshold is {k} nt for a sequence of {length} nt against the {} transcript bases of this reference",
                    thousands(bases as usize)
                )
            } else {
                String::new()
            };
            out.log.push(format!(
                "note: reference hits accepted: {what} `{name}` shares {k} nt or more with {} transcript(s) of reference `{reference}` (longest run {} nt: transcript {}, gene {}, {}{raised}); accepted by `accept reference_hits` on {} `{}`: {:?}",
                hits.len(),
                first.shared,
                first.transcript,
                first.gene,
                orientation(first.reverse_complement),
                a.declaration,
                a.name,
                a.reason,
            ));
            let entry = json!({
                "name": name,
                "declaration": a.declaration,
                "declared": a.name,
                "reason": a.reason,
                "hits": hits.len(),
                "shared": first.shared,
                "max_shared": k,
            });
            match summary["accepted_reference_hits"].as_array_mut() {
                Some(list) => list.push(entry),
                None => summary["accepted_reference_hits"] = json!([entry]),
            }
            continue;
        }
        let more = match hits.len() {
            1 => String::new(),
            n => format!(" and {} more transcripts", n - 1),
        };
        // Why this threshold: the floor, a reference large enough to raise it, or the whole
        // sequence when even that is at chance level.
        let size = thousands(bases as usize);
        let why = if expected_runs(length, k, bases) > CHANCE_LEVEL {
            format!(
                "the whole sequence: reference `{reference}` has {size} transcript bases, and a random sequence is expected to share any shorter run with them more than {CHANCE_LEVEL} times"
            )
        } else if k == MIN_RUN {
            format!(
                "the shortest run reported, inferred from Moffitt 2016's 11-nt rule; reference `{reference}` has {size} transcript bases, too few to raise it"
            )
        } else {
            format!(
                "the threshold grows with the reference: `{reference}` has {size} transcript bases, and {k} nt is the shortest run, of at least {MIN_RUN} nt, that a random sequence of this length is expected to share with them at most {CHANCE_LEVEL} times; a shorter run is at chance level there"
            )
        };
        out.log.push(format!(
            "warning[W0610]: {what} `{name}` shares {} nt with transcript {} (gene {}, {}){more}: it could bind that RNA in the sample; every transcript of reference `{reference}` was checked for exact runs in either orientation, and a run of {k} nt or more is reported for a sequence of {length} nt ({why}; expression not weighed); use another sequence, or, if it is meant to bind there, say so with `accept reference_hits \"reason\"` on {}",
            first.shared,
            first.transcript,
            first.gene,
            orientation(first.reverse_complement),
            if what == "design-level oligo" {
                "the oligo"
            } else {
                "its table"
            },
        ));
        if let Some(warnings) = summary["warnings"].as_array_mut() {
            let hits: Vec<Value> = hits
                .iter()
                .map(|h| {
                    json!({
                        "transcript": h.transcript,
                        "gene": h.gene,
                        "shared": h.shared,
                        "orientation": orientation(h.reverse_complement),
                    })
                })
                .collect();
            warnings
                .push(json!({"code": "W0610", "sequence": name, "max_shared": k, "hits": hits}));
        }
    }
    out
}

/// `W0611` (`upl.md` 21.8): the acceptances that accepted nothing. `checks` are the reference
/// checks of the run; an acceptance is unnecessary when the check of its kind ran and none of
/// its sequences shares a run that reaches its threshold (the threshold of `W0610`), or (a
/// table) when no check reads a sequence of it. `tables_read`
/// and `oligos_read`: whether the auxiliary sequences, and the design-level oligos, were
/// looked at (`false` without a reference, and when their check could not run): nothing is
/// said about a clause whose sequences were not. Appends to `summary["warnings"]` and
/// returns the lines for the log.
pub fn unnecessary_acceptances(
    reference: &str,
    accepted: &[Acceptance],
    checks: &[&Checked],
    tables_read: bool,
    oligos_read: bool,
    summary: &mut Value,
) -> Vec<String> {
    use upl_check::encoding::codes::ACCEPTED_NO_HIT;
    use upl_exec::reference_check::MIN_RUN;
    let mut log = Vec::new();
    for (i, a) in accepted.iter().enumerate() {
        let read = match a.declaration {
            "table" => tables_read,
            _ => oligos_read,
        };
        if !read {
            continue;
        }
        let found: Vec<(&Accepted, u64)> = checks
            .iter()
            .flat_map(|c| {
                c.searched
                    .iter()
                    .filter(|s| s.accept == i)
                    .map(|s| (s, c.transcript_bases))
            })
            .collect();
        if found
            .iter()
            .any(|(s, _)| s.longest.is_some_and(|run| run >= s.threshold))
        {
            continue;
        }
        let why = if found.is_empty() && a.declaration == "table" {
            "the reference check reads none of its sequences in this protocol (it reads the readouts of used slots and the component cells of bound rows; a design-level oligo built from the table takes the clause itself)".to_string()
        } else {
            let (low, high) = found
                .iter()
                .fold((usize::MAX, MIN_RUN), |(low, high), (s, _)| {
                    (low.min(s.threshold), high.max(s.threshold))
                });
            let low = low.min(high);
            let reach = if low == high {
                format!("shares {low} nt or more")
            } else {
                format!(
                    "shares a run of its threshold ({low} to {high} nt, by sequence length) or more"
                )
            };
            // A run that would have counted on a smaller reference: say what it is, and why
            // it does not count here.
            let longest = found
                .iter()
                .filter_map(|(s, bases)| s.longest.map(|run| (run, *s, *bases)))
                .reduce(|best, next| if next.0 > best.0 { next } else { best });
            let below = match longest {
                Some((run, s, bases)) => format!(
                    " (the longest shared run is {run} nt, of `{}`: under the threshold of {} nt for a sequence of {} nt against the {} transcript bases of this reference, where a run that short is at chance level)",
                    s.name,
                    s.threshold,
                    s.length,
                    crate::transcriptome::thousands(bases as usize)
                ),
                None => String::new(),
            };
            format!(
                "none of its checked sequences {reach} with a transcript of reference `{reference}`{below}"
            )
        };
        log.push(format!(
            "warning[{ACCEPTED_NO_HIT}]: `accept reference_hits` on {} `{}` is unnecessary: {why}; remove the clause (reason given: {:?})",
            a.declaration, a.name, a.reason
        ));
        if let Some(warnings) = summary["warnings"].as_array_mut() {
            warnings.push(json!({
                "code": ACCEPTED_NO_HIT,
                "declaration": a.declaration,
                "declared": a.name,
                "reason": a.reason,
            }));
        }
    }
    log
}
