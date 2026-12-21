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

/// `W0610` (`spec/encoding.md` 7): the auxiliary sequences of the protocol sharing a run of
/// `>= MAX_SHARED_REFERENCE` nt with a transcript of the reference, in either orientation
/// (`upl_exec::reference_check::auxiliary_hits`). Appends one entry per sequence with hits to
/// `summary["warnings"]` and returns the lines for the log; never fails the run (a check that
/// cannot run gives a `note:` line). Nothing when the protocol has no auxiliary sequence.
pub fn reference_check(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    enc: &Encoding,
    summary: &mut Value,
) -> Vec<String> {
    let what = |name: &str| match &enc.codebook {
        Some(cb) if cb.readouts.iter().any(|r| r.name == *name) => "readout",
        _ => "auxiliary sequence",
    };
    reference_check_of(plan, genomes, base_dir, &enc.auxiliary, &what, summary)
}

/// [`reference_check`] for the design-level oligos of a run (`upl.md` 21.5): each distinct
/// sequence once, under the name of its oligo and instance; `skip` holds the sequences the
/// encoding check has reported already.
pub fn reference_check_design(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    design: &upl_exec::design::Built,
    skip: &[(String, String)],
    summary: &mut Value,
) -> Vec<String> {
    let mut sequences: Vec<(String, String)> = Vec::new();
    for row in &design.rows {
        let known = |list: &[(String, String)]| list.iter().any(|(_, s)| *s == row.sequence);
        if row.sequence.is_empty() || known(skip) || known(&sequences) {
            continue;
        }
        let instance = match (row.level, row.targets.first()) {
            ("row", _) => format!(" ({} {})", row.table, row.row),
            ("target", Some(target)) => format!(" ({target})"),
            _ => String::new(),
        };
        sequences.push((format!("{}{instance}", row.oligo), row.sequence.clone()));
    }
    reference_check_of(
        plan,
        genomes,
        base_dir,
        &sequences,
        &|_| "design-level oligo",
        summary,
    )
}

fn reference_check_of(
    plan: &upl_plan::Plan,
    genomes: Option<&Path>,
    base_dir: Option<&Path>,
    auxiliary: &[(String, String)],
    what: &dyn Fn(&str) -> &'static str,
    summary: &mut Value,
) -> Vec<String> {
    use upl_check::encoding::MAX_SHARED_REFERENCE as K;
    if auxiliary.is_empty() {
        return Vec::new();
    }
    let hits =
        match upl_exec::reference_check::auxiliary_hits(plan, genomes, base_dir, auxiliary, K) {
            Ok(hits) => hits,
            Err(e) => {
                return vec![format!(
                "note: the auxiliary sequences were not checked against the reference (W0610): {e}"
            )]
            }
        };
    let reference = plan.reference.as_deref().unwrap_or("");
    let orientation = |rc: bool| {
        if rc {
            "reverse complement"
        } else {
            "as written"
        }
    };
    let mut log = Vec::new();
    for ((name, _), hits) in auxiliary.iter().zip(hits) {
        let Some(first) = hits.first() else {
            continue;
        };
        let what = what(name);
        let more = match hits.len() {
            1 => String::new(),
            n => format!(" and {} more transcripts", n - 1),
        };
        log.push(format!(
            "warning[W0610]: {what} `{name}` shares {} nt with transcript {} (gene {}, {}){more}: it could bind that RNA in the sample; every transcript of reference `{reference}` was checked for exact runs of {K} nt or more in either orientation (default threshold, inferred from Moffitt 2016's 11-nt rule; expression not weighed); use another sequence",
            first.shared,
            first.transcript,
            first.gene,
            orientation(first.reverse_complement),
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
                .push(json!({"code": "W0610", "sequence": name, "max_shared": K, "hits": hits}));
        }
    }
    log
}
