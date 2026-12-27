//! `probes.tsv` and `summary.json` (`compiler/spec/summary.md`).

use crate::bind::Bound;
use crate::eval::arg;
use crate::table::Table;
use crate::{RunError, Stage, Status};
use serde_json::{json, Map, Value as Json};
use upl_plan::{Emit, Key, Op, Plan, Value};
use upl_syntax::Diagnostic;

/// The probes table: `target`, `site`, the site parts, then the columns of the plan's
/// `emit` in its order; a detail column a plugin named at run time follows its measurement.
pub fn tsv(plan: &Plan, table: &Table, emit: &Emit) -> String {
    let x = match &plan.nodes[0].op {
        Op::Extract(x) => x,
        _ => unreachable!("a verified plan starts with extract"),
    };
    // (header, plan column) or (header, run-time detail).
    enum Source<'a> {
        Target,
        Column(usize),
        Detail(&'a crate::table::Detail),
        Provenance(&'a crate::table::Cells),
        Relaxed,
        NSites,
        Sites,
    }
    let mut names: Vec<String> = vec!["target".into(), "site".into()];
    let mut sources = vec![Source::Target, Source::Column(x.site)];
    for p in &x.parts {
        names.push(format!("site.{}", p.name));
        sources.push(Source::Column(p.column));
    }
    // Provenance follows the position columns the executor adds (`start`, `end`, `index`).
    let index = plan.finalize().map(|f| f.index);
    let position = |c: usize| c == x.start || c == x.end || Some(c) == index;
    let after = emit
        .columns
        .iter()
        .take_while(|c| position(c.column))
        .count();
    for (i, c) in emit.columns.iter().enumerate() {
        if i == after && plan.relax.is_some() {
            names.push("relaxed".into());
            sources.push(Source::Relaxed);
        }
        if i == after {
            for (name, cells) in &table.provenance {
                names.push(name.clone());
                sources.push(Source::Provenance(cells));
            }
        }
        names.push(c.name.clone());
        sources.push(Source::Column(c.column));
        for d in table.details.iter().filter(|d| d.of == c.column) {
            names.push(format!("{}.{}", c.name, d.name));
            sources.push(Source::Detail(d));
        }
    }
    // A kept unit that binds several sites of its target (`spacing`, `take_evenly`,
    // `take_uniform`, `cross_hybridization`, `dimer_limit` keep it once): `n_sites` and
    // `sites` (`start-end;...` along the target) on every row, the row's own site otherwise.
    let multi_site = table.sites.len() == table.rows() && table.sites.iter().any(Option::is_some);
    let own_site = |row: usize| -> (i64, i64) {
        let at = |c: usize| match table.col(c) {
            Some(crate::table::Cells::Int(v)) => v[row].unwrap_or(0),
            _ => 0,
        };
        (at(x.start), at(x.end))
    };
    let sites_of = |row: usize| -> Vec<(i64, i64)> {
        match table.sites[row].as_ref().filter(|s| !s.is_empty()) {
            Some(s) => s.to_vec(),
            None => vec![own_site(row)],
        }
    };
    let cell = |source: &Source, row: usize| match source {
        Source::Target => plan.targets[table.target[row]].name.clone(),
        Source::Column(id) => table.col(*id).map_or(String::new(), |c| c.text(row)),
        Source::Detail(d) => d.cells[row].replace(['\t', '\r', '\n'], " "),
        Source::Provenance(cells) => cells.text(row),
        Source::Relaxed => table.relaxed.get(row).copied().unwrap_or(0).to_string(),
        Source::NSites => sites_of(row).len().to_string(),
        Source::Sites => sites_of(row)
            .iter()
            .map(|(s, e)| format!("{s}-{e}"))
            .collect::<Vec<_>>()
            .join(";"),
    };
    if multi_site {
        names.extend(["n_sites".into(), "sites".into()]);
        sources.extend([Source::NSites, Source::Sites]);
    }
    let mut out = names.join("\t");
    out.push('\n');
    for row in 0..table.rows() {
        let line: Vec<String> = sources.iter().map(|s| cell(s, row)).collect();
        out.push_str(&line.join("\t"));
        out.push('\n');
    }
    out
}

/// A statistic as 0.7.0 writes it: rounded to four decimals, `null` when not finite.
fn number(v: f64) -> Json {
    if !v.is_finite() {
        return Json::Null;
    }
    let rounded: f64 = format!("{v:.4}").parse().unwrap_or(v);
    json!(rounded)
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let pos = q * (sorted.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

/// `count`, `min`, `median`, `max` as in schema 1, then the statistics of `summary(stats:)`.
fn statistics(values: &[f64], stats: &[String]) -> Json {
    let mut v: Vec<f64> = values.iter().copied().filter(|x| x.is_finite()).collect();
    v.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let mut out = Map::new();
    out.insert("count".into(), json!(v.len()));
    out.insert("min".into(), number(v.first().copied().unwrap_or(f64::NAN)));
    out.insert("median".into(), number(quantile(&v, 0.5)));
    out.insert("max".into(), number(v.last().copied().unwrap_or(f64::NAN)));
    for s in stats {
        let value = match s.as_str() {
            "mean" => mean,
            // The sample standard deviation, as pandas.
            "std" if v.len() > 1 => {
                (v.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (n - 1.0)).sqrt()
            }
            "std" => f64::NAN,
            "q25" => quantile(&v, 0.25),
            "q75" => quantile(&v, 0.75),
            "range" if !v.is_empty() => v[v.len() - 1] - v[0],
            "range" => f64::NAN,
            _ => continue,
        };
        out.insert(s.clone(), number(value));
    }
    Json::Object(out)
}

/// The stage names of schema 1 for the steps that have one.
fn stage_label(step: &str) -> String {
    match step {
        "spacing" => "Remove overlap",
        "take_evenly" => "Equal spacing",
        "take_uniform" => "Homogeneity",
        "order" => "Sort",
        "pool_limit" => "Off-target pool limit",
        "avoid_clusters" => "Avoid off-target priming",
        "cross_hybridization" => "Cross-hybridization",
        "offtarget_pool" => "Thermodynamic off-target pool",
        other => return other.to_string(),
    }
    .to_string()
}

/// The number of probes the selector asks for per target (0.7.0 `_requested_probes`):
/// `take_uniform` when the protocol has one, else `take_evenly`, else `take_best`.
fn requested(plan: &Plan, t: usize) -> Option<i64> {
    let steps: Vec<&upl_plan::Step> = plan
        .nodes
        .iter()
        .filter_map(|n| match &n.op {
            Op::Select(s) if s.external.is_none() => Some(s),
            _ => None,
        })
        .collect();
    let step = steps
        .iter()
        .find(|s| s.function == "take_uniform")
        .or_else(|| steps.iter().find(|s| s.function == "take_evenly"))
        .or_else(|| steps.iter().find(|s| s.function == "take_best"))?;
    // With `per:` the number is asked of every group, and how many groups a target has is
    // not a property of the protocol: no number per target (`upl.md` section 10).
    if arg(&step.args, "per").is_some() {
        return None;
    }
    let number = |v: &Value| match v {
        Value::Param(p) => plan.targets[t].values[*p].number(),
        other => other.number(),
    };
    let own = match arg(&step.args, "per_target") {
        Some(Value::Map(entries)) => entries
            .iter()
            .find(|(k, _)| matches!(k, Key::Target(n) if *n == plan.targets[t].name))
            .and_then(|(_, v)| number(v)),
        _ => None,
    };
    own.or_else(|| arg(&step.args, "count").and_then(number))
        .map(|v| v as i64)
        .filter(|v| *v > 0)
}

/// SHA-256 of the plan as JSON, hex: the identity of what was executed (`plan.sha256` of the
/// lock file, and `sha256` of `uprobe-upl plan --json`).
pub(crate) fn plan_hash(plan: &Plan) -> String {
    use sha2::{Digest, Sha256};
    let text = serde_json::to_string(plan).unwrap_or_default();
    Sha256::digest(text.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// `<name>.lock.json`: what the result depends on besides the protocol text
/// (`compiler/spec/lock.md`).
pub(crate) fn lock(plan: &Plan, bound: &Bound, plugins: &[(String, String, String)]) -> Json {
    let mut transcripts = Map::new();
    for (t, chosen) in plan.targets.iter().zip(&bound.transcripts) {
        if let Some(c) = chosen {
            transcripts.insert(t.name.clone(), c.json());
        }
    }
    let reference = bound.reference.as_ref().map(|r| {
        let mut json = r.json();
        // `null` for an inline reference (`reference NAME(fasta: ...)`): no registry was read.
        json["registry"] = json!(r.registry.as_ref().map(|p| p.display().to_string()));
        json["transcripts"] = Json::Object(transcripts);
        // The junctions the junction measurements count (`upl.md` 9.1), per `absent_from`
        // setting and target; the key is absent from the lock of a plan without one.
        if !bound.junctions.is_empty() {
            let mut sets = Map::new();
            for set in bound.junctions.iter() {
                let mut per_target = Map::new();
                for (t, junctions) in plan.targets.iter().zip(&set.per_target) {
                    if t.annotated() {
                        let texts: Vec<String> = junctions.iter().map(|j| j.text()).collect();
                        per_target.insert(t.name.clone(), json!(texts));
                    }
                }
                sets.insert(set.filter.clone(), Json::Object(per_target));
            }
            json["junctions"] = Json::Object(sets);
        }
        // The minimum intron length (`upl.md` 9.2): recorded when the protocol states it or
        // when it left a gap out, so that the lock of a run it did not touch is unchanged.
        if let Some(gaps) = bound.short_gaps.as_ref() {
            if gaps.stated || gaps.any() {
                json["min_intron"] = json!(gaps.min_intron);
            }
            if gaps.any() {
                let mut per_target = Map::new();
                for (t, found) in plan.targets.iter().zip(&gaps.per_target) {
                    if !found.is_empty() {
                        let texts: Vec<String> = found.iter().map(|j| j.text()).collect();
                        per_target.insert(t.name.clone(), json!(texts));
                    }
                }
                json["excluded_gaps"] = Json::Object(per_target);
            }
        }
        json
    });
    let mut lock = json!({
        "lock_version": 2,
        // Filled by the command line (`uprobe-cli`, `lock.rs`): the protocol file, the table.
        "source": null,
        "output": null,
        "platform": {"os": std::env::consts::OS, "arch": std::env::consts::ARCH},
        "protocol": plan.protocol,
        "compiler": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
        "plan": {"sha256": plan_hash(plan), "passes": plan.passes},
        "reference": reference,
        "plugins": plugins.iter().map(|(name, version, sha256)| json!({
            "name": name, "version": version, "sha256": sha256,
        })).collect::<Vec<_>>(),
    });
    // Only for a plan with a `subject_*` measurement: what each subject is and the checksum
    // of its sequence (`lock.md` 1).
    if !bound.subjects.is_empty() {
        lock["subjects"] = bound.subjects.json(plan);
    }
    lock
}

/// `windows`: candidate windows per target; `None` when the run stopped before extraction.
#[allow(clippy::too_many_arguments)]
pub(crate) fn summary(
    plan: &Plan,
    table: &Table,
    stages: &[Stage],
    windows: Option<&[usize]>,
    notes: &[Diagnostic],
    error: Option<&(String, RunError)>,
    tsv: Option<&str>,
    bound: &Bound,
    lock_file: &str,
) -> (Status, Json) {
    let names: Vec<&str> = plan.targets.iter().map(|t| t.name.as_str()).collect();
    let n = names.len();
    let is_invalid = |t: usize| bound.invalid.get(t).copied().unwrap_or(false);
    let valid: Vec<usize> = (0..n).filter(|t| !is_invalid(*t)).collect();
    let invalid: Vec<&str> = (0..n)
        .filter(|t| is_invalid(*t))
        .map(|t| names[t])
        .collect();
    let none_valid = n > 0 && valid.is_empty();
    let final_counts = table.per_target(n);
    let window_of = |t: usize| windows.and_then(|w| w.get(t).copied()).unwrap_or(0);
    let total_windows: usize = windows.map_or(0, |w| w.iter().sum());

    // Schema 1 has one `Filters` stage for all requirements (the plan may hold them as
    // several filters between measurements); every later step is a stage of its own.
    // (label, step, rows after, rows after per target)
    let mut merged: Vec<(String, String, usize, Vec<usize>)> = Vec::new();
    let leading = stages.iter().take_while(|s| !s.select).count();
    if let Some(last) = stages[..leading].last() {
        merged.push((
            "Filters".into(),
            "require".into(),
            last.after,
            last.per_target.clone(),
        ));
    }
    for s in &stages[leading..] {
        let label = if s.select {
            stage_label(&s.step)
        } else {
            format!("{} {}", s.step, s.detail.join(", "))
        };
        merged.push((label, s.step.clone(), s.after, s.per_target.clone()));
    }
    let mut previous = total_windows;
    let mut stage_json = Vec::new();
    for (label, step, after, _) in &merged {
        stage_json.push(json!({
            "stage": label,
            "step": step,
            "before": previous,
            "after": after,
            "removed": previous - after,
        }));
        previous = *after;
    }

    let mut targets = Map::new();
    let mut without: Vec<&str> = Vec::new();
    let mut eliminated = Map::new();
    let mut shortfall = Map::new();
    for &t in &valid {
        let mut after_stage = Map::new();
        let (mut before, mut most, mut top) = (window_of(t), 0usize, Json::Null);
        let mut gone = Json::Null;
        for (label, _, _, per_target) in &merged {
            let after = per_target[t];
            after_stage.insert(label.clone(), json!(after));
            if before.saturating_sub(after) > most {
                most = before - after;
                top = json!(label);
            }
            if before > 0 && after == 0 {
                gone = json!(label);
            }
            before = after;
        }
        let wanted = requested(plan, t);
        if error.is_none() && final_counts[t] == 0 {
            without.push(names[t]);
            eliminated.insert(names[t].into(), gone);
        }
        if let Some(w) = wanted {
            if error.is_none() && (final_counts[t] as i64) < w {
                shortfall.insert(
                    names[t].into(),
                    json!({"requested": w, "final": final_counts[t]}),
                );
            }
        }
        let counted = windows.map(|_| window_of(t));
        targets.insert(
            names[t].into(),
            json!({
                "candidate_windows": counted,
                "probes_constructed": counted,
                "after_stage": after_stage,
                "final": final_counts[t],
                "requested_probes": wanted,
                "top_removal_stage": top,
                "transcripts": bound.transcripts.get(t).and_then(|c| c.as_ref()).map(|c| c.json()),
            }),
        );
    }

    let total = table.rows();
    let status = if error.is_some() {
        Status::Error
    } else if none_valid {
        Status::NoValidTargets
    } else if total_windows == 0 {
        Status::NoWindows
    } else if total == 0 {
        Status::NoProbes
    } else if !without.is_empty() || !shortfall.is_empty() || !invalid.is_empty() {
        Status::Partial
    } else {
        Status::Ok
    };

    let mut warnings: Vec<Json> = Vec::new();
    if !invalid.is_empty() {
        // Without `--continue-invalid`, invalid targets stop the run instead.
        let outcome = if error.is_some() {
            "stopped the run; fix them or pass --continue-invalid to skip them"
        } else {
            "skipped"
        };
        warnings.push(json!({
            "code": "invalid_targets", "targets": invalid,
            "message": format!("{} target(s) not found in the reference and {outcome}.", invalid.len()),
        }));
    }
    if !bound.duplicate_gene_names.is_empty() {
        let loci: Map<String, Json> = bound
            .duplicate_gene_names
            .iter()
            .map(|(name, loci)| (name.clone(), json!(loci)))
            .collect();
        warnings.push(json!({
            "code": "duplicate_gene_names",
            "targets": loci.keys().collect::<Vec<_>>(), "loci": loci,
            "message": format!("{} target(s) name several genes or loci of the annotation, which were extracted together as one target (targets are matched by gene name).", bound.duplicate_gene_names.len()),
        }));
    }
    if error.is_none() && windows.is_some() {
        let no_windows: Vec<&str> = valid
            .iter()
            .filter(|t| window_of(**t) == 0)
            .map(|t| names[*t])
            .collect();
        if !no_windows.is_empty() {
            warnings.push(json!({
                "code": "no_candidate_windows", "targets": no_windows,
                "message": format!("{} target(s) yielded no candidate windows (sequence missing or shorter than the window length).", no_windows.len()),
            }));
        }
        for s in &stage_json {
            if s["before"].as_u64() > Some(0) && s["after"].as_u64() == Some(0) {
                warnings.push(json!({
                    "code": "stage_removed_all", "stage": s["stage"], "removed": s["before"],
                    "message": format!("Post-process stage '{}' removed all {} remaining candidates.", s["stage"].as_str().unwrap_or(""), s["before"]),
                }));
            }
        }
        // Also when no target gives a window and the run stops before post-processing.
        if !without.is_empty() {
            warnings.push(json!({
                "code": "targets_without_probes", "targets": without, "eliminated_by": eliminated,
                "message": format!("{} target(s) have no final probes.", without.len()),
            }));
        }
        let short: Map<String, Json> = shortfall
            .iter()
            .filter(|(_, v)| v["final"].as_u64() > Some(0))
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        if !short.is_empty() {
            warnings.push(json!({
                "code": "fewer_probes_than_requested",
                "targets": short.keys().collect::<Vec<_>>(), "counts": short,
                "message": format!("{} target(s) have fewer probes than requested; all their passing probes were kept.", short.len()),
            }));
        }
        // Kept oligos that bind several sites of their target, each once.
        let site_col = match &plan.nodes[0].op {
            Op::Extract(x) => table.col(x.site),
            _ => None,
        };
        let mut multi: Vec<Json> = Vec::new();
        let mut seen: Vec<(usize, String)> = Vec::new();
        for row in 0..table.rows() {
            let Some(sites) = table.sites[row].as_ref().filter(|s| s.len() > 1) else {
                continue;
            };
            let sequence = site_col.map_or(String::new(), |c| c.text(row));
            if seen.contains(&(table.target[row], sequence.clone())) {
                continue;
            }
            seen.push((table.target[row], sequence.clone()));
            multi.push(json!({
                "target": names[table.target[row]], "sequence": sequence, "n_sites": sites.len(),
                "sites": sites.iter().map(|(s, e)| format!("{s}-{e}")).collect::<Vec<_>>(),
            }));
        }
        if !multi.is_empty() {
            warnings.push(json!({
                "code": "multi_site_oligos", "count": multi.len(),
                "oligos": multi.iter().take(50).collect::<Vec<_>>(),
                "message": format!("{} kept oligo(s) bind several sites of their target (internal repeats). Each is counted once and occupies all its sites for spacing and take_evenly.", multi.len()),
            }));
        }
    }

    let message = match (status, error) {
        (_, Some((doing, e))) => format!("Run failed during {doing}: {}", e.message),
        (Status::NoValidTargets, _) => {
            "No valid targets remained after validation against the reference.".to_string()
        }
        (Status::NoWindows, _) => "No target region sequences were extracted.".to_string(),
        (Status::NoProbes, _) => "No candidate passed the requirements and selection.".to_string(),
        (Status::Partial, _) => {
            let mut gaps = Vec::new();
            if !without.is_empty() || !invalid.is_empty() {
                gaps.push(format!(
                    "{} of {n} requested target(s) have no probes",
                    without.len() + invalid.len()
                ));
            }
            let fewer = shortfall
                .values()
                .filter(|v| v["final"].as_u64() > Some(0))
                .count();
            if fewer > 0 {
                gaps.push(format!(
                    "{fewer} target(s) have fewer probes than requested"
                ));
            }
            format!("{total} probes designed; {}.", gaps.join("; "))
        }
        _ => format!("{total} probes designed for all {} target(s).", valid.len()),
    };

    let mut attributes = Map::new();
    if let (Some(e), None) = (plan.emit(), error) {
        for c in &e.summary.columns {
            let Some(cells) = table.col(c.column) else {
                continue;
            };
            let values: Vec<f64> = (0..table.rows()).map(|r| cells.num(r)).collect();
            attributes.insert(c.name.clone(), statistics(&values, &e.summary.stats));
        }
    }
    let extract = match &plan.nodes[0].op {
        Op::Extract(x) => Some(x),
        _ => None,
    };
    let length = extract.map(|x| {
        if x.length.is_exact() {
            json!(x.length.min)
        } else {
            json!([x.length.min, x.length.max])
        }
    });
    let execution: Vec<Json> = stages
        .iter()
        .map(|s| {
            json!({
                "step": s.step, "detail": s.detail,
                "before": s.before, "after": s.after, "removed": s.before - s.after,
            })
        })
        .collect();
    let valid_names: Vec<&str> = valid.iter().map(|t| names[*t]).collect();
    let stopped_at = match (error, status) {
        (Some((doing, _)), _) => Some(doing.clone()),
        (None, Status::NoValidTargets) => Some("validate_targets".to_string()),
        _ => None,
    };
    let rna = extract.is_some_and(|x| matches!(x.source.as_str(), "mrna" | "cds" | "utr"));
    let selection = bound.selection.clone().or_else(|| {
        (rna && plan.reference.is_some())
            .then(|| extract.map(crate::bind::selection_setting))
            .flatten()
    });
    let summary = json!({
        "schema_version": 1,
        "upl_summary_version": 3,
        "generator": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
        "protocol_name": plan.protocol,
        "status": status.as_str(),
        "message": message,
        "stopped_at": stopped_at,
        "error": error.map(|(_, e)| format!("{}: {}", e.code, e.message)),
        "inputs": {
            "genome": plan.reference,
            "extract_source": extract.map(|x| x.source.clone()),
            "transcripts": selection,
            "target_length": length,
            "step": extract.map(|x| x.step),
            "requested_targets": names,
            "valid_targets": valid_names,
            "invalid_targets": invalid,
        },
        "reference": bound.reference.as_ref().map(|r| r.json()),
        "counts": {
            "requested_targets": n,
            "valid_targets": valid.len(),
            "candidate_windows": windows.map(|_| total_windows),
            "probes_constructed": windows.map(|_| total_windows),
            "final_probes": total,
            "targets_with_probes": final_counts.iter().filter(|c| **c > 0).count(),
        },
        "stages": stage_json,
        "targets": targets,
        "attributes": attributes,
        // A run that failed writes no lock (`lock.md`): the summary is its only record.
        "output_files": {"tsv": tsv, "summary": "summary.json", "lock": if error.is_some() { None } else { Some(lock_file) }},
        "flags": {"no_filtered_probes": error.is_none() && windows.is_some() && total == 0},
        "warnings": warnings,
        "notes": notes.iter().map(|d| json!({"code": d.code, "message": d.message})).collect::<Vec<_>>(),
        "execution": {"passes": plan.passes, "steps": execution},
    });
    let mut summary = summary;
    if let (Some(modifications), None) = (crate::modify::summary(plan, table), error) {
        summary["modifications"] = modifications;
    }
    (status, summary)
}
