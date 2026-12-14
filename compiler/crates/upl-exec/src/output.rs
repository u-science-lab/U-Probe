//! `probes.tsv` and `summary.json` (`compiler/spec/summary.md`).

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
    }
    let mut names: Vec<String> = vec!["target".into(), "site".into()];
    let mut sources = vec![Source::Target, Source::Column(x.site)];
    for p in &x.parts {
        names.push(format!("site.{}", p.name));
        sources.push(Source::Column(p.column));
    }
    for c in &emit.columns {
        names.push(c.name.clone());
        sources.push(Source::Column(c.column));
        for d in table.details.iter().filter(|d| d.of == c.column) {
            names.push(format!("{}.{}", c.name, d.name));
            sources.push(Source::Detail(d));
        }
    }
    let cell = |source: &Source, row: usize| match source {
        Source::Target => plan.targets[table.target[row]].name.clone(),
        Source::Column(id) => table.col(*id).map_or(String::new(), |c| c.text(row)),
        Source::Detail(d) => d.cells[row].replace(['\t', '\r', '\n'], " "),
    };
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
        other => return other.to_string(),
    }
    .to_string()
}

/// The number of probes the selector asks for per target (0.7.0 `_requested_probes`):
/// `take_uniform` when the protocol has one, else `take_evenly`.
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
        .or_else(|| steps.iter().find(|s| s.function == "take_evenly"))?;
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

#[allow(clippy::too_many_arguments)]
pub(crate) fn summary(
    plan: &Plan,
    table: &Table,
    stages: &[Stage],
    windows: &[usize],
    notes: &[Diagnostic],
    error: Option<&(String, RunError)>,
    tsv: Option<&str>,
) -> (Status, Json) {
    let names: Vec<&str> = plan.targets.iter().map(|t| t.name.as_str()).collect();
    let n = names.len();
    let final_counts = table.per_target(n);
    let window_of = |t: usize| windows.get(t).copied().unwrap_or(0);
    let total_windows: usize = windows.iter().sum();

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
    for t in 0..n {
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
        targets.insert(
            names[t].into(),
            json!({
                "candidate_windows": window_of(t),
                "probes_constructed": window_of(t),
                "after_stage": after_stage,
                "final": final_counts[t],
                "requested_probes": wanted,
                "top_removal_stage": top,
            }),
        );
    }

    let total = table.rows();
    let status = if error.is_some() {
        Status::Error
    } else if total_windows == 0 {
        Status::NoWindows
    } else if total == 0 {
        Status::NoProbes
    } else if !without.is_empty() || !shortfall.is_empty() {
        Status::Partial
    } else {
        Status::Ok
    };

    let mut warnings: Vec<Json> = Vec::new();
    if error.is_none() {
        let no_windows: Vec<&str> = (0..n)
            .filter(|t| window_of(*t) == 0)
            .map(|t| names[t])
            .collect();
        if !no_windows.is_empty() {
            warnings.push(json!({
                "code": "no_candidate_windows", "targets": no_windows,
                "message": format!("{} target(s) yielded no candidate windows (sequence shorter than the window length).", no_windows.len()),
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
        // 0.7.0 stops before post-processing when no target gives a window: no final table,
        // and only `no_candidate_windows` is reported.
        if !without.is_empty() && total_windows > 0 {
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
        (Status::NoWindows, _) => "No target region sequences were extracted.".to_string(),
        (Status::NoProbes, _) => "No candidate passed the requirements and selection.".to_string(),
        (Status::Partial, _) => {
            let mut gaps = Vec::new();
            if !without.is_empty() {
                gaps.push(format!(
                    "{} of {n} requested target(s) have no probes",
                    without.len()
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
        _ => format!("{total} probes designed for all {n} target(s)."),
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
    let summary = json!({
        "schema_version": 1,
        "upl_summary_version": 1,
        "generator": format!("uprobe-upl {}", env!("CARGO_PKG_VERSION")),
        "protocol_name": plan.protocol,
        "status": status.as_str(),
        "message": message,
        "stopped_at": error.map(|(doing, _)| doing.clone()),
        "error": error.map(|(_, e)| format!("{}: {}", e.code, e.message)),
        "inputs": {
            "genome": plan.reference,
            "extract_source": extract.map(|x| x.source.clone()),
            "target_length": length,
            "step": extract.map(|x| x.step),
            "requested_targets": names,
            "valid_targets": names,
            "invalid_targets": [],
        },
        "counts": {
            "requested_targets": n,
            "valid_targets": n,
            "candidate_windows": total_windows,
            "probes_constructed": total_windows,
            "final_probes": total,
            "targets_with_probes": final_counts.iter().filter(|c| **c > 0).count(),
        },
        "stages": stage_json,
        "targets": targets,
        "attributes": attributes,
        "output_files": {"tsv": tsv, "summary": "summary.json"},
        "flags": {"no_filtered_probes": error.is_none() && total == 0},
        "warnings": warnings,
        "notes": notes.iter().map(|d| json!({"code": d.code, "message": d.message})).collect::<Vec<_>>(),
        "execution": {"passes": plan.passes, "steps": execution},
    });
    (status, summary)
}
