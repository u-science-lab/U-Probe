//! External measurements and selection steps: binding to the registered plugins, conversion
//! of arguments from the plan's base units to the declared units and of results back,
//! batching, `on_error`, and validation of what a step returns (`spec/extern.md`).

use crate::eval::arg;
use crate::table::{Cells, Detail, Table};
use crate::{RunError, PLUGIN_RUN};
use serde_json::{json, Map, Value as Json};
use std::collections::{BTreeMap, HashMap, HashSet};
use upl_check::codes::binding;
use upl_plan::{External, Measure, OnError, Plan, Scope, Step, Type, Value};
use upl_plugin::{Client, Registry};
use upl_syntax::{Diagnostic, Span};

/// The running plugins of one run, by name.
#[derive(Default)]
pub struct Plugins {
    clients: HashMap<String, Client>,
    /// `(name, version the plugin reports, SHA-256 of its executable)`, for the lock file.
    pub identities: Vec<(String, String, String)>,
    /// The cache of measurement results (`extcache`); off until it is opened.
    pub cache: crate::extcache::Cache,
}

fn externals(plan: &Plan) -> Vec<&External> {
    let mut out: Vec<&External> = plan
        .measures()
        .into_iter()
        .filter_map(|m| m.external.as_ref())
        .collect();
    for n in &plan.nodes {
        if let upl_plan::Op::Select(s) = &n.op {
            out.extend(s.external.as_ref());
        }
    }
    out
}

/// The plugins the plan calls, in order of first use.
pub fn plugin_names(plan: &Plan) -> Vec<String> {
    let mut names: Vec<String> = Vec::new();
    for x in externals(plan) {
        if !names.contains(&x.plugin) {
            names.push(x.plugin.clone());
        }
    }
    names
}

impl Plugins {
    /// Starts every plugin the plan calls and compares the declared signatures with the
    /// installed ones. Any problem is a binding diagnostic (`E0720`-`E0723`); nothing has
    /// been computed yet.
    pub fn bind(plan: &Plan, registry: &Registry) -> Result<Plugins, Vec<Diagnostic>> {
        let mut out = Plugins::default();
        let mut diagnostics = Vec::new();
        let none = Span::default();
        for name in plugin_names(plan) {
            let Some(entry) = registry.get(&name) else {
                diagnostics.push(Diagnostic::error(
                    binding::NOT_REGISTERED,
                    none,
                    format!(
                        "plugin `{name}` is not registered on this machine; register it with \
                         `uprobe-upl plugin add {name} -- COMMAND [ARGS...]`"
                    ),
                ));
                continue;
            };
            let client = match Client::start(entry) {
                Ok(c) => c,
                Err(e) => {
                    diagnostics.push(Diagnostic::error(
                        binding::PLUGIN_FAILED,
                        none,
                        format!("plugin `{name}` could not be started: {e}"),
                    ));
                    continue;
                }
            };
            let mut declared: Vec<String> = Vec::new();
            for x in externals(plan) {
                if x.plugin == name && !declared.contains(&x.signature) {
                    declared.push(x.signature.clone());
                }
            }
            for mismatch in client.bind(&declared) {
                diagnostics.push(match &mismatch.installed {
                    None => Diagnostic::error(
                        binding::MISSING_FUNCTION,
                        none,
                        format!(
                            "the installed plugin `{name}` (version {}) has no {}; declared: `{}`",
                            client.hello().version,
                            mismatch.function,
                            mismatch.declared
                        ),
                    ),
                    Some(installed) => Diagnostic::error(
                        binding::SIGNATURE_MISMATCH,
                        none,
                        format!(
                            "signature mismatch for `{name}` {}: declared: `{}`; installed: \
                             `{installed}`",
                            mismatch.function, mismatch.declared
                        ),
                    ),
                });
            }
            out.cache.register(entry, &client.hello().version);
            out.identities.push((
                name.clone(),
                client.hello().version.clone(),
                entry.sha256.clone(),
            ));
            out.clients.insert(name, client);
        }
        if diagnostics.is_empty() {
            Ok(out)
        } else {
            out.shutdown();
            Err(diagnostics)
        }
    }

    pub fn shutdown(self) {
        for (_, client) in self.clients {
            client.shutdown();
        }
    }

    fn client(&mut self, name: &str) -> Result<&mut Client, RunError> {
        self.clients
            .get_mut(name)
            .ok_or_else(|| RunError::new(PLUGIN_RUN, format!("plugin `{name}` is not bound")))
    }
}

fn number(v: f64) -> Json {
    if v.is_finite() && v == v.trunc() && v.abs() < 9.0e15 {
        json!(v as i64)
    } else {
        json!(v)
    }
}

/// The `conditions` record on the wire, every field in the unit of its name, from the
/// decimals as written.
fn conditions(record: &Value) -> Json {
    let Value::Record { fields, .. } = record else {
        return Json::Null;
    };
    let mut out = Map::new();
    for (field, key, unit) in [
        ("temperature", "temperature_c", "C"),
        ("sodium", "sodium_mM", "mM"),
        ("magnesium", "magnesium_mM", "mM"),
        ("dntp", "dntp_mM", "mM"),
        ("probe", "probe_nM", "nM"),
        ("formamide", "formamide_pct", "%"),
    ] {
        if let Some(v) = arg(fields, field).and_then(|v| v.number_in(Some(unit))) {
            out.insert(key.into(), number(v));
        }
    }
    Json::Object(out)
}

/// A constant argument in the declared unit of its parameter. `target`: the target whose
/// table row a per-target parameter is read from.
fn wire_arg(plan: &Plan, p: &upl_plan::ExternParam, v: &Value, target: Option<usize>) -> Json {
    match v {
        Value::Record { .. } => conditions(v),
        Value::Bool(b) => json!(b),
        Value::Word(w) | Value::Str(w) => json!(w),
        Value::Int(i) if p.unit.is_none() => json!(i),
        Value::Param(id) => {
            let cell = target.map(|t| &plan.targets[t].values[*id]);
            match cell {
                Some(upl_plan::ParamValue::Int(i)) => json!(i),
                Some(upl_plan::ParamValue::Number { value, exact }) => number(
                    exact
                        .as_ref()
                        .and_then(|e| e.in_unit(p.unit))
                        .unwrap_or_else(|| upl_plan::to_unit(*value, p.unit)),
                ),
                _ => Json::Null,
            }
        }
        other => other.number_in(p.unit).map_or(Json::Null, number),
    }
}

/// What an external measurement did to the rows.
pub struct Dropped {
    pub count: usize,
    pub message: String,
}

/// Evaluates an external measurement: one item per distinct tuple of its sequence arguments,
/// `batch` items per request. Returns the candidates dropped by `on_error: drop`.
pub fn measure(
    plan: &Plan,
    table: &mut Table,
    m: &Measure,
    plugins: &mut Plugins,
    batch: usize,
) -> Result<Option<Dropped>, RunError> {
    let x = m.external.as_ref().expect("an external measurement");
    let name = &plan.columns[m.out].name;
    let mut args = Map::new();
    let mut seq_params: Vec<(&str, &Cells)> = Vec::new();
    for p in &x.params {
        let Some(v) = arg(&m.args, &p.name) else {
            continue;
        };
        if p.ty == "seq" {
            let Value::Column(c) = v else { continue };
            let cells = table.col(*c).ok_or_else(|| {
                RunError::new(PLUGIN_RUN, format!("`{name}`: a sequence is not built yet"))
            })?;
            seq_params.push((&p.name, cells));
        } else {
            args.insert(p.name.clone(), wire_arg(plan, p, v, None));
        }
    }
    // Distinct argument tuples, in order of first occurrence.
    let mut key_of: HashMap<Vec<&[u8]>, usize> = HashMap::new();
    let mut items: Vec<Json> = Vec::new();
    let row_item: Vec<usize> = (0..table.rows())
        .map(|row| {
            let key: Vec<&[u8]> = seq_params.iter().map(|(_, c)| c.seq(row)).collect();
            let next = items.len();
            *key_of.entry(key.clone()).or_insert_with(|| {
                let mut item = Map::new();
                item.insert("k".into(), json!(next));
                for ((pname, _), s) in seq_params.iter().zip(&key) {
                    item.insert((*pname).into(), json!(String::from_utf8_lossy(s)));
                }
                items.push(Json::Object(item));
                next
            })
        })
        .collect();
    // Items the cache holds are not sent; the others keep their `k`.
    let result_type = plan.columns[m.out].ty;
    let fits = |v: &Json| match result_type {
        Type::Bool => v.is_boolean(),
        Type::Int => v.as_i64().is_some(),
        _ => v.is_number(),
    };
    let mut cached = plugins
        .cache
        .lookup(name, x, m.needs_reference, &args, &items, &fits);
    let mut results: Vec<Result<Json, String>> = Vec::with_capacity(items.len());
    let mut details: BTreeMap<i64, Json> = BTreeMap::new();
    let mut missing: Vec<usize> = Vec::new();
    for (k, hit) in cached.hits.iter_mut().enumerate() {
        match hit.take() {
            Some(hit) => {
                results.push(Ok(hit.value));
                details.extend(hit.details.map(|d| (k as i64, d)));
            }
            None => {
                results.push(Err(String::new()));
                missing.push(k);
            }
        }
    }
    for sent in missing.chunks(batch.max(1)) {
        let chunk: Vec<Json> = sent.iter().map(|k| items[*k].clone()).collect();
        let answer = plugins
            .client(&x.plugin)?
            .measure_batch(&x.function, &args, &chunk, None)
            .map_err(|e| RunError::new(PLUGIN_RUN, format!("`{name}`: {e}")))?;
        plugins.cache.store(&mut cached, sent, &answer);
        for (k, result) in sent.iter().zip(answer.results) {
            results[*k] = result;
        }
        details.extend(answer.details);
    }
    plugins.cache.finish(cached);
    let failed: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
    if let (Some(first), Some(OnError::Fail)) = (failed.first(), m.on_error) {
        return Err(RunError::new(
            PLUGIN_RUN,
            format!(
                "`{name}`: plugin `{}` failed on {} candidate sequence(s) (`on_error: fail`): \
                 {first}",
                x.plugin,
                failed.len()
            ),
        ));
    }
    let first_message = failed.first().map(|s| (*s).clone());
    let value = |row: usize| results[row_item[row]].as_ref().ok();
    let rows = table.rows();
    let cells = match plan.columns[m.out].ty {
        Type::Bool => Cells::Bool(
            (0..rows)
                .map(|r| value(r).and_then(Json::as_bool))
                .collect(),
        ),
        Type::Int => Cells::Int((0..rows).map(|r| value(r).and_then(Json::as_i64)).collect()),
        _ => Cells::Num(
            (0..rows)
                .map(|r| {
                    value(r)
                        .and_then(Json::as_f64)
                        .map_or(f64::NAN, |v| upl_plan::from_unit(v, x.result_unit))
                })
                .collect(),
        ),
    };
    // Detail values named by the plugin become text columns after the measurement.
    let mut names: Vec<String> = Vec::new();
    for d in details.values() {
        for key in d.as_object().into_iter().flat_map(|o| o.keys()) {
            if !names.contains(key) {
                names.push(key.clone());
            }
        }
    }
    table.details.retain(|d| d.of != m.out);
    for detail in names {
        let cells = (0..rows)
            .map(|r| {
                match details
                    .get(&(row_item[r] as i64))
                    .and_then(|d| d.get(&detail))
                {
                    None | Some(Json::Null) => String::new(),
                    Some(Json::String(s)) => s.clone(),
                    Some(other) => other.to_string(),
                }
            })
            .collect();
        table.details.push(Detail {
            of: m.out,
            name: detail,
            cells,
        });
    }
    let keep: Vec<bool> = (0..rows).map(|r| results[row_item[r]].is_ok()).collect();
    table.cols[m.out] = Some(cells);
    let removed = keep.iter().filter(|k| !**k).count();
    table.retain(&keep);
    Ok(first_message.map(|message| Dropped {
        count: removed,
        message,
    }))
}

/// Runs an external step: one call for the pool, or one per target. The plugin returns
/// identifiers; the client has checked that they are a duplicate-free subset of those sent.
pub fn step(
    plan: &Plan,
    table: &Table,
    s: &Step,
    plugins: &mut Plugins,
) -> Result<Vec<usize>, RunError> {
    let x = s.external.as_ref().expect("an external step");
    let extract = match &plan.nodes[0].op {
        upl_plan::Op::Extract(e) => e,
        _ => unreachable!("a verified plan starts with extract"),
    };
    let position = |col: usize, row: usize| table.col(col).map_or(Json::Null, |c| c.json(row));
    // `target:start`, made unique when several candidates of a target share a start.
    let mut seen: HashSet<String> = HashSet::new();
    let ids: Vec<String> = (0..table.rows())
        .map(|row| {
            let t = &plan.targets[table.target[row]].name;
            let (a, b) = (position(extract.start, row), position(extract.end, row));
            let mut id = format!("{t}:{a}");
            if seen.contains(&id) {
                id = format!("{t}:{a}-{b}");
            }
            if seen.contains(&id) {
                id = format!("{t}:{a}-{b}#{}", table.candidate[row]);
            }
            seen.insert(id.clone());
            id
        })
        .collect();
    let groups: Vec<(Option<usize>, Vec<usize>)> = match s.scope {
        Scope::Pool => vec![(None, (0..table.rows()).collect())],
        Scope::PerTarget => {
            let mut order: Vec<usize> = Vec::new();
            for t in &table.target {
                if !order.contains(t) {
                    order.push(*t);
                }
            }
            order
                .into_iter()
                .map(|t| {
                    (
                        Some(t),
                        (0..table.rows())
                            .filter(|r| table.target[*r] == t)
                            .collect(),
                    )
                })
                .collect()
        }
    };
    let row_of: HashMap<&str, usize> = ids
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    let mut kept: Vec<usize> = Vec::new();
    for (target, rows) in groups {
        let mut args = Map::new();
        let mut measures: Vec<(&str, &Cells)> = Vec::new();
        for p in &x.params {
            let Some(v) = arg(&s.args, &p.name) else {
                continue;
            };
            match (p.ty, v) {
                ("measure", Value::Column(c)) => {
                    if let Some(cells) = table.col(*c) {
                        measures.push((&p.name, cells));
                    }
                }
                _ => {
                    let t = target.or_else(|| rows.first().map(|r| table.target[*r]));
                    args.insert(p.name.clone(), wire_arg(plan, p, v, t));
                }
            }
        }
        let candidates: Vec<Json> = rows
            .iter()
            .map(|&row| {
                let mut c = Map::new();
                c.insert("id".into(), json!(ids[row]));
                c.insert("target".into(), json!(plan.targets[table.target[row]].name));
                c.insert("start".into(), position(extract.start, row));
                c.insert("end".into(), position(extract.end, row));
                let mut oligos = Map::new();
                for o in plan.emit().into_iter().flat_map(|e| &e.oligos) {
                    if let Some(cells) = table.col(o.column) {
                        oligos.insert(o.name.clone(), json!(cells.text(row)));
                    }
                }
                c.insert("oligos".into(), Json::Object(oligos));
                for (pname, cells) in &measures {
                    c.insert((*pname).into(), cells.json(row));
                }
                Json::Object(c)
            })
            .collect();
        let answer = plugins
            .client(&x.plugin)?
            .step(&x.function, &args, &candidates, None)
            .map_err(|e| RunError::new(PLUGIN_RUN, format!("`{}`: {e}", s.function)))?;
        let mut rows_kept: Vec<usize> = answer
            .iter()
            .filter_map(|id| row_of.get(id.as_str()).copied())
            .collect();
        if s.scope == Scope::PerTarget {
            // The kept rows of a target stay in place.
            rows_kept.sort_unstable();
        }
        kept.extend(rows_kept);
    }
    if s.scope == Scope::PerTarget {
        kept.sort_unstable();
    }
    Ok(kept)
}
