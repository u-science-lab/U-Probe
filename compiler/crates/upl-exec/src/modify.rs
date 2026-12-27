//! The modifications of the emitted oligos, written out for each row (`upl.md` 7.1, 11):
//! the column `OLIGO.modifications` of `probes.tsv` and the key `modifications` of
//! `summary.json`.
//!
//! A `modify` is a constant of the protocol; its sites are not, where a rule (`every`,
//! `each`, `of:`, `boundary`) depends on the row's own sequence. `emit` evaluates the rules
//! on the finished oligos. Nothing here changes a sequence or a measurement.

use crate::table::{Detail, Table};
use crate::{RunError, RUNTIME};
use serde_json::{json, Map, Value as Json};
use upl_plan::{EmitOligo, Plan, Value};

/// The name of the detail column.
pub const COLUMN: &str = "modifications";

fn err(message: impl Into<String>) -> RunError {
    RunError::new(RUNTIME, message)
}

fn field<'a>(fields: &'a [(String, Value)], name: &str) -> Option<&'a Value> {
    fields.iter().find(|(n, _)| n == name).map(|(_, v)| v)
}

/// One end or one item of `internal:` as declared.
struct Entry<'a> {
    /// `five_prime`, `three_prime` or `internal`.
    site: &'static str,
    kind: &'a str,
    /// The name: a string, or a `text` parameter of the target.
    name: Option<&'a Value>,
    /// `internal`: the position argument (`at` or `after`) and its value.
    position: Option<(&'static str, &'a Value)>,
    of: Option<&'a Value>,
    /// The operand ranges of the part, from the layout.
    regions: &'a [(usize, usize)],
}

fn entries<'a>(o: &'a EmitOligo) -> Vec<Entry<'a>> {
    let Some(Value::Record { fields, .. }) = &o.modification else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let kind_of = |v: &'a Value| -> Option<(&'a str, &'a [(String, Value)])> {
        match v {
            Value::Word(w) => Some((w.as_str(), &[])),
            Value::Record {
                function, fields, ..
            } => Some((function.as_str(), fields.as_slice())),
            _ => None,
        }
    };
    let name_of =
        |fields: &'a [(String, Value)]| field(fields, "name").or_else(|| field(fields, "dye"));
    let end = |param: &str, site: &'static str, out: &mut Vec<Entry<'a>>| {
        if let Some((kind, fields)) = field(fields, param).and_then(kind_of) {
            out.push(Entry {
                site,
                kind,
                name: name_of(fields),
                position: None,
                of: None,
                regions: &[],
            });
        }
    };
    end("five_prime", "five_prime", &mut out);
    if let Some(Value::List(items)) = field(fields, "internal") {
        for (i, item) in items.iter().enumerate() {
            let Some((kind, fields)) = kind_of(item) else {
                continue;
            };
            let position = field(fields, "at")
                .map(|v| ("at", v))
                .or_else(|| field(fields, "after").map(|v| ("after", v)));
            out.push(Entry {
                site: "internal",
                kind,
                name: name_of(fields),
                position,
                of: field(fields, "of"),
                regions: o
                    .layout
                    .as_ref()
                    .and_then(|l| l.regions.get(i))
                    .map_or(&[], Vec::as_slice),
            });
        }
    }
    end("three_prime", "three_prime", &mut out);
    out
}

fn int(v: &Value) -> Option<u64> {
    match v {
        Value::Int(n) if *n >= 1 => Some(*n as u64),
        _ => None,
    }
}

/// The sites of one internal entry on one oligo: positions along the oligo, sorted. A
/// base position `n` is base `n`; a bond position `n` is the bond after base `n`.
///
/// `starts` holds the start of every operand of the layout and the length of the oligo
/// last (empty without a layout).
fn sites(e: &Entry<'_>, oligo: &[u8], starts: &[usize]) -> Vec<usize> {
    let Some((argument, rule)) = e.position else {
        return Vec::new();
    };
    let bond = argument == "after";
    let total = oligo.len();
    let rule_name = match rule {
        Value::Record { function, .. } => function.as_str(),
        _ => "",
    };
    // (start, length) of every region the rule counts in.
    let whole = [(0, total)];
    let named: Vec<(usize, usize)> = e
        .regions
        .iter()
        .filter_map(|&(lo, hi)| {
            let (start, end) = (*starts.get(lo)?, *starts.get(hi + 1)?);
            Some((start, end.checked_sub(start)?))
        })
        .collect();
    let regions: &[(usize, usize)] = if e.of.is_some() || rule_name == "boundary" {
        &named
    } else {
        &whole
    };
    let mut out = Vec::new();
    for &(start, length) in regions {
        // A base may be the last of the region; a bond lies before the last base.
        let last = if bond {
            length.saturating_sub(1)
        } else {
            length
        };
        let mut put = |relative: usize| {
            if (1..=last).contains(&relative) {
                out.push(start + relative);
            }
        };
        match rule {
            Value::Int(_) => int(rule).into_iter().for_each(|n| put(n as usize)),
            Value::List(items) => items.iter().filter_map(int).for_each(|n| put(n as usize)),
            Value::Record { fields, .. } if rule_name == "every" => {
                let n = field(fields, "n").and_then(int).unwrap_or(1) as usize;
                let first = field(fields, "start").and_then(int).unwrap_or(1) as usize;
                (first..=last).step_by(n.max(1)).for_each(&mut put);
            }
            Value::Record { fields, .. } if rule_name == "each" => {
                let Some(Value::Str(bases)) = field(fields, "bases") else {
                    continue;
                };
                for (k, b) in oligo[start..start + length].iter().enumerate() {
                    if bases.as_bytes().contains(&b.to_ascii_uppercase()) {
                        put(k + 1);
                    }
                }
            }
            // The bond after the last base of the left part.
            Value::Record { .. } if rule_name == "boundary" => {
                let at = start + length;
                if at >= 1 && at < total {
                    out.push(at);
                }
            }
            _ => {}
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// The LNA bases of one rule of a measured piece (`upl.md` 7.2), 1-based along `seq`: the
/// resolver of the `modifications` column, so a mask and the column agree by construction.
/// `starts`: the start of every operand of the piece and its length last.
pub(crate) fn lna_sites(item: &upl_plan::LnaItem, seq: &[u8], starts: &[usize]) -> Vec<usize> {
    let entry = Entry {
        site: "internal",
        kind: "nucleotide",
        name: None,
        position: Some(("at", &item.at)),
        of: item.region.as_ref().map(|_| &item.at),
        regions: item.region.as_slice(),
    };
    sites(&entry, seq, starts)
}

/// The name of an entry on a row.
fn name<'a>(plan: &'a Plan, target: usize, v: &'a Value) -> Option<&'a str> {
    match v {
        Value::Str(s) => Some(s),
        Value::Param(p) => plan.targets[target].values.get(*p)?.text(),
        _ => None,
    }
}

/// The start of every operand of the layout in the oligo of `row`, and the total last.
fn operand_starts(
    plan: &Plan,
    table: &Table,
    o: &EmitOligo,
    row: usize,
    length: usize,
) -> Result<Vec<usize>, RunError> {
    let Some(layout) = &o.layout else {
        return Ok(Vec::new());
    };
    let mut starts = vec![0];
    for operand in &layout.operands {
        let s = crate::eval::seq_now(plan, table, operand, row)?;
        starts.push(starts.last().copied().unwrap_or(0) + s.len());
    }
    if starts.last() != Some(&length) {
        return Err(err(format!(
            "the parts of `{}` do not add up to its length; its modifications cannot be placed",
            o.name
        )));
    }
    Ok(starts)
}

/// Per row, the sites of every entry of the oligo (ends have none of their own).
fn placed(
    plan: &Plan,
    table: &Table,
    o: &EmitOligo,
    entries: &[Entry<'_>],
) -> Result<Vec<Vec<Vec<usize>>>, RunError> {
    if table.rows() == 0 {
        return Ok(Vec::new());
    }
    let cells = table
        .col(o.column)
        .ok_or_else(|| err(format!("`{}` is emitted before it is built", o.name)))?;
    let mut out = Vec::with_capacity(table.rows());
    for row in 0..table.rows() {
        let oligo = cells.seq(row);
        let starts = operand_starts(plan, table, o, row, oligo.len())?;
        out.push(entries.iter().map(|e| sites(e, oligo, &starts)).collect());
    }
    Ok(out)
}

/// The position of an entry as the table and the summary name it.
fn position(site: &str) -> &'static str {
    match site {
        "five_prime" => "5prime",
        "three_prime" => "3prime",
        _ => "internal",
    }
}

/// The cell of one row: a JSON array with one record per modified site, the 5' end first,
/// the internal sites in 5'->3' order, the 3' end last. A record has the keys U-Probe
/// writes for a modification (`probe`, `type`, `position`, `name`, `after_base`) and
/// `at_base` for a site on a base; the text is that of Python's `json.dumps`.
fn cell(
    plan: &Plan,
    target: usize,
    oligo: &str,
    entries: &[Entry<'_>],
    sites: &[Vec<usize>],
) -> String {
    let quote = |s: &str| Json::String(s.to_string()).to_string();
    let record = |e: &Entry<'_>, site: Option<(&str, usize)>| {
        let mut out = format!(
            "{{\"probe\": {}, \"type\": {}, \"position\": {}",
            quote(oligo),
            quote(e.kind),
            quote(position(e.site))
        );
        if let Some(name) = e.name.and_then(|v| name(plan, target, v)) {
            out.push_str(&format!(", \"name\": {}", quote(name)));
        }
        if let Some((key, n)) = site {
            out.push_str(&format!(", \"{key}\": {n}"));
        }
        out.push('}');
        out
    };
    let mut five = None;
    let mut three = None;
    // (site, a bond sorts after the base it follows, order written, record)
    let mut internal: Vec<(usize, bool, usize, String)> = Vec::new();
    for (i, (e, at)) in entries.iter().zip(sites).enumerate() {
        match e.site {
            "five_prime" => five = Some(record(e, None)),
            "three_prime" => three = Some(record(e, None)),
            _ => {
                let bond = matches!(e.position, Some(("after", _)));
                let key = if bond { "after_base" } else { "at_base" };
                for &n in at {
                    internal.push((n, bond, i, record(e, Some((key, n)))));
                }
            }
        }
    }
    internal.sort_by_key(|(n, bond, i, _)| (*n, *bond, *i));
    let records: Vec<String> = five
        .into_iter()
        .chain(internal.into_iter().map(|(_, _, _, text)| text))
        .chain(three)
        .collect();
    format!("[{}]", records.join(", "))
}

/// Adds the column `OLIGO.modifications` for every emitted oligo with a `modify`.
pub fn annotate(plan: &Plan, table: &mut Table, oligos: &[EmitOligo]) -> Result<(), RunError> {
    for o in oligos {
        let entries = entries(o);
        if entries.is_empty() {
            continue;
        }
        let sites = placed(plan, table, o, &entries)?;
        let cells = sites
            .iter()
            .enumerate()
            .map(|(row, s)| cell(plan, table.target[row], &o.name, &entries, s))
            .collect();
        table
            .details
            .retain(|d| !(d.of == o.column && d.name == COLUMN));
        table.details.push(Detail {
            of: o.column,
            name: COLUMN.into(),
            cells,
        });
    }
    Ok(())
}

/// A position argument in canonical text (`at: every(4, start: 1)`).
fn position_text(plan: &Plan, argument: &str, v: &Value) -> String {
    fn text(plan: &Plan, v: &Value) -> String {
        match v {
            Value::Int(n) => n.to_string(),
            Value::Str(s) => format!("\"{s}\""),
            Value::Column(c) => plan.columns[*c].name.clone(),
            Value::List(items) => {
                let items: Vec<String> = items.iter().map(|i| text(plan, i)).collect();
                format!("[{}]", items.join(", "))
            }
            Value::Record {
                function, fields, ..
            } => {
                let args: Vec<String> = fields
                    .iter()
                    .map(|(n, v)| match n.as_str() {
                        "n" | "bases" | "a" | "b" => text(plan, v),
                        _ => format!("{n}: {}", text(plan, v)),
                    })
                    .collect();
                format!("{function}({})", args.join(", "))
            }
            _ => String::new(),
        }
    }
    format!("{argument}: {}", text(plan, v))
}

/// The key `modifications` of `summary.json`: per modified oligo its entries as declared
/// and the number of rows that carry each. `None` without a `modify`.
pub fn summary(plan: &Plan, table: &Table) -> Option<Json> {
    summary_of(plan, table, &plan.emit()?.oligos)
}

/// The same for the oligos given: per name, the entries as declared.
pub fn summary_of(plan: &Plan, table: &Table, oligos: &[EmitOligo]) -> Option<Json> {
    let mut out = Map::new();
    for o in oligos {
        let entries = entries(o);
        if entries.is_empty() {
            continue;
        }
        let sites = placed(plan, table, o, &entries).ok()?;
        let list: Vec<Json> = entries
            .iter()
            .enumerate()
            .map(|(i, e)| {
                let mut entry = Map::new();
                entry.insert("position".into(), json!(position(e.site)));
                entry.insert("type".into(), json!(e.kind));
                match e.name {
                    Some(Value::Str(s)) => {
                        entry.insert("name".into(), json!(s));
                    }
                    Some(Value::Param(p)) => {
                        entry.insert("name_from".into(), json!(plan.params[*p].name));
                    }
                    _ => {}
                }
                if let Some((argument, v)) = e.position {
                    entry.insert("rule".into(), json!(position_text(plan, argument, v)));
                }
                if let Some(Value::Column(c)) = e.of {
                    entry.insert("of".into(), json!(plan.columns[*c].name));
                }
                let units = match e.site {
                    "internal" => sites.iter().filter(|row| !row[i].is_empty()).count(),
                    _ => table.rows(),
                };
                entry.insert("units".into(), json!(units));
                Json::Object(entry)
            })
            .collect();
        out.insert(o.name.clone(), Json::Array(list));
    }
    (!out.is_empty()).then_some(Json::Object(out))
}
