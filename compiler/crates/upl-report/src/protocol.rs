//! What the report reads from the protocol (the YAML as written): the sequence groups that
//! order and colour the columns (0.7.0 `report/formatting.py`, `report/excel.py`) and the
//! hybridization conditions (`hybridization.py`).

use crate::frame::{Cell, Frame};
use crate::json::J;
use crate::pandas::g;

/// Suffixes of the columns an off-target attribute adds (0.7.0 `offtarget.py`).
const DERIVED: [&str; 4] = [
    "_off_targets",
    "_unexpressed",
    "_hit_transcripts",
    "_copies",
];

/// The colours of the groups: (sequence cell, attribute cell, header), cycled.
const PALETTE: [(&str, &str, &str); 6] = [
    ("E5EDFA", "F3F6FC", "C9D8F0"),
    ("E1F0EA", "F1F8F4", "BFDCCC"),
    ("FCEEDB", "FEF8EE", "EBD4AF"),
    ("EEE5F7", "F7F3FC", "D9C8EA"),
    ("F8E4E9", "FCF3F5", "EAC8D2"),
    ("DDF1F4", "F0F9FA", "B9DDE2"),
];

fn attributes(p: &J) -> &J {
    static EMPTY: J = J::Null;
    p.get("attributes").unwrap_or(&EMPTY)
}

/// `sequence_groups`: `target_region`, `target_parts` with a layout, every extract and every
/// probe, in protocol order, once each.
pub fn sequence_groups(p: &J) -> Vec<String> {
    let mut out: Vec<String> = vec!["target_region".into()];
    if p.at(&["extracts", "target_region", "layout"])
        .is_some_and(J::truthy)
    {
        out.push("target_parts".into());
    }
    let extracts = p.get("extracts").map(J::keys).unwrap_or_default();
    let probes = p.get("probes").map(J::keys).unwrap_or_default();
    for name in extracts.into_iter().chain(probes) {
        if !out.iter().any(|g| g == name) {
            out.push(name.to_string());
        }
    }
    out
}

/// `derived_attribute`: the attribute whose off-target lists the column holds.
fn derived_attribute<'a>(column: &'a str, p: &J) -> Option<&'a str> {
    let attrs = attributes(p);
    DERIVED.iter().find_map(|suffix| {
        column
            .strip_suffix(suffix)
            .filter(|base| attrs.get(base).is_some())
    })
}

/// `column_group`: the sequence group a column belongs to (a sequence, one of its parts, or
/// an attribute of either), or `None`.
pub fn column_group(column: &str, p: &J) -> Option<String> {
    let column = derived_attribute(column, p).unwrap_or(column);
    let config = attributes(p).get(column);
    let target = match config {
        Some(c @ J::Obj(_)) => match c.get("target") {
            Some(J::Str(t)) => t.clone(),
            Some(_) => return None,
            None => column.to_string(),
        },
        _ => column.to_string(),
    };
    let mut groups = sequence_groups(p);
    groups.sort_by_key(|g| std::cmp::Reverse(g.len()));
    groups
        .into_iter()
        .find(|g| target == *g || target.starts_with(&format!("{g}.")))
}

/// `ordered_columns`: columns of no group first, then per group the sequence, its parts and
/// its attributes, each followed by its off-target lists.
pub fn ordered_columns(columns: &[String], p: &J) -> Vec<String> {
    let groups: Vec<Option<String>> = columns.iter().map(|c| column_group(c, p)).collect();
    let attrs = attributes(p);
    let is_attr = |c: &str| attrs.get(c).is_some();
    let derived: Vec<Option<&str>> = columns.iter().map(|c| derived_attribute(c, p)).collect();
    let mut out: Vec<String> = columns
        .iter()
        .zip(&groups)
        .filter(|(_, g)| g.is_none())
        .map(|(c, _)| c.clone())
        .collect();
    for group in sequence_groups(p) {
        let members: Vec<usize> = (0..columns.len())
            .filter(|i| groups[*i].as_deref() == Some(group.as_str()))
            .collect();
        out.extend(
            members
                .iter()
                .filter(|i| columns[**i] == group)
                .map(|i| columns[*i].clone()),
        );
        out.extend(
            members
                .iter()
                .filter(|i| {
                    columns[**i] != group && !is_attr(&columns[**i]) && derived[**i].is_none()
                })
                .map(|i| columns[*i].clone()),
        );
        for i in &members {
            let c = &columns[*i];
            if *c != group && is_attr(c) {
                out.push(c.clone());
                out.extend(
                    members
                        .iter()
                        .filter(|j| derived[**j] == Some(c.as_str()))
                        .map(|j| columns[*j].clone()),
                );
            }
        }
    }
    out
}

/// `prepare_result_table`: without `start` / `end`, transcript lists as `a; b`, and the
/// columns in report order.
pub fn prepare(frame: &Frame, p: &J) -> Frame {
    let kept: Vec<String> = frame
        .columns
        .iter()
        .filter(|c| *c != "start" && *c != "end")
        .cloned()
        .collect();
    let mut out = frame.select(&ordered_columns(&kept, p));
    if let Some(c) = out.col("transcript_names") {
        for row in &mut out.rows {
            if let Cell::Str(s) = &row[c] {
                let t = s.trim();
                if (t.starts_with('[') && t.ends_with(']'))
                    || (t.starts_with('(') && t.ends_with(')'))
                {
                    let inner = &t[1..t.len() - 1];
                    let items: Vec<String> = inner
                        .split(',')
                        .map(|i| i.trim().trim_matches(['\'', '"']).to_string())
                        .filter(|i| !i.is_empty())
                        .collect();
                    row[c] = Cell::Str(items.join("; "));
                }
            }
        }
    }
    out
}

/// The style of a column of a group (`column_styles`).
#[derive(Debug, Clone, PartialEq)]
pub struct Style {
    pub group: String,
    pub background: &'static str,
    pub header: &'static str,
    /// A sequence or part (monospace), not an attribute.
    pub sequence: bool,
}

pub fn column_styles(columns: &[String], p: &J) -> Vec<(String, Style)> {
    let groups = sequence_groups(p);
    columns
        .iter()
        .filter_map(|c| {
            let group = column_group(c, p)?;
            let index = groups.iter().position(|g| *g == group)?;
            let (sequence, attribute, header) = PALETTE[index % PALETTE.len()];
            let is_sequence = *c == group || c.starts_with(&format!("{group}."));
            Some((
                c.clone(),
                Style {
                    background: if *c == group { sequence } else { attribute },
                    header,
                    sequence: is_sequence,
                    group,
                },
            ))
        })
        .collect()
}

pub fn styles_json(styles: &[(String, Style)]) -> J {
    let mut out = J::obj();
    for (c, s) in styles {
        let mut o = J::obj();
        o.set("group", s.group.as_str().into());
        o.set("background", s.background.into());
        o.set("header", s.header.into());
        o.set("sequence", s.sequence.into());
        out.set(c, o);
    }
    out
}

const TM_DEFAULTS: [(&str, f64); 5] = [
    ("na_mM", 50.0),
    ("mg_mM", 0.0),
    ("dntp_mM", 0.6),
    ("probe_nM", 50.0),
    ("formamide_pct", 0.0),
];
const FOLD_DEFAULTS: [(&str, f64); 1] = [("temperature_c", 37.0)];

/// `declares_hybridization`.
pub fn declares_hybridization(p: &J) -> bool {
    p.get("hybridization").is_some()
        || attributes(p)
            .entries()
            .iter()
            .any(|(_, a)| a.is_obj() && a.get("hybridization").is_some())
}

fn kind_of(attr: &J) -> String {
    attr.get("type")
        .map(J::py_str)
        .unwrap_or_default()
        .to_lowercase()
}

/// `effective_conditions`: per Tm and fold attribute the conditions in effect, the legacy
/// defaults filled in, in the order of the defaults.
pub fn effective_conditions(p: &J) -> Vec<(String, Vec<(&'static str, f64)>)> {
    let declared = |block: Option<&J>, into: &mut Vec<(String, f64)>| {
        for (k, v) in block.map(J::entries).unwrap_or_default() {
            if let Some(x) = v.as_f64() {
                into.retain(|(key, _)| key != k);
                into.push((k.clone(), x));
            }
        }
    };
    attributes(p)
        .entries()
        .iter()
        .filter_map(|(name, attr)| {
            let defaults: &[(&'static str, f64)] = match kind_of(attr).as_str() {
                "annealing_temperature" => &TM_DEFAULTS,
                "fold_score" => &FOLD_DEFAULTS,
                _ => return None,
            };
            let mut values = Vec::new();
            declared(p.get("hybridization"), &mut values);
            declared(attr.get("hybridization"), &mut values);
            Some((
                name.clone(),
                defaults
                    .iter()
                    .map(|(k, d)| {
                        (
                            *k,
                            values.iter().find(|(key, _)| key == k).map_or(*d, |e| e.1),
                        )
                    })
                    .collect(),
            ))
        })
        .collect()
}

/// The conditions as `json.dumps` writes them (the workbook's custom properties).
pub fn conditions_json(conditions: &[(&'static str, f64)]) -> String {
    let mut o = J::obj();
    for (k, v) in conditions {
        o.set(k, J::Float(*v));
    }
    o.dumps()
}

/// `describe_conditions`: one line per distinct set of conditions, with its attributes.
pub fn describe_conditions(p: &J) -> Vec<String> {
    let unit = |key: &str, v: f64| -> String {
        let v = g(v);
        match key {
            "temperature_c" => format!("{v} °C"),
            "na_mM" => format!("{v} mM Na+"),
            "mg_mM" => format!("{v} mM Mg2+"),
            "dntp_mM" => format!("{v} mM dNTP"),
            "probe_nM" => format!("{v} nM probe"),
            _ => format!("{v}% formamide"),
        }
    };
    let mut groups: Vec<((String, String), Vec<String>)> = Vec::new();
    for (name, conditions) in effective_conditions(p) {
        let tm = conditions.iter().any(|(k, _)| *k == "na_mM");
        let method = attributes(p)
            .get(&name)
            .and_then(|a| a.get("tm_method"))
            .map(J::py_str)
            .filter(|_| tm)
            .unwrap_or_else(|| "primer3".into());
        let (kind, fields): (String, Option<&[&str]>) = match method.as_str() {
            "primer3" => ((if tm { "Tm" } else { "fold" }).into(), None),
            "multi_padlock_design" => (
                format!("Tm [{method}]"),
                Some(&["na_mM", "mg_mM", "probe_nM", "formamide_pct"]),
            ),
            "merfish_design" => (format!("Tm [{method}]"), Some(&["na_mM", "probe_nM"])),
            _ => (
                format!("Tm [{method}]"),
                Some(&["na_mM", "probe_nM", "formamide_pct"]),
            ),
        };
        let text = conditions
            .iter()
            .filter(|(k, _)| fields.is_none_or(|f| f.contains(k)))
            .map(|(k, v)| unit(k, *v))
            .collect::<Vec<_>>()
            .join(", ");
        match groups
            .iter_mut()
            .find(|(key, _)| key.0 == kind && key.1 == text)
        {
            Some((_, names)) => names.push(name),
            None => groups.push(((kind, text), vec![name])),
        }
    }
    groups
        .into_iter()
        .map(|((kind, text), names)| format!("{kind} ({}): {text}", names.join(", ")))
        .collect()
}
