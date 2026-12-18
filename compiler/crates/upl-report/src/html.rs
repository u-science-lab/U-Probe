//! The self-contained HTML design report of U-Probe 0.7.0 (`report/compact.py`): the page
//! is 0.7.0's template, unchanged; the data block is built here as
//! `build_report_data` builds it.

use crate::frame::{Cell, Frame, Kind};
use crate::json::J;
use crate::pandas::{cut, median, to_json_number};
use crate::protocol::{
    column_styles, declares_hybridization, describe_conditions, prepare, styles_json,
};
use crate::xlsx::{exceeds_excel_rows, workbook};

const PAGE: &str = include_str!("report.html");
const OPTIMIZER_CSS: &str = include_str!("optimizer.css");
const OPTIMIZER_JS: &str = include_str!("optimizer.js");

/// Raw candidates embedded as rows (the raw dialog's preview).
pub const RAW_PREVIEW_ROWS: usize = 100;

/// One filter of `post_process.filters` in the diagnostics: how many raw candidates pass it
/// alone (`None`: unknown).
#[derive(Debug, Clone, PartialEq)]
pub struct FilterDiagnostic {
    pub metric: String,
    /// The condition as written (a string, or a list of strings), or the description of a
    /// sequence filter.
    pub condition: J,
    pub passed: Option<usize>,
}

/// What the report is built from.
pub struct Input<'a> {
    /// The protocol as written (YAML), or what a UPL protocol has of it.
    pub protocol: &'a J,
    /// The final table (header only when no probe passed).
    pub table: &'a Frame,
    /// The candidates before post-processing, when known.
    pub raw: Option<&'a Frame>,
    /// `post_process.filters` (or the requirements of a UPL protocol), each on its own.
    pub diagnostics: Vec<FilterDiagnostic>,
    /// Raw candidates that pass every filter (`None`: unknown).
    pub filter_count: Option<usize>,
    pub filters_configured: bool,
    /// `summary.json` `stages`.
    pub stages: J,
    /// `summary.json` `optimizer`.
    pub optimizer: Option<&'a J>,
    /// Local time of the report, `%Y-%m-%d %H:%M`.
    pub generated: String,
    /// The name of the workbook of the final table (`probes.csv` when there is none).
    pub csv_filename: Option<String>,
    /// The raw tables written next to the report.
    pub raw_files: Vec<String>,
}

fn row_json(frame: &Frame) -> J {
    J::Arr(
        frame
            .rows
            .iter()
            .map(|row| {
                let mut o = J::obj();
                for (c, cell) in row.iter().enumerate() {
                    let v = match cell {
                        Cell::Str(s) if frame.kinds[c] == Kind::List => serde_json::from_str(s)
                            .map_or_else(|_| J::Str(s.clone()), |v| J::from_serde(&v)),
                        Cell::Null => J::Null,
                        Cell::Str(s) => J::Str(s.clone()),
                        Cell::Int(i) => J::Int(*i),
                        Cell::Float(f) if f.is_finite() => J::Float(to_json_number(*f)),
                        Cell::Float(_) => J::Null,
                        Cell::Bool(b) => J::Bool(*b),
                    };
                    o.set(&frame.columns[c], v);
                }
                o
            })
            .collect(),
    )
}

/// `value_counts` of the target column: (target, rows) in first-seen order.
fn target_counts(frame: &Frame) -> Option<Vec<(String, usize)>> {
    let c = frame.col("target").or_else(|| frame.col("gene"))?;
    let mut out: Vec<(String, usize)> = Vec::new();
    for r in 0..frame.len() {
        let t = frame.text(r, c);
        match out.iter_mut().find(|(n, _)| *n == t) {
            Some(e) => e.1 += 1,
            None => out.push((t, 1)),
        }
    }
    Some(out)
}

fn count(counts: &[(String, usize)], target: &str) -> usize {
    counts.iter().find(|(t, _)| t == target).map_or(0, |e| e.1)
}

/// The base64 of `bytes` (standard alphabet, padded).
pub fn base64(bytes: &[u8]) -> String {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b = [
            chunk[0],
            *chunk.get(1).unwrap_or(&0),
            *chunk.get(2).unwrap_or(&0),
        ];
        let n = (u32::from(b[0]) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]);
        for i in 0..4 {
            if i <= chunk.len() {
                out.push(ALPHABET[((n >> (18 - 6 * i)) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

/// Python's `round` (half to even) of a non-negative product.
fn round_half_even(x: f64) -> f64 {
    x.round_ties_even()
}

/// `_optimizer_data`: the stages that recorded a report, with what the page shows of them.
fn optimizer_data(reports: &J, protocol: &J, targets: &[String]) -> J {
    let post = protocol.get("post_process").cloned().unwrap_or(J::obj());
    let mut result = J::obj();
    // Per-target objects in the order of the targets (summary.json's keys are sorted).
    let in_order = |rows: &J| -> J {
        let mut entries: Vec<(String, J)> = rows.entries().to_vec();
        entries.sort_by_key(|(k, _)| targets.iter().position(|t| t == k).unwrap_or(usize::MAX));
        J::Obj(entries)
    };
    if let Some(cross) = reports.get("cross_hybridization").filter(|c| c.is_obj()) {
        let config = post.get("cross_hybridization").cloned().unwrap_or(J::Null);
        let mut parameters = J::obj();
        if config.truthy() && config.is_obj() {
            let probes: Vec<J> = protocol
                .get("probes")
                .map(J::keys)
                .unwrap_or_default()
                .into_iter()
                .map(J::from)
                .collect();
            let get = |key: &str, default: J| config.get(key).cloned().unwrap_or(default);
            parameters.set("aligner", "blastn".into());
            parameters.set("perc_identity", get("perc_identity", J::Int(80)));
            parameters.set("coverage", get("coverage", J::Int(0)));
            parameters.set(
                "min_alignment_length",
                get("min_alignment_length", J::Int(10)),
            );
            parameters.set("strategy", get("strategy", "remove_by_degree".into()));
            parameters.set("oligos", get("oligos", J::Arr(probes)));
            parameters.set(
                "allowed_interactions",
                get("allowed_interactions", J::Arr(Vec::new())),
            );
        }
        let mut rows = cross.clone();
        if let Some(per) = cross.get("per_target_counts") {
            rows.set("per_target_counts", in_order(per));
        }
        let mut o = J::obj();
        o.set("rows", rows);
        o.set("parameters", parameters);
        result.set("cross_hybridization", o);
    }
    if let Some(hom) = reports.get("homogeneity").filter(|h| h.is_obj()) {
        let hom = in_order(hom);
        let total = |key: &str| -> J {
            let values: Vec<Option<f64>> = hom
                .entries()
                .iter()
                .map(|(_, r)| r.get(key).and_then(J::as_f64))
                .collect();
            if values.is_empty() || values.iter().any(Option::is_none) {
                J::Null
            } else {
                J::Int(values.iter().flatten().sum::<f64>() as i64)
            }
        };
        let unit_of = |kind: &str| -> Option<&'static str> {
            Some(match kind {
                "annealing_temperature" | "tm" => "°C",
                "length" | "max_homopolymer" => "nt",
                "fold_score" | "rna_dna_dg37" => "kcal/mol",
                "gc_content" | "base_fraction" => "fraction",
                _ => return None,
            })
        };
        let mut by_name: Vec<(String, String)> = vec![("tm_diff".into(), "°C".into())];
        for (name, attr) in protocol
            .get("attributes")
            .map(J::entries)
            .unwrap_or_default()
        {
            let kind = attr
                .get("type")
                .map(J::py_str)
                .unwrap_or_default()
                .to_lowercase();
            let unit = if kind == "difference" {
                let mut sources: Vec<String> = Vec::new();
                for key in attr.get("of").map(J::items).unwrap_or_default() {
                    let k = key.py_str();
                    let u = by_name
                        .iter()
                        .find(|(n, _)| *n == k)
                        .map(|e| e.1.clone())
                        .unwrap_or_default();
                    if !sources.contains(&u) {
                        sources.push(u);
                    }
                }
                if sources.len() == 1 {
                    sources.remove(0)
                } else {
                    String::new()
                }
            } else {
                unit_of(&kind)
                    .map(str::to_string)
                    .unwrap_or_else(|| attr.get("unit").map(J::py_str).unwrap_or_default())
            };
            by_name.retain(|(n, _)| n != name);
            by_name.push((name.clone(), unit));
        }
        let first = hom
            .entries()
            .first()
            .map(|(_, r)| r.clone())
            .unwrap_or(J::obj());
        let weights = [
            first.get("weights").cloned(),
            post.at(&["homogeneity", "properties"]).cloned(),
        ]
        .into_iter()
        .flatten()
        .find(J::truthy)
        .unwrap_or(J::obj());
        let names: Vec<String> = match first.get("properties").filter(|p| p.truthy()) {
            Some(J::Arr(items)) => items.iter().map(J::py_str).collect(),
            Some(other) => other.keys().into_iter().map(str::to_string).collect(),
            None if weights.truthy() => weights.keys().into_iter().map(str::to_string).collect(),
            None => first
                .get("attribute_statistics")
                .map(J::keys)
                .unwrap_or_default()
                .into_iter()
                .map(str::to_string)
                .collect(),
        };
        let properties = names
            .iter()
            .map(|name| {
                let mut p = J::obj();
                p.set("name", name.as_str().into());
                p.set(
                    "unit",
                    by_name
                        .iter()
                        .find(|(n, _)| n == name)
                        .map_or(String::new(), |e| e.1.clone())
                        .into(),
                );
                p.set("weight", weights.get(name).cloned().unwrap_or(J::Null));
                p
            })
            .collect();
        let mut o = J::obj();
        o.set("rows", hom.clone());
        o.set("requested", total("requested_units"));
        o.set("selected", total("output_units"));
        o.set("shortfall", total("shortfall"));
        o.set("properties", J::Arr(properties));
        result.set("homogeneity", o);
    }
    if let Some(iso) = reports.get("isoform_coverage").filter(|i| i.is_obj()) {
        let iso = in_order(iso);
        let threshold = post
            .at(&["isoform_coverage", "min_probes_per_isoform"])
            .cloned()
            .unwrap_or(J::Int(1));
        let t = threshold.as_f64().unwrap_or(1.0);
        let evaluated: Vec<&J> = iso
            .entries()
            .iter()
            .map(|(_, r)| r)
            .filter(|r| {
                r.get("status").and_then(J::as_str) == Some("ok")
                    && r.get("total_isoforms").and_then(J::as_f64).unwrap_or(0.0) > 0.0
            })
            .collect();
        let covered_count = |row: &J, effective: bool| -> Option<f64> {
            let total = row.get("total_isoforms").and_then(J::as_f64).unwrap_or(0.0);
            if !effective {
                if let Some(v) = row.get("covered_isoforms").and_then(J::as_f64) {
                    return Some(v);
                }
            }
            let counts = row
                .get("isoform_probe_counts")
                .map(J::entries)
                .unwrap_or_default();
            if counts.len() as f64 == total {
                let floor = if effective { t } else { 1.0 };
                return Some(
                    counts
                        .iter()
                        .filter(|(_, n)| n.as_f64().unwrap_or(0.0) >= floor)
                        .count() as f64,
                );
            }
            let key = if effective {
                "effective_isoform_coverage"
            } else {
                "isoform_coverage"
            };
            row.get(key)
                .and_then(J::as_f64)
                .map(|f| round_half_even(f * total))
        };
        let aggregate = |effective: bool| -> J {
            let counts: Vec<Option<f64>> = evaluated
                .iter()
                .map(|r| covered_count(r, effective))
                .collect();
            if counts.iter().any(Option::is_none) {
                J::Null
            } else {
                J::Int(counts.iter().flatten().sum::<f64>() as i64)
            }
        };
        let total: f64 = evaluated
            .iter()
            .filter_map(|r| r.get("total_isoforms").and_then(J::as_f64))
            .sum();
        let mut o = J::obj();
        o.set("rows", iso.clone());
        o.set("threshold", threshold);
        o.set("total", J::Int(total as i64));
        o.set("covered", aggregate(false));
        o.set("effective", aggregate(true));
        o.set(
            "unevaluated",
            J::Int((iso.entries().len() - evaluated.len()) as i64),
        );
        result.set("isoform_coverage", o);
    }
    result
}

/// The requested targets (`protocol.targets`: names and the keys of literal targets).
pub fn requested_targets(protocol: &J) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for t in protocol.get("targets").map(J::items).unwrap_or_default() {
        let names: Vec<String> = match t {
            J::Obj(entries) => entries.iter().map(|(k, _)| k.clone()).collect(),
            other => vec![other.py_str()],
        };
        for n in names {
            if !out.contains(&n) {
                out.push(n);
            }
        }
    }
    out
}

/// `build_report_data` with the fields `save_compact_report` adds.
pub fn report_data(input: &Input) -> Result<J, String> {
    let p = input.protocol;
    let df = input.table;
    let display = prepare(df, p);
    let raw_display = input.raw.map(|r| prepare(&r.head(RAW_PREVIEW_ROWS), p));
    let counts = target_counts(df);
    let raw_counts = input.raw.and_then(target_counts);
    let mut requested = requested_targets(p);
    if requested.is_empty() {
        if let Some(c) = &counts {
            requested = c.iter().map(|(t, _)| t.clone()).collect();
        }
    }
    let summary = p.get("summary").cloned().unwrap_or(J::Null);
    let settings = summary
        .get("report")
        .filter(|s| s.is_obj())
        .cloned()
        .unwrap_or(J::obj());
    let attributes = p.get("attributes").cloned().unwrap_or(J::obj());
    let configured: Vec<String> = summary
        .get("attributes")
        .map(J::items)
        .unwrap_or_default()
        .iter()
        .map(J::py_str)
        .collect();
    let candidates: Vec<String> = if configured.is_empty() {
        attributes.keys().into_iter().map(str::to_string).collect()
    } else {
        configured
    };
    let numeric_col = |c: &str| df.col(c).is_some_and(|i| df.kinds[i].is_numeric());
    let mut numeric: Vec<String> = candidates.into_iter().filter(|c| numeric_col(c)).collect();
    if numeric.is_empty() {
        numeric = df
            .columns
            .iter()
            .enumerate()
            .filter(|(i, c)| {
                matches!(df.kinds[*i], Kind::Int | Kind::Float)
                    && !["start", "end", "n_trans"].contains(&c.as_str())
            })
            .map(|(_, c)| c.clone())
            .collect();
    }
    let wanted: Vec<String> = match settings.get("key_metrics") {
        Some(J::Arr(items)) => items.iter().map(J::py_str).collect(),
        _ => numeric.iter().take(3).cloned().collect(),
    };
    let metrics: Vec<J> = wanted
        .into_iter()
        .filter(|c| df.col(c).is_some())
        .take(3)
        .map(J::from)
        .collect();
    let mut statistics = Vec::new();
    for col in &numeric {
        let values = df.numbers(df.col(col).expect("numeric column"));
        if values.is_empty() {
            continue;
        }
        let kind = attributes
            .get(col)
            .and_then(|a| a.get("type"))
            .map(J::py_str)
            .unwrap_or_default();
        let unit = if kind == "annealing_temperature" || kind == "tm" {
            "°C"
        } else {
            ""
        };
        let mut s = J::obj();
        s.set("name", col.as_str().into());
        s.set("median", J::Float(median(&values)));
        s.set(
            "min",
            J::Float(values.iter().copied().fold(f64::INFINITY, f64::min)),
        );
        s.set(
            "max",
            J::Float(values.iter().copied().fold(f64::NEG_INFINITY, f64::max)),
        );
        s.set("unit", unit.into());
        let bins = cut(&values, 12)
            .into_iter()
            .map(|(label, n)| {
                let mut b = J::obj();
                b.set("label", label.into());
                b.set("count", n.into());
                b
            })
            .collect();
        s.set("bins", J::Arr(bins));
        statistics.push(s);
    }
    let covered = counts
        .as_ref()
        .map(|c| requested.iter().filter(|t| count(c, t) > 0).count());
    let state = if df.is_empty() {
        "empty"
    } else if covered.is_some_and(|n| n < requested.len()) {
        "partial"
    } else {
        "complete"
    };
    let optimizer = input
        .optimizer
        .map(|o| optimizer_data(o, p, &requested))
        .filter(J::truthy);
    let mut data = J::obj();
    if let Some(o) = optimizer {
        data.set("optimizer", o);
    }
    data.set(
        "name",
        p.get("name")
            .map_or("Probe design".into(), J::py_str)
            .into(),
    );
    data.set(
        "genome",
        p.get("genome")
            .map_or("Not specified".into(), J::py_str)
            .into(),
    );
    data.set(
        "source",
        p.at(&["extracts", "target_region", "source"])
            .map_or("Not specified".into(), J::py_str)
            .into(),
    );
    data.set("generated", input.generated.as_str().into());
    data.set("state", state.into());
    data.set("finalCount", df.len().into());
    data.set("rawCount", input.raw.map(Frame::len).into());
    data.set(
        "filterCount",
        if input.filters_configured {
            input.filter_count.into()
        } else {
            J::Null
        },
    );
    data.set("filtersConfigured", input.filters_configured.into());
    data.set("covered", covered.into());
    data.set("targetCount", requested.len().into());
    let targets = requested
        .iter()
        .map(|t| {
            let mut o = J::obj();
            o.set("target", t.as_str().into());
            o.set("raw", raw_counts.as_ref().map(|c| count(c, t)).into());
            o.set("final", counts.as_ref().map(|c| count(c, t)).into());
            o
        })
        .collect();
    data.set("targets", J::Arr(targets));
    let raw_len = input.raw.map(Frame::len);
    let diagnostics = input
        .diagnostics
        .iter()
        .map(|d| {
            let mut o = J::obj();
            o.set("metric", d.metric.as_str().into());
            o.set("condition", d.condition.clone());
            o.set("passed", d.passed.into());
            o.set(
                "rejected",
                match (raw_len, d.passed) {
                    (Some(n), Some(p)) => J::Int(n as i64 - p as i64),
                    _ => J::Null,
                },
            );
            o
        })
        .collect();
    data.set("diagnostics", J::Arr(diagnostics));
    data.set("postProcessStages", input.stages.clone());
    data.set("metrics", J::Arr(metrics));
    data.set("statistics", J::Arr(statistics));
    let columns = J::Arr(
        display
            .columns
            .iter()
            .map(|c| J::from(c.as_str()))
            .collect(),
    );
    data.set("columns", columns.clone());
    data.set("tableColumns", columns);
    data.set(
        "columnStyles",
        styles_json(&column_styles(&display.columns, p)),
    );
    let sequence_columns = std::iter::once("target_region".to_string())
        .chain(
            p.get("probes")
                .map(J::keys)
                .unwrap_or_default()
                .into_iter()
                .map(str::to_string),
        )
        .filter(|c| display.col(c).is_some())
        .map(J::from)
        .collect();
    data.set("sequenceColumns", J::Arr(sequence_columns));
    data.set("rows", row_json(&display));
    data.set(
        "rawColumns",
        J::Arr(
            raw_display
                .as_ref()
                .map(|r| r.columns.iter().map(|c| J::from(c.as_str())).collect())
                .unwrap_or_default(),
        ),
    );
    data.set(
        "rawRows",
        raw_display.as_ref().map_or(J::Arr(Vec::new()), row_json),
    );
    let csv = input
        .csv_filename
        .clone()
        .unwrap_or_else(|| "probes.csv".into());
    data.set("csvFilename", csv.as_str().into());
    let hybridization = if declares_hybridization(p) {
        describe_conditions(p).into_iter().map(J::from).collect()
    } else {
        Vec::new()
    };
    data.set("hybridization", J::Arr(hybridization));
    data.set("protocol", p.clone());
    let stem = csv.rsplit_once('.').map_or(csv.as_str(), |(s, _)| s);
    data.set("xlsxFilename", format!("{stem}.xlsx").into());
    let embed = |frame: &Frame| -> Result<J, String> {
        if exceeds_excel_rows(frame) {
            return Ok(J::Null);
        }
        Ok(J::Str(base64(&workbook(frame, p, None, &mut Vec::new())?)))
    };
    data.set("xlsxData", embed(df)?);
    let embed_raw = settings.get("embed_raw") == Some(&J::Bool(true));
    data.set(
        "rawXlsxData",
        match input.raw {
            Some(raw) if embed_raw => embed(raw)?,
            _ => J::Null,
        },
    );
    data.set(
        "rawFiles",
        J::Arr(
            input
                .raw_files
                .iter()
                .map(|f| J::from(f.as_str()))
                .collect(),
        ),
    );
    Ok(data)
}

/// The page: 0.7.0's template with the optimizer section when the data has one, and the data
/// block (`json.dumps`, `&`, `<`, `>` escaped).
pub fn page(data: &J) -> String {
    let payload = data
        .dumps()
        .replace('&', "\\u0026")
        .replace('<', "\\u003c")
        .replace('>', "\\u003e");
    let optimized = data.get("optimizer").is_some();
    let mut sections = String::new();
    if optimized {
        sections.push_str("<section id=\"optimization\"></section>\n");
    }
    if let Some(p) = data.get("protocol") {
        sections.push_str(&codebook_section(p));
    }
    PAGE.replace("$optimizer_css", if optimized { OPTIMIZER_CSS } else { "" })
        .replace("$optimizer_section", &sections)
        .replace("$optimizer_js", if optimized { OPTIMIZER_JS } else { "" })
        .replace("$payload", &payload)
}

/// Text escaped for HTML.
fn esc(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

/// A scalar for the page: `-` for null or absent, numbers as Python prints them.
fn shown(value: Option<&J>) -> String {
    match value {
        None | Some(J::Null) => "-".into(),
        Some(J::Bool(true)) => "yes".into(),
        Some(J::Bool(false)) => "no".into(),
        Some(J::Float(f)) => format!("{:.3}", f)
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string(),
        Some(J::Arr(items)) => items
            .iter()
            .map(|i| shown(Some(i)))
            .collect::<Vec<_>>()
            .join(", "),
        Some(v) => v.py_str(),
    }
}

/// An HTML table of `{"columns", "rows"}`, the rows `keep` accepts.
fn html_table(table: Option<&J>, keep: impl Fn(&[J]) -> bool) -> String {
    let Some(table) = table else {
        return String::new();
    };
    let columns = table.get("columns").map(J::items).unwrap_or_default();
    let mut out = String::from("<div class=\"scroll\"><table><thead><tr>");
    for c in columns {
        out.push_str(&format!("<th>{}</th>", esc(&c.py_str())));
    }
    out.push_str("</tr></thead><tbody>");
    for row in table.get("rows").map(J::items).unwrap_or_default() {
        if !keep(row.items()) {
            continue;
        }
        out.push_str("<tr>");
        for (c, cell) in row.items().iter().enumerate() {
            let mono = matches!(
                columns.get(c).and_then(J::as_str),
                Some("word" | "readout_probe")
            );
            out.push_str(&format!(
                "<td{}>{}</td>",
                if mono { " class=\"mono-cell\"" } else { "" },
                esc(&cell.py_str())
            ));
        }
        out.push_str("</tr>");
    }
    out.push_str("</tbody></table></div>");
    out
}

/// The Codebook section of a protocol with a codebook (`protocol.upl_encoding`, as the run
/// puts it): the code, its assignment and load, the notices, and the targets' words; empty
/// without one.
pub fn codebook_section(protocol: &J) -> String {
    let Some(e) = protocol.get("upl_encoding") else {
        return String::new();
    };
    let kind = match e.get("kind") {
        Some(k) => match k.get("type").and_then(J::as_str) {
            Some("binary") => format!(
                "binary, {} bits, weight {}",
                shown(k.get("bits")),
                shown(k.get("weight"))
            ),
            Some("pseudocolour") => format!(
                "pseudocolour, {} rounds, {} colours{}",
                shown(k.get("rounds")),
                shown(k.get("colours")),
                if k.get("parity") == Some(&J::Bool(true)) {
                    ", parity"
                } else {
                    ""
                }
            ),
            _ => "-".into(),
        },
        None => "-".into(),
    };
    let targets = e.get("targets").map(J::items).unwrap_or_default().len();
    let blanks = e.get("blanks").map(J::items).unwrap_or_default().len();
    let size = format!(
        "{} words ({} targets, {} blanks)",
        shown(e.get("size")),
        targets,
        blanks
    );
    let optimal = match (e.get("optimal"), e.get("johnson_bound")) {
        (Some(J::Bool(true)), _) => "yes".to_string(),
        (Some(J::Bool(false)), Some(b)) if *b != J::Null => {
            format!("no (Johnson bound {})", shown(Some(b)))
        }
        (o, _) => shown(o),
    };
    let imaging = e.get("imaging");
    let imaging_text = match imaging {
        Some(i) => format!(
            "{}{} rounds, channels {}",
            i.get("plan")
                .and_then(J::as_str)
                .map_or(String::new(), |p| format!("{p}: ")),
            shown(i.get("rounds")),
            shown(i.get("channels"))
        ),
        None => "-".into(),
    };
    let facts = [
        ("Code", kind),
        ("Construction", shown(e.get("construction"))),
        ("Size", size),
        ("Optimal", optimal),
        ("Minimum distance", shown(e.get("distance"))),
        ("Assignment", shown(e.get("assignment"))),
        ("Blanks", blanks.to_string()),
        ("Max load", shown(e.get("max_load"))),
        ("Spots per round", shown(e.get("spots_per_round"))),
        ("Imaging", imaging_text),
    ];
    let mut out = format!(
        "<section class=\"panel\" id=\"codebook\"><div class=\"head\"><h2>Codebook</h2>\
         <span class=\"muted\">{}</span></div><div class=\"quality\">",
        esc(&shown(e.get("codebook")))
    );
    for (label, value) in facts {
        out.push_str(&format!(
            "<div><span class=\"muted\">{label}</span><b>{}</b></div>",
            esc(&value)
        ));
    }
    out.push_str("</div>");
    let notices = protocol
        .get("upl_notices")
        .map(J::items)
        .unwrap_or_default();
    if !notices.is_empty() {
        out.push_str("<div class=\"notice\"><strong>Notices</strong><ul>");
        for n in notices {
            out.push_str(&format!(
                "<li>{} ({}): {}</li>",
                esc(&shown(n.get("code"))),
                esc(&shown(n.get("family"))),
                esc(&shown(n.get("text")))
            ));
        }
        out.push_str("</ul></div>");
    }
    let flags = e
        .at(&["tables", "codebook", "columns"])
        .map(J::items)
        .unwrap_or_default()
        .iter()
        .position(|c| c.as_str() == Some("flags"));
    out.push_str(&html_table(e.at(&["tables", "codebook"]), |row| {
        flags.is_none_or(|i| row.get(i).and_then(J::as_str) != Some("blank"))
    }));
    out.push_str(&format!(
        "<p class=\"muted\">{blanks} blank words are not listed here; the workbook's \
         <code>codebook</code> sheet and the codebook files list every word.</p></section>\n"
    ));
    out
}

#[cfg(test)]
mod tests {
    use super::base64;

    #[test]
    fn base64_is_standard() {
        assert_eq!(base64(b""), "");
        assert_eq!(base64(b"f"), "Zg==");
        assert_eq!(base64(b"fo"), "Zm8=");
        assert_eq!(base64(b"foobar"), "Zm9vYmFy");
    }
}
