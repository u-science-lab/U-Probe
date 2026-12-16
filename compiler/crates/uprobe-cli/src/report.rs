//! The workbooks and the HTML report of `run`, and the `report` command (0.7.0
//! `generate-report`): `compiler/spec/report.md`.

use std::path::{Path, PathBuf};
use std::process::ExitCode;
use upl_front::{Format, Profile, Source};
use upl_report::{FilterDiagnostic, Frame, Hint, J};

/// Which reports a run writes.
#[derive(Debug, Clone, Copy, Default)]
pub struct Wanted {
    pub xlsx: bool,
    pub html: bool,
}

/// A YAML protocol run with the `uprobe` profile writes what `uprobe run` writes: the
/// workbooks, and the HTML report when `summary.report_name` is set (0.7.0 also when the
/// protocol has no `summary`, which it generates with a report name). Any other run writes
/// both with `--report`. `--no-report`: none.
pub fn wanted(source: &Source, report: bool, no_report: bool) -> Wanted {
    if no_report {
        return Wanted::default();
    }
    if source.format == Format::Yaml && source.profile == Profile::Uprobe {
        let protocol = protocol_json(source, None);
        let html = match protocol.get("summary") {
            Some(summary) if summary.truthy() => summary.get("report_name").is_some_and(J::truthy),
            _ => true,
        };
        return Wanted { xlsx: true, html };
    }
    Wanted {
        xlsx: report,
        html: report,
    }
}

/// The protocol as the reports read it: the YAML tree, or for UPL what a protocol file of
/// 0.7.0 would say of it (name, genome, targets, source).
pub fn protocol_json(source: &Source, plan: Option<&upl_plan::Plan>) -> J {
    if let Some(tree) = source.yaml_tree() {
        return J::from_yaml(tree);
    }
    let mut out = J::obj();
    if let Some(plan) = plan {
        out.set("name", plan.protocol.as_str().into());
        if let Some(reference) = &plan.reference {
            out.set("genome", reference.as_str().into());
        }
        out.set(
            "targets",
            J::Arr(
                plan.targets
                    .iter()
                    .map(|t| J::from(t.name.as_str()))
                    .collect(),
            ),
        );
        if let upl_plan::Op::Extract(x) = &plan.nodes[0].op {
            let mut region = J::obj();
            region.set("source", x.source.as_str().into());
            let mut extracts = J::obj();
            extracts.set("target_region", region);
            out.set("extracts", extracts);
        }
    }
    out
}

/// How the columns of a table of this run are read back: the columns 0.7.0 holds as
/// strings (names, sequences, off-target lists) are text, the others by their cells.
pub fn hint(source: &Source) -> impl Fn(&str) -> Hint + '_ {
    let uprobe = source.profile == Profile::Uprobe && source.format == Format::Yaml;
    move |name: &str| {
        let c = &source.columns;
        let text = ["probe_id", "target", "target_region", "layout_id"].contains(&name)
            || (uprobe
                && (c.probes.iter().any(|(py, _)| py == name)
                    || c.layout
                        .iter()
                        .any(|(py, _)| name == format!("target_parts.{py}"))
                    || c.attributes.iter().any(|(py, _)| {
                        [
                            "_off_targets",
                            "_unexpressed",
                            "_copies",
                            "_hit_transcripts",
                        ]
                        .iter()
                        .any(|s| name == format!("{py}{s}"))
                    })));
        if text {
            Hint::Text
        } else {
            Hint::Infer
        }
    }
}

/// The filter diagnostics of the report and the number of raw candidates that pass every
/// filter. YAML: each `post_process.filters` entry with a condition or a sequence pattern,
/// passed by a candidate that passes every requirement translated from it. UPL: each
/// requirement. `None` counts without a raw run.
pub fn diagnostics(
    source: &Source,
    protocol: &J,
    raw: Option<&upl_exec::Outcome>,
) -> (Vec<FilterDiagnostic>, Option<usize>, bool) {
    let rows: Vec<(usize, i64)> = raw
        .map(|o| {
            o.table
                .target
                .iter()
                .copied()
                .zip(o.table.candidate.iter().copied())
                .collect()
        })
        .unwrap_or_default();
    let passing = |checks: &[&upl_exec::FilterCheck]| -> Option<usize> {
        raw?;
        Some(
            rows.iter()
                .filter(|key| {
                    checks.iter().all(|c| {
                        c.keeps
                            .iter()
                            .find(|(k, _)| k == *key)
                            .is_none_or(|(_, keep)| *keep)
                    })
                })
                .count(),
        )
    };
    let checks: Vec<&upl_exec::FilterCheck> = raw
        .map(|o| o.filter_checks.iter().collect())
        .unwrap_or_default();
    if source.format == Format::Yaml {
        let filters = protocol
            .at(&["post_process", "filters"])
            .cloned()
            .unwrap_or(J::Null);
        let from = |prefix: &str, check: &upl_exec::FilterCheck| {
            check.requires.iter().any(|(_, span)| {
                source
                    .origin(*span)
                    .is_some_and(|p| p == prefix || p.starts_with(&format!("{prefix}.")))
            })
        };
        let mut out = Vec::new();
        for (name, config) in filters.entries() {
            let condition = match (
                config.get("condition"),
                config.get("type").and_then(J::as_str),
            ) {
                (_, Some("sequence_pattern")) => {
                    let patterns: Vec<String> = config
                        .get("exclude_patterns")
                        .map(J::items)
                        .unwrap_or_default()
                        .iter()
                        .map(J::py_str)
                        .collect();
                    J::Str(format!(
                        "{}: exclude {} (case insensitive)",
                        config.get("target").map(J::py_str).unwrap_or_default(),
                        patterns.join(", ")
                    ))
                }
                (Some(condition), _) => condition.clone(),
                _ => continue,
            };
            let prefix = format!("post_process.filters.{name}");
            let own: Vec<&upl_exec::FilterCheck> = checks
                .iter()
                .copied()
                .filter(|c| from(&prefix, c))
                .collect();
            out.push(FilterDiagnostic {
                metric: name.clone(),
                condition,
                passed: passing(&own),
            });
        }
        let all: Vec<&upl_exec::FilterCheck> = checks
            .iter()
            .copied()
            .filter(|c| from("post_process.filters", c))
            .collect();
        let configured = filters.truthy();
        (out, passing(&all), configured)
    } else {
        let out = checks
            .iter()
            .map(|c| {
                let text = c
                    .requires
                    .iter()
                    .map(|(t, _)| t.as_str())
                    .collect::<Vec<_>>()
                    .join(" and ");
                FilterDiagnostic {
                    metric: text.clone(),
                    condition: J::Str(text),
                    passed: passing(&[c]),
                }
            })
            .collect();
        (out, passing(&checks), !checks.is_empty())
    }
}

/// `summary.json` `stages` as 0.7.0 records them (`stage`, `before`, `after`, `removed`).
pub fn stages(summary: &serde_json::Value) -> J {
    J::Arr(
        summary["stages"]
            .as_array()
            .map(Vec::as_slice)
            .unwrap_or_default()
            .iter()
            .map(|s| {
                let mut o = J::obj();
                for key in ["stage", "before", "after", "removed"] {
                    o.set(key, J::from_serde(&s[key]));
                }
                o
            })
            .collect(),
    )
}

/// `date "+%Y-%m-%d %H:%M"`: the local time the report shows.
pub fn generated() -> String {
    std::process::Command::new("date")
        .arg("+%Y-%m-%d %H:%M")
        .output()
        .ok()
        .filter(|o| o.status.success())
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_default()
}

/// What writing a workbook gave, for `summary.json`.
pub enum Workbook {
    Written(PathBuf),
    /// Cells were cut: `(column, cells)`.
    Truncated(PathBuf, Vec<(String, usize)>),
    /// Too many rows for a worksheet.
    TooLong,
}

/// Writes the workbook of `frame` to `path` (`_save_table`): not when it has more rows than
/// a worksheet; cells too long for Excel are cut and name `full_table`.
pub fn write_workbook(
    frame: &Frame,
    protocol: &J,
    path: &Path,
    full_table: &str,
) -> Result<Workbook, String> {
    let name = path
        .file_name()
        .map_or(String::new(), |n| n.to_string_lossy().into_owned());
    if upl_report::exceeds_excel_rows(frame) {
        let _ = std::fs::remove_file(path);
        eprintln!(
            "warning: the table has {} rows, more than an Excel worksheet holds ({}); writing \
             {full_table} instead of {name}",
            upl_report::xlsx::thousands(frame.len()),
            upl_report::xlsx::thousands(upl_report::EXCEL_MAX_ROWS - 1)
        );
        return Ok(Workbook::TooLong);
    }
    let mut truncated = Vec::new();
    let bytes = upl_report::workbook(frame, protocol, Some(full_table), &mut truncated)?;
    std::fs::write(path, bytes).map_err(|e| format!("cannot write {}: {e}", path.display()))?;
    if !truncated.is_empty() {
        let cells: usize = truncated.iter().map(|(_, n)| n).sum();
        let columns: Vec<&str> = truncated.iter().map(|(c, _)| c.as_str()).collect();
        eprintln!(
            "warning: {cells} cell(s) of {name} hold more than Excel's {} characters ({}); they \
             are cut there and marked, and {full_table} keeps the full values",
            upl_report::xlsx::thousands(upl_report::EXCEL_MAX_CELL_CHARS),
            columns.join(", ")
        );
    }
    Ok(if truncated.is_empty() {
        Workbook::Written(path.to_path_buf())
    } else {
        Workbook::Truncated(path.to_path_buf(), truncated)
    })
}

/// The `excel_limits` entry of a table that did not fit (0.7.0 `_save_table`).
pub fn excel_limit(
    kind: &str,
    rows: usize,
    written: &Workbook,
    xlsx: &str,
    tsv: &str,
) -> Option<serde_json::Value> {
    match written {
        Workbook::Written(_) => None,
        Workbook::TooLong => {
            Some(serde_json::json!({"table": kind, "rows": rows, "xlsx": null, "tsv": tsv}))
        }
        Workbook::Truncated(_, cut) => {
            let cells: serde_json::Map<String, serde_json::Value> = cut
                .iter()
                .map(|(c, n)| (c.clone(), serde_json::json!(n)))
                .collect();
            Some(
                serde_json::json!({"table": kind, "rows": rows, "xlsx": xlsx, "tsv": tsv, "truncated_cells": cells}),
            )
        }
    }
}

/// The `excel_limits` warning of `summary.json`.
pub fn excel_warning(tables: Vec<serde_json::Value>) -> serde_json::Value {
    serde_json::json!({
        "code": "excel_limits",
        "tables": tables,
        "message": "Some result data did not fit Excel (1,048,576 rows, 32,767 characters per cell); \
                    the TSV files listed keep every row and the full values.",
    })
}

/// `uprobe-upl report PROTOCOL --probes TABLE`: the HTML report of a result table, as
/// `uprobe generate-report` writes it (no raw candidates, no post-processing record).
pub fn command(
    protocol: &Path,
    probes: &Path,
    output: Option<&Path>,
    python_names: bool,
    stamp: impl Fn() -> String,
) -> Result<ExitCode, ExitCode> {
    let options = upl_front::Options::default();
    let source = upl_front::load(protocol, &options).map_err(|e| {
        eprintln!("error: {e}");
        ExitCode::from(2)
    })?;
    let plan = source
        .protocol()
        .and_then(|p| upl_plan::compile(p, Some(&[])).ok());
    if source.yaml_tree().is_none() && plan.is_none() {
        eprintln!(
            "error: {}: the protocol has errors; `uprobe-upl check` shows them",
            source.name
        );
        return Err(ExitCode::from(1));
    }
    let json = protocol_json(&source, plan.as_ref());
    let text = std::fs::read_to_string(probes).map_err(|e| {
        eprintln!("error: cannot read {}: {e}", probes.display());
        ExitCode::from(2)
    })?;
    let separator = if probes.extension().is_some_and(|e| e == "csv") {
        ','
    } else {
        '\t'
    };
    let frame = Frame::from_delimited(&text, separator, |_| Hint::Infer);
    if frame.is_empty() {
        eprintln!("error: no probe data found in {}", probes.display());
        return Err(ExitCode::from(1));
    }
    let (diagnostics, filter_count, configured) = diagnostics(&source, &json, None);
    let data = upl_report::report_data(&upl_report::Input {
        protocol: &json,
        table: &frame,
        raw: None,
        diagnostics,
        filter_count,
        filters_configured: configured,
        stages: J::Arr(Vec::new()),
        optimizer: None,
        generated: generated(),
        csv_filename: None,
        raw_files: Vec::new(),
    })
    .map_err(|e| {
        eprintln!("error: report: {e}");
        ExitCode::from(1)
    })?;
    let name = json.get("name").map_or("probes".to_string(), J::py_str);
    let stem = upl_exec::file_stem(&name);
    let file = if python_names {
        format!("{stem}_report_{}.html", stamp())
    } else {
        format!("{stem}_report.html")
    };
    let dir = output.map_or_else(|| PathBuf::from("results"), Path::to_path_buf);
    let path = dir.join(file);
    std::fs::create_dir_all(&dir)
        .and_then(|()| std::fs::write(&path, upl_report::page(&data)))
        .map_err(|e| {
            eprintln!("error: cannot write {}: {e}", path.display());
            ExitCode::from(1)
        })?;
    eprintln!("wrote {}", path.display());
    Ok(ExitCode::SUCCESS)
}
