//! `assign: balanced(SAMPLE)` of a codebook (`spec/encoding.md` 4.3): the expression of the
//! sample is read when the protocol file is read, the words are assigned by it, and the
//! warnings that need expression (`W0851` load per slot, `W0852` spots per round) are added.
//!
//! A target's expression is the value of the first row of the sample's table whose `ids`
//! column holds the target's name (a target missing from the table counts 0). Without the
//! file (text not read from disk, a sample whose file cannot be read) the words stay in
//! declaration order; `run` reports the codebook's assignment as not applied.

use crate::{Format, Source};
use std::collections::HashMap;
use std::path::Path;
use upl_check::encoding::Assign;
use upl_check::hir::{ExprKind, Value};

fn string(value: &Value) -> Option<&str> {
    match &value.expr()?.kind {
        ExprKind::Str(s) => Some(s),
        _ => None,
    }
}

pub(crate) fn attach(source: &mut Source, path: &Path) {
    if source.format != Format::Upl {
        return;
    }
    let Some(analysis) = source.analysis.as_mut() else {
        return;
    };
    let Some(codebook) = analysis.encoding.as_mut().and_then(|e| e.codebook.as_mut()) else {
        return;
    };
    let Assign::Balanced { sample, .. } = &codebook.assign else {
        return;
    };
    let Some(record) = analysis
        .protocol
        .as_ref()
        .and_then(|p| p.samples.iter().find(|s| s.name == *sample))
    else {
        return;
    };
    let Some(file) = record.call.arg("file").and_then(|a| string(&a.value)) else {
        return;
    };
    let ids: Vec<String> = record
        .call
        .arg("ids")
        .map(|a| {
            a.value
                .list()
                .iter()
                .filter_map(string)
                .map(str::to_string)
                .collect()
        })
        .unwrap_or_default();
    let Some(value) = record.call.arg("value").and_then(|a| string(&a.value)) else {
        return;
    };
    let full = match path.parent() {
        Some(b) if !Path::new(file).is_absolute() => b.join(file),
        _ => Path::new(file).to_path_buf(),
    };
    let Ok(rows) = upl_ref::read_expression_table(&full, file, &ids, value) else {
        return;
    };
    let mut by_id: HashMap<&str, f64> = HashMap::new();
    for row in &rows.rows {
        let Some(v) = rows.number(row) else {
            continue;
        };
        for &c in &rows.id_columns {
            if let Some(id) = row.get(c) {
                by_id.entry(id.as_str()).or_insert(v);
            }
        }
    }
    let expression: Vec<f64> = codebook
        .targets
        .iter()
        .map(|t| by_id.get(t.name.as_str()).copied().unwrap_or(0.0))
        .collect();
    let mut found = codebook.rebalance(&expression, analysis.protocol.as_mut());
    analysis.diagnostics.append(&mut found);
    analysis
        .diagnostics
        .sort_by_key(|d| (d.span.start, d.span.end));
}
