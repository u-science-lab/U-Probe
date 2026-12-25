//! The design-level oligos of a plan (`upl.md` 21): built, measured and checked once, before
//! any window is cut, and written to `<protocol>_design_oligos.tsv`.
//!
//! Each group of the plan (`Plan::design`: the design, the targets, the rows of one table) is
//! a small plan whose "targets" are its instances; its builds and measurements run on a table
//! with one row per instance through the executor's own `eval::build` and `measure_any`, so
//! there is no second implementation of a sequence expression or of a measurement.

use serde_json::{json, Value as Json};
use upl_plan::{Cond, DesignGroup, Op, Plan};
use upl_syntax::Diagnostic;

use crate::external::Plugins;
use crate::table::Table;
use crate::{eval, measure_any, optimise, Options, RunError};

/// `E0568`: an instance of a design-level oligo fails a `require`.
pub const REQUIREMENT_FAILED: &str = "E0568";

/// The step name of a run that stops here.
pub const STEP: &str = "design-level oligos";

/// One row of the design-level table.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub oligo: String,
    /// `design`, `target`, `row` or `element`.
    pub level: &'static str,
    /// The table of a `row` or `element` oligo.
    pub table: String,
    /// The row of a `row` oligo; the element of an `element` oligo (`ROW`, or `ROW[k]` in
    /// a list column).
    pub row: String,
    /// The target of a `target` oligo; the targets that bind the row of a `row` oligo.
    pub targets: Vec<String>,
    pub sequence: String,
}

/// The design-level oligos of a run.
#[derive(Debug, Clone, Default)]
pub struct Built {
    pub rows: Vec<Row>,
    /// The content of `<protocol>_design_oligos.tsv`.
    pub tsv: String,
    /// `summary.json` `design_oligos`, without the file name.
    pub summary: Json,
    /// The `backends` entries of the lock file for the measurements of these oligos.
    pub backends: Vec<Json>,
    pub notes: Vec<Diagnostic>,
}

/// Why the design-level oligos stop a run.
pub enum Failure {
    /// A back end is missing, or a build or measurement failed.
    Fatal(Vec<Diagnostic>),
    /// One diagnostic per `require` that an instance fails.
    Unmet(Vec<Diagnostic>),
}

/// The name of the design-level table of a protocol.
pub fn file_name(protocol: &str) -> String {
    format!("{}_design_oligos.tsv", crate::file_stem(protocol))
}

fn fatal(plan: &Plan, group: &DesignGroup, e: RunError) -> Failure {
    let at = group
        .oligos
        .first()
        .map_or(Default::default(), |o| plan.spans.column(&o.name));
    Failure::Fatal(vec![Diagnostic::error(
        e.code,
        at,
        format!(
            "{} (while building the oligos `{}`)",
            e.message,
            group.per()
        ),
    )])
}

/// Builds every design-level oligo of the plan, measures it and checks its requirements.
pub fn run(plan: &Plan, options: &Options) -> Result<Built, Failure> {
    let mut built = Built::default();
    let mut unmet = Vec::new();
    // (header, per row of `built.rows`: the cell)
    let mut measure_columns: Vec<(String, Vec<(usize, String)>)> = Vec::new();
    let mut modifications: Vec<(usize, String)> = Vec::new();
    let mut oligos = Vec::new();
    let mut requirements = Vec::new();
    for group in &plan.design {
        let sub = group.as_plan(plan);
        let n = group.instances.len();
        let mut table = Table::new(sub.columns.len());
        table.target = (0..n).collect();
        table.candidate = vec![1; n];
        table.origin = vec![(1, 0); n];
        let mut programs =
            optimise::Programs::open(&sub, options.tools_dir, options.threads, options.backend)
                .map_err(Failure::Fatal)?;
        let mut plugins = Plugins::default();
        for node in &group.nodes {
            match &node.op {
                Op::Build(b) => eval::build(&sub, &mut table, b),
                Op::Measure(m) => measure_any(
                    &sub,
                    &mut table,
                    m,
                    &mut plugins,
                    programs.as_mut(),
                    None,
                    crate::DEFAULT_BATCH,
                )
                .map(|_| ()),
                _ => Ok(()),
            }
            .map_err(|e| fatal(plan, group, e))?;
        }
        if let Some(programs) = &programs {
            built.backends.extend(programs.lock());
            built.notes.extend(programs.notes.iter().cloned());
        }
        for oligo in &group.oligos {
            let first = built.rows.len();
            let (mut shortest, mut longest) = (usize::MAX, 0);
            for (i, instance) in group.instances.iter().enumerate() {
                let sequence = table.col(oligo.column).map_or(String::new(), |c| c.text(i));
                shortest = shortest.min(sequence.len());
                longest = longest.max(sequence.len());
                built.rows.push(Row {
                    oligo: oligo.name.clone(),
                    level: group.level,
                    table: group.table.clone().unwrap_or_default(),
                    row: if group.table.is_some() {
                        instance.name.clone()
                    } else {
                        String::new()
                    },
                    targets: instance.targets.clone(),
                    sequence,
                });
            }
            // The cell and the summary entries are those of `OLIGO.modifications`
            // (`upl.md` 11): the rules are written out per instance, a name from a `text`
            // column is that of the instance's row.
            let mut modification = None;
            if oligo.modification.is_some() {
                let as_emitted = [upl_plan::EmitOligo {
                    name: oligo.name.clone(),
                    column: oligo.column,
                    modification: oligo.modification.clone(),
                    layout: oligo.layout.clone(),
                }];
                crate::modify::annotate(&sub, &mut table, &as_emitted)
                    .map_err(|e| fatal(plan, group, e))?;
                let cells = table
                    .details
                    .iter()
                    .find(|d| d.of == oligo.column && d.name == crate::modify::COLUMN);
                if let Some(d) = cells {
                    modifications.extend(
                        d.cells
                            .iter()
                            .enumerate()
                            .map(|(i, c)| (first + i, c.clone())),
                    );
                }
                modification = crate::modify::summary_of(&sub, &table, &as_emitted)
                    .and_then(|mut all| all.get_mut(&oligo.name).map(serde_json::Value::take));
            }
            for m in &oligo.measures {
                let cells = (0..n)
                    .map(|i| {
                        (
                            first + i,
                            table.col(m.column).map_or(String::new(), |c| c.text(i)),
                        )
                    })
                    .collect();
                measure_columns.push((m.name.clone(), cells));
                // The instance a `cross_dg` / `cross_bound` value is against.
                for d in table
                    .details
                    .iter()
                    .filter(|d| d.of == m.column && d.name == crate::thermo::CROSS_PARTNER)
                {
                    let cells = (0..n)
                        .map(|i| (first + i, d.cells.get(i).cloned().unwrap_or_default()))
                        .collect();
                    measure_columns.push((format!("{}.{}", m.name, d.name), cells));
                }
            }
            let mut entry = json!({
                "name": oligo.name,
                "level": group.level,
                "instances": n,
                "length": {"min": if n == 0 { 0 } else { shortest }, "max": longest},
                "measures": oligo.measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
            });
            if let Some(t) = &group.table {
                entry["table"] = json!(t);
            }
            if let Some(c) = &group.column {
                entry["column"] = json!(c);
            }
            if let Some(entries) = modification {
                entry["modifications"] = entries;
            }
            oligos.push(entry);
        }
        let Some(filter) = &group.requires else {
            continue;
        };
        let items: Vec<&Cond> = match &filter.cond {
            Cond::And(items) if items.len() == filter.requires.len() => items.iter().collect(),
            whole => vec![whole; filter.requires.len().min(1)],
        };
        for (item, require) in items.into_iter().zip(&filter.requires) {
            let failing: Vec<usize> = (0..n)
                .filter(|&i| !eval::holds(&sub, &table, item, i))
                .collect();
            let mut entry = json!({
                "require": require.text,
                "level": group.level,
                "instances": n,
                "failed": failing.len(),
            });
            if let Some(t) = &group.table {
                entry["table"] = json!(t);
            }
            if let Some(c) = &group.column {
                entry["column"] = json!(c);
            }
            requirements.push(entry);
            if failing.is_empty() {
                continue;
            }
            let columns = item.columns();
            let shown: Vec<String> = failing
                .iter()
                .take(5)
                .map(|&i| {
                    let values: Vec<String> = columns
                        .iter()
                        .map(|c| {
                            let value = table.col(*c).map_or(String::new(), |cells| cells.text(i));
                            let value = if value.is_empty() {
                                "undefined".to_string()
                            } else {
                                value
                            };
                            format!("{} = {value}", sub.columns[*c].name)
                        })
                        .collect();
                    match group.instances[i].name.as_str() {
                        "" => values.join(", "),
                        name => format!("{name}: {}", values.join(", ")),
                    }
                })
                .collect();
            let more = match failing.len().saturating_sub(shown.len()) {
                0 => String::new(),
                k => format!("; and {k} more"),
            };
            unmet.push(Diagnostic::error(
                REQUIREMENT_FAILED,
                require.span,
                format!(
                    "design-level requirement `{}` is not met by {} of {} instance(s) built \
                     `{}` ({}{more}); a design-level oligo is not filtered: change the \
                     sequence or the requirement",
                    require.text,
                    failing.len(),
                    n,
                    group.per(),
                    shown.join("; "),
                ),
            ));
        }
    }
    if !unmet.is_empty() {
        return Err(Failure::Unmet(unmet));
    }
    let mut header: Vec<String> = [
        "oligo", "level", "table", "row", "targets", "sequence", "length",
    ]
    .map(String::from)
    .to_vec();
    if !modifications.is_empty() {
        header.push(crate::modify::COLUMN.into());
    }
    header.extend(measure_columns.iter().map(|(name, _)| name.clone()));
    let mut tsv = header.join("\t");
    tsv.push('\n');
    for (r, row) in built.rows.iter().enumerate() {
        let mut line = vec![
            row.oligo.clone(),
            row.level.to_string(),
            row.table.clone(),
            row.row.clone(),
            row.targets.join(";"),
            row.sequence.clone(),
            row.sequence.len().to_string(),
        ];
        if !modifications.is_empty() {
            line.push(
                modifications
                    .iter()
                    .find(|(at, _)| *at == r)
                    .map_or(String::new(), |(_, text)| text.clone()),
            );
        }
        for (_, cells) in &measure_columns {
            line.push(
                cells
                    .iter()
                    .find(|(at, _)| *at == r)
                    .map_or(String::new(), |(_, text)| text.clone()),
            );
        }
        tsv.push_str(&line.join("\t"));
        tsv.push('\n');
    }
    built.summary = json!({
        "rows": built.rows.len(),
        "oligos": oligos,
        "requirements": requirements,
    });
    built.tsv = tsv;
    Ok(built)
}
