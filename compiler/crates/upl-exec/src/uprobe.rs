//! The `uprobe` output profile: the probes table as U-Probe 0.7.0 (`uprobe run`) writes it
//! for the same protocol: its column names, column set, column order and cell formats
//! (`compiler/spec/yaml.md`). The table is derived from the UPL table of the run and the
//! bookkeeping the executor keeps per row (window number, layout, sites).

use crate::bind::python_chromosome;
use crate::Outcome;
use upl_plan::{Op, Plan};

/// What the front end knows about the 0.7.0 columns of a protocol: each (0.7.0 name, UPL
/// column name), in the order 0.7.0 writes them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Spec {
    /// Layout parts (`target_parts.<name>` / `site.<name>`).
    pub layout: Vec<(String, String)>,
    /// Probes and their parts, children before their parent.
    pub probes: Vec<(String, String)>,
    /// Attributes in declaration order, the automatic `tm_diff` last.
    pub attributes: Vec<(String, String)>,
    /// `mapped_sites` attributes (0.7.0 name): written as `<name>` and `<name>_num`.
    pub mapped_sites: Vec<String>,
    /// Literal targets as written in the YAML (name, sequence with its case).
    pub literals: Vec<(String, String)>,
    /// The protocol reads `probe_index`: 0.7.0 then writes the column (from 0).
    pub probe_index: bool,
    /// The table is the raw table (`Options::raw`): the columns 0.7.0 adds during
    /// post-processing (`avoid_otp`, `n_sites`, `probe_index`) are not part of it.
    pub raw: bool,
}

/// `repr(float)` of Python, which pandas writes: the shortest digits that round-trip, fixed
/// notation for exponents from -4 to 15, else `d.ddde+XX` with at least two exponent digits.
pub fn python_float(v: f64) -> String {
    if v.is_nan() {
        return String::new();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf" } else { "-inf" }.to_string();
    }
    if v == 0.0 {
        return if v.is_sign_negative() { "-0.0" } else { "0.0" }.to_string();
    }
    let sci = format!("{v:e}");
    let (mantissa, exponent) = sci.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    let negative = mantissa.starts_with('-');
    let digits: String = mantissa.chars().filter(char::is_ascii_digit).collect();
    let sign = if negative { "-" } else { "" };
    if (-4..16).contains(&exponent) {
        let n = digits.len() as i32;
        let body = if exponent < 0 {
            format!("0.{}{digits}", "0".repeat((-exponent - 1) as usize))
        } else if n <= exponent + 1 {
            format!("{digits}{}.0", "0".repeat((exponent + 1 - n) as usize))
        } else {
            let (a, b) = digits.split_at((exponent + 1) as usize);
            format!("{a}.{b}")
        };
        format!("{sign}{body}")
    } else {
        let (first, rest) = digits.split_at(1);
        let point = if rest.is_empty() {
            String::new()
        } else {
            format!(".{rest}")
        };
        let e_sign = if exponent < 0 { '-' } else { '+' };
        format!("{sign}{first}{point}e{e_sign}{:02}", exponent.abs())
    }
}

/// A numeric cell of the UPL table in the format of pandas; other text unchanged.
fn python_cell(cell: &str) -> String {
    let floatish = cell.bytes().any(|b| b.is_ascii_digit())
        && cell.bytes().any(|b| matches!(b, b'.' | b'e' | b'E'))
        && cell
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'.' | b'e' | b'E' | b'-' | b'+'));
    match cell {
        "true" => "True".into(),
        "false" => "False".into(),
        c if floatish => c
            .parse::<f64>()
            .map_or_else(|_| c.to_string(), python_float),
        c => c.to_string(),
    }
}

/// A column of whole numbers with undefined cells is a float column in pandas (`3.0`).
fn pandas_numbers(cells: &mut [String]) {
    let integer = |c: &String| {
        !c.is_empty()
            && c.trim_start_matches('-')
                .bytes()
                .all(|b| b.is_ascii_digit())
    };
    let any_empty = cells.iter().any(String::is_empty);
    let any_value = cells.iter().any(|c| !c.is_empty());
    if any_empty && any_value && cells.iter().all(|c| c.is_empty() || integer(c)) {
        for c in cells.iter_mut().filter(|c| !c.is_empty()) {
            c.push_str(".0");
        }
    }
}

struct Upl {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Upl {
    fn column(&self, name: &str) -> Option<Vec<String>> {
        let i = self.header.iter().position(|h| h == name)?;
        Some(
            self.rows
                .iter()
                .map(|r| r.get(i).cloned().unwrap_or_default())
                .collect(),
        )
    }
}

/// The UPL table with the letter case 0.7.0 would write: the windows of literal targets as
/// the YAML has them, and every part and probe built from them again with the case kept.
/// `None` when no window has a lower-case letter.
fn with_case(plan: &Plan, outcome: &Outcome, spec: &Spec) -> Option<String> {
    use crate::table::Cells;
    let Op::Extract(x) = &plan.nodes[0].op else {
        return None;
    };
    if !spec
        .literals
        .iter()
        .any(|(_, s)| s.bytes().any(|b| b.is_ascii_lowercase()))
    {
        return None;
    }
    let mut t = outcome.table.clone();
    let (Some(Cells::Seq(site)), Some(Cells::Int(start)), Some(Cells::Int(end))) =
        (t.col(x.site), t.col(x.start), t.col(x.end))
    else {
        return None;
    };
    let mut cased = site.clone();
    let mut changed = false;
    for row in 0..t.rows() {
        let name = &plan.targets[t.target[row]].name;
        let (Some((_, text)), Some(s), Some(e)) = (
            spec.literals.iter().find(|(n, _)| n == name),
            start[row],
            end[row],
        ) else {
            continue;
        };
        let slice = text
            .as_bytes()
            .get((s.max(1) - 1) as usize..e.max(0) as usize);
        if let Some(slice) = slice.filter(|sl| sl.eq_ignore_ascii_case(&site[row])) {
            if slice != &*site[row] {
                cased[row] = std::rc::Rc::from(slice);
                changed = true;
            }
        }
    }
    if !changed {
        return None;
    }
    // The layout parts are consecutive pieces of the window.
    let mut offsets = vec![0usize; t.rows()];
    let mut parts = Vec::new();
    for p in &x.parts {
        let Some(Cells::Seq(cells)) = t.col(p.column) else {
            return None;
        };
        let mut out = Vec::with_capacity(cells.len());
        for row in 0..cells.len() {
            let n = cells[row].len();
            let piece = cased[row].get(offsets[row]..offsets[row] + n)?;
            out.push(std::rc::Rc::from(piece));
            offsets[row] += n;
        }
        parts.push((p.column, out));
    }
    t.cols[x.site] = Some(Cells::Seq(cased));
    for (column, cells) in parts {
        t.cols[column] = Some(Cells::Seq(cells));
    }
    for node in &plan.nodes {
        match &node.op {
            Op::Build(b) => crate::eval::rebuild_keeping_case(plan, &mut t, b),
            Op::Finalize(f) => {
                for b in &f.builds {
                    crate::eval::rebuild_keeping_case(plan, &mut t, b);
                }
            }
            _ => {}
        }
    }
    Some(crate::output::tsv(plan, &t, plan.emit()?))
}

/// The probes table of the `uprobe` profile; `None` when the run designed no probe.
pub fn table(plan: &Plan, outcome: &Outcome, spec: &Spec) -> Option<String> {
    let cased = outcome
        .tsv
        .as_ref()
        .and_then(|_| with_case(plan, outcome, spec));
    let text = cased.as_ref().or(outcome.tsv.as_ref())?;
    let mut lines = text.lines();
    let upl = Upl {
        header: lines.next()?.split('\t').map(String::from).collect(),
        rows: lines
            .map(|l| l.split('\t').map(String::from).collect())
            .collect(),
    };
    let rows = upl.rows.len();
    let source = match &plan.nodes[0].op {
        Op::Extract(x) => x.source.clone(),
        _ => String::new(),
    };
    let t = &outcome.table;
    let col = |name: &str| upl.column(name);
    let constant = |v: &str| vec![v.to_string(); rows];
    let target = col("target")?;
    let (start, end) = (col("start")?, col("end")?);
    let site = col("site")?;
    let probe_id: Vec<String> = (0..rows)
        .map(|row| {
            let (window, layout) = t.origin.get(row).copied().unwrap_or((0, 0));
            if layout > 0 {
                format!("{}_{window}__layout{layout}", target[row])
            } else {
                format!("{}_{window}", target[row])
            }
        })
        .collect();
    let dash: Vec<String> = (0..rows)
        .map(|r| format!("{}-{}", start[r], end[r]))
        .collect();
    let mut out: Vec<(String, Vec<String>)> = vec![
        ("probe_id".into(), probe_id),
        ("target".into(), target.clone()),
    ];
    let segment = col("segment");
    match (&segment, col("chrom")) {
        // Literal targets only.
        (None, None) => {
            out.push(("sub_region".into(), dash));
            out.push(("target_region".into(), site));
            out.push(("start".into(), start));
            out.push(("end".into(), end));
            out.push(("transcript_names".into(), constant("custom")));
            out.push(("n_trans".into(), constant("1")));
            out.push(("exon_name".into(), constant(".")));
        }
        // `source: genome`: regions, and literal sequences next to them.
        (None, Some(chrom)) => {
            let literal: Vec<bool> = chrom.iter().map(String::is_empty).collect();
            out.push(("sub_region".into(), dash));
            out.push(("target_region".into(), site));
            if literal.iter().any(|l| *l) {
                let only = |v: &[String]| -> Vec<String> {
                    (0..rows)
                        .map(|r| {
                            if literal[r] {
                                v[r].clone()
                            } else {
                                String::new()
                            }
                        })
                        .collect()
                };
                let (mut s, mut e) = (only(&start), only(&end));
                let mut n = only(&constant("1"));
                pandas_numbers(&mut s);
                pandas_numbers(&mut e);
                pandas_numbers(&mut n);
                out.push(("start".into(), s));
                out.push(("end".into(), e));
                out.push(("transcript_names".into(), only(&constant("custom"))));
                out.push(("n_trans".into(), n));
                out.push(("exon_name".into(), only(&constant("."))));
            }
        }
        // RNA sources.
        (Some(segment), _) => {
            let utr = source == "utr";
            let (seg_start, seg_end) = (col("segment_start")?, col("segment_end")?);
            let transcripts = col("transcripts")?;
            let literal: Vec<bool> = segment.iter().map(String::is_empty).collect();
            let any_literal = literal.iter().any(|l| *l);
            let pick = |a: &[String], b: &[String]| -> Vec<String> {
                (0..rows)
                    .map(|r| {
                        if literal[r] {
                            b[r].clone()
                        } else {
                            a[r].clone()
                        }
                    })
                    .collect()
            };
            let under: Vec<String> = (0..rows)
                .map(|r| format!("{}_{}", seg_start[r], seg_end[r]))
                .collect();
            let names: Vec<String> = (0..rows)
                .map(|r| {
                    segment[r]
                        .split(';')
                        .filter(|p| !p.is_empty())
                        .filter_map(|p| {
                            let (place, strand) = p.rsplit_once('(')?;
                            let (chrom, range) = place.rsplit_once(':')?;
                            let (a, b) = range.split_once('-')?;
                            Some(if utr {
                                format!("{}_{a}_{b}", target[r])
                            } else {
                                format!(
                                    "{}_{a}_{b}_{}",
                                    python_chromosome(chrom),
                                    strand.trim_end_matches(')')
                                )
                            })
                        })
                        .collect::<Vec<_>>()
                        .join(";")
                })
                .collect();
            let empty = constant("");
            let transcript_names: Vec<String> =
                transcripts.iter().map(|c| c.replace(';', ", ")).collect();
            let n_trans: Vec<String> = transcripts
                .iter()
                .map(|c| c.split(';').filter(|n| !n.is_empty()).count().to_string())
                .collect();
            out.push(("sub_region".into(), pick(&under, &dash)));
            let name_column = if utr { "utr_name" } else { "exon_name" };
            let dots = constant(".");
            out.push((
                name_column.into(),
                pick(&names, if utr { &empty } else { &dots }),
            ));
            out.push((
                "transcript_names".into(),
                pick(&transcript_names, &constant("custom")),
            ));
            out.push(("start".into(), pick(&seg_start, &start)));
            out.push(("end".into(), pick(&seg_end, &end)));
            out.push(("target_start".into(), start.clone()));
            out.push(("target_end".into(), end.clone()));
            out.push(("target_region".into(), site));
            out.push(("n_trans".into(), pick(&n_trans, &constant("1"))));
            if utr && any_literal {
                out.push(("exon_name".into(), pick(&empty, &dots)));
            }
        }
    }
    // Layouts.
    if !spec.layout.is_empty() {
        let parts: Vec<Vec<String>> = spec
            .layout
            .iter()
            .map(|(_, u)| col(&format!("site.{u}")).unwrap_or_else(|| constant("")))
            .collect();
        let id: Vec<String> = (0..rows)
            .map(|r| {
                spec.layout
                    .iter()
                    .zip(&parts)
                    .map(|((py, _), cells)| format!("{py}:{}", cells[r].len()))
                    .collect::<Vec<_>>()
                    .join("_")
            })
            .collect();
        out.push(("layout_id".into(), id));
        let mut offset = vec![0usize; rows];
        for ((py, _), cells) in spec.layout.iter().zip(&parts) {
            let name = format!("target_parts.{py}");
            let length: Vec<String> = cells.iter().map(|c| c.len().to_string()).collect();
            let first: Vec<String> = offset.iter().map(|o| (o + 1).to_string()).collect();
            for (o, c) in offset.iter_mut().zip(cells) {
                *o += c.len();
            }
            let last: Vec<String> = offset.iter().map(usize::to_string).collect();
            out.push((name.clone(), cells.clone()));
            out.push((format!("{name}.length"), length));
            out.push((format!("{name}.start"), first));
            out.push((format!("{name}.end"), last));
        }
    }
    for (py, u) in &spec.probes {
        if let Some(cells) = col(u) {
            out.push((py.clone(), cells));
        }
    }
    for (py, u) in &spec.attributes {
        if spec.mapped_sites.contains(py) {
            if let Some(cells) = col(u) {
                out.push((format!("{py}_num"), cells));
            }
            if let Some(cells) = col(&format!("{u}.sites")) {
                out.push((py.clone(), cells));
            }
            continue;
        }
        let Some(mut cells) = col(u) else { continue };
        for c in &mut cells {
            *c = python_cell(c);
        }
        pandas_numbers(&mut cells);
        // An integer column that had an undefined value in a removed row is a float
        // column in pandas as well.
        // 0.7.0 writes `-mfe`: an energy of 0 is the float `-0.0`.
        let folded = plan.emit().is_some_and(|e| {
            e.columns.iter().any(|c| {
                c.name == *u
                    && plan.nodes.iter().any(|n| match &n.op {
                        Op::Measure(m) => m.out == c.column && m.function == "fold",
                        Op::Finalize(f) => f
                            .measures
                            .iter()
                            .any(|m| m.out == c.column && m.function == "fold"),
                        _ => false,
                    })
            })
        });
        if folded {
            for c in cells.iter_mut().filter(|c| *c == "0.0") {
                *c = "-0.0".into();
            }
        }
        let was_float = plan.emit().is_some_and(|e| {
            e.columns
                .iter()
                .any(|c| c.name == *u && t.undefined_seen.contains(&c.column))
        });
        if was_float {
            for c in &mut cells {
                if !c.is_empty()
                    && c.trim_start_matches('-')
                        .bytes()
                        .all(|b| b.is_ascii_digit())
                {
                    c.push_str(".0");
                }
            }
        }
        out.push((py.clone(), cells));
        // The detail columns of an off-target attribute, in the order 0.7.0 adds them.
        let prefix = format!("{u}.");
        let mut details: Vec<&str> = upl
            .header
            .iter()
            .filter_map(|h| h.strip_prefix(&prefix))
            .collect();
        let rank = |d: &str| {
            ["off_targets", "unexpressed", "copies", "hit_transcripts"]
                .iter()
                .position(|k| *k == d)
                .unwrap_or(usize::MAX)
        };
        details.sort_by_key(|d| rank(d));
        for d in details {
            if let Some(cells) = col(&format!("{prefix}{d}")) {
                out.push((format!("{py}_{d}"), cells));
            }
        }
    }
    // `avoid_otp` adds its counts and ratio.
    for name in ["on_target", "off_target", "target_ratio"] {
        if spec.raw {
            break;
        }
        if let Some(mut cells) = col(name) {
            for c in &mut cells {
                *c = python_cell(c);
            }
            out.push((name.to_string(), cells));
        }
    }
    if !spec.raw && t.sites.len() == rows && t.sites.iter().any(Option::is_some) {
        // Started by a unit step (`cross_hybridization`, `take_uniform`): pandas holds a float
        // column with empty cells for the rows that were not merged.
        let unfilled = t.sites_unfilled;
        let count: Vec<String> = (0..rows)
            .map(|r| match (&t.sites[r], unfilled) {
                (None, true) => String::new(),
                (Some(s), true) => format!("{}.0", s.len()),
                (s, false) => s.as_ref().map_or(1, |s| s.len().max(1)).to_string(),
            })
            .collect();
        let sites: Vec<String> = (0..rows)
            .map(|r| match t.sites[r].as_ref().filter(|s| !s.is_empty()) {
                Some(s) => s
                    .iter()
                    .map(|(a, b)| format!("{a}-{b}"))
                    .collect::<Vec<_>>()
                    .join(";"),
                None if unfilled => String::new(),
                None => format!(
                    "{}-{}",
                    out_start(&upl, r, "start"),
                    out_start(&upl, r, "end")
                ),
            })
            .collect();
        out.push(("n_sites".into(), count));
        out.push(("oligo_sites".into(), sites));
    }
    if spec.probe_index && !spec.raw {
        if let Some(index) = col("index") {
            let zero_based = index
                .iter()
                .map(|c| {
                    c.parse::<i64>()
                        .map_or(String::new(), |v| (v - 1).to_string())
                })
                .collect();
            out.push(("probe_index".into(), zero_based));
        }
    }
    let mut text = out
        .iter()
        .map(|(n, _)| n.as_str())
        .collect::<Vec<_>>()
        .join("\t");
    text.push('\n');
    for row in 0..rows {
        let line: Vec<&str> = out.iter().map(|(_, c)| c[row].as_str()).collect();
        text.push_str(&line.join("\t"));
        text.push('\n');
    }
    Some(text)
}

/// The probes table of the `uprobe` profile for a UPL protocol (`spec/yaml.md` 3a). A UPL
/// file has no 0.7.0 column list, so the table is in two parts: the columns `uprobe run`
/// writes for any protocol (`probe_id` ... and the layout parts), under its names and in
/// its order, then every column of the UPL table that is not among them cell for cell,
/// under its UPL name, in UPL order and with UPL cell formats. No column is left out. A
/// UPL column whose name one of the first part has with other content is written as
/// `upl.<name>`. `raw`: as [`Spec::raw`].
pub fn table_upl(plan: &Plan, outcome: &Outcome, raw: bool) -> Option<String> {
    let layout = match &plan.nodes[0].op {
        Op::Extract(x) => x
            .parts
            .iter()
            .map(|p| (p.name.clone(), p.name.clone()))
            .collect(),
        _ => Vec::new(),
    };
    let spec = Spec {
        layout,
        raw,
        ..Spec::default()
    };
    let python = table(plan, outcome, &spec)?;
    let parse = |text: &str| -> Option<(Vec<String>, Vec<Vec<String>>)> {
        let mut lines = text.lines();
        let header: Vec<String> = lines.next()?.split('\t').map(String::from).collect();
        let rows = lines
            .map(|l| l.split('\t').map(String::from).collect())
            .collect();
        Some((header, rows))
    };
    let (mut header, mut rows) = parse(&python)?;
    let (upl_header, upl_rows) = parse(outcome.tsv.as_ref()?)?;
    if rows.len() != upl_rows.len() {
        return None;
    }
    let first = header.len();
    // The 0.7.0 column that holds a UPL column, when the profile wrote it.
    let renamed = |name: &str| -> Vec<String> {
        match name {
            "site" => vec!["target_region".into()],
            "start" => vec!["target_start".into(), "start".into()],
            "end" => vec!["target_end".into(), "end".into()],
            "segment_start" => vec!["start".into()],
            "segment_end" => vec!["end".into()],
            "sites" => vec!["oligo_sites".into()],
            _ => match name.strip_prefix("site.") {
                Some(part) => vec![format!("target_parts.{part}")],
                None => vec![name.to_string()],
            },
        }
    };
    for (i, name) in upl_header.iter().enumerate() {
        let cell = |row: &Vec<String>| row.get(i).cloned().unwrap_or_default();
        let held = renamed(name).iter().any(|py| {
            header[..first]
                .iter()
                .position(|h| h == py)
                .is_some_and(|j| {
                    rows.iter()
                        .zip(&upl_rows)
                        .all(|(out, upl)| out.get(j) == upl.get(i))
                })
        });
        if held {
            continue;
        }
        header.push(if header[..first].contains(name) {
            format!("upl.{name}")
        } else {
            name.clone()
        });
        for (out, upl) in rows.iter_mut().zip(&upl_rows) {
            out.push(cell(upl));
        }
    }
    let mut text = header.join("\t");
    text.push('\n');
    for row in &rows {
        text.push_str(&row.join("\t"));
        text.push('\n');
    }
    Some(text)
}

fn out_start(upl: &Upl, row: usize, name: &str) -> String {
    upl.column(name)
        .and_then(|c| c.get(row).cloned())
        .unwrap_or_default()
}

#[cfg(test)]
mod tests {
    use super::python_float;

    #[test]
    fn floats_print_as_python_repr() {
        for (v, text) in [
            (0.5, "0.5"),
            (63.0, "63.0"),
            (0.4666666666666667, "0.4666666666666667"),
            (1e-7, "1e-07"),
            (1.5e-5, "1.5e-05"),
            (0.0001, "0.0001"),
            (1e16, "1e+16"),
            (123456789012345680.0, "1.2345678901234568e+17"),
            (1e15, "1000000000000000.0"),
            (-31.578494051358305, "-31.578494051358305"),
            (0.0, "0.0"),
            (100.0, "100.0"),
        ] {
            assert_eq!(python_float(v), text);
        }
    }
}
