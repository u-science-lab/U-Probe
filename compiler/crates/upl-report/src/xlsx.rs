//! The workbook of a result table, as U-Probe 0.7.0 writes it (`report/excel.py`
//! `workbook_bytes`): one sheet `Probes`, the columns in report order, a colour per sequence
//! group, frozen header and first two columns, an autofilter, and the hybridization
//! conditions as custom document properties.

use crate::frame::{Cell, Frame};
use crate::json::J;
use crate::protocol::{
    column_styles, conditions_json, declares_hybridization, effective_conditions, prepare,
};
use rust_xlsxwriter::{
    Color, DocProperties, ExcelDateTime, Format, FormatAlign, FormatBorder, Workbook,
};

/// Rows of a worksheet, the header included.
pub const EXCEL_MAX_ROWS: usize = 1_048_576;
/// Characters of a cell.
pub const EXCEL_MAX_CELL_CHARS: usize = 32_767;

/// Whether the table (with its header row) has more rows than a worksheet holds.
pub fn exceeds_excel_rows(frame: &Frame) -> bool {
    frame.len() + 1 > EXCEL_MAX_ROWS
}

/// `fit_excel_cell`: a string longer than a cell holds, cut and ending with a marker that
/// names `full_table`.
pub fn fit_excel_cell(value: &str, full_table: Option<&str>) -> String {
    let chars = value.chars().count();
    if chars <= EXCEL_MAX_CELL_CHARS && value.encode_utf16().count() <= EXCEL_MAX_CELL_CHARS {
        return value.to_string();
    }
    let place = full_table.map_or(String::new(), |t| format!("; full value in {t}"));
    let marker = format!(" ...[truncated: {} characters{place}]", thousands(chars));
    let keep = EXCEL_MAX_CELL_CHARS.saturating_sub(marker.chars().count());
    let mut cut: String = value.chars().take(keep).collect();
    // A character outside the BMP counts twice in Excel's limit.
    while cut.encode_utf16().count() + marker.encode_utf16().count() > EXCEL_MAX_CELL_CHARS {
        cut.pop();
    }
    cut + &marker
}

/// `f"{n:,}"`.
pub fn thousands(n: usize) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// The number as XlsxWriter writes it (`%.16G`): 0.7.0's workbooks hold every float rounded
/// to 16 significant digits.
fn xlsx_number(v: f64) -> f64 {
    format!("{v:.15e}").parse().unwrap_or(v)
}

/// The creation time of every workbook: fixed, so that the same table gives the same file.
fn created() -> ExcelDateTime {
    ExcelDateTime::from_ymd(1980, 1, 1).expect("a valid date")
}

/// The workbook of `frame` (`workbook_bytes`). Cells longer than Excel allows are cut
/// (`fit_excel_cell`, naming `full_table`); `truncated` receives the number of cut cells per
/// column. The caller checks [`exceeds_excel_rows`] first.
pub fn workbook(
    frame: &Frame,
    protocol: &J,
    full_table: Option<&str>,
    truncated: &mut Vec<(String, usize)>,
) -> Result<Vec<u8>, String> {
    if exceeds_excel_rows(frame) {
        return Err(format!(
            "{} rows exceed Excel's limit of {} data rows",
            thousands(frame.len()),
            thousands(EXCEL_MAX_ROWS - 1)
        ));
    }
    let table = prepare(frame, protocol);
    let fail = |e: rust_xlsxwriter::XlsxError| e.to_string();
    let mut book = Workbook::new();
    let mut properties = DocProperties::new().set_creation_datetime(&created());
    if declares_hybridization(protocol) {
        for (name, conditions) in effective_conditions(protocol) {
            properties = properties.set_custom_property(
                format!("hybridization:{name}"),
                conditions_json(&conditions).as_str(),
            );
        }
    }
    book.set_properties(&properties);
    let sheet = book.add_worksheet();
    sheet.set_name("Probes").map_err(fail)?;
    let ncols = table.columns.len();
    sheet
        .set_freeze_panes(1, ncols.min(2) as u16)
        .map_err(fail)?;
    sheet.set_zoom(90);
    sheet.set_screen_gridlines(false);
    let styles = column_styles(&table.columns, protocol);
    let border = Color::RGB(0xBBC7D2);
    let hex = |s: &str| Color::RGB(u32::from_str_radix(s, 16).unwrap_or(0));
    let mut bodies = Vec::with_capacity(ncols);
    for (index, column) in table.columns.iter().enumerate() {
        let style = styles.iter().find(|(c, _)| c == column).map(|(_, s)| s);
        let sequence = style.is_some_and(|s| s.sequence);
        let mut body = Format::new()
            .set_align(FormatAlign::VerticalCenter)
            .set_border(FormatBorder::Thin)
            .set_border_color(border);
        if sequence {
            body = body.set_font_name("Consolas");
        }
        if column == "tm_diff" {
            body = body.set_num_format("0.00");
        }
        if let Some(s) = style {
            body = body.set_background_color(hex(s.background));
        }
        bodies.push(body);
        let header = Format::new()
            .set_bold()
            .set_font_color(Color::RGB(0x25313C))
            .set_background_color(hex(style.map_or("E9EEF3", |s| s.header)))
            .set_border(FormatBorder::Thin)
            .set_border_color(border);
        let col = index as u16;
        sheet
            .write_string_with_format(0, col, column, &header)
            .map_err(fail)?;
        let width = if sequence {
            48.0
        } else if ["target", "probe_id", "transcript_names"].contains(&column.as_str()) {
            27.0
        } else {
            20.0
        };
        sheet.set_column_width(col, width).map_err(fail)?;
    }
    sheet.set_row_height(0, 26).map_err(fail)?;
    for (r, row) in table.rows.iter().enumerate() {
        let r = (r + 1) as u32;
        for (c, cell) in row.iter().enumerate() {
            let (col, format) = (c as u16, &bodies[c]);
            match cell {
                Cell::Null => sheet.write_blank(r, col, format),
                Cell::Float(f) if !f.is_finite() => sheet.write_blank(r, col, format),
                Cell::Str(s) => {
                    let fitted = fit_excel_cell(s, full_table);
                    if fitted.len() != s.len() {
                        let name = &table.columns[c];
                        match truncated.iter_mut().find(|(n, _)| n == name) {
                            Some(entry) => entry.1 += 1,
                            None => truncated.push((name.clone(), 1)),
                        }
                    }
                    sheet.write_string_with_format(r, col, fitted, format)
                }
                Cell::Int(i) => sheet.write_number_with_format(r, col, *i as f64, format),
                Cell::Float(f) => sheet.write_number_with_format(r, col, xlsx_number(*f), format),
                Cell::Bool(b) => sheet.write_boolean_with_format(r, col, *b, format),
            }
            .map_err(fail)?;
        }
    }
    if ncols > 0 {
        sheet
            .autofilter(0, 0, table.len() as u32, (ncols - 1) as u16)
            .map_err(fail)?;
    }
    // A UPL run with a codebook (not the `encoding` of a 0.7.0 YAML protocol).
    if let Some(encoding) = protocol.get("upl_encoding") {
        encoding_sheets(&mut book, encoding, protocol.get("upl_amplifiers")).map_err(fail)?;
    }
    book.save_to_buffer().map_err(fail)
}

/// Columns whose cells are numbers when they read as one.
const NUMERIC: [&str; 5] = ["channel", "expression", "probes", "round", "rounds"];

/// Writes a table (`columns`, rows of cells as text) from `row`; returns the next free row.
fn write_table(
    sheet: &mut rust_xlsxwriter::Worksheet,
    row: u32,
    columns: &[String],
    rows: &[Vec<String>],
) -> Result<u32, rust_xlsxwriter::XlsxError> {
    let border = Color::RGB(0xBBC7D2);
    let header = Format::new()
        .set_bold()
        .set_font_color(Color::RGB(0x25313C))
        .set_background_color(Color::RGB(0xE9EEF3))
        .set_border(FormatBorder::Thin)
        .set_border_color(border);
    let body = Format::new()
        .set_align(FormatAlign::VerticalCenter)
        .set_border(FormatBorder::Thin)
        .set_border_color(border);
    let sequence = body.clone().set_font_name("Consolas");
    for (c, name) in columns.iter().enumerate() {
        sheet.write_string_with_format(row, c as u16, name, &header)?;
    }
    for (r, cells) in rows.iter().enumerate() {
        let r = row + 1 + r as u32;
        for (c, cell) in cells.iter().enumerate() {
            let col = c as u16;
            let name = columns.get(c).map_or("", String::as_str);
            let number = cell.parse::<f64>().ok().filter(|f| f.is_finite());
            match number {
                _ if cell.is_empty() => sheet.write_blank(r, col, &body)?,
                Some(f) if NUMERIC.contains(&name) => {
                    sheet.write_number_with_format(r, col, f, &body)?
                }
                _ if name == "readout_probe" => {
                    sheet.write_string_with_format(r, col, cell, &sequence)?
                }
                _ => sheet.write_string_with_format(r, col, cell, &body)?,
            };
        }
    }
    Ok(row + 1 + rows.len() as u32)
}

/// `{"columns": [...], "rows": [[...]]}` as written by the run.
fn table_of(j: Option<&J>) -> (Vec<String>, Vec<Vec<String>>) {
    let Some(j) = j else {
        return (Vec::new(), Vec::new());
    };
    let columns = j
        .get("columns")
        .map(J::items)
        .unwrap_or_default()
        .iter()
        .map(J::py_str)
        .collect();
    let rows = j
        .get("rows")
        .map(J::items)
        .unwrap_or_default()
        .iter()
        .map(|r| r.items().iter().map(J::py_str).collect())
        .collect();
    (columns, rows)
}

/// The sheets `codebook` (as `PROTOCOL.codebook.tsv`) and `imaging` (as `PROTOCOL.rounds.tsv`,
/// then the amplifier imaging plans) of a protocol with a codebook (`spec/encoding.md` 8).
fn encoding_sheets(
    book: &mut Workbook,
    encoding: &J,
    amplifiers: Option<&J>,
) -> Result<(), rust_xlsxwriter::XlsxError> {
    let widths = |sheet: &mut rust_xlsxwriter::Worksheet, columns: &[String]| {
        for (c, name) in columns.iter().enumerate() {
            let width = match name.as_str() {
                "readout_probe" => 34.0,
                "word" | "slots" | "readouts" | "targets" => 27.0,
                _ => 14.0,
            };
            sheet.set_column_width(c as u16, width)?;
        }
        Ok::<(), rust_xlsxwriter::XlsxError>(())
    };
    let (columns, rows) = table_of(encoding.at(&["tables", "codebook"]));
    let sheet = book.add_worksheet();
    sheet.set_name("codebook")?;
    sheet.set_freeze_panes(1, 0)?;
    sheet.set_screen_gridlines(false);
    widths(sheet, &columns)?;
    write_table(sheet, 0, &columns, &rows)?;
    if !columns.is_empty() {
        sheet.autofilter(0, 0, rows.len() as u32, (columns.len() - 1) as u16)?;
    }
    let (columns, rows) = table_of(encoding.at(&["tables", "rounds"]));
    let sheet = book.add_worksheet();
    sheet.set_name("imaging")?;
    sheet.set_freeze_panes(1, 0)?;
    sheet.set_screen_gridlines(false);
    widths(sheet, &columns)?;
    let mut next = write_table(sheet, 0, &columns, &rows)?;
    let plans = amplifiers.map(J::items).unwrap_or_default();
    if !plans.is_empty() {
        let columns: Vec<String> = ["table", "plan", "target", "amplifier", "round", "channel"]
            .map(String::from)
            .to_vec();
        let mut rows = Vec::new();
        for plan in plans {
            let cell = |j: Option<&J>| {
                j.filter(|v| **v != J::Null)
                    .map_or(String::new(), J::py_str)
            };
            for t in plan.get("targets").map(J::items).unwrap_or_default() {
                rows.push(vec![
                    cell(plan.get("table")),
                    cell(plan.get("plan")),
                    cell(t.get("target")),
                    cell(t.get("amplifier")),
                    cell(t.get("round")),
                    cell(t.get("channel")),
                ]);
            }
        }
        next += 1;
        let title = Format::new().set_bold();
        sheet.write_string_with_format(next, 0, "amplifier imaging", &title)?;
        write_table(sheet, next + 1, &columns, &rows)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_cells_are_cut_with_a_marker() {
        let long = "A".repeat(40_000);
        let cut = fit_excel_cell(&long, Some("x_probes.tsv"));
        assert_eq!(cut.chars().count(), EXCEL_MAX_CELL_CHARS);
        assert!(cut.ends_with(" ...[truncated: 40,000 characters; full value in x_probes.tsv]"));
        assert_eq!(thousands(1_048_575), "1,048,575");
    }
}
