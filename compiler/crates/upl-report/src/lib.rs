//! The reports of `uprobe run` (U-Probe 0.7.0, `uprobe/core/report`): the XLSX workbook of
//! a result table and the self-contained HTML design report (`compiler/spec/report.md`).
//!
//! The input is the result table as the run wrote it (TSV), read back with the pandas dtype
//! of each column ([`Frame`]), and the protocol as written ([`J`], the YAML tree, or what a
//! UPL protocol has of it).

pub mod frame;
pub mod html;
pub mod json;
pub mod pandas;
pub mod protocol;
pub mod xlsx;

pub use frame::{Cell, Frame, Hint, Kind};
pub use html::{page, report_data, FilterDiagnostic, Input};
pub use json::J;
pub use xlsx::{exceeds_excel_rows, workbook, EXCEL_MAX_CELL_CHARS, EXCEL_MAX_ROWS};
