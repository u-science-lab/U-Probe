//! The workbooks, the HTML report, `--raw` and `optimizer.homogeneity` of `uprobe-upl run`
//! against U-Probe 0.7.0 (`compiler/spec/report.md`). Every case of `tests/report_corpus` is
//! run as the goldens in `tests/report_golden` were (`compiler/tools/gen_report_golden.py`)
//! and compared:
//!
//! - the files written, without the time stamp of 0.7.0;
//! - each workbook (and each workbook embedded in the report) is *equivalent*: the same parts,
//!   styles, column widths, panes, filter and custom properties, and the same cells with the
//!   same style and value (numbers to 12 significant digits; an empty text cell is a blank
//!   cell), the row heights as Excel shows them (26 pt is 35 px, 26.25 pt);
//! - the page of the report is the same around its data block, and the data block holds the
//!   same values (numbers to 1e-9 relative), except `generated` (the clock) and `protocol`
//!   (0.7.0 shows the protocol after its normalisation, the compiler as written);
//! - `summary.json`: `output_files`, `flags` and `optimizer.homogeneity`.
//!
//! The cases on the reference `offt` need bowtie, bowtie2 and jellyfish (`UPL_TOOLS_DIR` or
//! `PATH`); without them they are skipped with a note.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

use serde_json::Value;

fn here() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn golden(case: &str) -> PathBuf {
    here().join("tests/report_golden").join(case)
}

fn read_json(path: &Path) -> Value {
    serde_json::from_str(
        &std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    )
    .unwrap()
}

/// Columns whose cells are not compared, by case and workbook, with the reason.
/// `oligopaint` raw: the sites of a candidate with more than the allowed sites (removed by
/// the filter, so absent from the final table) are found in another order and number by the
/// k-mer search; the final table agrees.
const UNCOMPARED: &[(&str, &str, &[&str])] = &[(
    "oligopaint",
    "raw",
    &["homology_sites", "homology_sites_num"],
)];

fn find_program(name: &str) -> bool {
    let dirs = std::env::var_os("UPL_TOOLS_DIR")
        .into_iter()
        .chain(std::env::var_os("PATH"))
        .flat_map(|p| std::env::split_paths(&p).collect::<Vec<_>>());
    dirs.into_iter().any(|d| d.join(name).is_file())
}

fn scratch() -> PathBuf {
    let dir = std::env::temp_dir().join(format!("uprobe-upl-report-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("stub.fa"), ">stub\nACGT\n").unwrap();
    std::fs::write(dir.join("stub.gtf"), "").unwrap();
    let refs = here().join("../upl-exec/tests/refs");
    std::fs::write(
        dir.join("genomes.yaml"),
        format!(
            "ref:\n  fasta: {stub}/stub.fa\n  gtf: {stub}/stub.gtf\n  align_index: []\n\
             offt:\n  fasta: {offt}/offt.fa\n  gtf: {offt}/offt.gtf\n  index_dir: {stub}/idx-offt\n  \
             align_index: [bowtie, bowtie2]\n  jellyfish: true\n\
             optimizer:\n  fasta: {opt}/reference.fa\n  gtf: {opt}/annotation.gtf\n  index_dir: {stub}/idx-opt\n  \
             align_index: []\n",
            stub = dir.display(),
            offt = refs.join("offt").display(),
            opt = refs.join("optimizer").display(),
        ),
    )
    .unwrap();
    dir
}

// ---------------------------------------------------------------------------------------------
// Workbooks

#[derive(Debug, Clone, PartialEq)]
enum CellValue {
    Blank,
    Number(f64),
    Text(String),
    Bool(bool),
}

struct Sheet {
    /// The worksheet part outside `<sheetData>`.
    frame: String,
    /// The attributes of each `<row>`, with the row height in pixels.
    rows: Vec<String>,
    /// Cell reference -> (style, value).
    cells: BTreeMap<String, (String, CellValue)>,
}

fn parts(bytes: &[u8]) -> BTreeMap<String, String> {
    let mut zip = zip::ZipArchive::new(std::io::Cursor::new(bytes)).expect("a zip file");
    let mut out = BTreeMap::new();
    for i in 0..zip.len() {
        let mut file = zip.by_index(i).unwrap();
        let mut text = String::new();
        file.read_to_string(&mut text).unwrap();
        out.insert(file.name().unwrap().to_string(), text);
    }
    out
}

fn attr(tag: &str, name: &str) -> Option<String> {
    let key = format!(" {name}=\"");
    let start = tag.find(&key)? + key.len();
    let len = tag[start..].find('"')?;
    Some(tag[start..start + len].to_string())
}

fn between<'a>(text: &'a str, open: &str, close: &str) -> Option<&'a str> {
    let start = text.find(open)? + open.len();
    let len = text[start..].find(close)?;
    Some(&text[start..start + len])
}

fn shared_strings(xml: Option<&String>) -> Vec<String> {
    let Some(xml) = xml else { return Vec::new() };
    xml.split("<si>")
        .skip(1)
        .map(|si| {
            let t = &si[si.find("<t").unwrap()..];
            let body = &t[t.find('>').unwrap() + 1..];
            body[..body.find("</t>").unwrap_or(0)].to_string()
        })
        .collect()
}

fn sheet(parts: &BTreeMap<String, String>) -> Sheet {
    let xml = &parts["xl/worksheets/sheet1.xml"];
    let strings = shared_strings(parts.get("xl/sharedStrings.xml"));
    let open = xml.find("<sheetData>").unwrap();
    let close = xml.find("</sheetData>").unwrap();
    let frame = format!("{}{}", &xml[..open], &xml[close..]);
    let data = &xml[open..close];
    let mut rows = Vec::new();
    for row in data.split("<row ").skip(1) {
        let tag = &row[..row.find('>').unwrap()];
        let r = attr(&format!(" {tag}"), "r").unwrap();
        let ht =
            attr(&format!(" {tag}"), "ht").map(|h| (h.parse::<f64>().unwrap() * 4.0 / 3.0).round());
        let custom = attr(&format!(" {tag}"), "customHeight");
        rows.push(format!("{r} {ht:?} {custom:?}"));
    }
    let mut cells = BTreeMap::new();
    for c in data.split("<c ").skip(1) {
        let end = c.find('>').unwrap();
        let tag = format!(" {}", &c[..end]);
        let r = attr(&tag, "r").unwrap();
        let s = attr(&tag, "s").unwrap_or_default();
        let value = if tag.ends_with('/') {
            CellValue::Blank
        } else {
            let v = between(c, "<v>", "</v>").unwrap_or("");
            match attr(&tag, "t").as_deref() {
                Some("s") => CellValue::Text(strings[v.parse::<usize>().unwrap()].clone()),
                Some("b") => CellValue::Bool(v == "1"),
                Some("str") | Some("inlineStr") => CellValue::Text(v.to_string()),
                _ => CellValue::Number(v.parse().unwrap()),
            }
        };
        let value = match value {
            CellValue::Text(t) if t.is_empty() => CellValue::Blank,
            v => v,
        };
        cells.insert(r, (s, value));
    }
    Sheet { frame, rows, cells }
}

fn column_of(reference: &str) -> String {
    reference
        .chars()
        .take_while(char::is_ascii_alphabetic)
        .collect()
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    a == b || (a - b).abs() <= rel * a.abs().max(b.abs())
}

/// Every way `ours` differs from the 0.7.0 workbook `theirs`, at most a few per kind.
fn workbook_differences(theirs: &[u8], ours: &[u8], skip: &[&str]) -> Vec<String> {
    let (a, b) = (parts(theirs), parts(ours));
    let mut out = Vec::new();
    let names_a: BTreeSet<&String> = a.keys().collect();
    let names_b: BTreeSet<&String> = b.keys().collect();
    if names_a != names_b {
        out.push(format!("parts: {names_a:?} != {names_b:?}"));
    }
    for name in names_a.intersection(&names_b) {
        let (x, y) = (&a[*name], &b[*name]);
        let same = match name.as_str() {
            "xl/worksheets/sheet1.xml" | "xl/sharedStrings.xml" => true,
            "docProps/core.xml" => {
                let strip = |s: &str| {
                    s.split("<dcterms:")
                        .map(|p| {
                            if p.starts_with("created") || p.starts_with("modified") {
                                ""
                            } else {
                                p
                            }
                        })
                        .collect::<String>()
                };
                strip(x) == strip(y)
            }
            _ => x.trim_end() == y.trim_end(),
        };
        if !same {
            out.push(format!("part {name} differs"));
        }
    }
    let (sa, sb) = (sheet(&a), sheet(&b));
    if sa.frame != sb.frame {
        out.push(format!(
            "worksheet outside the cells:\n{}\n{}",
            sa.frame, sb.frame
        ));
    }
    if sa.rows != sb.rows {
        let first = sa.rows.iter().zip(&sb.rows).find(|(x, y)| x != y);
        out.push(format!(
            "rows: {} vs {}, first difference {first:?}",
            sa.rows.len(),
            sb.rows.len()
        ));
    }
    let header: BTreeMap<String, String> = sa
        .cells
        .iter()
        .filter(|(r, _)| r[column_of(r).len()..] == *"1")
        .filter_map(|(r, (_, v))| match v {
            CellValue::Text(t) => Some((column_of(r), t.clone())),
            _ => None,
        })
        .collect();
    let skipped: BTreeSet<String> = header
        .iter()
        .filter(|(_, name)| skip.contains(&name.as_str()))
        .map(|(c, _)| c.clone())
        .collect();
    let refs: BTreeSet<&String> = sa.cells.keys().chain(sb.cells.keys()).collect();
    let mut cells = 0;
    for r in refs {
        let blank = (String::new(), CellValue::Blank);
        let (x, y) = (
            sa.cells.get(r).unwrap_or(&blank),
            sb.cells.get(r).unwrap_or(&blank),
        );
        let same_value = match (&x.1, &y.1) {
            (CellValue::Number(p), CellValue::Number(q)) => close(*p, *q, 1e-12),
            (p, q) => p == q,
        };
        if x.0 != y.0 || (!same_value && !skipped.contains(&column_of(r))) {
            cells += 1;
            if cells <= 5 {
                out.push(format!("cell {r}: {x:?} != {y:?}"));
            }
        }
    }
    if cells > 5 {
        out.push(format!("... {cells} cells differ"));
    }
    out
}

// ---------------------------------------------------------------------------------------------
// The report

fn base64(text: &str) -> Vec<u8> {
    let value = |c: u8| match c {
        b'A'..=b'Z' => c - b'A',
        b'a'..=b'z' => c - b'a' + 26,
        b'0'..=b'9' => c - b'0' + 52,
        b'+' => 62,
        _ => 63,
    };
    let bytes: Vec<u8> = text.bytes().filter(|&c| c != b'=').collect();
    let mut out = Vec::with_capacity(bytes.len() * 3 / 4);
    for chunk in bytes.chunks(4) {
        let n = chunk
            .iter()
            .enumerate()
            .fold(0u32, |n, (i, &c)| n | (u32::from(value(c)) << (18 - 6 * i)));
        out.extend_from_slice(&n.to_be_bytes()[1..chunk.len()]);
    }
    out
}

/// Removes the time stamp of a 0.7.0 file name (`_20261216_151109`).
fn unstamp(name: &str) -> String {
    let b = name.as_bytes();
    let mut out = String::new();
    let mut i = 0;
    while i < name.len() {
        let stamp = i + 16 <= b.len()
            && b[i] == b'_'
            && b[i + 1..i + 9].iter().all(u8::is_ascii_digit)
            && b[i + 9] == b'_'
            && b[i + 10..i + 16].iter().all(u8::is_ascii_digit);
        if stamp {
            i += 16;
        } else {
            out.push(b[i] as char);
            i += 1;
        }
    }
    out
}

fn unstamp_value(v: &Value) -> Value {
    match v {
        Value::String(s) => Value::String(unstamp(s)),
        Value::Array(a) => Value::Array(a.iter().map(unstamp_value).collect()),
        v => v.clone(),
    }
}

/// Where `ours` differs from `theirs` (numbers to `rel`), as JSON paths.
fn json_differences(path: &str, theirs: &Value, ours: &Value, rel: f64, out: &mut Vec<String>) {
    match (theirs, ours) {
        (Value::Number(a), Value::Number(b)) => {
            if !close(a.as_f64().unwrap(), b.as_f64().unwrap(), rel) {
                out.push(format!("{path}: {a} != {b}"));
            }
        }
        (Value::Object(a), Value::Object(b)) => {
            let keys: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
            for k in keys {
                let (x, y) = (
                    a.get(k).unwrap_or(&Value::Null),
                    b.get(k).unwrap_or(&Value::Null),
                );
                json_differences(&format!("{path}.{k}"), x, y, rel, out);
            }
        }
        (Value::Array(a), Value::Array(b)) if a.len() == b.len() => {
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                json_differences(&format!("{path}[{i}]"), x, y, rel, out);
            }
        }
        (a, b) if a != b => out.push(format!("{path}: {} != {}", short(a), short(b))),
        _ => {}
    }
}

fn short(v: &Value) -> String {
    let s = v.to_string();
    if s.len() > 300 {
        format!("{}...", &s[..300])
    } else {
        s
    }
}

/// The data block of a report and the page around it.
fn report_parts(html: &str) -> (String, Value) {
    let open = "<script type=\"application/json\" id=\"report-data\">";
    let start = html.find(open).unwrap() + open.len();
    let end = start + html[start..].find("</script>").unwrap();
    let page = format!("{}$payload{}", &html[..start], &html[end..]);
    (page, serde_json::from_str(&html[start..end]).unwrap())
}

// ---------------------------------------------------------------------------------------------

fn check_case(case: &str, work: &Path, problems: &mut Vec<String>) {
    let dir = golden(case);
    let meta = read_json(&dir.join("meta.json"));
    let out = work.join("out").join(case);
    let protocol = here()
        .join("tests/report_corpus")
        .join(format!("{case}.yaml"));
    let mut command = Command::new(env!("CARGO_BIN_EXE_uprobe-upl"));
    command
        .current_dir(work)
        .arg("run")
        .arg(&protocol)
        .arg("-g")
        .arg(work.join("genomes.yaml"));
    command.arg("-o").arg(&out);
    for a in meta["args"].as_array().unwrap() {
        command.arg(a.as_str().unwrap());
    }
    let ran = command.output().unwrap();
    let mut fail = |what: String| problems.push(format!("{case}: {what}"));
    let code = ran.status.code().unwrap_or(-1);
    if i64::from(code) != meta["exit_code"].as_i64().unwrap() {
        fail(format!(
            "exit {code}, 0.7.0 {}\n{}",
            meta["exit_code"],
            String::from_utf8_lossy(&ran.stderr)
        ));
        return;
    }
    // The files: as 0.7.0 names them without the time stamp, and the lock file.
    let theirs: BTreeSet<String> = meta["files"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| f.as_str().unwrap().replace("_TIME", ""))
        .collect();
    let mut ours: BTreeSet<String> = std::fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    ours.remove(&format!("{case}.lock.json"));
    if theirs != ours {
        fail(format!("files {ours:?}, 0.7.0 {theirs:?}"));
    }
    let skip = |which: &str| -> &[&str] {
        UNCOMPARED
            .iter()
            .find(|(c, w, _)| *c == case && *w == which)
            .map_or(&[], |(_, _, s)| s)
    };
    let mut workbooks = BTreeMap::new();
    for (which, file) in [
        ("final", format!("{case}.xlsx")),
        ("raw", format!("{case}_raw.xlsx")),
    ] {
        if let Ok(theirs) = std::fs::read(dir.join(format!("{which}.xlsx"))) {
            // A missing file is reported with the files above.
            if let Ok(ours) = std::fs::read(out.join(&file)) {
                for d in workbook_differences(&theirs, &ours, skip(which)) {
                    fail(format!("{file}: {d}"));
                }
            }
            workbooks.insert(which, theirs);
        } else if let Ok(theirs) = std::fs::read(dir.join(format!("embedded_{which}.xlsx"))) {
            workbooks.insert(which, theirs);
        }
    }
    // The report.
    let html = std::fs::read_to_string(out.join(format!("{case}_report.html"))).unwrap();
    let (page, mut data) = report_parts(&html);
    if page != std::fs::read_to_string(dir.join("page.html")).unwrap() {
        fail("the page around the data block differs".into());
    }
    let mut expected = read_json(&dir.join("report.json"));
    for (key, which) in [("xlsxData", "final"), ("rawXlsxData", "raw")] {
        if let Some(text) = data[key].as_str() {
            match workbooks.get(which) {
                Some(theirs) => {
                    for d in workbook_differences(theirs, &base64(text), skip(which)) {
                        fail(format!("{key}: {d}"));
                    }
                }
                None => fail(format!(
                    "{key} embedded, no {which} workbook to compare with"
                )),
            }
            data[key] = Value::Bool(true);
        }
    }
    for key in ["csvFilename", "xlsxFilename", "rawFiles"] {
        expected[key] = unstamp_value(&expected[key]);
    }
    let (Value::Object(theirs), Value::Object(ours)) = (&expected, &mut data) else {
        panic!()
    };
    ours.remove("generated");
    let order: Vec<&String> = theirs.keys().collect();
    if order != ours.keys().collect::<Vec<_>>() {
        fail(format!(
            "data keys {:?}, 0.7.0 {order:?}",
            ours.keys().collect::<Vec<_>>()
        ));
    }
    let mut differences = Vec::new();
    for (key, value) in theirs {
        if key != "protocol" {
            json_differences(
                key,
                value,
                ours.get(key).unwrap_or(&Value::Null),
                1e-9,
                &mut differences,
            );
        }
    }
    // summary.json
    let summary_theirs = read_json(&dir.join("summary.json"));
    let summary_ours = read_json(&out.join("summary.json"));
    let mut files = summary_theirs["output_files"].clone();
    for v in files.as_object_mut().unwrap().values_mut() {
        *v = unstamp_value(v);
    }
    let mut our_files = summary_ours["output_files"].clone();
    our_files.as_object_mut().unwrap().remove("lock");
    json_differences("output_files", &files, &our_files, 0.0, &mut differences);
    json_differences(
        "flags",
        &unstamp_value_deep(&summary_theirs["flags"]),
        &summary_ours["flags"],
        0.0,
        &mut differences,
    );
    json_differences(
        "optimizer.homogeneity",
        &summary_theirs["optimizer"]["homogeneity"],
        &summary_ours["optimizer"]["homogeneity"],
        1e-9,
        &mut differences,
    );
    let n = differences.len();
    for d in differences.into_iter().take(8) {
        fail(d);
    }
    if n > 8 {
        fail(format!("... {n} differences"));
    }
}

fn unstamp_value_deep(v: &Value) -> Value {
    match v {
        Value::Object(o) => Value::Object(
            o.iter()
                .map(|(k, v)| (k.clone(), unstamp_value_deep(v)))
                .collect(),
        ),
        v => unstamp_value(v),
    }
}

#[test]
fn reports_match_uprobe_0_7_0() {
    let work = scratch();
    let tools = ["bowtie", "bowtie2", "jellyfish"]
        .iter()
        .all(|p| find_program(p));
    let mut problems = Vec::new();
    let mut ran = 0;
    let mut cases: Vec<String> = std::fs::read_dir(here().join("tests/report_golden"))
        .unwrap()
        .filter_map(|e| {
            let e = e.unwrap();
            e.path()
                .is_dir()
                .then(|| e.file_name().to_string_lossy().into_owned())
        })
        .collect();
    cases.sort();
    for case in &cases {
        let text = std::fs::read_to_string(
            here()
                .join("tests/report_corpus")
                .join(format!("{case}.yaml")),
        )
        .unwrap();
        if text.lines().any(|l| l == "genome: offt") && !tools {
            eprintln!("\nSKIPPED: report case {case}: bowtie, bowtie2 or jellyfish not found in UPL_TOOLS_DIR or PATH.\n");
            continue;
        }
        check_case(case, &work, &mut problems);
        ran += 1;
    }
    let _ = std::fs::remove_dir_all(&work);
    assert!(ran >= 9, "only {ran} report cases ran");
    assert!(
        problems.is_empty(),
        "{} difference(s) from U-Probe 0.7.0:\n{}",
        problems.len(),
        problems.join("\n")
    );
}
