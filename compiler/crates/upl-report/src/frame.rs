//! A result table with typed cells, as the pandas DataFrame U-Probe 0.7.0 writes its
//! workbooks and report from: the TSV of the run read back with the type of each column.

/// One cell.
#[derive(Debug, Clone, PartialEq)]
pub enum Cell {
    /// pandas `NaN` / `None`.
    Null,
    Str(String),
    Int(i64),
    Float(f64),
    Bool(bool),
}

/// The pandas dtype family of a column.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    /// `object` holding strings (or a mixture).
    Text,
    /// `int64`.
    Int,
    /// `float64` (also a column of whole numbers with undefined cells, or none at all).
    Float,
    /// `bool`.
    Bool,
    /// `object` holding lists (a `mapped_sites` column), written as JSON text.
    List,
}

impl Kind {
    /// `pd.api.types.is_numeric_dtype`.
    pub fn is_numeric(self) -> bool {
        matches!(self, Kind::Int | Kind::Float | Kind::Bool)
    }
}

/// How a column of a TSV is read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Hint {
    /// By its cells, as `pd.read_csv` infers a dtype; an empty cell is undefined.
    Infer,
    /// Strings, whatever they look like; an empty cell is the empty string.
    Text,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Frame {
    pub columns: Vec<String>,
    pub kinds: Vec<Kind>,
    pub rows: Vec<Vec<Cell>>,
}

fn is_int(s: &str) -> bool {
    let digits = s.strip_prefix('-').unwrap_or(s);
    !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) && digits.len() < 19
}

fn is_float(s: &str) -> bool {
    s.bytes()
        .any(|b| b.is_ascii_digit() || b == b'i' || b == b'n')
        && s.parse::<f64>().is_ok()
}

impl Frame {
    /// Reads a TSV (header line, then one line per row; no quoting) as U-Probe writes it.
    pub fn from_tsv(text: &str, hint: impl Fn(&str) -> Hint) -> Frame {
        Frame::from_delimited(text, '\t', hint)
    }

    /// Reads a table with `separator` (`,` for a CSV without quoted fields).
    pub fn from_delimited(text: &str, separator: char, hint: impl Fn(&str) -> Hint) -> Frame {
        let mut lines = text.lines();
        let Some(header) = lines.next() else {
            return Frame::default();
        };
        let columns: Vec<String> = header.split(separator).map(str::to_string).collect();
        let texts: Vec<Vec<&str>> = lines
            .filter(|l| !l.is_empty())
            .map(|l| l.split(separator).collect())
            .collect();
        fn cell<'t>(row: &[&'t str], c: usize) -> &'t str {
            row.get(c).copied().unwrap_or("")
        }
        let mut kinds = Vec::with_capacity(columns.len());
        for (c, name) in columns.iter().enumerate() {
            let values: Vec<&str> = texts
                .iter()
                .map(|r| cell(r, c))
                .filter(|v| !v.is_empty())
                .collect();
            let has_empty = texts.iter().any(|r| cell(r, c).is_empty());
            let kind = if hint(name) == Hint::Text {
                Kind::Text
            } else if values.is_empty() {
                Kind::Float
            } else if values.iter().all(|v| *v == "True" || *v == "False") {
                if has_empty {
                    Kind::Text
                } else {
                    Kind::Bool
                }
            } else if values.iter().all(|v| is_int(v)) && !has_empty {
                Kind::Int
            } else if values.iter().all(|v| is_float(v)) {
                Kind::Float
            } else if values.iter().all(|v| {
                v.starts_with('[') && serde_json::from_str::<Vec<serde_json::Value>>(v).is_ok()
            }) {
                // A column of site lists (`oligo_sites`), JSON text in the table.
                Kind::List
            } else {
                Kind::Text
            };
            kinds.push(kind);
        }
        // Booleans with undefined cells: an `object` column of `True`, `False` and `NaN`.
        let booleans: Vec<bool> = (0..columns.len())
            .map(|c| {
                kinds[c] == Kind::Text
                    && hint(&columns[c]) == Hint::Infer
                    && texts
                        .iter()
                        .all(|r| matches!(cell(r, c), "" | "True" | "False"))
            })
            .collect();
        let empty_text: Vec<bool> = columns.iter().map(|n| hint(n) == Hint::Text).collect();
        let rows = texts
            .iter()
            .map(|r| {
                (0..columns.len())
                    .map(|c| match (kinds[c], cell(r, c)) {
                        (Kind::Text, "") if empty_text[c] => Cell::Str(String::new()),
                        (_, "") => Cell::Null,
                        (Kind::Int, v) => Cell::Int(v.parse().unwrap_or_default()),
                        (Kind::Float, v) => Cell::Float(v.parse().unwrap_or(f64::NAN)),
                        (Kind::Bool, v) => Cell::Bool(v == "True"),
                        (Kind::Text, v) if booleans[c] => Cell::Bool(v == "True"),
                        (Kind::Text | Kind::List, v) => Cell::Str(v.to_string()),
                    })
                    .collect()
            })
            .collect();
        Frame {
            columns,
            kinds,
            rows,
        }
    }

    pub fn col(&self, name: &str) -> Option<usize> {
        self.columns.iter().position(|c| c == name)
    }

    pub fn len(&self) -> usize {
        self.rows.len()
    }

    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// The same columns without rows (`df.iloc[:0]`).
    pub fn header_only(&self) -> Frame {
        Frame {
            columns: self.columns.clone(),
            kinds: self.kinds.clone(),
            rows: Vec::new(),
        }
    }

    /// The first `n` rows (`df.head(n)`).
    pub fn head(&self, n: usize) -> Frame {
        Frame {
            columns: self.columns.clone(),
            kinds: self.kinds.clone(),
            rows: self.rows.iter().take(n).cloned().collect(),
        }
    }

    /// The columns `names` (existing ones), in that order.
    pub fn select(&self, names: &[String]) -> Frame {
        let idx: Vec<usize> = names.iter().filter_map(|n| self.col(n)).collect();
        Frame {
            columns: idx.iter().map(|i| self.columns[*i].clone()).collect(),
            kinds: idx.iter().map(|i| self.kinds[*i]).collect(),
            rows: self
                .rows
                .iter()
                .map(|r| idx.iter().map(|i| r[*i].clone()).collect())
                .collect(),
        }
    }

    /// The finite numbers of a column (`pd.to_numeric(...).dropna()` without infinities).
    pub fn numbers(&self, c: usize) -> Vec<f64> {
        self.rows
            .iter()
            .filter_map(|r| match &r[c] {
                Cell::Int(i) => Some(*i as f64),
                Cell::Float(f) if f.is_finite() => Some(*f),
                Cell::Bool(b) => Some(f64::from(u8::from(*b))),
                _ => None,
            })
            .collect()
    }

    /// The text of a cell as `astype(str)` gives it for a target column.
    pub fn text(&self, row: usize, c: usize) -> String {
        match &self.rows[row][c] {
            Cell::Null => "nan".into(),
            Cell::Str(s) => s.clone(),
            Cell::Int(i) => i.to_string(),
            Cell::Float(f) => upl_exec::uprobe::python_float(*f),
            Cell::Bool(b) => if *b { "True" } else { "False" }.into(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn columns_get_the_dtype_pandas_gives_them() {
        let tsv = "a\tb\tc\td\te\tf\n1\t1.0\tx\tTrue\t\t\n2\t\ty\tFalse\t\t\n";
        let f = Frame::from_tsv(tsv, |n| if n == "f" { Hint::Text } else { Hint::Infer });
        assert_eq!(
            f.kinds,
            vec![
                Kind::Int,
                Kind::Float,
                Kind::Text,
                Kind::Bool,
                Kind::Float,
                Kind::Text
            ]
        );
        assert_eq!(f.rows[1][1], Cell::Null);
        assert_eq!(f.rows[0][5], Cell::Str(String::new()));
    }
}
