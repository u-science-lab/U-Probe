//! A small YAML tree with line numbers, built from the events of `saphyr-parser`.
//!
//! Plain scalars are resolved the way PyYAML's `safe_load` resolves them (YAML 1.1: `yes`/`no`/
//! `on`/`off` are booleans, `1e-5` is a string, `0x10` and `1_000` are integers), because the
//! 0.7.0 semantics are those of the values Python saw. The source text of every scalar is kept
//! (`raw`) so that numbers can be written out as the author wrote them.

use saphyr_parser::{Event, Parser, ScalarStyle};
use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq)]
pub enum Val {
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
    Seq(Vec<Node>),
    Map(Vec<(Node, Node)>),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub val: Val,
    /// 1-based line of the first character of the node.
    pub line: usize,
    /// The scalar's text (empty for collections).
    pub raw: String,
}

/// A YAML syntax error: line and message.
#[derive(Debug, Clone)]
pub struct YamlError {
    pub line: usize,
    pub message: String,
}

impl Node {
    fn scalar(val: Val, line: usize, raw: &str) -> Node {
        Node {
            val,
            line,
            raw: raw.to_string(),
        }
    }

    pub fn is_null(&self) -> bool {
        matches!(self.val, Val::Null)
    }

    pub fn as_map(&self) -> Option<&[(Node, Node)]> {
        match &self.val {
            Val::Map(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_seq(&self) -> Option<&[Node]> {
        match &self.val {
            Val::Seq(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match &self.val {
            Val::Str(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_int(&self) -> Option<i64> {
        match self.val {
            Val::Int(i) => Some(i),
            _ => None,
        }
    }

    pub fn as_bool(&self) -> Option<bool> {
        match self.val {
            Val::Bool(b) => Some(b),
            _ => None,
        }
    }

    /// An int or float (not a bool), as Python's `isinstance(x, (int, float))`.
    pub fn as_number(&self) -> Option<f64> {
        match self.val {
            Val::Int(i) => Some(i as f64),
            Val::Float(f) => Some(f),
            _ => None,
        }
    }

    /// A number, or a string that Python's `float()` accepts (`density_thresh: 1e-5`).
    pub fn as_floatish(&self) -> Option<f64> {
        self.as_number()
            .or_else(|| self.as_str().and_then(|s| s.trim().parse::<f64>().ok()))
    }

    /// The text of a number as the author wrote it (`0.40`), falling back to a printed value.
    pub fn number_text(&self) -> String {
        let raw = self.raw.trim().trim_start_matches('+').replace('_', "");
        let plain = !raw.is_empty()
            && raw
                .trim_start_matches('-')
                .chars()
                .all(|c| c.is_ascii_digit() || c == '.')
            && raw.chars().filter(|c| *c == '.').count() <= 1
            && !raw.ends_with('.')
            && !raw.trim_start_matches('-').starts_with('.');
        if plain {
            return raw;
        }
        match self.val {
            Val::Int(i) => i.to_string(),
            Val::Float(f) => fmt_float(f),
            _ => match self.as_floatish() {
                Some(f) => fmt_float(f),
                None => raw,
            },
        }
    }

    /// The key text of a scalar (what `str(key)` gives in Python, near enough).
    pub fn key_text(&self) -> String {
        match &self.val {
            Val::Str(s) => s.clone(),
            Val::Null => String::new(),
            _ => self.raw.clone(),
        }
    }

    /// The last entry with this key (PyYAML keeps the last duplicate).
    pub fn get(&self, key: &str) -> Option<&Node> {
        self.as_map()?
            .iter()
            .rev()
            .find(|(k, _)| k.key_text() == key)
            .map(|(_, v)| v)
    }

    /// The line of the key of an entry, else the node's own line.
    pub fn key_line(&self, key: &str) -> usize {
        self.as_map()
            .and_then(|m| m.iter().rev().find(|(k, _)| k.key_text() == key))
            .map_or(self.line, |(k, _)| k.line)
    }

    /// Entries with duplicates removed (last value, first position), as a Python dict.
    pub fn entries(&self) -> Vec<(String, &Node, &Node)> {
        let mut out: Vec<(String, &Node, &Node)> = Vec::new();
        for (k, v) in self.as_map().unwrap_or(&[]) {
            let text = k.key_text();
            match out.iter_mut().find(|(t, _, _)| *t == text) {
                Some(slot) => slot.2 = v,
                None => out.push((text, k, v)),
            }
        }
        out
    }

    /// Python truthiness.
    pub fn truthy(&self) -> bool {
        match &self.val {
            Val::Null => false,
            Val::Bool(b) => *b,
            Val::Int(i) => *i != 0,
            Val::Float(f) => *f != 0.0,
            Val::Str(s) => !s.is_empty(),
            Val::Seq(s) => !s.is_empty(),
            Val::Map(m) => !m.is_empty(),
        }
    }
}

/// A float without a trailing `.0` noise: `0.5`, `30`, `1e-5`.
pub fn fmt_float(f: f64) -> String {
    if f.fract() == 0.0 && f.abs() < 1e15 {
        return format!("{}", f as i64);
    }
    let s = format!("{f}");
    if s.len() > 12 && f.abs() < 1e-4 {
        format!("{f:e}")
    } else {
        s
    }
}

fn resolve_plain(text: &str) -> Val {
    match text {
        "" | "~" | "null" | "Null" | "NULL" => return Val::Null,
        "yes" | "Yes" | "YES" | "true" | "True" | "TRUE" | "on" | "On" | "ON" => {
            return Val::Bool(true)
        }
        "no" | "No" | "NO" | "false" | "False" | "FALSE" | "off" | "Off" | "OFF" => {
            return Val::Bool(false)
        }
        _ => {}
    }
    let (negative, body) = match text.as_bytes()[0] {
        b'-' => (true, &text[1..]),
        b'+' => (false, &text[1..]),
        _ => (false, text),
    };
    let sign = if negative { -1 } else { 1 };
    if body.is_empty() {
        return Val::Str(text.to_string());
    }
    let digits = body.replace('_', "");
    // Integers: decimal, 0x hex, 0o / leading-zero octal, 0b binary.
    if !digits.is_empty() && body.as_bytes()[0].is_ascii_digit() {
        let int = if let Some(hex) = digits.strip_prefix("0x") {
            i64::from_str_radix(hex, 16).ok()
        } else if let Some(bin) = digits.strip_prefix("0b") {
            i64::from_str_radix(bin, 2).ok()
        } else if digits.len() > 1
            && digits.starts_with('0')
            && digits.chars().all(|c| c.is_ascii_digit())
        {
            i64::from_str_radix(&digits, 8).ok()
        } else if digits.chars().all(|c| c.is_ascii_digit()) {
            digits.parse::<i64>().ok()
        } else {
            None
        };
        if let Some(i) = int {
            return Val::Int(sign * i);
        }
    }
    match body {
        ".inf" | ".Inf" | ".INF" => return Val::Float(f64::INFINITY * sign as f64),
        ".nan" | ".NaN" | ".NAN" => return Val::Float(f64::NAN),
        _ => {}
    }
    // PyYAML floats need a dot; an exponent needs a sign (`1e5` and `1.5e3` are strings).
    if is_pyyaml_float(&digits) {
        if let Ok(f) = digits.parse::<f64>() {
            return Val::Float(f * sign as f64);
        }
    }
    Val::Str(text.to_string())
}

fn is_pyyaml_float(s: &str) -> bool {
    let (mantissa, exponent) = match s.find(['e', 'E']) {
        Some(i) => (&s[..i], Some(&s[i + 1..])),
        None => (s, None),
    };
    let Some(dot) = mantissa.find('.') else {
        return false;
    };
    let (int, frac) = (&mantissa[..dot], &mantissa[dot + 1..]);
    if !int.chars().all(|c| c.is_ascii_digit()) || !frac.chars().all(|c| c.is_ascii_digit()) {
        return false;
    }
    if int.is_empty() && frac.is_empty() {
        return false;
    }
    match exponent {
        None => true,
        Some(e) => {
            let mut chars = e.chars();
            matches!(chars.next(), Some('+' | '-'))
                && e.len() > 1
                && chars.all(|c| c.is_ascii_digit())
        }
    }
}

enum Frame {
    Seq(Vec<Node>, usize, usize),
    Map(Vec<(Node, Node)>, Option<Node>, usize, usize),
}

/// Parses the first document of a YAML text.
pub fn parse(text: &str) -> Result<Node, YamlError> {
    let mut stack: Vec<Frame> = Vec::new();
    let mut anchors: HashMap<usize, Node> = HashMap::new();
    let mut root: Option<Node> = None;
    let mut documents = 0;
    for item in Parser::new_from_str(text) {
        let (event, span) = item.map_err(|e| YamlError {
            line: e.marker().line(),
            message: e.info().to_string(),
        })?;
        let line = span.start.line();
        let done: Option<(Node, usize)> = match event {
            Event::DocumentStart(_) => {
                documents += 1;
                None
            }
            Event::Scalar(value, style, anchor, tag) => {
                if documents > 1 {
                    continue;
                }
                let tagged_str = tag.as_ref().is_some_and(|t| t.suffix == "str");
                let val = if matches!(style, ScalarStyle::Plain) && !tagged_str {
                    resolve_plain(&value)
                } else {
                    Val::Str(value.to_string())
                };
                Some((Node::scalar(val, line, &value), anchor))
            }
            Event::Alias(id) => {
                let node = anchors.get(&id).cloned().ok_or(YamlError {
                    line,
                    message: "unknown alias".to_string(),
                })?;
                Some((Node { line, ..node }, 0))
            }
            Event::SequenceStart(anchor, _) => {
                stack.push(Frame::Seq(Vec::new(), line, anchor));
                None
            }
            Event::MappingStart(anchor, _) => {
                stack.push(Frame::Map(Vec::new(), None, line, anchor));
                None
            }
            Event::SequenceEnd => match stack.pop() {
                Some(Frame::Seq(items, line, anchor)) => Some((
                    Node {
                        val: Val::Seq(items),
                        line,
                        raw: String::new(),
                    },
                    anchor,
                )),
                _ => None,
            },
            Event::MappingEnd => match stack.pop() {
                Some(Frame::Map(items, _, line, anchor)) => Some((
                    Node {
                        val: Val::Map(merge_keys(items)),
                        line,
                        raw: String::new(),
                    },
                    anchor,
                )),
                _ => None,
            },
            _ => None,
        };
        let Some((node, anchor)) = done else { continue };
        if documents > 1 {
            continue;
        }
        if anchor != 0 {
            anchors.insert(anchor, node.clone());
        }
        match stack.last_mut() {
            Some(Frame::Seq(items, _, _)) => items.push(node),
            Some(Frame::Map(items, key, _, _)) => match key.take() {
                Some(k) => items.push((k, node)),
                None => *key = Some(node),
            },
            None => {
                if root.is_none() {
                    root = Some(node);
                }
            }
        }
    }
    Ok(root.unwrap_or(Node {
        val: Val::Null,
        line: 1,
        raw: String::new(),
    }))
}

/// YAML merge keys (`<<: *base`): the merged entries come first, explicit keys override.
fn merge_keys(items: Vec<(Node, Node)>) -> Vec<(Node, Node)> {
    if !items.iter().any(|(k, _)| k.raw == "<<") {
        return items;
    }
    let mut merged: Vec<(Node, Node)> = Vec::new();
    let mut own: Vec<(Node, Node)> = Vec::new();
    for (k, v) in items {
        if k.raw == "<<" {
            match v.val {
                Val::Map(m) => merged.extend(m),
                Val::Seq(maps) => {
                    for m in maps {
                        if let Val::Map(m) = m.val {
                            merged.extend(m);
                        }
                    }
                }
                _ => {}
            }
        } else {
            own.push((k, v));
        }
    }
    merged.retain(|(k, _)| !own.iter().any(|(o, _)| o.key_text() == k.key_text()));
    merged.extend(own);
    merged
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scalars_resolve_as_pyyaml() {
        let n =
            parse("a: 1e-5\nb: 0.40\nc: yes\nd: 1_000\ne: '12'\nf: ~\ng: -3\nh: 1.0e+3\n").unwrap();
        assert_eq!(n.get("a").unwrap().val, Val::Str("1e-5".into()));
        assert_eq!(n.get("b").unwrap().number_text(), "0.40");
        assert_eq!(n.get("c").unwrap().val, Val::Bool(true));
        assert_eq!(n.get("d").unwrap().val, Val::Int(1000));
        assert_eq!(n.get("e").unwrap().val, Val::Str("12".into()));
        assert!(n.get("f").unwrap().is_null());
        assert_eq!(n.get("g").unwrap().val, Val::Int(-3));
        assert_eq!(n.get("h").unwrap().val, Val::Float(1000.0));
        assert_eq!(n.get("a").unwrap().as_floatish(), Some(1e-5));
    }

    #[test]
    fn lines_and_duplicates() {
        let n = parse("x:\n  - a\n  - b: 1\ny: 1\ny: 2\n").unwrap();
        assert_eq!(n.key_line("y"), 5);
        assert_eq!(n.get("y").unwrap().as_int(), Some(2));
        assert_eq!(n.get("x").unwrap().as_seq().unwrap()[1].line, 3);
        assert_eq!(n.entries().len(), 2);
    }

    #[test]
    fn anchors_and_merge() {
        let n = parse("base: &b {k: 1, j: 2}\nuse:\n  <<: *b\n  j: 3\n").unwrap();
        let u = n.get("use").unwrap();
        assert_eq!(u.get("k").unwrap().as_int(), Some(1));
        assert_eq!(u.get("j").unwrap().as_int(), Some(3));
    }

    #[test]
    fn syntax_error_has_a_line() {
        let e = parse("a: [1, 2\nb: }\n").unwrap_err();
        assert!(e.line >= 1);
    }
}
