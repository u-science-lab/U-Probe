//! An ordered JSON value written as Python's `json.dumps` writes it. The report holds the
//! protocol and per-target objects whose order the page shows (`serde_json::Map` sorts its
//! keys), and its numbers must print as Python prints them.

use upl_exec::uprobe::python_float;

#[derive(Debug, Clone, PartialEq)]
pub enum J {
    Null,
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn obj() -> J {
        J::Obj(Vec::new())
    }

    /// Appends (or replaces) `key` of an object.
    pub fn set(&mut self, key: &str, value: J) {
        if let J::Obj(entries) = self {
            match entries.iter_mut().find(|(k, _)| k == key) {
                Some(entry) => entry.1 = value,
                None => entries.push((key.to_string(), value)),
            }
        }
    }

    pub fn get(&self, key: &str) -> Option<&J> {
        match self {
            J::Obj(entries) => entries.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    /// `get` through a path of keys.
    pub fn at(&self, path: &[&str]) -> Option<&J> {
        path.iter().try_fold(self, |node, key| node.get(key))
    }

    pub fn entries(&self) -> &[(String, J)] {
        match self {
            J::Obj(entries) => entries,
            _ => &[],
        }
    }

    pub fn keys(&self) -> Vec<&str> {
        self.entries().iter().map(|(k, _)| k.as_str()).collect()
    }

    pub fn items(&self) -> &[J] {
        match self {
            J::Arr(items) => items,
            _ => &[],
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            J::Str(s) => Some(s),
            _ => None,
        }
    }

    /// A number (not a boolean), as Python's `isinstance(x, (int, float))` without `bool`.
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            J::Int(i) => Some(*i as f64),
            J::Float(f) => Some(*f),
            _ => None,
        }
    }

    pub fn is_obj(&self) -> bool {
        matches!(self, J::Obj(_))
    }

    /// Python truthiness.
    pub fn truthy(&self) -> bool {
        match self {
            J::Null => false,
            J::Bool(b) => *b,
            J::Int(i) => *i != 0,
            J::Float(f) => *f != 0.0,
            J::Str(s) => !s.is_empty(),
            J::Arr(a) => !a.is_empty(),
            J::Obj(o) => !o.is_empty(),
        }
    }

    /// Python `str(value)` of a scalar (`None` for null).
    pub fn py_str(&self) -> String {
        match self {
            J::Null => "None".into(),
            J::Bool(true) => "True".into(),
            J::Bool(false) => "False".into(),
            J::Int(i) => i.to_string(),
            J::Float(f) => python_float(*f),
            J::Str(s) => s.clone(),
            other => other.dumps(),
        }
    }

    /// From a `serde_json` value (object keys in its order, which is sorted).
    pub fn from_serde(v: &serde_json::Value) -> J {
        match v {
            serde_json::Value::Null => J::Null,
            serde_json::Value::Bool(b) => J::Bool(*b),
            serde_json::Value::Number(n) => match n.as_i64() {
                Some(i) => J::Int(i),
                None => J::Float(n.as_f64().unwrap_or(f64::NAN)),
            },
            serde_json::Value::String(s) => J::Str(s.clone()),
            serde_json::Value::Array(a) => J::Arr(a.iter().map(J::from_serde).collect()),
            serde_json::Value::Object(o) => J::Obj(
                o.iter()
                    .map(|(k, v)| (k.clone(), J::from_serde(v)))
                    .collect(),
            ),
        }
    }

    /// From a YAML tree as `yaml.safe_load` gives it, keys in file order.
    pub fn from_yaml(node: &upl_migrate::yaml::Node) -> J {
        use upl_migrate::yaml::Val;
        match &node.val {
            Val::Null => J::Null,
            Val::Bool(b) => J::Bool(*b),
            Val::Int(i) => J::Int(*i),
            Val::Float(f) => J::Float(*f),
            Val::Str(s) => J::Str(s.clone()),
            Val::Seq(items) => J::Arr(items.iter().map(J::from_yaml).collect()),
            Val::Map(entries) => {
                let mut out = J::obj();
                for (k, v) in entries {
                    out.set(&k.key_text(), J::from_yaml(v));
                }
                out
            }
        }
    }

    /// `json.dumps(value, ensure_ascii=True, allow_nan=False)`; a non-finite float is `null`.
    pub fn dumps(&self) -> String {
        let mut out = String::new();
        self.write(&mut out);
        out
    }

    fn write(&self, out: &mut String) {
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Int(i) => out.push_str(&i.to_string()),
            J::Float(f) if f.is_finite() => out.push_str(&python_float(*f)),
            J::Float(_) => out.push_str("null"),
            J::Str(s) => write_str(s, out),
            J::Arr(items) => {
                out.push('[');
                for (i, item) in items.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    item.write(out);
                }
                out.push(']');
            }
            J::Obj(entries) => {
                out.push('{');
                for (i, (k, v)) in entries.iter().enumerate() {
                    if i > 0 {
                        out.push_str(", ");
                    }
                    write_str(k, out);
                    out.push_str(": ");
                    v.write(out);
                }
                out.push('}');
            }
        }
    }
}

fn write_str(s: &str, out: &mut String) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{8}' => out.push_str("\\b"),
            '\u{c}' => out.push_str("\\f"),
            c if (c as u32) < 0x20 || (c as u32) > 0x7e => {
                let mut units = [0u16; 2];
                for unit in c.encode_utf16(&mut units) {
                    out.push_str(&format!("\\u{unit:04x}"));
                }
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

impl From<&str> for J {
    fn from(s: &str) -> J {
        J::Str(s.to_string())
    }
}

impl From<String> for J {
    fn from(s: String) -> J {
        J::Str(s)
    }
}

impl From<Option<usize>> for J {
    fn from(v: Option<usize>) -> J {
        v.map_or(J::Null, |n| J::Int(n as i64))
    }
}

impl From<usize> for J {
    fn from(n: usize) -> J {
        J::Int(n as i64)
    }
}

impl From<bool> for J {
    fn from(b: bool) -> J {
        J::Bool(b)
    }
}

#[cfg(test)]
mod tests {
    use super::J;

    #[test]
    fn dumps_as_python() {
        let mut o = J::obj();
        o.set("a", J::Float(0.5));
        o.set("b", J::Arr(vec![J::Int(1), J::Null, "°C <x>".into()]));
        o.set("c", J::Float(63.0));
        assert_eq!(
            o.dumps(),
            r#"{"a": 0.5, "b": [1, null, "\u00b0C <x>"], "c": 63.0}"#
        );
        assert_eq!(J::Str("\u{1F600}".into()).dumps(), r#""\ud83d\ude00""#);
    }
}
