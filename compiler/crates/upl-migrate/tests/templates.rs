//! The nine bundled 0.7.0 templates migrate exactly, and the result means the same as the hand
//! translation in `compiler/examples/`: the `explain --json` of both are equal after removing
//! what does not change the design (provenance, comments, written/defaulted flags, the
//! description) and after resolving the free naming choices of a hand translation (the names
//! of tables, table rows, conditions and pattern measurements, the case of table columns, and
//! which parts are named instead of written inline).

use serde_json::{json, Map, Value};
use std::collections::BTreeMap;
use std::path::PathBuf;

const TEMPLATES: [&str; 9] = [
    "double_hyb_rca",
    "hcr_v3",
    "merfish",
    "mipseq",
    "oligopaint",
    "padlock_iss",
    "seqfish_plus",
    "smfish_stellaris",
    "starmap",
];

fn repo() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn read(rel: &str) -> String {
    let path = repo().join(rel);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn explain(src: &str, what: &str) -> Value {
    let analysis = upl_check::analyze(src);
    let errors: Vec<_> = analysis
        .diagnostics
        .iter()
        .filter(|d| d.is_error())
        .collect();
    assert!(errors.is_empty(), "{what}: {errors:?}");
    upl_check::explain::to_json(analysis.protocol.as_ref().expect("protocol"))
}

/// Applies `f` to every identifier outside string literals; `f` gets the identifier and
/// whether it follows a `.`.
fn map_idents(text: &str, f: &dyn Fn(&str, bool, Option<char>) -> String) -> String {
    let chars: Vec<char> = text.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c == '"' {
            let start = i;
            i += 1;
            while i < chars.len() && chars[i] != '"' {
                i += if chars[i] == '\\' { 2 } else { 1 };
            }
            i = (i + 1).min(chars.len());
            out.extend(&chars[start..i]);
        } else if c.is_ascii_alphabetic() || c == '_' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            let ident: String = chars[start..i].iter().collect();
            let after_dot =
                start > 0 && chars[start - 1] == '.' && (start < 2 || chars[start - 2] != '.');
            out.push_str(&f(&ident, after_dot, chars.get(i).copied()));
        } else {
            out.push(c);
            i += 1;
        }
    }
    out
}

struct Names {
    tables: Vec<String>,
    conditions: BTreeMap<String, String>,
    parts: BTreeMap<String, String>,
    matches: BTreeMap<String, String>,
}

impl Names {
    fn rename(&self, text: &str) -> String {
        // Tables to one name, columns to lower case; conditions and pattern measurements to
        // their content.
        let pass = map_idents(text, &|id, after_dot, _| {
            if after_dot {
                return id.to_string();
            }
            if self.tables.iter().any(|t| t == id) {
                return "TABLE".into();
            }
            if let Some(c) = self.conditions.get(id) {
                return c.clone();
            }
            if let Some(m) = self.matches.get(id) {
                return m.clone();
            }
            id.to_string()
        });
        let chars: Vec<char> = pass.chars().collect();
        let mut out = String::new();
        let mut i = 0;
        while i < chars.len() {
            if pass[pass.char_indices().nth(i).map(|(b, _)| b).unwrap_or(0)..].starts_with("TABLE.")
            {
                out.push_str("TABLE.");
                i += 6;
                while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                    out.push(chars[i].to_ascii_lowercase());
                    i += 1;
                }
            } else {
                out.push(chars[i]);
                i += 1;
            }
        }
        out
    }

    /// Writes every named part inline.
    fn inline(&self, text: &str) -> String {
        let mut current = text.to_string();
        for _ in 0..16 {
            let next = map_idents(
                &current,
                &|id, after_dot, following| match self.parts.get(id) {
                    Some(expr) if !after_dot => {
                        if expr.contains(" + ") && following == Some('[') {
                            format!("({expr})")
                        } else {
                            expr.clone()
                        }
                    }
                    _ => id.to_string(),
                },
            );
            if next == current {
                break;
            }
            current = next;
        }
        current
    }

    fn text(&self, v: &Value) -> Value {
        json!(self.inline(&self.rename(v.as_str().unwrap_or_default())))
    }

    fn args(&self, args: &Value) -> Value {
        Value::Array(
            args.as_array()
                .map(|a| a.iter().map(|x| json!({"name": x["name"], "value": self.text(&x["value"]), "type": x["type"]})).collect())
                .unwrap_or_default(),
        )
    }
}

fn normalize(v: &Value) -> Value {
    let decls = v["declarations"].as_array().unwrap();
    let of = |kind: &str| -> Vec<&Value> { decls.iter().filter(|d| d["kind"] == kind).collect() };
    let mut names = Names {
        tables: of("table")
            .iter()
            .map(|t| t["name"].as_str().unwrap().to_string())
            .collect(),
        conditions: BTreeMap::new(),
        parts: BTreeMap::new(),
        matches: BTreeMap::new(),
    };
    for c in of("conditions") {
        let content: Vec<String> = c["args"]
            .as_array()
            .unwrap()
            .iter()
            .map(|a| {
                format!(
                    "{}={}",
                    a["name"].as_str().unwrap(),
                    a["value"].as_str().unwrap()
                )
            })
            .collect();
        let key = format!(
            "COND_{}",
            content
                .join("_")
                .replace(|ch: char| !ch.is_ascii_alphanumeric(), "_")
        );
        names
            .conditions
            .insert(c["name"].as_str().unwrap().to_string(), key);
    }
    for m in of("measure") {
        if m["function"] == "matches" {
            let args: Vec<String> = m["args"]
                .as_array()
                .unwrap()
                .iter()
                .map(|a| a["value"].as_str().unwrap().to_string())
                .collect();
            let key = format!(
                "MATCHES_{}",
                args.join("_")
                    .replace(|ch: char| !ch.is_ascii_alphanumeric(), "_")
            );
            names
                .matches
                .insert(m["name"].as_str().unwrap().to_string(), key);
        }
    }
    // Parts in dependency order: explain lists declarations so, so one pass with inlining of
    // the earlier ones is enough; `inline` iterates anyway.
    for p in of("part") {
        let expr = names.rename(p["expr"].as_str().unwrap());
        names
            .parts
            .insert(p["name"].as_str().unwrap().to_string(), expr);
    }
    // Pattern measurements read parts too: finish their names after the parts are known.
    for (_, key) in names.matches.clone() {
        let _ = key;
    }

    // The table cells each target binds, by lower-case column.
    let mut targets = Vec::new();
    for t in v["targets"].as_array().unwrap() {
        let mut cells = Map::new();
        for b in t["bindings"].as_array().unwrap() {
            let table = of("table")
                .into_iter()
                .find(|d| d["name"] == b["table"])
                .unwrap();
            let row = table["rows"]
                .as_array()
                .unwrap()
                .iter()
                .find(|r| r["name"] == b["row"])
                .unwrap();
            for (col, cell) in table["columns"]
                .as_array()
                .unwrap()
                .iter()
                .zip(row["cells"].as_array().unwrap())
            {
                cells.insert(
                    col["name"].as_str().unwrap().to_lowercase(),
                    json!({"type": col["type"], "cell": cell}),
                );
            }
        }
        targets.push(json!({"kind": t["kind"], "name": t["name"], "sequence": t["sequence"], "cells": cells}));
    }
    let mut conditions: Vec<Value> = names.conditions.values().map(|c| json!(c)).collect();
    conditions.sort_by_key(|c| c.to_string());
    conditions.dedup();
    let site = of("site")[0];
    let mut oligos: Vec<Value> = of("oligo").iter().map(|o| json!({"name": o["name"], "expr": names.text(&o["expr"]), "length": o["length"], "index_dependent": o["index_dependent"]})).collect();
    oligos.sort_by_key(|o| o["name"].to_string());
    let mut measures: Vec<Value> = of("measure")
        .iter()
        .map(|m| {
            let name = names.rename(m["name"].as_str().unwrap());
            let mut args = names.args(&m["args"]);
            if m["function"] == "matches" {
                // The name of a pattern measurement is its content, with parts inline.
                args = names.args(&m["args"]);
                return json!({"name": names.inline(&name), "function": "matches", "args": args, "type": m["type"]});
            }
            json!({"name": name, "function": m["function"], "args": args, "type": m["type"]})
        })
        .collect();
    measures.sort_by_key(|m| m["name"].to_string());
    let mut requires: Vec<Value> = of("require")
        .iter()
        .map(|r| names.text(&r["condition"]))
        .collect();
    requires.sort_by_key(|r| r.to_string());
    let steps: Vec<Value> = of("select")
        .iter()
        .flat_map(|s| s["steps"].as_array().unwrap().iter())
        .map(|s| json!({"step": s["step"], "args": names.args(&s["args"])}))
        .collect();
    let simple = |kind: &str| -> Vec<Value> {
        of(kind)
            .iter()
            .map(|d| {
                let mut d = (*d).clone();
                strip(&mut d);
                d
            })
            .collect()
    };
    json!({
        "protocol": v["protocol"]["name"],
        "reference": v["reference"]["name"],
        "targets": targets,
        "conditions": conditions,
        "site": {"args": names.args(&site["args"]), "parts": site["parts"], "length": site["length"], "source": site["source"]},
        "oligos": oligos,
        "measures": measures,
        "requires": requires,
        "select": steps,
        "emit": simple("emit"),
        "modify": simple("modify"),
        "sample": simple("sample"),
        "summary": of("summary").iter().map(|s| names.args(&s["args"])).collect::<Vec<_>>(),
    })
}

/// Removes provenance and the written/defaulted flags from a declaration kept as it is.
fn strip(v: &mut Value) {
    match v {
        Value::Object(map) => {
            for key in ["from", "defaulted", "reads", "positional"] {
                map.remove(key);
            }
            map.values_mut().for_each(strip);
        }
        Value::Array(items) => items.iter_mut().for_each(strip),
        _ => {}
    }
}

fn migrate_template(name: &str) -> upl_migrate::Migration {
    upl_migrate::migrate(
        &read(&format!("uprobe/templates/{name}.yaml")),
        &upl_migrate::Options::default(),
    )
}

#[test]
fn templates_migrate_exactly_and_check() {
    for name in TEMPLATES {
        let m = migrate_template(name);
        let upl = m
            .output
            .clone()
            .unwrap_or_else(|| panic!("{name}: {}", m.render(name)));
        assert!(m.exact, "{name} is not exact:\n{}", m.render(name));
        let analysis = upl_check::analyze(&upl);
        assert!(!analysis.has_errors(), "{name}: {:?}", analysis.diagnostics);
        assert_eq!(
            upl_syntax::format(&upl).unwrap(),
            upl,
            "{name}: output is canonical"
        );
        assert!(
            upl.contains("// Citations:"),
            "{name}: citations are carried"
        );
        assert!(
            upl.contains(" from \""),
            "{name}: parameter sources are carried"
        );
    }
}

#[test]
fn templates_equal_the_hand_translations() {
    let mut failures = Vec::new();
    for name in TEMPLATES {
        let migrated = migrate_template(name).output.expect("translated");
        let ours = normalize(&explain(&migrated, name));
        let theirs = normalize(&explain(
            &read(&format!("compiler/examples/{name}.upl")),
            name,
        ));
        if ours != theirs {
            let a = format!("{ours:#}");
            let b = format!("{theirs:#}");
            let mut diff = String::new();
            for d in diff_lines(&a, &b) {
                diff.push_str(&d);
                diff.push('\n');
            }
            failures.push(format!(
                "== {name} (- migrated, + hand translation)\n{diff}"
            ));
        }
    }
    assert!(failures.is_empty(), "\n{}", failures.join("\n"));
    // One statement is the hand translation's alone: HybISS padlocks bind first-strand cDNA.
    // The YAML cannot say it, `migrate` never writes it, and it changes no window, oligo or
    // measurement of the template (compared above), only what a thermodynamic measurement
    // added later would score and what `check` says about an `rc` arm.
    let migrated = migrate_template("padlock_iss").output.expect("translated");
    assert!(explain(&migrated, "padlock_iss")
        .get("experiment")
        .is_none());
    let hand = explain(&read("compiler/examples/padlock_iss.upl"), "padlock_iss");
    assert_eq!(hand["experiment"]["target"], "cdna");
    assert_eq!(hand["experiment"]["hybridize"]["subject"], "padlock");
}

/// Lines only in one of two texts (order kept; good enough to read a mismatch).
fn diff_lines(a: &str, b: &str) -> Vec<String> {
    let la: Vec<&str> = a.lines().collect();
    let lb: Vec<&str> = b.lines().collect();
    let mut out = Vec::new();
    for l in &la {
        if !lb.contains(l) {
            out.push(format!("- {}", l.trim()));
        }
    }
    for l in &lb {
        if !la.contains(l) {
            out.push(format!("+ {}", l.trim()));
        }
    }
    if out.is_empty() {
        out.push("(same lines, different order or count)".into());
    }
    out
}

#[test]
fn normalizer_sees_real_differences() {
    let base = "protocol p reference hg38 targets { gene GAPDH }
        site = windows(mrna(), length: 20 nt) part b = rc(site) oligo o = b + \"AC\"
        measure g = gc(site) require g >= 0.4 emit o";
    let same = "protocol p \"other description\" reference hg38 from \"x\" targets { gene GAPDH }
        site = windows(mrna(), length: 20 nt, step: 1 nt) oligo o = rc(site) + \"AC\"
        measure g = gc(site) require g >= 0.4 from \"paper\" emit o";
    let other = same.replace("0.4", "0.5");
    let n = |s: &str| normalize(&explain(s, "inline"));
    assert_eq!(n(base), n(same));
    assert_ne!(n(base), n(&other));
    assert_ne!(n(base), n(&same.replace("\"AC\"", "\"AG\"")));
    assert_ne!(n(base), n(&same.replace("20 nt", "21 nt")));
}
