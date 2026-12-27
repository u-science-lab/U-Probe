//! The parameter files of `params/`, embedded at compile time and parsed once.
//!
//! Every number the energy model uses is a [`Value`] of one [`ParamSet`] (one TOML file), with
//! its source (paper, table, row). The model refers to values by `(set id, key)`, and so does
//! every [`crate::Term`] of an evaluated energy: [`db`]`().value(set, key)` gives the
//! provenance of any term.

use std::collections::{BTreeMap, HashMap};
use std::sync::OnceLock;

/// The parameter files, as `(file stem, text)`. The stem equals the file's `id`.
pub const PARAM_FILES: &[(&str, &str)] = &[
    (
        "dna_nn_santalucia1998",
        include_str!("../params/dna_nn_santalucia1998.toml"),
    ),
    (
        "dna_santaluciahicks2004",
        include_str!("../params/dna_santaluciahicks2004.toml"),
    ),
    (
        "dna_mismatch_gt_allawi1997",
        include_str!("../params/dna_mismatch_gt_allawi1997.toml"),
    ),
    (
        "dna_mismatch_ga_allawi1998a",
        include_str!("../params/dna_mismatch_ga_allawi1998a.toml"),
    ),
    (
        "dna_mismatch_ac_allawi1998b",
        include_str!("../params/dna_mismatch_ac_allawi1998b.toml"),
    ),
    (
        "dna_mismatch_ct_allawi1998c",
        include_str!("../params/dna_mismatch_ct_allawi1998c.toml"),
    ),
    (
        "dna_mismatch_homo_peyret1999",
        include_str!("../params/dna_mismatch_homo_peyret1999.toml"),
    ),
    (
        "dna_dangle_bommarito2000",
        include_str!("../params/dna_dangle_bommarito2000.toml"),
    ),
    (
        "dna_bulge1_tanaka2004",
        include_str!("../params/dna_bulge1_tanaka2004.toml"),
    ),
    (
        "dna_loops_santaluciahicks2004_supp",
        include_str!("../params/dna_loops_santaluciahicks2004_supp.toml"),
    ),
    (
        "rnadna_nn_sugimoto1995",
        include_str!("../params/rnadna_nn_sugimoto1995.toml"),
    ),
    (
        "rnadna_nn_banerjee2020",
        include_str!("../params/rnadna_nn_banerjee2020.toml"),
    ),
    (
        "rnadna_nn_banerjee2020_1M",
        include_str!("../params/rnadna_nn_banerjee2020_1M.toml"),
    ),
    (
        "rnadna_mismatch_watkins2011",
        include_str!("../params/rnadna_mismatch_watkins2011.toml"),
    ),
    (
        "lna_dna_nn_owczarzy2011",
        include_str!("../params/lna_dna_nn_owczarzy2011.toml"),
    ),
    (
        "lna_dna_mismatch_owczarzy2011",
        include_str!("../params/lna_dna_mismatch_owczarzy2011.toml"),
    ),
    (
        "salt_owczarzy",
        include_str!("../params/salt_owczarzy.toml"),
    ),
    (
        "formamide_solution_tm",
        include_str!("../params/formamide_solution_tm.toml"),
    ),
    (
        "formamide_yilmaz2012",
        include_str!("../params/formamide_yilmaz2012.toml"),
    ),
];

/// The measured validation data of `validation/`, as `(file stem, text)`. Never used by the
/// model.
pub const VALIDATION_FILES: &[(&str, &str)] = &[(
    "rnadna_mismatch_watkins2011_duplexes",
    include_str!("../validation/rnadna_mismatch_watkins2011_duplexes.toml"),
)];

/// All parameter sets.
#[derive(Debug)]
pub struct ParamDb {
    pub sets: Vec<ParamSet>,
    index: HashMap<(String, String), (usize, usize)>,
}

/// One parameter file.
#[derive(Debug)]
pub struct ParamSet {
    pub id: String,
    /// `nn`, `mismatch`, `dangle`, `bulge`, `salt`, `formamide`, ...
    pub kind: String,
    /// `dna/dna`, `rna/dna` or `lna-dna/dna` (LNA nucleotides in one strand, the other DNA).
    pub duplex: String,
    /// The experimental conditions the values refer to, as the file states them.
    pub conditions: String,
    pub description: String,
    pub notation: String,
    /// `complete` or `partial` (the file's `[transcription] status`).
    pub status: String,
    pub references: Vec<Reference>,
    pub values: Vec<Value>,
    pub checks: Vec<Check>,
}

/// A cited paper.
#[derive(Debug)]
pub struct Reference {
    pub id: String,
    pub citation: String,
    pub doi: Option<String>,
}

/// One transcribed value (a row of a paper's table, or an equation coefficient).
#[derive(Debug)]
pub struct Value {
    pub key: String,
    /// The `type` field: `stack`, `mismatch_stack`, `dangle5`, `bulge1`, `init`, ...
    pub kind: String,
    /// Every numeric field (`dH`, `dS`, `dG37`, `value`, `dG37_pH5`, `dS_derived`, ...).
    pub numbers: BTreeMap<String, f64>,
    /// Every string field other than `key`, `type` and `note` (`key_top3`, `equation`, ...).
    pub strings: BTreeMap<String, String>,
    /// Every array of numbers (`coefficients`).
    pub arrays: BTreeMap<String, Vec<f64>>,
    pub source: Source,
    pub note: Option<String>,
}

/// Where a value was printed.
#[derive(Debug, Default)]
pub struct Source {
    /// The id of a [`Reference`] of the same set.
    pub reference: String,
    pub table: Option<String>,
    pub row: Option<String>,
    pub location: Option<String>,
}

/// A worked example of the paper recorded with the data (`[[checks]]`).
#[derive(Debug)]
pub struct Check {
    pub id: String,
    pub description: String,
    /// `dG37`, `dH`, `dS` (a sum of [`Check::terms`]) or another quantity recomputed by a
    /// dedicated test (`Tm_C`, `inv_Tm_correction`, `Tm_C_vs_measured`, ...).
    pub quantity: String,
    pub terms: Vec<CheckTerm>,
    pub expected: f64,
    pub tolerance: f64,
    pub computed: Option<f64>,
    /// `pass`, or `fail` for an inconsistency of the paper that must stay failing.
    pub status: String,
    pub note: Option<String>,
}

/// One term of a check: a value (`set`, `key`, `field`) or a printed number, times `count`.
#[derive(Debug)]
pub struct CheckTerm {
    pub set: Option<String>,
    pub key: Option<String>,
    pub literal: Option<f64>,
    pub field: Option<String>,
    pub count: f64,
}

impl Value {
    /// A numeric field.
    pub fn get(&self, field: &str) -> Option<f64> {
        self.numbers.get(field).copied()
    }

    /// Enthalpy, kcal/mol.
    pub fn dh(&self) -> Option<f64> {
        self.get("dH")
    }

    /// Free energy at 37 C, kcal/mol.
    pub fn dg37(&self) -> Option<f64> {
        self.get("dG37")
    }

    /// The `value` field of an equation coefficient.
    pub fn number(&self) -> Option<f64> {
        self.get("value")
    }
}

impl ParamDb {
    /// A set by id.
    pub fn set(&self, id: &str) -> Option<&ParamSet> {
        self.sets.iter().find(|s| s.id == id)
    }

    /// A value by set id and key (the first with that key).
    pub fn value(&self, set: &str, key: &str) -> Option<&Value> {
        let &(s, v) = self.index.get(&(set.to_string(), key.to_string()))?;
        Some(&self.sets[s].values[v])
    }

    /// Like [`ParamDb::value`], for keys the model needs: a missing one is a bug in the data.
    pub(crate) fn need(&self, set: &str, key: &str) -> &Value {
        self.value(set, key)
            .unwrap_or_else(|| panic!("parameter {set}:{key} is missing from the embedded data"))
    }

    /// A short citation for a value: `"SantaLucia & Hicks 2004, Table 1, row AA/TT (doi:...)"`.
    pub fn provenance(&self, set: &str, key: &str) -> Option<String> {
        let s = self.set(set)?;
        let v = self.value(set, key)?;
        let r = s.references.iter().find(|r| r.id == v.source.reference);
        let mut out = r.map_or(v.source.reference.clone(), |r| r.citation.clone());
        for part in [&v.source.table, &v.source.row, &v.source.location]
            .into_iter()
            .flatten()
        {
            out.push_str("; ");
            out.push_str(part);
        }
        if let Some(doi) = r.and_then(|r| r.doi.as_ref()) {
            out.push_str(&format!(" (doi:{doi})"));
        }
        Some(out)
    }
}

/// The parameter database, parsed on first use.
pub fn db() -> &'static ParamDb {
    static DB: OnceLock<ParamDb> = OnceLock::new();
    DB.get_or_init(|| {
        let sets: Vec<ParamSet> = PARAM_FILES
            .iter()
            .map(|(stem, text)| parse_set(stem, text))
            .collect();
        let mut index = HashMap::new();
        for (si, s) in sets.iter().enumerate() {
            for (vi, v) in s.values.iter().enumerate() {
                index
                    .entry((s.id.clone(), v.key.clone()))
                    .or_insert((si, vi));
            }
        }
        ParamDb { sets, index }
    })
}

fn text(t: &toml::Table, k: &str) -> String {
    t.get(k)
        .and_then(|v| v.as_str())
        .unwrap_or_default()
        .to_string()
}

fn num(v: &toml::Value) -> Option<f64> {
    v.as_float().or_else(|| v.as_integer().map(|i| i as f64))
}

fn parse_set(stem: &str, text_: &str) -> ParamSet {
    let t: toml::Table = text_
        .parse()
        .unwrap_or_else(|e| panic!("params/{stem}.toml does not parse: {e}"));
    let id = text(&t, "id");
    assert_eq!(
        id, stem,
        "params/{stem}.toml: id differs from the file stem"
    );
    let status = t
        .get("transcription")
        .and_then(|v| v.as_table())
        .map(|tr| text(tr, "status"))
        .unwrap_or_default();
    let tables = |k: &str| -> Vec<toml::Table> {
        t.get(k)
            .and_then(|v| v.as_array())
            .map(|a| a.iter().filter_map(|x| x.as_table().cloned()).collect())
            .unwrap_or_default()
    };
    let references = tables("references")
        .iter()
        .map(|r| Reference {
            id: text(r, "id"),
            citation: text(r, "citation"),
            doi: r.get("doi").and_then(|d| d.as_str()).map(str::to_string),
        })
        .collect();
    let values = tables("values").iter().map(parse_value).collect();
    let checks = tables("checks").iter().map(parse_check).collect();
    ParamSet {
        id,
        kind: text(&t, "kind"),
        duplex: text(&t, "duplex"),
        conditions: text(&t, "conditions"),
        description: text(&t, "description"),
        notation: text(&t, "notation"),
        status,
        references,
        values,
        checks,
    }
}

fn parse_source(v: Option<&toml::Value>) -> Source {
    let Some(s) = v.and_then(|v| v.as_table()) else {
        return Source::default();
    };
    let opt = |k: &str| s.get(k).and_then(|v| v.as_str()).map(str::to_string);
    Source {
        reference: text(s, "ref"),
        table: opt("table"),
        row: opt("row"),
        location: opt("location"),
    }
}

fn parse_value(r: &toml::Table) -> Value {
    let mut numbers = BTreeMap::new();
    let mut strings = BTreeMap::new();
    let mut arrays = BTreeMap::new();
    for (k, v) in r {
        if let Some(a) = v.as_array() {
            let xs: Option<Vec<f64>> = a.iter().map(num).collect();
            if let Some(xs) = xs {
                arrays.insert(k.clone(), xs);
            }
        } else if let Some(x) = num(v) {
            numbers.insert(k.clone(), x);
        } else if let Some(s) = v.as_str() {
            if k != "key" && k != "type" && k != "note" {
                strings.insert(k.clone(), s.to_string());
            }
        }
    }
    Value {
        key: text(r, "key"),
        kind: text(r, "type"),
        numbers,
        strings,
        arrays,
        source: parse_source(r.get("source")),
        note: r.get("note").and_then(|n| n.as_str()).map(str::to_string),
    }
}

fn parse_check(c: &toml::Table) -> Check {
    let terms = c
        .get("terms")
        .and_then(|v| v.as_array())
        .map(|a| {
            a.iter()
                .filter_map(|x| x.as_table())
                .map(|x| CheckTerm {
                    set: x.get("set").and_then(|v| v.as_str()).map(str::to_string),
                    key: x.get("key").and_then(|v| v.as_str()).map(str::to_string),
                    literal: x.get("literal").and_then(num),
                    field: x.get("field").and_then(|v| v.as_str()).map(str::to_string),
                    count: x.get("count").and_then(num).unwrap_or(1.0),
                })
                .collect()
        })
        .unwrap_or_default();
    Check {
        id: text(c, "id"),
        description: text(c, "description"),
        quantity: text(c, "quantity"),
        terms,
        expected: c.get("expected").and_then(num).unwrap_or(f64::NAN),
        tolerance: c.get("tolerance").and_then(num).unwrap_or(0.0),
        computed: c.get("computed").and_then(num),
        status: text(c, "status"),
        note: c.get("note").and_then(|n| n.as_str()).map(str::to_string),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_file_parses_with_provenance() {
        let d = db();
        assert_eq!(d.sets.len(), PARAM_FILES.len());
        for s in &d.sets {
            assert!(!s.references.is_empty(), "{}", s.id);
            assert!(!s.values.is_empty(), "{}", s.id);
            for v in &s.values {
                assert!(
                    s.references.iter().any(|r| r.id == v.source.reference),
                    "{}:{} cites unknown reference {:?}",
                    s.id,
                    v.key,
                    v.source.reference
                );
            }
        }
        let p = d.provenance("dna_santaluciahicks2004", "AA/TT").unwrap();
        assert!(p.contains("Table 1") && p.contains("10.1146"), "{p}");
    }
}
