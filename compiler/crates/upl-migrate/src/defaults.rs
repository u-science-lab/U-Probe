//! The blocks 0.7.0 generates when `attributes`, `post_process` or `summary` is missing or
//! empty (`uprobe/core/cli.py`: `_generate_default_attributes`, `_generate_default_post_process`,
//! `_generate_default_summary`), rebuilt as YAML nodes so that they are translated by the same
//! code as written blocks.

use crate::migrate::Mig;
use crate::yaml::{self, Node, Val};

fn j(s: &str) -> String {
    serde_json::Value::String(s.to_string()).to_string()
}

fn reline(node: &mut Node, line: usize) {
    node.line = line;
    match &mut node.val {
        Val::Seq(items) => items.iter_mut().for_each(|n| reline(n, line)),
        Val::Map(entries) => entries.iter_mut().for_each(|(k, v)| {
            reline(k, line);
            reline(v, line);
        }),
        _ => {}
    }
}

fn node(text: &str, line: usize) -> Node {
    let mut n = yaml::parse(text).expect("generated YAML parses");
    reline(&mut n, line);
    n
}

/// How the generated `target_mapped_genes` was decided.
pub(crate) enum Aligner {
    /// The genome entry has no `bowtie` in `align_index`: Bowtie2 whatever is installed.
    Bowtie2,
    /// Bowtie 1 if it is installed on the machine that runs 0.7.0; assumed.
    BowtieAssumed(&'static str),
}

const LEGACY_TM: [(&str, f64); 5] = [
    ("na_mM", 50.0),
    ("mg_mM", 0.0),
    ("dntp_mM", 0.6),
    ("probe_nM", 50.0),
    ("formamide_pct", 0.0),
];

/// Python's `f'{value:f}'.rstrip('0').rstrip('.')`.
fn number(value: f64) -> String {
    let s = format!("{value:.6}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl Mig<'_> {
    /// The genome entry of `--genomes`, if the file and the entry exist.
    fn genome_entry(&self) -> Option<&Node> {
        let name = self.root.get("genome")?.key_text();
        self.genomes.as_ref()?.get(&name)
    }

    pub(crate) fn default_aligner(&self) -> Aligner {
        match self.genome_entry() {
            None => Aligner::BowtieAssumed(if self.genomes.is_some() {
                "the genome is not in the --genomes file"
            } else {
                "no --genomes file was given"
            }),
            Some(entry) => {
                let has = entry
                    .get("align_index")
                    .and_then(Node::as_seq)
                    .is_some_and(|l| l.iter().any(|x| x.as_str() == Some("bowtie")));
                if has {
                    Aligner::BowtieAssumed("it also depends on Bowtie 1 being installed")
                } else {
                    Aligner::Bowtie2
                }
            }
        }
    }

    /// `_generate_default_attributes`.
    pub(crate) fn default_attributes(&self, line: usize) -> Node {
        let mut out = String::new();
        let mut add = |name: &str, target: &str, rest: &str| {
            out.push_str(&format!("{}: {{target: {}, {rest}}}\n", j(name), j(target)));
        };
        let kmer = "type: kmer_count, kmer_len: 35, size: 1G, aligner: jellyfish";
        if self.is_dna {
            add("target_kmer_count", "target_region", kmer);
        } else {
            add("target_gc", "target_region", "type: gc_content");
            add("target_tm", "target_region", "type: annealing_temperature");
            add("target_fold", "target_region", "type: fold_score");
            add("target_self_match", "target_region", "type: self_match");
            match self.default_aligner() {
                Aligner::Bowtie2 => add(
                    "target_mapped_genes",
                    "target_region",
                    "type: mapped_genes, aligner: bowtie2",
                ),
                Aligner::BowtieAssumed(_) => add(
                    "target_mapped_genes",
                    "target_region",
                    "type: mapped_genes, aligner: bowtie, max_mismatches: 2, strand: sense",
                ),
            }
        }
        for n in &self.nodes {
            if self.is_dna && n.top {
                continue;
            }
            let safe = n.path.replace('.', "_");
            add(&format!("{safe}_gc"), &n.path, "type: gc_content");
            add(
                &format!("{safe}_tm"),
                &n.path,
                "type: annealing_temperature",
            );
            add(&format!("{safe}_fold"), &n.path, "type: fold_score");
            add(&format!("{safe}_self_match"), &n.path, "type: self_match");
            if self.is_dna && !n.top {
                add(
                    &format!("{safe}_mapped_sites"),
                    &n.path,
                    "type: mapped_sites, aligner: bowtie2",
                );
                add(&format!("{safe}_kmer_count"), &n.path, kmer);
            }
        }
        node(&out, line)
    }

    /// `default_tm_window` of `uprobe/core/hybridization.py`: the generated Tm filter.
    fn tm_window(&self, attrs: &Node, name: &str) -> (f64, f64) {
        let fields = |n: Option<&Node>| -> Vec<(String, f64)> {
            n.map(|n| {
                n.entries()
                    .into_iter()
                    .filter_map(|(k, _, v)| v.as_number().map(|x| (k, x)))
                    .collect()
            })
            .unwrap_or_default()
        };
        let block = fields(self.root.get("hybridization"));
        let over = fields(attrs.get(name).and_then(|a| a.get("hybridization")));
        let get = |m: &[(String, f64)], k: &str| m.iter().find(|(x, _)| x == k).map(|(_, v)| *v);
        let own = LEGACY_TM
            .iter()
            .any(|(k, d)| get(&over, k).is_some_and(|v| v != get(&block, k).unwrap_or(*d)));
        let t = if let Some(t) = get(&over, "temperature_c") {
            t
        } else if own {
            return (50.0, 90.0);
        } else if let Some(t) = get(&block, "temperature_c") {
            t
        } else if LEGACY_TM.iter().any(|(k, _)| get(&block, k).is_some()) {
            37.0
        } else {
            return (50.0, 90.0);
        };
        (t, t + 40.0)
    }

    /// `_generate_default_post_process`.
    pub(crate) fn default_post_process(&self, attrs: &Node, line: usize) -> Node {
        let names: Vec<(String, String)> = attrs
            .entries()
            .into_iter()
            .map(|(k, _, v)| (k, v.get("target").map(Node::key_text).unwrap_or_default()))
            .collect();
        let has = |n: &str| names.iter().any(|(k, _)| k == n);
        let tm = |name: &str| {
            let (low, high) = self.tm_window(attrs, name);
            format!("{name} >= {} & {name} <= {}", number(low), number(high))
        };
        let mut filters = Vec::new();
        let mut put = |name: &str, cond: String| {
            filters.retain(|(n, _): &(String, String)| n != name);
            filters.push((name.to_string(), cond));
        };
        if has("target_gc") {
            put("target_gc", "target_gc >= 0.2 & target_gc <= 0.8".into());
        }
        if has("target_tm") {
            put("target_tm", tm("target_tm"));
        }
        if self.is_dna && has("target_kmer_count") {
            put("target_kmer_count", "target_kmer_count <= 100".into());
        }
        if !self.is_dna && has("target_mapped_genes") {
            put("target_mapped_genes", "target_mapped_genes <= 4".into());
        }
        for (name, target) in &names {
            if name.starts_with("target_") {
                continue;
            }
            if name.ends_with("_tm") {
                put(name, tm(name));
            }
            if name.ends_with("_gc") && !target.contains('.') {
                put(name, format!("{name} >= 0.2 & {name} <= 0.8"));
            }
        }
        let mut sorts: Vec<&str> = Vec::new();
        for (name, _) in &names {
            if name.ends_with("_gc") || name.ends_with("_tm") || name.ends_with("_mapped_genes") {
                sorts.push(name);
            }
        }
        for (name, _) in &names {
            if ["_fold", "_self_match", "_kmer_count"]
                .iter()
                .any(|s| name.ends_with(s))
            {
                sorts.push(name);
            }
        }
        let mut out = String::from("filters:\n");
        if filters.is_empty() {
            out = String::from("filters: {}\n");
        }
        for (name, cond) in &filters {
            out.push_str(&format!("  {}: {{condition: {}}}\n", j(name), j(cond)));
        }
        out.push_str(&format!(
            "sorts:\n  is_ascending: [{}]\n  is_descending: []\n",
            sorts.iter().map(|s| j(s)).collect::<Vec<_>>().join(", ")
        ));
        node(&out, line)
    }

    /// `_generate_default_summary`.
    pub(crate) fn default_summary(&self, attrs: &Node, line: usize) -> Node {
        let mut listed = Vec::new();
        for (name, _, _) in attrs.entries() {
            let ends = |suffixes: &[&str]| suffixes.iter().any(|s| name.ends_with(s));
            let keep = if self.is_dna {
                name == "target_kmer_count"
                    || (name.contains("_part") && ends(&["_gc", "_tm", "_kmer_count"]))
            } else if name.starts_with("target_") {
                ends(&["_gc", "_tm", "_fold", "_self_match", "_mapped_genes"])
            } else if !name.contains("_part") {
                ends(&["_gc", "_tm", "_fold"])
            } else {
                ends(&["_tm"])
            };
            if keep {
                listed.push(j(&name));
            }
        }
        let report = if self.is_dna {
            "dna_report"
        } else {
            "rna_report"
        };
        node(
            &format!(
                "report_name: {report}\nattributes: [{}]\n",
                listed.join(", ")
            ),
            line,
        )
    }
}
