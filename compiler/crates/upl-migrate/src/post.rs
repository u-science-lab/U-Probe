//! Attributes and conditions, requirements, the select block in the fixed 0.7.0 step order,
//! summary, sample, `meta`, and the assembly of the output text.

use crate::defaults::Aligner;
use crate::migrate::{ascii, name_tok, quote, wrap, Decl, MType, Measure, Mig, R};
use crate::pattern::{self, Rewritten};
use crate::yaml::{fmt_float, Node, Val};

const ATTRIBUTE_KEYS: &[&str] = &[
    "target",
    "type",
    "aligner",
    "threads",
    "kmer_len",
    "size",
    "hybridization",
    "max_mismatches",
    "strand",
    "exempt_copies",
    "tm_method",
    "of",
    "sequence",
    "locus_only",
    "oligos",
    "max_gap",
    "bases",
    "window",
    "positions",
    "with",
    "scope",
    "exclude",
    "min_bound_pct",
    "seed",
    "seed_floor",
];
const OPTIMIZER_STEPS: &[&str] = &[
    "cross_hybridization",
    "dimer_limit",
    "offtarget_pool",
    "homogeneity",
    "isoform_coverage",
];
/// Options of `post_process.dimer_limit` (UPL extension).
const DIMER_OPTIONS: &[&str] = &[
    "max_bound_pct",
    "strategy",
    "oligos",
    "allowed_interactions",
    "enabled",
];
/// Options of `post_process.offtarget_pool` (UPL extension).
const OFFTARGET_POOL_OPTIONS: &[&str] = &["attribute", "max_probes", "min_value", "enabled"];
/// The thermodynamic attribute types (UPL extension, `yaml-mapping.md` 1).
pub(crate) const THERMO_ATTRIBUTES: &[&str] = &[
    "duplex_dg",
    "hairpin_dg",
    "bound_fraction",
    "dimer_dg",
    "offtarget_dg",
    "offtarget_load",
    "specificity",
];
/// The thermodynamic off-target attribute types (UPL extension, `yaml-mapping.md` 1).
const OFFTARGET_ATTRIBUTES: &[&str] = &["offtarget_dg", "offtarget_load", "specificity"];
const STEP_ORDER: &[&str] = &[
    "filters",
    "avoid_otp",
    "remove_overlap",
    "off_target_pool",
    "offtarget_pool",
    "cross_hybridization",
    "dimer_limit",
    "equal_space",
    "homogeneity",
    "sorts",
    "isoform_coverage",
];
const HOMOGENEITY_OPTIONS: &[&str] = &[
    "number_desired",
    "properties",
    "normalization",
    "n_iterations",
    "random_seed",
];
const CROSS_OPTIONS: &[&str] = &[
    "aligner",
    "perc_identity",
    "coverage",
    "min_alignment_length",
    "strategy",
    "oligos",
    "allowed_interactions",
];
const HYB_FIELDS: &[(&str, &str, &str)] = &[
    ("temperature_c", "temperature", "C"),
    ("na_mM", "sodium", "mM"),
    ("mg_mM", "magnesium", "mM"),
    ("dntp_mM", "dntp", "mM"),
    ("probe_nM", "probe", "nM"),
    ("formamide_pct", "formamide", "%"),
];
const LEGACY: &[(&str, &str)] = &[
    ("temperature_c", "37"),
    ("na_mM", "50"),
    ("dntp_mM", "0.6"),
    ("probe_nM", "50"),
];
const STATS: &[&str] = &[
    "count", "mean", "std", "min", "max", "median", "q25", "q75", "range",
];

fn has_options(settings: &Node) -> bool {
    settings
        .entries()
        .iter()
        .any(|(_, _, v)| !v.is_null() && v.as_str() != Some(""))
}

/// `step_enabled` of `uprobe/core/process/__init__.py`.
fn step_enabled(pp: &Node, name: &str) -> bool {
    let Some(settings) = pp.get(name) else {
        return false;
    };
    if settings.as_map().is_some() {
        if OPTIMIZER_STEPS.contains(&name) {
            return match settings.get("enabled").and_then(Node::as_bool) {
                Some(enabled) => enabled,
                None => has_options(settings),
            };
        }
        if name == "equal_space" && OPTIMIZER_STEPS.iter().any(|s| step_enabled(pp, s)) {
            return has_options(settings);
        }
    }
    settings.truthy()
}

/// `_is_blank_step` of `uprobe/core/cli.py`.
fn is_blank_step(v: &Node) -> bool {
    match &v.val {
        Val::Map(m) if !m.is_empty() => !has_options(v),
        _ => !v.truthy(),
    }
}

/// The fields a Tm method or `fold` reads from its conditions.
fn fields_read(kind: &str, method: &str) -> &'static [&'static str] {
    match (kind, method) {
        ("fold_score", _) => &["temperature_c"],
        (_, "multi_padlock_design") => &["na_mM", "mg_mM", "probe_nM", "formamide_pct"],
        (_, "merfish_design") => &["na_mM", "probe_nM"],
        (_, "oligominer") => &["na_mM", "probe_nM", "formamide_pct"],
        _ => &["na_mM", "mg_mM", "dntp_mM", "probe_nM", "formamide_pct"],
    }
}

struct Group {
    /// Merged declared fields (0.7.0 name -> number text); the protocol block for `hyb`.
    declared: Vec<(String, String)>,
    is_block: bool,
    read: Vec<&'static str>,
    name: String,
    key: String,
    first_line: usize,
}

fn field_value(fields: &[(String, String)], key: &str) -> Option<f64> {
    fields
        .iter()
        .find(|(k, _)| k == key)
        .and_then(|(_, v)| v.parse().ok())
}

struct Cmp {
    col: String,
    op: String,
    value: String,
}

/// `parse_condition`: `\w+ op number` at the start of each `&` operand; the rest is ignored.
fn parse_condition(cond: &str) -> Result<Vec<Cmp>, String> {
    let mut out = Vec::new();
    for part in cond.split('&') {
        let part = part.trim();
        let invalid = || {
            format!("Invalid condition format: cannot read '{part}'; expected '<column> <operator> <number>'")
        };
        let chars: Vec<char> = part.chars().collect();
        let mut i = 0;
        let take = |i: &mut usize, keep: &dyn Fn(char) -> bool| -> String {
            let start = *i;
            while *i < chars.len() && keep(chars[*i]) {
                *i += 1;
            }
            chars[start..*i].iter().collect()
        };
        let col = take(&mut i, &|c| c.is_alphanumeric() || c == '_');
        take(&mut i, &|c| c.is_whitespace());
        let op = take(&mut i, &|c| "<>=".contains(c));
        take(&mut i, &|c| c.is_whitespace());
        // [+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?
        let sign = take(&mut i, &|c| "+-".contains(c));
        let whole = take(&mut i, &|c| c.is_ascii_digit());
        let dot = i < chars.len() && chars[i] == '.';
        i += usize::from(dot);
        let fraction = if dot {
            take(&mut i, &|c| c.is_ascii_digit())
        } else {
            String::new()
        };
        let mut exponent = String::new();
        if i < chars.len() && (chars[i] == 'e' || chars[i] == 'E') {
            let mut j = i + 1;
            let exp_sign = if j < chars.len() && "+-".contains(chars[j]) {
                j += 1;
                chars[j - 1].to_string()
            } else {
                String::new()
            };
            let digits = take(&mut j, &|c| c.is_ascii_digit());
            if !digits.is_empty() {
                exponent = format!("{exp_sign}{digits}");
                i = j;
            }
        }
        if col.is_empty()
            || op.is_empty()
            || sign.len() > 1
            || (whole.is_empty() && fraction.is_empty())
            || i != chars.len()
        {
            return Err(invalid());
        }
        if !["<=", ">=", "<", ">", "=="].contains(&op.as_str()) {
            return Err(format!("Unsupported operator: {op}"));
        }
        // An integer when written as one, else a float (`3e-1` is 0.3), in UPL number syntax.
        let minus = if sign == "-" { "-" } else { "" };
        let value = if !dot && exponent.is_empty() {
            format!("{minus}{whole}")
        } else if exponent.is_empty() && !whole.is_empty() && !fraction.is_empty() {
            // A plain decimal is kept as written (`0.40`).
            format!("{minus}{whole}.{fraction}")
        } else {
            let text = format!(
                "{minus}{whole}.{fraction}0e{}",
                if exponent.is_empty() { "0" } else { &exponent }
            );
            let x: f64 = text.parse().map_err(|_| invalid())?;
            if x.fract() == 0.0 && x.abs() < 1e15 {
                format!("{x:.1}")
            } else {
                format!("{x}")
            }
        };
        out.push(Cmp { col, op, value });
    }
    Ok(out)
}

impl Mig<'_> {
    fn todo(decl: &mut Decl, text: &str) {
        decl.comments.push(format!("TODO(migrate): {text}"));
    }

    fn add_measure(
        &mut self,
        yaml_name: &str,
        decl: Decl,
        ty: MType,
        index_dep: bool,
        kind: &str,
    ) -> usize {
        let upl = decl
            .text
            .split_whitespace()
            .nth(1)
            .unwrap_or("")
            .to_string();
        self.measures.push(Measure {
            upl,
            ty,
            index_dep,
            kind: kind.to_string(),
        });
        if decl.key.starts_with("attributes.") {
            self.py_attributes.push((
                yaml_name.to_string(),
                self.measures[self.measures.len() - 1].upl.clone(),
            ));
        }
        self.measure_decls.push(decl);
        let i = self.measures.len() - 1;
        self.columns.insert(yaml_name.to_string(), Some(i));
        i
    }

    /// Whether the protocol uses the thermodynamic extension: an attribute of
    /// [`THERMO_ATTRIBUTES`], `post_process.dimer_limit`, `wash`, `salt_model` or `target_type`.
    fn uses_thermo(&self, attrs: &Node) -> bool {
        let root = self.root;
        attrs.entries().iter().any(|(_, _, a)| {
            a.get("type")
                .map(Node::key_text)
                .is_some_and(|t| THERMO_ATTRIBUTES.contains(&t.to_lowercase().as_str()))
        }) || root
            .get("post_process")
            .is_some_and(|pp| pp.get("dimer_limit").is_some())
            || root.get("wash").is_some_and(Node::truthy)
            || root.get("target_type").is_some()
            || root.get("salt_model").is_some()
    }

    /// `wash:` as `conditions hyb_wash(...)` and the `experiment` block: the probes are
    /// hybridised at `hyb`, washed at the wash conditions, `target_type` stated.
    fn experiment(&mut self, hyb: &str) -> R<()> {
        let root = self.root;
        let mut lines = Vec::new();
        if let Some(t) = root.get("target_type") {
            let word = t.key_text().to_lowercase();
            if word != "rna" && word != "dna" {
                return self.fatal(
                    "M0002",
                    "target_type",
                    root.key_line("target_type"),
                    if word == "cdna" {
                        "target_type must be rna or dna: U-Probe YAML has no first-strand cDNA \
                         target; translate without `target_type` and state `target cdna` in \
                         the `experiment` block of the UPL by hand (`upl.md` 18)"
                    } else {
                        "target_type must be rna or dna"
                    },
                );
            }
            lines.push(format!("  target {word}"));
        }
        if let Some(t) = root.get("salt_model") {
            let word = t.key_text().to_lowercase();
            if !matches!(word.as_str(), "auto" | "santalucia") {
                return self.fatal(
                    "M0002",
                    "salt_model",
                    root.key_line("salt_model"),
                    "salt_model must be auto or santalucia",
                );
            }
            lines.push(format!("  salt_model {word}"));
        }
        lines.push(format!("  hybridize probes at {hyb}"));
        if let Some(w) = root.get("wash").filter(|n| n.truthy()) {
            let fields = self.hyb_fields(Some(w), "wash")?;
            let group = Group {
                declared: fields,
                is_block: true,
                read: Vec::new(),
                name: self.fresh("hyb_wash"),
                key: "wash".into(),
                first_line: root.key_line("wash"),
            };
            let decl = self.render_conditions(&group);
            self.conditions.push(decl);
            lines.push(format!("  wash at {}", group.name));
        }
        self.experiment_decl = Some(Decl::new(
            "experiment",
            format!("experiment {{\n{}\n}}", lines.join("\n")),
        ));
        Ok(())
    }

    /// The measure behind a 0.7.0 column name; built-in columns get a measure on first use.
    fn column(&mut self, name: &str) -> Option<usize> {
        if let Some(c) = self.columns.get(name) {
            return *c;
        }
        let (func, kind) = match name {
            "target_start" => ("start(site)", "start"),
            "target_end" => ("end(site)", "end"),
            _ => return None,
        };
        let upl = self.fresh(name);
        let decl = Decl::new(format!("columns.{name}"), format!("measure {upl} = {func}"));
        Some(self.add_measure(name, decl, MType::Length, false, kind))
    }

    fn hyb_fields(&mut self, node: Option<&Node>, path: &str) -> R<Vec<(String, String)>> {
        let Some(node) = node.filter(|n| !n.is_null()) else {
            return Ok(Vec::new());
        };
        if node.as_map().is_none() {
            return self.fatal("M0002", path, node.line, "hybridization must be a mapping of temperature_c, na_mM, mg_mM, dntp_mM, probe_nM, formamide_pct");
        }
        let mut out = Vec::new();
        for (key, k, v) in node.entries() {
            if !HYB_FIELDS.iter().any(|(f, _, _)| *f == key) {
                return self.fatal(
                    "M0002",
                    &format!("{path}.{key}"),
                    k.line,
                    format!("unknown hybridization field `{key}` (0.7.0 rejects it)"),
                );
            }
            match v.as_number() {
                Some(x) if x >= 0.0 && x.is_finite() => out.push((key, v.number_text())),
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.{key}"),
                        k.line,
                        "a hybridization field must be a number >= 0",
                    )
                }
            }
        }
        Ok(out)
    }

    fn render_conditions(&mut self, g: &Group) -> Decl {
        let mut args = Vec::new();
        let mut legacy = Vec::new();
        for (field, upl, unit) in HYB_FIELDS {
            let declared = g
                .declared
                .iter()
                .find(|(k, _)| k == field)
                .map(|(_, v)| v.clone());
            let read = g.read.contains(field);
            let value = match declared {
                Some(v) if g.is_block || read => v,
                Some(_) => continue,
                None if read => match LEGACY.iter().find(|(k, _)| k == field) {
                    Some((_, v)) => {
                        legacy.push(format!("{upl}: {v} {unit}"));
                        v.to_string()
                    }
                    None => continue,
                },
                None => continue,
            };
            let zero = value.parse::<f64>().is_ok_and(|x| x == 0.0);
            if zero && ["mg_mM", "dntp_mM", "formamide_pct"].contains(field) {
                continue;
            }
            args.push(format!("{upl}: {value} {unit}"));
        }
        if !legacy.is_empty() {
            self.note(
                "M0006",
                &g.key,
                g.first_line,
                format!("0.7.0 legacy value(s) written out in conditions `{}`: {} (UPL has no such defaults)", g.name, legacy.join(", ")),
            );
        }
        Decl::new(
            g.key.clone(),
            format!("conditions {}({})", g.name, args.join(", ")),
        )
    }

    fn positions(&mut self, attr: &Node, path: &str) -> R<Option<String>> {
        let Some(p) = attr.get("positions").filter(|n| !n.is_null()) else {
            return Ok(None);
        };
        match p.as_seq() {
            Some([a, b])
                if a.as_int().is_some_and(|x| x != 0) && b.as_int().is_some_and(|x| x != 0) =>
            {
                Ok(Some(format!(
                    "positions: {} .. {}",
                    a.as_int().unwrap(),
                    b.as_int().unwrap()
                )))
            }
            _ => self.fatal(
                "M0002",
                &format!("{path}.positions"),
                p.line,
                "positions must be two non-zero integers [start, end]",
            ),
        }
    }

    fn bases(&mut self, attr: &Node, path: &str, required: bool) -> R<Option<String>> {
        let Some(b) = attr.get("bases").filter(|n| !n.is_null()) else {
            if required {
                return self.fatal(
                    "M0002",
                    &format!("{path}.bases"),
                    attr.line,
                    "`bases` is required, e.g. bases: A",
                );
            }
            return Ok(None);
        };
        let text = match &b.val {
            Val::Str(s) => s.clone(),
            Val::Seq(items) => items.iter().filter_map(Node::as_str).collect::<String>(),
            _ => String::new(),
        };
        let mut out = String::new();
        for c in text.to_uppercase().replace('U', "T").chars() {
            if !"ACGT".contains(c) || text.is_empty() {
                return self.fatal(
                    "M0002",
                    &format!("{path}.bases"),
                    b.line,
                    "bases may contain only A, C, G, T (or U)",
                );
            }
            if !out.contains(c) {
                out.push(c);
            }
        }
        Ok(Some(format!("bases: {}", quote(&out))))
    }

    fn read_attributes(&mut self, attrs: &Node, generated: bool) -> R<()> {
        if attrs.as_map().is_none() {
            return self.fatal(
                "M0002",
                "attributes",
                attrs.line,
                "`attributes` must be a mapping of name -> {target, type}",
            );
        }
        let root = self.root;
        let block = self.hyb_fields(root.get("hybridization"), "hybridization")?;
        let entries = attrs.entries();
        // Pass 1: the conditions each Tm and fold attribute is computed under.
        let mut groups: Vec<Group> = vec![Group {
            declared: block.clone(),
            is_block: true,
            read: Vec::new(),
            name: String::new(),
            key: "hybridization".into(),
            first_line: root.key_line("hybridization"),
        }];
        let mut group_of: Vec<Option<usize>> = Vec::new();
        let mut tm_effective: Vec<(String, String, Vec<Option<f64>>)> = Vec::new();
        for (name, _, attr) in &entries {
            let kind = attr
                .get("type")
                .map(Node::key_text)
                .unwrap_or_default()
                .to_lowercase();
            let path = format!("attributes.{name}");
            let over = attr.get("hybridization");
            if over.is_some() && !["annealing_temperature", "fold_score"].contains(&kind.as_str()) {
                return self.fatal("M0002", &format!("{path}.hybridization"), attr.key_line("hybridization"), "hybridization is only supported for annealing_temperature and fold_score attributes");
            }
            if !["annealing_temperature", "fold_score"].contains(&kind.as_str()) {
                if attr.get("tm_method").is_some() {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.tm_method"),
                        attr.key_line("tm_method"),
                        "tm_method is only supported for annealing_temperature attributes",
                    );
                }
                group_of.push(None);
                continue;
            }
            let method = attr
                .get("tm_method")
                .map(Node::key_text)
                .unwrap_or_else(|| "primer3".into());
            if ![
                "primer3",
                "multi_padlock_design",
                "merfish_design",
                "oligominer",
            ]
            .contains(&method.as_str())
                || (kind == "fold_score" && attr.get("tm_method").is_some())
            {
                return self.fatal("M0002", &format!("{path}.tm_method"), attr.key_line("tm_method"), "tm_method must be one of primer3, multi_padlock_design, merfish_design, oligominer, on an annealing_temperature attribute");
            }
            let over = self.hyb_fields(over, &format!("{path}.hybridization"))?;
            let mut merged = block.clone();
            for (k, v) in &over {
                merged.retain(|(x, _)| x != k);
                merged.push((k.clone(), v.clone()));
            }
            let read = fields_read(&kind, &method);
            let same = HYB_FIELDS
                .iter()
                .all(|(f, _, _)| field_value(&merged, f) == field_value(&block, f));
            let gi = if same {
                0
            } else {
                let found = groups.iter().position(|g| {
                    !g.is_block
                        && HYB_FIELDS
                            .iter()
                            .all(|(f, _, _)| field_value(&g.declared, f) == field_value(&merged, f))
                });
                found.unwrap_or_else(|| {
                    groups.push(Group {
                        declared: merged.clone(),
                        is_block: false,
                        read: Vec::new(),
                        name: format!("hyb_{name}"),
                        key: format!("{path}.hybridization"),
                        first_line: attr.key_line("hybridization"),
                    });
                    groups.len() - 1
                })
            };
            for f in read {
                if !groups[gi].read.contains(f) {
                    groups[gi].read.push(f);
                }
            }
            if kind == "annealing_temperature" {
                let legacy = [
                    ("na_mM", 50.0),
                    ("mg_mM", 0.0),
                    ("dntp_mM", 0.6),
                    ("probe_nM", 50.0),
                    ("formamide_pct", 0.0),
                ];
                let eff = legacy
                    .iter()
                    .map(|(f, d)| Some(field_value(&merged, f).unwrap_or(*d)))
                    .collect();
                tm_effective.push((name.clone(), method.clone(), eff));
            }
            group_of.push(Some(gi));
        }
        let thermo = self.uses_thermo(attrs);
        if thermo && root.get("hybridization").is_none_or(|h| !h.truthy()) {
            return self.fatal(
                "M0002",
                "hybridization",
                root.line,
                "thermodynamic attributes, `dimer_limit`, `wash`, `salt_model` and `target_type` need the \
                 `hybridization` conditions",
            );
        }
        let block_used = thermo
            || !groups[0].read.is_empty()
            || root.get("hybridization").is_some_and(|h| h.truthy());
        for (gi, g) in groups.iter_mut().enumerate() {
            if gi == 0 && !block_used {
                continue;
            }
            g.name = self.fresh(if gi == 0 { "hyb" } else { &g.name });
        }
        for (gi, g) in groups.iter().enumerate() {
            if gi == 0 && !block_used {
                continue;
            }
            let decl = self.render_conditions(g);
            if gi > 0 {
                self.note(
                    "M0007",
                    &g.key,
                    g.first_line,
                    format!("the attribute `hybridization` override, merged over the protocol block, is written as conditions `{}` (only the fields its measurements read)", g.name),
                );
            }
            self.conditions.push(decl);
        }
        if thermo {
            self.experiment(&groups[0].name)?;
        }
        // The gene_expression block is named on every mapped_genes.
        self.read_sample()?;
        // Pass 2: the measurements.
        let mut dropped_settings: Vec<String> = Vec::new();
        let mut settings_line = 0;
        for ((name, k, attr), gi) in entries.iter().zip(&group_of) {
            let path = format!("attributes.{name}");
            let line = k.line;
            if attr.as_map().is_none() {
                return self.fatal(
                    "M0002",
                    &path,
                    line,
                    "an attribute must be a mapping with `target` and `type`",
                );
            }
            for (key, kk, _) in attr.entries() {
                if !ATTRIBUTE_KEYS.contains(&key.as_str()) {
                    self.warn(
                        "M0003",
                        &format!("{path}.{key}"),
                        kk.line,
                        format!("unknown option `{key}` is ignored by 0.7.0"),
                    );
                }
            }
            let mut kind = attr
                .get("type")
                .map(Node::key_text)
                .unwrap_or_default()
                .to_lowercase();
            if kind == "n_mapped_genes" {
                kind = "mapped_genes".into();
            }
            // `locus_only` of a kmer_count is carried (`scope: locus`): it decides which index
            // the run needs. On another attribute 0.7.0 ignores it with a warning.
            let run_settings: &[&str] = if kind == "kmer_count" {
                &["threads", "size"]
            } else {
                &["threads", "size", "locus_only"]
            };
            for key in run_settings.iter().copied() {
                if attr.get(key).is_some() && !generated {
                    dropped_settings.push(format!("{name}.{key}"));
                    settings_line = if settings_line == 0 {
                        attr.key_line(key)
                    } else {
                        settings_line
                    };
                }
            }
            if kind == "blocks" {
                self.warn(
                    "M0027",
                    &path,
                    line,
                    "the legacy `blocks` attribute has no UPL counterpart and is dropped",
                );
                continue;
            }
            if name == "tm_diff" {
                return self.fatal(
                    "M0002",
                    &path,
                    line,
                    "attributes.tm_diff is reserved for the automatic Tm difference",
                );
            }
            if kind == "difference" {
                let of: Vec<String> = attr
                    .get("of")
                    .and_then(Node::as_seq)
                    .unwrap_or(&[])
                    .iter()
                    .map(Node::key_text)
                    .collect();
                let cols: Vec<Option<usize>> = of
                    .iter()
                    .map(|n| self.columns.get(n).copied().flatten())
                    .collect();
                let (Some(&Some(a)), Some(&Some(b)), 2) = (cols.first(), cols.get(1), cols.len())
                else {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.of"),
                        line,
                        "`of` must name two numeric attributes declared before this one",
                    );
                };
                let (ma, mb) = (self.measures[a].clone(), self.measures[b].clone());
                let upl = self.fresh_named(name, &path, line);
                let decl = Decl::new(
                    path.clone(),
                    format!("measure {upl} = spread({}, {})", ma.upl, mb.upl),
                );
                self.add_measure(
                    name,
                    decl,
                    ma.ty,
                    ma.index_dep || mb.index_dep,
                    "difference",
                );
                continue;
            }
            // The options of the off-target attributes (UPL extension): elsewhere 0.7.0
            // ignores them as unknown options; `exclude` on specificity is an error.
            for key in ["scope", "exclude", "min_bound_pct", "seed", "seed_floor"] {
                if attr.get(key).is_none() || OFFTARGET_ATTRIBUTES.contains(&kind.as_str()) {
                    if key == "exclude" && kind == "specificity" && attr.get(key).is_some() {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.exclude"),
                            attr.key_line(key),
                            "`exclude` applies to offtarget_dg and offtarget_load only: specificity weighs the own sites against the off-target ones",
                        );
                    }
                    continue;
                }
                self.warn(
                    "M0003",
                    &format!("{path}.{key}"),
                    attr.key_line(key),
                    format!("unknown option `{key}` is ignored by 0.7.0 (it applies to offtarget_dg, offtarget_load and specificity only)"),
                );
            }
            let target = attr.get("target").map(Node::key_text).unwrap_or_default();
            let Some((s, dep, sense)) = self.seq_ref(&target)? else {
                return self.fatal("M0002", &format!("{path}.target"), line, format!("attribute target `{target}` is not target_region, a target part, a probe or a probe part"));
            };
            let mut args = vec![s.clone()];
            let ty = match kind.as_str() {
                "gc_content" => MType::Float,
                "length" => MType::Length,
                "self_match" => MType::Float,
                "base_fraction" | "max_homopolymer" | "max_window_count" => {
                    args.extend(self.bases(attr, &path, kind != "max_homopolymer")?);
                    if kind == "max_window_count" {
                        match attr.get("window").and_then(Node::as_int) {
                            Some(w) if w >= 1 => args.push(format!("window: {w} nt")),
                            _ => {
                                return self.fatal(
                                    "M0002",
                                    &format!("{path}.window"),
                                    line,
                                    "window must be a positive integer",
                                )
                            }
                        }
                    }
                    args.extend(self.positions(attr, &path)?);
                    if kind == "base_fraction" {
                        MType::Float
                    } else {
                        MType::Int
                    }
                }
                "annealing_temperature" | "fold_score" => {
                    let g = gi.expect("conditions group");
                    args.push(format!("at: {}", groups[g].name));
                    let method = attr
                        .get("tm_method")
                        .map(Node::key_text)
                        .unwrap_or_default();
                    if !method.is_empty() && method != "primer3" {
                        args.push(format!("method: {method}"));
                    }
                    if kind == "fold_score" {
                        MType::Energy
                    } else {
                        MType::Temp
                    }
                }
                "duplex_dg" | "hairpin_dg" | "bound_fraction" | "dimer_dg" => {
                    // The probe-side sequence as synthesised: a sense target is the site the
                    // probe binds, measured as the probe `rc(...)`.
                    if sense {
                        args[0] = format!("rc({s})");
                    }
                    if let Some(w) = attr.get("with").filter(|n| !n.is_null()) {
                        let name = w.key_text();
                        if kind != "dimer_dg" {
                            return self.fatal(
                                "M0002",
                                &format!("{path}.with"),
                                line,
                                "`with` applies to dimer_dg attributes only",
                            );
                        }
                        match self.seq_ref(&name)? {
                            Some((text, false, _)) if crate::migrate::is_ident(&text) => {
                                args.push(format!("with: {text}"))
                            }
                            _ => {
                                return self.fatal(
                                    "M0002",
                                    &format!("{path}.with"),
                                    line,
                                    format!("`{name}` is not a probe or a declared probe part"),
                                )
                            }
                        }
                    }
                    if kind == "bound_fraction" {
                        MType::Float
                    } else {
                        MType::Energy
                    }
                }
                "offtarget_dg" | "offtarget_load" | "specificity" => {
                    // The probe strand, as for the other thermodynamic attributes.
                    if sense {
                        args[0] = format!("rc({s})");
                    }
                    args.extend(self.offtarget_args(attr, &path, &kind)?);
                    if kind == "offtarget_dg" {
                        MType::Energy
                    } else {
                        MType::Float
                    }
                }
                "rna_dna_dg37" => {
                    let of = attr
                        .get("sequence")
                        .map(Node::key_text)
                        .unwrap_or_else(|| "probe".into());
                    match of.as_str() {
                        "target" => args[0] = format!("rc({s})"),
                        "probe" => {
                            if sense {
                                self.note("M0019", &path, line, format!("`{target}` is the target in sense orientation, read as the probe as in 0.7.0 (the value of the other strand); write `rc({s})` for the duplex the probe forms"));
                            }
                        }
                        _ => {
                            return self.fatal(
                                "M0002",
                                &format!("{path}.sequence"),
                                line,
                                "sequence must be probe or target",
                            )
                        }
                    }
                    MType::Energy
                }
                "mapped_sites" => {
                    if attr.get("aligner").map(Node::key_text).as_deref() != Some("bowtie2") {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.aligner"),
                            line,
                            "mapped_sites needs `aligner: bowtie2` in 0.7.0",
                        );
                    }
                    MType::Int
                }
                "kmer_count" => {
                    if attr.get("aligner").map(Node::key_text).as_deref() != Some("jellyfish") {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.aligner"),
                            line,
                            "kmer_count needs `aligner: jellyfish` in 0.7.0",
                        );
                    }
                    if let Some(kn) = attr.get("kmer_len").filter(|n| !n.is_null()) {
                        match kn.as_int() {
                            Some(v) if v > 0 => args.push(format!("k: {v} nt")),
                            _ => {
                                return self.fatal(
                                    "M0002",
                                    &format!("{path}.kmer_len"),
                                    line,
                                    "kmer_len must be a positive integer",
                                )
                            }
                        }
                    }
                    if let Some(st) = attr.get("strand") {
                        let st = st.key_text();
                        if !["both", "sense", "antisense"].contains(&st.as_str()) {
                            return self.fatal(
                                "M0002",
                                &format!("{path}.strand"),
                                line,
                                "strand must be one of both, sense, antisense",
                            );
                        }
                        args.push(format!("strand: {st}"));
                    }
                    if let Some(lo) = attr.get("locus_only") {
                        match lo.key_text().as_str() {
                            "true" | "True" => args.push("scope: locus".into()),
                            "false" | "False" => {}
                            _ => {
                                return self.fatal(
                                    "M0002",
                                    &format!("{path}.locus_only"),
                                    line,
                                    "locus_only must be true or false",
                                )
                            }
                        }
                    }
                    MType::Int
                }
                "mapped_genes" => {
                    let aligner = attr.get("aligner").map(Node::key_text).unwrap_or_default();
                    match aligner.as_str() {
                        "bowtie" => {
                            let mm = match attr.get("max_mismatches") {
                                None => 2,
                                Some(v) => match v.as_int() {
                                    Some(x) if (0..=3).contains(&x) => x,
                                    _ => {
                                        return self.fatal(
                                            "M0002",
                                            &format!("{path}.max_mismatches"),
                                            line,
                                            "max_mismatches must be an integer from 0 to 3",
                                        )
                                    }
                                },
                            };
                            args.push("method: end_to_end".into());
                            args.push(format!("mismatches: {mm}"));
                        }
                        "bowtie2" => args.push("method: local".into()),
                        _ => return self.fatal(
                            "M0002",
                            &format!("{path}.aligner"),
                            line,
                            "mapped_genes needs `aligner: bowtie` or `aligner: bowtie2` in 0.7.0",
                        ),
                    }
                    let strand = attr
                        .get("strand")
                        .map(Node::key_text)
                        .unwrap_or_else(|| "both".into());
                    if !["both", "sense", "antisense"].contains(&strand.as_str()) {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.strand"),
                            line,
                            "strand must be one of both, sense, antisense",
                        );
                    }
                    args.push(format!("strand: {strand}"));
                    if let Some(ex) = attr.get("exempt_copies").filter(|n| n.truthy()) {
                        // 0.7.0 `copies_settings` stops on anything but true or a mapping of
                        // `kmer` (an integer) and `min_shared` (a number): no default is
                        // put in place of a value that cannot be read.
                        let malformed =
                            match &ex.val {
                                Val::Map(entries) => entries.iter().any(|(key, value)| {
                                    match key.key_text().as_str() {
                                        "kmer" => value.as_int().is_none(),
                                        "min_shared" => value.as_number().is_none(),
                                        _ => true,
                                    }
                                }),
                                _ => ex.as_bool() != Some(true),
                            };
                        if malformed {
                            return self.fatal(
                                "M0002",
                                &format!("{path}.exempt_copies"),
                                attr.key_line("exempt_copies"),
                                "exempt_copies must be true, false or a mapping with kmer (an integer) and/or min_shared (a number)",
                            );
                        }
                        let mut inner = Vec::new();
                        if let Some(kmer) = ex.get("kmer").and_then(Node::as_int) {
                            inner.push(format!("kmer: {kmer} nt"));
                        }
                        if let Some(shared) =
                            ex.get("min_shared").filter(|n| n.as_number().is_some())
                        {
                            inner.push(format!("shared: {}", shared.number_text()));
                        }
                        args.push(format!("exempt: copies({})", inner.join(", ")));
                    }
                    if let Some(oligos) = attr.get("oligos").filter(|n| !n.is_null()) {
                        let mut units = Vec::new();
                        let items = oligos.as_seq().unwrap_or(&[]);
                        for item in items {
                            let names: Vec<String> = match &item.val {
                                Val::Seq(parts) => parts.iter().map(Node::key_text).collect(),
                                _ => vec![item.key_text()],
                            };
                            let mut sites = Vec::new();
                            for n in names {
                                match self.layout.iter().find(|(y, _)| *y == n) {
                                    Some((_, u)) => sites.push(format!("site.{u}")),
                                    None => {
                                        return self.fatal(
                                            "M0002",
                                            &format!("{path}.oligos"),
                                            line,
                                            format!("`{n}` is not a layout part"),
                                        )
                                    }
                                }
                            }
                            units.push(sites.join(" + "));
                        }
                        if units.len() < 2
                            || target.replace(':', ".") != "target_region"
                            || aligner != "bowtie"
                        {
                            return self.fatal("M0002", &format!("{path}.oligos"), line, "oligos lists at least two oligos and needs target: target_region and aligner: bowtie");
                        }
                        args.push(format!("binding: [{}]", units.join(", ")));
                        if let Some(gap) = attr.get("max_gap").and_then(Node::as_int) {
                            args.push(format!("max_gap: {gap} nt"));
                        }
                    }
                    if let Some(gap) = attr.get("max_gap").filter(|n| !n.is_null()) {
                        // 0.7.0 `mapped_genes_settings`.
                        let message = if gap.as_int().is_none_or(|v| v < 0) {
                            Some("max_gap must be a non-negative integer (nt)")
                        } else if attr.get("oligos").filter(|n| !n.is_null()).is_none() {
                            Some("max_gap only applies with oligos")
                        } else {
                            None
                        };
                        if let Some(message) = message {
                            return self.fatal(
                                "M0002",
                                &format!("{path}.max_gap"),
                                attr.key_line("max_gap"),
                                message,
                            );
                        }
                    }
                    if let Some(sample) = &self.sample {
                        args.push(format!("expression: {sample}"));
                    }
                    MType::Int
                }
                "" => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.type"),
                        line,
                        "missing attribute `type`",
                    )
                }
                other => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.type"),
                        line,
                        format!("unknown attribute type `{other}`"),
                    )
                }
            };
            let func = match kind.as_str() {
                "gc_content" => "gc",
                "annealing_temperature" => "tm",
                "fold_score" => "fold",
                other => other,
            };
            let upl = self.fresh_named(name, &path, line);
            let decl = Decl::new(
                path.clone(),
                format!("measure {upl} = {func}({})", args.join(", ")),
            );
            let i = self.add_measure(name, decl, ty, dep, &kind);
            if kind == "mapped_sites" {
                self.py_mapped_sites.push(name.clone());
                self.columns.insert(name.clone(), None);
                self.columns.insert(format!("{name}_num"), Some(i));
                self.renamed_columns.push(format!(
                    "`{name}_num` -> `{upl}`, `{name}` -> `{upl}.sites`"
                ));
            }
        }
        if !dropped_settings.is_empty() {
            self.note(
                "M0020",
                "attributes",
                settings_line,
                format!("back-end and run settings are dropped ({}); `aligner` is kept only as the search method", dropped_settings.join(", ")),
            );
        }
        // The automatic tm_diff column.
        if tm_effective.len() >= 2 {
            let first = tm_effective[0].clone();
            let comparable = tm_effective
                .iter()
                .all(|(_, m, e)| *m == first.1 && *e == first.2);
            let line = attrs.line;
            if comparable {
                let names: Vec<String> = tm_effective
                    .iter()
                    .filter_map(|(n, _, _)| self.columns.get(n).copied().flatten())
                    .map(|i| self.measures[i].upl.clone())
                    .collect();
                let dep = tm_effective
                    .iter()
                    .filter_map(|(n, _, _)| self.columns.get(n).copied().flatten())
                    .any(|i| self.measures[i].index_dep);
                if self.column_is_read("tm_diff") || self.uprobe {
                    let upl = self.fresh("tm_diff");
                    let decl = Decl::new(
                        "columns.tm_diff",
                        format!("measure {upl} = spread({})", names.join(", ")),
                    );
                    self.py_attributes.push(("tm_diff".into(), upl.clone()));
                    self.add_measure("tm_diff", decl, MType::Temp, dep, "difference");
                    self.note("M0018", "attributes", line, "the automatic `tm_diff` column is read by the protocol and is declared as a `spread` measurement");
                } else {
                    self.note("M0018", "attributes", line, format!("0.7.0 adds a `tm_diff` column (max - min of {}); UPL adds nothing unasked: declare `measure tm_diff = spread(...)` to keep it", names.join(", ")));
                }
            }
        }
        if !self.renamed_columns.is_empty() {
            let list = self.renamed_columns.join("; ");
            self.note(
                "M0031",
                "",
                0,
                format!("output columns are named differently in UPL: {list}"),
            );
        }
        Ok(())
    }

    /// `scope`, `exclude`, `min_bound_pct`, `seed`, `seed_floor` of an off-target attribute and the sample of
    /// `gene_expression`, as arguments of `offtarget_dg`, `offtarget_load`, `specificity`.
    fn offtarget_args(&mut self, attr: &Node, path: &str, kind: &str) -> R<Vec<String>> {
        let mut args = Vec::new();
        let scope = attr
            .get("scope")
            .filter(|n| !n.is_null())
            .map(Node::key_text);
        if let Some(scope) = &scope {
            if scope != "transcriptome" && scope != "genome" {
                return self.fatal(
                    "M0002",
                    &format!("{path}.scope"),
                    attr.key_line("scope"),
                    "scope must be transcriptome or genome",
                );
            }
            args.push(format!("scope: {scope}"));
        }
        let genome = scope.as_deref() == Some("genome");
        if let Some(ex) = attr.get("exclude").filter(|n| !n.is_null()) {
            let ex = ex.key_text();
            if ex != "own_gene" && ex != "none" {
                return self.fatal(
                    "M0002",
                    &format!("{path}.exclude"),
                    attr.key_line("exclude"),
                    "exclude must be own_gene or none",
                );
            }
            // `own_gene` is the default: written only when it differs.
            if ex == "none" {
                args.push("exclude: none".into());
            }
        }
        if kind != "offtarget_dg" {
            match (&self.sample, genome) {
                (Some(sample), false) => args.push(format!("expression: {sample}")),
                (Some(_), true) if kind == "offtarget_load" => {
                    self.note("M0017", path, attr.key_line("scope"), "`scope: genome` sums the genome sites unweighted: `gene_expression` is not written on this offtarget_load (`expression:` weighs transcripts only)");
                }
                (_, true) => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.scope"),
                        attr.key_line("scope"),
                        "specificity weighs transcripts by `gene_expression` and has no `scope: genome`; use `scope: transcriptome` or an offtarget_load attribute",
                    )
                }
                (None, false) if kind == "specificity" => {
                    return self.fatal(
                        "M0002",
                        path,
                        attr.key_line("type"),
                        "specificity needs the protocol's `gene_expression`: UPL `specificity` requires an `expression:` sample; add `gene_expression` or use an offtarget_load attribute",
                    )
                }
                (None, false) => {}
            }
        }
        if let Some(v) = attr.get("min_bound_pct").filter(|n| !n.is_null()) {
            match v.as_number() {
                Some(x) if x > 0.0 && x <= 100.0 => {
                    args.push(format!("min_bound: {} %", v.number_text()))
                }
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.min_bound_pct"),
                        attr.key_line("min_bound_pct"),
                        "min_bound_pct must be a number above 0 and at most 100",
                    )
                }
            }
        }
        let seed = attr
            .get("seed")
            .filter(|n| !n.is_null())
            .map(Node::key_text);
        if let Some(seed) = &seed {
            if seed != "exact" && seed != "one_mismatch" {
                return self.fatal(
                    "M0002",
                    &format!("{path}.seed"),
                    attr.key_line("seed"),
                    "seed must be exact or one_mismatch",
                );
            }
            // `exact` is the default: written only when it differs.
            if seed == "one_mismatch" {
                args.push("seed: one_mismatch".into());
            }
        }
        if let Some(v) = attr.get("seed_floor").filter(|n| !n.is_null()) {
            let least = if seed.as_deref() == Some("one_mismatch") {
                12.0
            } else {
                10.0
            };
            match v.as_number() {
                Some(x) if x.fract() == 0.0 && (least..=64.0).contains(&x) => {
                    args.push(format!("seed_floor: {} nt", v.number_text()))
                }
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.seed_floor"),
                        attr.key_line("seed_floor"),
                        format!(
                            "seed_floor must be a whole number of bases from {least} to 64{}",
                            if least > 10.0 {
                                " with seed: one_mismatch (E0535)"
                            } else {
                                ""
                            }
                        ),
                    )
                }
            }
        }
        Ok(args)
    }

    /// Whether a filter, sort, optimizer option or the summary names this column.
    fn column_is_read(&self, name: &str) -> bool {
        fn mentions(node: &Node, name: &str) -> bool {
            match &node.val {
                Val::Str(s) => s
                    .split(|c: char| !(c.is_alphanumeric() || c == '_'))
                    .any(|w| w == name),
                Val::Seq(items) => items.iter().any(|n| mentions(n, name)),
                Val::Map(entries) => entries
                    .iter()
                    .any(|(k, v)| k.key_text() == name || mentions(v, name)),
                _ => false,
            }
        }
        ["post_process", "summary"]
            .iter()
            .any(|k| self.root.get(k).is_some_and(|n| mentions(n, name)))
    }

    fn read_sample(&mut self) -> R<()> {
        let root = self.root;
        let Some(ge) = root.get("gene_expression").filter(|n| !n.is_null()) else {
            return Ok(());
        };
        let line = root.key_line("gene_expression");
        let p = "gene_expression";
        let known = [
            "table",
            "level",
            "gene_column",
            "transcript_column",
            "value_column",
            "min_value",
            "min_fraction_of_target",
            "absent",
        ];
        for (key, k, _) in ge.entries() {
            if !known.contains(&key.as_str()) {
                return self.fatal(
                    "M0002",
                    &format!("{p}.{key}"),
                    k.line,
                    format!("unknown gene_expression field `{key}` (0.7.0 rejects it)"),
                );
            }
        }
        let (Some(table), Some(min_value)) = (
            ge.get("table").and_then(Node::as_str),
            ge.get("min_value").filter(|n| n.as_number().is_some()),
        ) else {
            return self.fatal(
                "M0002",
                p,
                line,
                "gene_expression needs `table` (a file path) and `min_value` (a number)",
            );
        };
        let level = ge
            .get("level")
            .map(Node::key_text)
            .unwrap_or_else(|| "gene".into());
        let mut decl = Decl::new(p, "");
        let mut args = vec![format!("file: {}", quote(table))];
        match level.as_str() {
            "gene" => {}
            "transcript" => args.push("level: transcripts".into()),
            _ => {
                return self.fatal(
                    "M0002",
                    &format!("{p}.level"),
                    line,
                    "level must be gene or transcript",
                )
            }
        }
        let ids: Vec<String> = match ge
            .get(if level == "gene" {
                "gene_column"
            } else {
                "transcript_column"
            })
            .map(|n| &n.val)
        {
            Some(Val::Str(s)) => vec![s.clone()],
            Some(Val::Seq(items)) => items.iter().map(Node::key_text).collect(),
            _ => Vec::new(),
        };
        if ids.is_empty() {
            self.warn("M0005", p, line, "0.7.0 finds the id column(s) by reading the expression table; UPL needs `ids`: a placeholder is written");
            Self::todo(&mut decl, "name the id column(s) of the expression table in `ids` (0.7.0 detected them from the file)");
            args.push("ids: [\"TODO\"]".into());
        } else {
            args.push(format!(
                "ids: [{}]",
                ids.iter().map(|s| quote(s)).collect::<Vec<_>>().join(", ")
            ));
        }
        match ge.get("value_column").and_then(Node::as_str) {
            Some(v) => args.push(format!("value: {}", quote(v))),
            None => {
                self.warn("M0005", p, line, "0.7.0 uses the only numeric column of the expression table; UPL needs `value`: a placeholder is written");
                Self::todo(&mut decl, "name the value column of the expression table in `value` (0.7.0 used its only numeric column)");
                args.push("value: \"TODO\"".into());
            }
        }
        args.push(format!("min_value: {}", min_value.number_text()));
        if let Some(f) = ge
            .get("min_fraction_of_target")
            .filter(|n| n.as_number().is_some())
        {
            args.push(format!("min_fraction_of_target: {}", f.number_text()));
        }
        match ge.get("absent").map(Node::key_text).as_deref() {
            None | Some("count") => {}
            Some("ignore") => args.push("absent: ignore".into()),
            Some(_) => {
                return self.fatal(
                    "M0002",
                    &format!("{p}.absent"),
                    line,
                    "absent must be count or ignore",
                )
            }
        }
        let name = self.fresh("expressed");
        decl.text = format!("sample {name}({})", args.join(", "));
        self.sample = Some(name.clone());
        self.sample_decl = Some(decl);
        self.note("M0017", p, line, format!("0.7.0 applies `gene_expression` to every mapped_genes attribute implicitly; UPL names the sample: `expression: {name}` is written on each (and on each offtarget_load and specificity of the transcriptome)"));
        Ok(())
    }

    /// A numeric measurement usable before selection, for an option that names a column.
    fn numeric(&mut self, name: &str, path: &str, line: usize, what: &str) -> Option<String> {
        match self.column(name) {
            // The `uprobe` profile does as 0.7.0: the value under provisional numbering.
            Some(i) if self.measures[i].index_dep && self.uprobe => {
                self.warn("M0014", path, line, format!("{what} `{name}` reads an attribute that depends on `probe_index`: it is applied to provisional values (each candidate numbered in extraction order within its target); the final table holds the values recomputed with the final probe numbers, which the filters did not check"));
                Some(self.measures[i].upl.clone())
            }
            Some(i) if self.measures[i].index_dep => {
                let upl = self.measures[i].upl.clone();
                self.warn("M0014", path, line, format!("{what} `{name}` depends on `probe_index`: 0.7.0 reads the value under extraction-order numbering, UPL cannot read `{upl}` before selection; it is left out"));
                None
            }
            Some(i) => Some(self.measures[i].upl.clone()),
            None => {
                self.warn("M0011", path, line, format!("{what} `{name}` is not a column of the candidate table (no such attribute): U-Probe skips it silently; it is left out"));
                None
            }
        }
    }

    fn read_filters(&mut self, filters: &Node) -> R<()> {
        for (fname, k, f) in filters.entries() {
            let path = format!("post_process.filters.{fname}");
            let line = k.line;
            if f.as_map().is_none() {
                self.note(
                    "M0008",
                    &path,
                    line,
                    "a filter without `condition` does nothing in 0.7.0 and is dropped",
                );
                continue;
            }
            if f.get("type").map(Node::key_text).as_deref() == Some("sequence_pattern") {
                self.sequence_filter(&fname, f, &path, line)?;
                continue;
            }
            let conditions: Vec<(String, usize)> =
                match f.get("condition").map(|c| (&c.val, c.line)) {
                    Some((Val::Str(s), l)) => vec![(s.clone(), l)],
                    Some((Val::Seq(items), _)) => {
                        items.iter().map(|c| (c.key_text(), c.line)).collect()
                    }
                    _ => {
                        self.note(
                            "M0008",
                            &path,
                            line,
                            "a filter without `condition` does nothing in 0.7.0 and is dropped",
                        );
                        continue;
                    }
                };
            for (cond, cline) in conditions {
                let cmps = match parse_condition(&cond) {
                    Ok(x) => x,
                    Err(why) => {
                        return self.fatal(
                            "M0002",
                            &path,
                            cline,
                            format!("U-Probe fails on the condition `{cond}`: {why}"),
                        )
                    }
                };
                // Translate every comparison, then join a lower and an upper bound into a range.
                let mut done: Vec<(String, String, String)> = Vec::new();
                for c in &cmps {
                    if self.column(&c.col).is_none() {
                        return self.fatal(
                            "M0002",
                            &path,
                            cline,
                            format!("U-Probe fails the run on this filter: no column `{}` to compare with {} {} (filters read attributes and other columns of the candidate table)", c.col, c.op, c.value),
                        );
                    }
                    if matches!(c.col.as_str(), "target_start" | "target_end")
                        && self
                            .targets
                            .iter()
                            .all(|t| matches!(t.kind, crate::migrate::TargetKind::Literal(_)))
                    {
                        self.warn("M0011", &path, cline, format!("`{}` exists only for gene and region targets: with literal sequences only, U-Probe leaves the comparison out with a warning; it is left out", c.col));
                        continue;
                    }
                    let Some(upl) = self.numeric(&c.col, &path, cline, "the filter column") else {
                        continue;
                    };
                    let col = self.column(&c.col).unwrap();
                    let ty = self.measures[col].ty;
                    let mut op = c.op.clone();
                    let mut value = c.value.clone();
                    if ty == MType::Int && value.contains('.') {
                        let x: f64 = value.parse().unwrap_or(0.0);
                        if x.fract() == 0.0 {
                            value = format!("{}", x as i64);
                        } else {
                            let (new_op, v) = match op.as_str() {
                                "<=" | "<" => ("<=", x.floor()),
                                ">=" | ">" => (">=", x.ceil()),
                                _ => {
                                    self.warn("M0029", &path, cline, format!("`{} == {value}` never holds for a count; the comparison is left out", c.col));
                                    continue;
                                }
                            };
                            op = new_op.to_string();
                            value = format!("{}", v as i64);
                        }
                    }
                    let unit = match ty {
                        MType::Temp => " C",
                        MType::Energy => " kcal/mol",
                        MType::Length => " nt",
                        _ => "",
                    };
                    done.push((upl, op, format!("{value}{unit}")));
                }
                let mut i = 0;
                while i < done.len() {
                    let (upl, op, value) = done[i].clone();
                    let partner = done.iter().enumerate().position(|(j, (u, o, _))| {
                        j > i
                            && *u == upl
                            && ((op == ">=" && o == "<=") || (op == "<=" && o == ">="))
                    });
                    let single = done.iter().filter(|(u, _, _)| *u == upl).count() == 2;
                    let num = |s: &str| {
                        s.split(' ')
                            .next()
                            .unwrap_or("")
                            .parse::<f64>()
                            .unwrap_or(f64::NAN)
                    };
                    let text = match partner {
                        Some(j) if single => {
                            let other = done[j].2.clone();
                            let (low, high) = if op == ">=" {
                                (value.clone(), other)
                            } else {
                                (other, value.clone())
                            };
                            if num(&low) <= num(&high) {
                                done.remove(j);
                                format!("require {upl} in {low} .. {high}")
                            } else {
                                format!("require {upl} {op} {value}")
                            }
                        }
                        _ => format!("require {upl} {op} {value}"),
                    };
                    self.requires.push(Decl::new(path.clone(), text));
                    i += 1;
                }
            }
        }
        Ok(())
    }

    fn sequence_filter(&mut self, fname: &str, f: &Node, path: &str, line: usize) -> R<()> {
        let target = f.get("target").map(Node::key_text).unwrap_or_default();
        let Some((s, dep, _)) = self.seq_ref(&target)? else {
            return self.fatal(
                "M0002",
                &format!("{path}.target"),
                line,
                format!("sequence filter target `{target}` is not a sequence column (0.7.0 fails)"),
            );
        };
        let patterns: Vec<String> = f
            .get("exclude_patterns")
            .and_then(Node::as_seq)
            .unwrap_or(&[])
            .iter()
            .map(Node::key_text)
            .collect();
        if patterns.is_empty() || patterns.iter().any(String::is_empty) {
            return self.fatal(
                "M0002",
                &format!("{path}.exclude_patterns"),
                line,
                "a sequence filter requires non-empty exclude_patterns",
            );
        }
        if dep && self.uprobe {
            self.warn("M0014", path, line, format!("the filter reads `{target}`, which depends on `probe_index`: it is applied to the sequence built with provisional numbers (each candidate numbered in extraction order within its target), not to the final one"));
        } else if dep {
            self.warn("M0014", path, line, format!("the filter reads `{target}`, which depends on `probe_index`; UPL cannot read it before selection and the filter is left out"));
            return Ok(());
        }
        let mut branches = Vec::new();
        let mut unknown_base = false;
        let mut failed = Vec::new();
        for p in &patterns {
            match pattern::rewrite(p) {
                Ok(Rewritten::Pattern(b)) => branches.push(b),
                Ok(Rewritten::UnknownBase) => unknown_base = true,
                Err(why) => failed.push(format!("`{p}`: {why}")),
            }
        }
        let rewritten = patterns.iter().any(|p| !branches.contains(p));
        if !branches.is_empty() {
            let upl = self.fresh_named(fname, path, line);
            let pat = branches.join("|");
            let decl = Decl::new(
                path,
                format!("measure {upl} = matches({s}, {})", quote(&pat)),
            );
            self.add_measure(
                &format!("filters.{fname}"),
                decl,
                MType::Bool,
                false,
                "matches",
            );
            let mut req = Decl::new(path, format!("require not {upl}"));
            if !failed.is_empty() {
                Self::todo(
                    &mut req,
                    &format!(
                        "exclude_patterns without a base pattern were left out: {}",
                        failed.join("; ")
                    ),
                );
            }
            self.requires.push(req);
            if rewritten {
                self.note("M0022", path, line, format!("exclude_patterns (Python regular expressions, case-insensitive) are rewritten as the base pattern \"{pat}\""));
            }
        }
        if unknown_base {
            let upl = self.fresh(&format!("{fname}_definite"));
            let decl = Decl::new(path, format!("measure {upl} = matches({s}, \"^N{{1,}}$\")"));
            self.add_measure(
                &format!("filters.{fname}.definite"),
                decl,
                MType::Bool,
                false,
                "matches",
            );
            self.requires
                .push(Decl::new(path, format!("require {upl}")));
            self.note("M0022", path, line, "the pattern `N` (an unknown base) is written as `require` of `matches(s, \"^N{1,}$\")`: only A, C, G, T; this also rejects other ambiguity codes (R, Y, ...), which 0.7.0 lets pass");
        }
        if !failed.is_empty() {
            self.warn(
                "M0023",
                path,
                line,
                format!(
                    "no base pattern for {}; the pattern is left out of the requirement",
                    failed.join("; ")
                ),
            );
            if branches.is_empty() {
                self.header.push(format!("TODO(migrate): filter `{fname}` on `{target}` has exclude_patterns without a base pattern: {}", failed.join("; ")));
            }
        }
        Ok(())
    }

    /// The sort keys U-Probe applies: the keys that are columns, each in its own direction
    /// (`sort_table`); a key that is no column is dropped (`M0011`).
    fn sort_keys(&mut self, sorts: &Node, for_pool: bool) -> Vec<String> {
        let path = "post_process.sorts";
        let mut listed: Vec<(String, bool, usize)> = Vec::new();
        for (option, ascending) in [("is_ascending", true), ("is_descending", false)] {
            for key in sorts.get(option).and_then(Node::as_seq).unwrap_or(&[]) {
                listed.push((key.key_text(), ascending, key.line));
            }
        }
        let mut keys: Vec<String> = Vec::new();
        for (name, own_direction, line) in &listed {
            let upl = if for_pool {
                self.column(name)
                    .filter(|i| !self.measures[*i].index_dep)
                    .map(|i| self.measures[i].upl.clone())
            } else {
                self.numeric(name, path, *line, "the sort key")
            };
            let Some(upl) = upl else { continue };
            let ascending = *own_direction;
            if keys.iter().any(|k| k.starts_with(&format!("{upl} "))) {
                continue;
            }
            keys.push(format!(
                "{upl} {}",
                if ascending { "ascending" } else { "descending" }
            ));
        }
        keys
    }

    fn per_target(
        &mut self,
        config: &Node,
        options: &[&str],
        path: &str,
    ) -> (Option<i64>, Vec<String>) {
        let count = config.get("number_desired").and_then(Node::as_int);
        let mut per = Vec::new();
        for (key, k, v) in config.entries() {
            if options.contains(&key.as_str()) || key == "enabled" || key == "number_desired" {
                continue;
            }
            let Some(n) = v.get("number_desired").and_then(Node::as_int) else {
                continue;
            };
            if self.targets.iter().any(|t| t.name == key) {
                per.push(format!("{}: {n}", name_tok(&key)));
            } else {
                self.note(
                    "M0008",
                    &format!("{path}.{key}"),
                    k.line,
                    format!(
                        "`{key}` is not a target of the protocol; its number_desired is dropped"
                    ),
                );
            }
        }
        (count, per)
    }

    /// `strategy`, `oligos` and `allowed_interactions` of `cross_hybridization` and
    /// `dimer_limit`, as UPL arguments.
    fn pair_step_args(&mut self, ch: &Node, path: &str, line: usize, step: &str) -> R<Vec<String>> {
        let mut args = Vec::new();
        match ch.get("strategy").map(Node::key_text).as_deref() {
            None => {}
            Some("remove_by_degree") => args.push("strategy: by_degree".into()),
            Some("remove_by_larger_region") => args.push("strategy: by_larger_region".into()),
            Some(_) => {
                return self.fatal(
                    "M0002",
                    &format!("{path}.strategy"),
                    line,
                    "strategy must be remove_by_degree or remove_by_larger_region",
                )
            }
        }
        let listed: Vec<String> = match ch.get("oligos").and_then(Node::as_seq) {
            Some(items) => items.iter().map(Node::key_text).collect(),
            None => self
                .nodes
                .iter()
                .filter(|n| n.top)
                .map(|n| n.path.clone())
                .collect(),
        };
        let mut oligos = Vec::new();
        for o in &listed {
            match self.seq_ref(o)? {
                Some((text, false, false)) => oligos.push(text),
                Some((_, true, _)) => {
                    self.warn("M0014", &format!("{path}.oligos"), line, format!("`{o}` depends on `probe_index`; UPL cannot read it during selection and it is left out of `oligos`"));
                }
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.oligos"),
                        line,
                        format!("`{o}` is not a probe or probe part"),
                    )
                }
            }
        }
        if oligos.is_empty() {
            return self.fatal(
                "M0034",
                &format!("{path}.oligos"),
                line,
                format!("not expressible: every sequence of `{step}` depends on `probe_index`"),
            );
        }
        args.push(format!("oligos: [{}]", oligos.join(", ")));
        let mut allow = Vec::new();
        for rule in ch
            .get("allowed_interactions")
            .and_then(Node::as_seq)
            .unwrap_or(&[])
        {
            let parts: Vec<String> = rule
                .get("parts")
                .and_then(Node::as_seq)
                .unwrap_or(&[])
                .iter()
                .map(Node::key_text)
                .collect();
            let scope = rule.get("scope").map(Node::key_text).unwrap_or_default();
            let func = match (scope.as_str(), parts.len()) {
                ("unit", 2) => "within_unit",
                ("pool", 2) => "across_pool",
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.allowed_interactions"),
                        rule.line,
                        "an allowed interaction is {parts: [a, b], scope: unit | pool}",
                    )
                }
            };
            let mut refs = Vec::new();
            for part in &parts {
                match self.seq_ref(part)? {
                    Some((text, _, false)) => refs.push(text),
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.allowed_interactions"),
                            rule.line,
                            format!("`{part}` is not a probe or probe part"),
                        )
                    }
                }
            }
            allow.push(format!("{func}({})", refs.join(", ")));
        }
        if !allow.is_empty() {
            args.push(format!("allow: [{}]", allow.join(", ")));
        }
        Ok(args)
    }

    fn read_steps(&mut self, pp: &Node) -> R<()> {
        let p = "post_process";
        let line_of = |name: &str| pp.key_line(name);
        let sorts = pp.get("sorts").filter(|n| n.truthy()).cloned();
        // avoid_otp
        if let Some(otp) = pp.get("avoid_otp").filter(|n| n.truthy()) {
            let path = format!("{p}.avoid_otp");
            let line = line_of("avoid_otp");
            let sites: Vec<String> = self
                .measures
                .iter()
                .filter(|m| m.kind == "mapped_sites" && !m.index_dep)
                .map(|m| m.upl.clone())
                .collect();
            if sites.is_empty() {
                self.note("M0008", &path, line, "`avoid_otp` finds no mapped_sites attribute: 0.7.0 logs an error and skips the step; it is dropped");
            } else {
                // 0.7.0 pools the hits of every mapped_sites attribute; so does a list.
                let sites_arg = match &sites[..] {
                    [one] => one.clone(),
                    many => format!("[{}]", many.join(", ")),
                };
                // One step per group of targets with the same settings.
                let mut groups: Vec<(String, Vec<String>)> = Vec::new();
                for (target, k, cfg) in otp.entries() {
                    if !self.targets.iter().any(|t| t.name == target) {
                        self.note("M0008", &format!("{path}.{target}"), k.line, format!("`{target}` is not a target of the protocol: 0.7.0 finds no probes for it and skips it"));
                        continue;
                    }
                    let regions: Vec<String> = cfg
                        .get("target_regions")
                        .and_then(Node::as_seq)
                        .unwrap_or(&[])
                        .iter()
                        .map(|r| quote(&r.key_text()))
                        .collect();
                    let mut settings = Vec::new();
                    if let Some(d) = cfg.get("density_thresh").filter(|n| !n.is_null()) {
                        match d.as_floatish() {
                            Some(x) => settings.push(format!(
                                "density: {}",
                                if d.as_number().is_some() {
                                    d.number_text()
                                } else {
                                    fmt_float(x)
                                }
                            )),
                            None => {
                                return self.fatal(
                                    "M0002",
                                    &format!("{path}.{target}.density_thresh"),
                                    d.line,
                                    "density_thresh must be a number",
                                )
                            }
                        }
                    }
                    if let Some(range) = cfg.get("search_range").filter(|n| !n.is_null()) {
                        match range
                            .as_seq()
                            .map(|r| r.iter().filter_map(Node::as_floatish).collect::<Vec<_>>())
                            .as_deref()
                        {
                            Some([a, b])
                                if *a <= 0.0
                                    && *b >= 0.0
                                    && a.fract() == 0.0
                                    && b.fract() == 0.0 =>
                            {
                                settings.push(format!("upstream: {} nt", (-*a) as i64));
                                settings.push(format!("downstream: {} nt", *b as i64));
                            }
                            _ => {
                                return self.fatal("M0034", &format!("{path}.{target}.search_range"), range.line, "not expressible: `search_range` must be [-upstream, downstream] in whole nucleotides around the hit for `avoid_clusters(upstream:, downstream:)`");
                            }
                        }
                    }
                    if cfg.get("avoid_target_overlap").and_then(Node::as_bool) == Some(false) {
                        settings.push("overlap_target: false".into());
                    }
                    let entry = format!("{}: [{}]", quote(&target), regions.join(", "));
                    let key = settings.join(", ");
                    match groups.iter_mut().find(|(k, _)| *k == key) {
                        Some((_, entries)) => entries.push(entry),
                        None => groups.push((key, vec![entry])),
                    }
                }
                for (settings, entries) in groups {
                    let mut text = format!(
                        "avoid_clusters({}, on_target: {{{}}}",
                        sites_arg,
                        entries.join(", ")
                    );
                    if !settings.is_empty() {
                        text.push_str(&format!(", {settings}"));
                    }
                    text.push(')');
                    self.steps.push(Decl::new(path.clone(), text));
                }
            }
        }
        // remove_overlap
        if let Some(ro) = pp.get("remove_overlap").filter(|n| n.truthy()) {
            let path = format!("{p}.remove_overlap");
            let line = line_of("remove_overlap");
            let gap = match ro.get("location_interval") {
                None => 0,
                Some(v) => match v.as_int() {
                    Some(x) => x,
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.location_interval"),
                            line,
                            "location_interval must be an integer",
                        )
                    }
                },
            };
            // A negative interval lets kept windows share up to that many bases.
            let mut text = if gap < 0 {
                format!("spacing(overlap: {} nt", -gap)
            } else {
                format!("spacing({gap} nt")
            };
            if let Some(prefer) = ro.get("prefer").filter(|n| !n.is_null()) {
                match self.column(&prefer.key_text()) {
                    Some(i) if !self.measures[i].index_dep => {
                        text.push_str(&format!(", prefer: {}", self.measures[i].upl))
                    }
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.prefer"),
                            line,
                            format!(
                                "remove_overlap.prefer: no column `{}` (0.7.0 fails)",
                                prefer.key_text()
                            ),
                        )
                    }
                }
            }
            text.push(')');
            self.steps.push(Decl::new(path, text));
        }
        // off_target_pool, ranked by the sort keys
        if let Some(pool) = pp.get("off_target_pool").filter(|n| n.truthy()) {
            let path = format!("{p}.off_target_pool");
            let line = line_of("off_target_pool");
            let names: Vec<String> = match pool.get("attribute").map(|n| &n.val) {
                Some(Val::Str(s)) => vec![s.clone()],
                Some(Val::Seq(items)) => items.iter().map(Node::key_text).collect(),
                _ => Vec::new(),
            };
            let mut ms = Vec::new();
            for n in &names {
                match self.columns.get(n).copied().flatten() {
                    Some(i) if self.measures[i].kind == "mapped_genes" => {
                        ms.push(self.measures[i].upl.clone())
                    }
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.attribute"),
                            line,
                            format!(
                                "off_target_pool.attribute `{n}` is not a mapped_genes attribute"
                            ),
                        )
                    }
                }
            }
            let limit = pool
                .get("max_probes_per_gene")
                .and_then(Node::as_int)
                .filter(|x| *x >= 0);
            let (Some(limit), false) = (limit, ms.is_empty()) else {
                return self.fatal(
                    "M0002",
                    &path,
                    line,
                    "off_target_pool needs `attribute` and an integer `max_probes_per_gene` >= 0",
                );
            };
            // 0.7.0 `rank_order`: the pool is visited by the sort keys, each in its own
            // direction, while the rows stay where they are (`sorts` itself runs last).
            let rank = match &sorts {
                Some(sorts) => self.sort_keys(sorts, true),
                None => Vec::new(),
            };
            let rank = if rank.is_empty() {
                String::new()
            } else {
                self.note("M0010", &path, line, "`off_target_pool` ranks candidates by `sorts`, which 0.7.0 runs later: the keys are written as `rank:` of `pool_limit`");
                format!(", rank: [{}]", rank.join(", "))
            };
            self.steps.push(Decl::new(
                path,
                format!("pool_limit({}, max_per_gene: {limit}{rank})", ms.join(", ")),
            ));
        }
        // offtarget_pool (UPL extension, `yaml-mapping.md` 1), ranked by the sort keys
        if step_enabled(pp, "offtarget_pool") {
            let op = pp.get("offtarget_pool").unwrap();
            let path = format!("{p}.offtarget_pool");
            let line = line_of("offtarget_pool");
            for (key, k, _) in op.entries() {
                if !OFFTARGET_POOL_OPTIONS.contains(&key.as_str()) {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.{key}"),
                        k.line,
                        format!("unknown offtarget_pool option `{key}`"),
                    );
                }
            }
            let name = op.get("attribute").map(Node::key_text).unwrap_or_default();
            let m = match self.columns.get(&name).copied().flatten() {
                Some(i)
                    if ["offtarget_load", "specificity"]
                        .contains(&self.measures[i].kind.as_str()) =>
                {
                    self.measures[i].upl.clone()
                }
                _ => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.attribute"),
                        line,
                        format!(
                            "offtarget_pool.attribute `{name}` is not an offtarget_load or specificity attribute"
                        ),
                    )
                }
            };
            let mut args = vec![m.clone()];
            for key in ["max_probes", "min_value"] {
                let Some(v) = op.get(key).filter(|n| !n.is_null()) else {
                    continue;
                };
                match v.as_number() {
                    Some(x) if x >= 0.0 => args.push(format!("{key}: {}", v.number_text())),
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.{key}"),
                            op.key_line(key),
                            format!("{key} must be a number >= 0"),
                        )
                    }
                }
            }
            if op.get("min_value").is_some_and(|n| !n.is_null()) {
                let sampled = self.measure_decls.iter().any(|d| {
                    d.text.starts_with(&format!("measure {m} =")) && d.text.contains("expression: ")
                });
                if !sampled {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.min_value"),
                        op.key_line("min_value"),
                        format!("offtarget_pool.min_value compares the expression of off-target transcripts, but `{name}` has no sample: add `gene_expression` (with `scope: transcriptome`) or leave `min_value` out"),
                    );
                }
            }
            let rank = match &sorts {
                Some(sorts) => self.sort_keys(sorts, true),
                None => Vec::new(),
            };
            if !rank.is_empty() {
                self.note("M0010", &path, line, "`offtarget_pool` ranks candidates by `sorts`, which runs later: the keys are written as `rank:` of `offtarget_pool`");
                args.push(format!("rank: [{}]", rank.join(", ")));
            }
            self.steps.push(Decl::new(
                path,
                format!("offtarget_pool({})", args.join(", ")),
            ));
        }
        // cross_hybridization
        if step_enabled(pp, "cross_hybridization") {
            let ch = pp.get("cross_hybridization").unwrap();
            let path = format!("{p}.cross_hybridization");
            let line = line_of("cross_hybridization");
            for (key, k, _) in ch.entries() {
                if !CROSS_OPTIONS.contains(&key.as_str()) && key != "enabled" {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.{key}"),
                        k.line,
                        format!("unknown cross_hybridization option `{key}` (0.7.0 rejects it)"),
                    );
                }
            }
            if ch.get("aligner").is_some_and(|a| a.key_text() != "blastn") {
                return self.fatal(
                    "M0002",
                    &format!("{path}.aligner"),
                    line,
                    "cross_hybridization supports `aligner: blastn` only",
                );
            }
            let mut args = Vec::new();
            for (key, upl, unit) in [
                ("perc_identity", "identity", " %"),
                ("coverage", "coverage", " %"),
                ("min_alignment_length", "min_length", " nt"),
            ] {
                if let Some(v) = ch.get(key).filter(|n| n.as_number().is_some()) {
                    args.push(format!("{upl}: {}{unit}", v.number_text()));
                }
            }
            args.extend(self.pair_step_args(ch, &path, line, "cross_hybridization")?);
            self.steps.push(Decl::new(
                path,
                format!("cross_hybridization({})", args.join(", ")),
            ));
        }
        // dimer_limit (UPL extension, `yaml-mapping.md` 1)
        if step_enabled(pp, "dimer_limit") {
            let dl = pp.get("dimer_limit").unwrap();
            let path = format!("{p}.dimer_limit");
            let line = line_of("dimer_limit");
            for (key, k, _) in dl.entries() {
                if !DIMER_OPTIONS.contains(&key.as_str()) {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.{key}"),
                        k.line,
                        format!("unknown dimer_limit option `{key}`"),
                    );
                }
            }
            let mut args = Vec::new();
            if let Some(v) = dl.get("max_bound_pct").filter(|n| !n.is_null()) {
                match v.as_number() {
                    Some(x) if x > 0.0 && x <= 100.0 => {
                        args.push(format!("max_bound: {} %", v.number_text()))
                    }
                    _ => {
                        return self.fatal(
                            "M0002",
                            &format!("{path}.max_bound_pct"),
                            line,
                            "max_bound_pct must be a number above 0 and at most 100",
                        )
                    }
                }
            }
            args.extend(self.pair_step_args(dl, &path, line, "dimer_limit")?);
            self.steps
                .push(Decl::new(path, format!("dimer_limit({})", args.join(", "))));
        }
        // equal_space
        if step_enabled(pp, "equal_space") {
            let es = pp.get("equal_space").unwrap();
            let path = format!("{p}.equal_space");
            let (count, per) = self.per_target(es, &[], &path);
            let mut args = Vec::new();
            args.extend(count.map(|c| c.to_string()));
            if !per.is_empty() {
                args.push(format!("per_target: {{{}}}", per.join(", ")));
            }
            if args.is_empty() {
                self.note(
                    "M0008",
                    &path,
                    line_of("equal_space"),
                    "`equal_space` without a number_desired keeps every candidate and is dropped",
                );
            } else {
                self.steps
                    .push(Decl::new(path, format!("take_evenly({})", args.join(", "))));
            }
        }
        // homogeneity
        if step_enabled(pp, "homogeneity") {
            let h = pp.get("homogeneity").unwrap();
            let path = format!("{p}.homogeneity");
            let line = line_of("homogeneity");
            let (count, per) = self.per_target(h, HOMOGENEITY_OPTIONS, &path);
            let mut args = Vec::new();
            args.extend(count.map(|c| c.to_string()));
            if !per.is_empty() {
                args.push(format!("per_target: {{{}}}", per.join(", ")));
            }
            let mut by = Vec::new();
            for (name, k, w) in h.get("properties").map(Node::entries).unwrap_or_default() {
                match (self.column(&name), w.as_number()) {
                    (Some(i), Some(_)) if !self.measures[i].index_dep => by.push(format!("{}: {}", self.measures[i].upl, w.number_text())),
                    _ => return self.fatal("M0002", &format!("{path}.properties.{name}"), k.line, "properties must map attribute columns to weights (0.7.0 rejects an unknown column)"),
                }
            }
            if by.is_empty() || (count.is_none() && per.is_empty()) {
                return self.fatal(
                    "M0002",
                    &path,
                    line,
                    "homogeneity needs number_desired and non-empty properties",
                );
            }
            args.push(format!("by: {{{}}}", by.join(", ")));
            match h.get("normalization").map(Node::key_text).as_deref() {
                None => {}
                Some(n @ ("minmax" | "zscore" | "none")) => args.push(format!("normalize: {n}")),
                Some(_) => {
                    return self.fatal(
                        "M0002",
                        &format!("{path}.normalization"),
                        line,
                        "normalization must be minmax, zscore or none",
                    )
                }
            }
            if let Some(n) = h.get("n_iterations").and_then(Node::as_int) {
                args.push(format!("iterations: {n}"));
            }
            let mut decl = Decl::new(path.clone(), "");
            match h.get("random_seed").and_then(Node::as_int) {
                Some(seed) => args.push(format!("seed: {seed}")),
                None => {
                    self.warn("M0021", &format!("{path}.random_seed"), line, "`homogeneity` without `random_seed` gives a different set on each 0.7.0 run; UPL requires a seed: `seed: 0` is written");
                    Self::todo(
                        &mut decl,
                        "0.7.0 ran unseeded (a different set each run); choose the seed",
                    );
                    args.push("seed: 0".into());
                }
            }
            decl.text = format!("take_uniform({})", args.join(", "));
            self.steps.push(decl);
        }
        // sorts
        if let Some(sorts) = &sorts {
            for (key, k, _) in sorts.entries() {
                if !["is_ascending", "is_descending"].contains(&key.as_str()) {
                    self.warn(
                        "M0003",
                        &format!("{p}.sorts.{key}"),
                        k.line,
                        format!("unknown sort key `{key}` is ignored by 0.7.0"),
                    );
                }
            }
            let keys = self.sort_keys(sorts, false);
            if !keys.is_empty() {
                self.steps.push(Decl::new(
                    format!("{p}.sorts"),
                    format!("order({})", keys.join(", ")),
                ));
            }
        }
        // isoform_coverage
        if step_enabled(pp, "isoform_coverage") {
            let ic = pp.get("isoform_coverage").unwrap();
            let path = format!("{p}.isoform_coverage");
            let text = match ic.get("min_probes_per_isoform").and_then(Node::as_int) {
                Some(n) => format!("isoform_coverage(min_probes: {n})"),
                None => "isoform_coverage()".to_string(),
            };
            self.steps.push(Decl::new(path, text));
        }
        Ok(())
    }

    fn read_summary(&mut self, summary: &Node) -> R<()> {
        let p = "summary";
        if summary.as_map().is_none() {
            return self.fatal(
                "M0002",
                p,
                summary.line,
                "`summary` must be a mapping with report_name and attributes",
            );
        }
        let mut args = Vec::new();
        let mut stats: Vec<Vec<String>> = Vec::new();
        let mut columns = Vec::new();
        let mut extras = Vec::new();
        let mut visit = |mig: &mut Self, name: String, line: usize, options: Option<&Node>| {
            match mig.column(&name) {
                Some(i) if mig.measures[i].ty != MType::Bool => {
                    let upl = mig.measures[i].upl.clone();
                    if !columns.contains(&upl) {
                        columns.push(upl);
                    }
                }
                _ => mig.warn("M0011", &format!("{p}.attributes"), line, format!("summary attribute `{name}` is not a numeric column of the candidate table; it is left out")),
            }
            if let Some(o) = options {
                if let Some(s) = o.get("stats").and_then(Node::as_seq) {
                    stats.push(s.iter().map(Node::key_text).collect());
                }
                for key in ["group_by_target", "visualizations"] {
                    if o.get(key).is_some() && !extras.contains(&key) {
                        extras.push(key);
                    }
                }
            }
        };
        let attributes = summary.get("attributes").filter(|n| !n.is_null());
        match attributes.map(|a| &a.val) {
            Some(Val::Seq(items)) => {
                for item in items {
                    match &item.val {
                        Val::Map(_) => {
                            for (name, k, o) in item.entries() {
                                visit(self, name, k.line, Some(o));
                            }
                        }
                        _ => visit(self, item.key_text(), item.line, None),
                    }
                }
            }
            Some(Val::Map(_)) => {
                for (name, k, o) in attributes.unwrap().entries() {
                    visit(self, name, k.line, Some(o));
                }
            }
            _ => {}
        }
        if attributes.is_some() {
            args.push(format!("columns: [{}]", columns.join(", ")));
        } else {
            self.note("M0030", p, summary.line, "`summary` lists no attributes; the UPL default (every numeric measurement) applies");
        }
        if !extras.is_empty() {
            self.note(
                "M0030",
                &format!("{p}.attributes"),
                summary.line,
                format!(
                    "per-attribute {} have no UPL counterpart (report layout) and are dropped",
                    extras.join(", ")
                ),
            );
        }
        if !stats.is_empty() {
            let mut union: Vec<&str> = Vec::new();
            for s in STATS {
                if stats.iter().any(|l| l.iter().any(|x| x == s)) {
                    union.push(s);
                }
            }
            if stats.iter().any(|l| l.len() != union.len()) || stats.len() != columns.len() {
                self.warn("M0030", &format!("{p}.attributes"), summary.line, "per-attribute `stats` lists differ; UPL has one `stats` list for all columns: their union is written");
            }
            if union != ["count", "mean", "std", "min", "max"] {
                args.push(format!("stats: [{}]", union.join(", ")));
            }
        }
        match summary.get("report_name").map(Node::key_text).as_deref() {
            Some("rna_report") => args.push("report: rna".into()),
            Some("dna_report") => args.push("report: dna".into()),
            None | Some("") => {}
            Some(other) => self.warn(
                "M0030",
                &format!("{p}.report_name"),
                summary.key_line("report_name"),
                format!("unknown report `{other}`; no report is written"),
            ),
        }
        if summary
            .get("report")
            .and_then(|r| r.get("embed_raw"))
            .and_then(Node::as_bool)
            == Some(true)
        {
            args.push("embed_raw: true".into());
        }
        for (key, k, _) in summary.entries() {
            if !["report_name", "attributes", "report"].contains(&key.as_str()) {
                self.warn(
                    "M0003",
                    &format!("{p}.{key}"),
                    k.line,
                    format!("unknown key `{key}` is ignored by 0.7.0"),
                );
            }
        }
        self.summary = Some(Decl::new(p, format!("summary({})", args.join(", "))));
        Ok(())
    }

    fn decls_mut(&mut self) -> Vec<&mut Decl> {
        let mut all: Vec<&mut Decl> = Vec::new();
        all.push(&mut self.reference);
        all.extend(self.target_decls.iter_mut());
        all.extend(self.table_decl.iter_mut());
        all.extend(self.conditions.iter_mut());
        all.extend(self.sample_decl.iter_mut());
        all.extend(self.experiment_decl.iter_mut());
        all.extend(self.site_args.iter_mut());
        all.push(&mut self.site);
        all.extend(self.parts.iter_mut());
        all.extend(self.oligos.iter_mut());
        all.extend(self.modifies.iter_mut());
        all.extend(self.measure_decls.iter_mut());
        all.extend(self.requires.iter_mut());
        all.extend(self.steps.iter_mut());
        all.extend(self.summary.iter_mut());
        all
    }

    /// `meta`: description and citations to the header, `parameter_sources` to `from`, and the
    /// whole block to comments.
    fn read_meta(&mut self) {
        let root = self.root;
        self.header.insert(
            0,
            "Migrated from a U-Probe 0.7.0 protocol by `uprobe-upl migrate`.".into(),
        );
        let Some(meta) = root.get("meta").filter(|m| m.as_map().is_some()) else {
            return;
        };
        let mline = root.key_line("meta");
        let mut head = Vec::new();
        if let Some(t) = meta.get("technology").and_then(Node::as_str) {
            head.push(format!("Technology: {t}"));
        }
        if let (Some(d), true) = (
            meta.get("description").and_then(Node::as_str),
            root.get("description").is_some(),
        ) {
            head.extend(wrap(d, ""));
        }
        let citations = meta.get("citations").and_then(Node::as_seq).unwrap_or(&[]);
        if !citations.is_empty() {
            head.push("Citations:".into());
            for c in citations {
                let mut text = c
                    .get("short")
                    .or(c.get("title"))
                    .map(Node::key_text)
                    .unwrap_or_else(|| c.key_text());
                if let Some(doi) = c.get("doi") {
                    text.push_str(&format!(", doi:{}", doi.key_text()));
                } else if let Some(url) = c.get("url") {
                    text.push_str(&format!(", {}", url.key_text()));
                }
                head.push(format!("- {text}"));
            }
        }
        let probe_names: Vec<String> = self.nodes.iter().map(|n| n.path.clone()).collect();
        let mut loose = Vec::new();
        for entry in meta
            .get("parameter_sources")
            .and_then(Node::as_seq)
            .unwrap_or(&[])
        {
            let parameter = entry
                .get("parameter")
                .map(Node::key_text)
                .unwrap_or_default();
            let Some(source) = entry.get("source").map(Node::key_text) else {
                continue;
            };
            let short = shorten(&source);
            let mut attached = false;
            // Only the path tokens in front of the first parenthesis name the value.
            let named = parameter.split('(').next().unwrap_or("");
            for (nth, token) in named
                .split(|c: char| !(c.is_ascii_alphanumeric() || c == '_' || c == '.'))
                .enumerate()
            {
                let token = token.trim_matches('.');
                let mut candidate = if probe_names.iter().any(|n| n == token) {
                    format!("probes.{token}")
                } else if token.contains('.')
                    || (nth == 0
                        && [
                            "encoding",
                            "hybridization",
                            "genome",
                            "gene_expression",
                            "summary",
                        ]
                        .contains(&token))
                {
                    token.to_string()
                } else {
                    continue;
                };
                for alias in ["transcripts", "masked", "mask"] {
                    if candidate == format!("extracts.target_region.{alias}") {
                        candidate = "extracts.target_region.source".into();
                    }
                }
                loop {
                    let mut hit = false;
                    for d in self.decls_mut() {
                        if d.key == candidate
                            && (!d.text.is_empty() || candidate == "extracts.target_region")
                        {
                            if !d.from.contains(&short) {
                                d.from.push(short.clone());
                            }
                            hit = true;
                        }
                    }
                    if hit {
                        attached = true;
                        break;
                    }
                    match candidate.rsplit_once('.') {
                        Some((shorter, _)) if shorter.contains('.') => {
                            candidate = shorter.to_string()
                        }
                        _ => break,
                    }
                }
            }
            if !attached {
                loose.push(format!("- {parameter}: {short}"));
            }
        }
        if !loose.is_empty() {
            head.push("Sources that match no single value:".into());
            head.extend(loose.iter().cloned());
            self.note("M0035", "meta.parameter_sources", mline, format!("{} parameter source(s) match no single UPL value and are kept as header comments", loose.len()));
        }
        // Everything else, and the full text of what was shortened above, stays readable: the
        // whole block is written as comments, key by key.
        let mut block =
            vec!["meta (the 0.7.0 `meta` block in full; no design step reads it):".to_string()];
        for (key, _, value) in meta.entries() {
            if key == "description" && root.get("description").is_some() && value.as_str().is_some()
            {
                block.push("  description: (the paragraph at the top of this file)".into());
            } else {
                meta_lines(&key, value, 2, &mut block);
            }
        }
        self.meta_block = block;
        let other: Vec<String> = meta
            .entries()
            .into_iter()
            .map(|(k, _, _)| k)
            .filter(|k| {
                ![
                    "name",
                    "technology",
                    "description",
                    "citations",
                    "parameter_sources",
                ]
                .contains(&k.as_str())
            })
            .collect();
        if !other.is_empty() {
            self.note(
                "M0035",
                "meta",
                mline,
                format!(
                    "`meta.{}` (free-form notes) are kept as header comments; no design step reads them",
                    other.join("`, `meta.")
                ),
            );
        }
        let at = 1.min(self.header.len());
        self.header.splice(at..at, head);
    }

    /// Everything after the probes are read: returns the output text.
    pub(crate) fn post(&mut self) -> R<String> {
        let root = self.root;
        // Attributes: written or generated.
        let given = root.get("attributes").filter(|a| a.truthy());
        let attrs_generated = given.is_none();
        let attrs: Node = match given {
            Some(a) => a.clone(),
            None => {
                let line = root.key_line("attributes");
                let mode = if self.is_dna { "DNA" } else { "RNA" };
                self.note("M0004", "attributes", line, format!("`attributes` is missing or empty: the block 0.7.0 generates from the probe structure ({mode} mode) is written out"));
                if !self.is_dna {
                    match self.default_aligner() {
                        Aligner::Bowtie2 => {}
                        Aligner::BowtieAssumed(why) => {
                            self.warn("M0005", "attributes.target_mapped_genes", line, format!("the generated `target_mapped_genes` uses Bowtie 1 (end_to_end, 2 mismatches, strand sense) when the genome entry lists `bowtie` in align_index and Bowtie 1 is installed, else Bowtie2 (local, strand both); {why}: the Bowtie 1 form is written"));
                        }
                    }
                }
                self.default_attributes(line)
            }
        };
        // post_process: cleaned as 0.7.0 does, or generated.
        let mut kept: Vec<(Node, Node)> = Vec::new();
        let mut any_left = false;
        if let Some(pp) = root.get("post_process").filter(|p| p.truthy()) {
            if pp.as_map().is_none() {
                return self.fatal(
                    "M0002",
                    "post_process",
                    pp.line,
                    "`post_process` must be a mapping of steps",
                );
            }
            for (name, k, v) in pp.entries() {
                let path = format!("post_process.{name}");
                if !self.is_dna && name == "avoid_otp" {
                    self.note("M0009", &path, k.line, "`avoid_otp` is a DNA-only step: 0.7.0 drops it silently from an RNA protocol, and so does the translation");
                    continue;
                }
                let keep = if OPTIMIZER_STEPS.contains(&name.as_str()) {
                    step_enabled(pp, &name)
                } else {
                    !is_blank_step(v)
                };
                if !keep {
                    self.note("M0008", &path, k.line, format!("`{name}` is an empty stub, has only blank options or `enabled: false`: 0.7.0 does not run it and it is dropped"));
                    continue;
                }
                any_left = true;
                if name == "summary" {
                    self.note(
                        "M0030",
                        &path,
                        k.line,
                        "`post_process.summary` is ignored by 0.7.0 and is dropped",
                    );
                } else if !STEP_ORDER.contains(&name.as_str()) {
                    self.warn(
                        "M0003",
                        &path,
                        k.line,
                        format!("unknown step `{name}` is ignored by 0.7.0 and is not translated"),
                    );
                } else {
                    kept.push((k.clone(), v.clone()));
                }
            }
        }
        let pp: Node = if any_left {
            let order: Vec<usize> = kept
                .iter()
                .filter_map(|(k, _)| STEP_ORDER.iter().position(|s| *s == k.key_text()))
                .collect();
            if order.windows(2).any(|w| w[0] > w[1]) {
                self.note("M0010", "post_process", root.key_line("post_process"), format!("0.7.0 runs the steps in a fixed order whatever the YAML order ({}); `select` lists them in that order", STEP_ORDER.join(", ")));
            }
            Node {
                val: Val::Map(kept),
                line: root.key_line("post_process"),
                raw: String::new(),
            }
        } else {
            let line = root.key_line("post_process");
            self.note("M0004", "post_process", line, "`post_process` is missing or empty: the filters and sorts 0.7.0 generates from the attributes are written out");
            self.default_post_process(&attrs, line)
        };
        let summary: Node = match root.get("summary").filter(|s| s.truthy()) {
            Some(s) => s.clone(),
            None => {
                let line = root.key_line("summary");
                let kind = if self.is_dna { "dna" } else { "rna" };
                self.note("M0004", "summary", line, format!("`summary` is missing or empty: the generated list and `report: {kind}` (0.7.0 picks the report by the source) are written out"));
                self.default_summary(&attrs, line)
            }
        };
        // Which parts are read from outside the probes.
        for (_, _, attr) in attrs.entries() {
            if let Some(t) = attr.get("target") {
                self.mark_read(&t.key_text());
            }
            if let Some(t) = attr.get("with") {
                self.mark_read(&t.key_text());
            }
        }
        if let Some(filters) = pp.get("filters") {
            for (_, _, f) in filters.entries() {
                if let Some(t) = f.get("target") {
                    self.mark_read(&t.key_text());
                }
            }
        }
        for ch in ["cross_hybridization", "dimer_limit"]
            .iter()
            .filter_map(|k| pp.get(k))
        {
            for o in ch.get("oligos").and_then(Node::as_seq).unwrap_or(&[]) {
                self.mark_read(&o.key_text());
            }
            for rule in ch
                .get("allowed_interactions")
                .and_then(Node::as_seq)
                .unwrap_or(&[])
            {
                for part in rule.get("parts").and_then(Node::as_seq).unwrap_or(&[]) {
                    self.mark_read(&part.key_text());
                }
            }
        }
        self.build_probes()?;
        self.finish_tables();
        self.read_attributes(&attrs, attrs_generated)?;
        if let Some(filters) = pp.get("filters").filter(|n| n.truthy()) {
            if filters.as_map().is_none() {
                return self.fatal(
                    "M0002",
                    "post_process.filters",
                    filters.line,
                    "`filters` must be a mapping of name -> {condition}",
                );
            }
            self.read_filters(filters)?;
        }
        self.read_steps(&pp)?;
        self.read_summary(&summary)?;
        if attrs_generated && !self.is_dna {
            if let (Aligner::BowtieAssumed(_), Some(d)) = (
                self.default_aligner(),
                self.measure_decls
                    .iter_mut()
                    .find(|d| d.key == "attributes.target_mapped_genes"),
            ) {
                Self::todo(d, "generated by 0.7.0 from the genome entry and the installed tools; with no Bowtie 1 it is mapped_genes(site, method: local, strand: both)");
            }
        }
        self.read_meta();
        self.drop_unread_reference();
        Ok(self.assemble())
    }

    /// `reference` is optional in UPL when every target is a literal sequence and nothing
    /// reads the reference (`upl.md` 5, check 31); 0.7.0 requires `genome` even then
    /// (`python-behaviours.md` 16). It is kept only when needed.
    fn drop_unread_reference(&mut self) {
        if !self.all_literal {
            return;
        }
        let body = self.assemble();
        let reads = [
            "mapped_genes(",
            "mapped_sites(",
            "kmer_count(",
            "avoid_clusters(",
            "isoform_coverage(",
        ];
        if reads.iter().any(|call| body.contains(call)) {
            return;
        }
        self.reference = Decl::default();
        self.note(
            "M0037",
            "genome",
            0,
            "every target is a literal sequence and nothing reads the reference: `genome` is not carried (UPL needs no `reference` here; 0.7.0 requires the key)",
        );
    }

    fn assemble(&self) -> String {
        let mut out = String::new();
        for line in &self.header {
            out.push_str(&format!("// {}\n", ascii(line)));
        }
        for line in &self.meta_block {
            let text = line.trim_start();
            let indent = line.len() - text.len();
            out.push_str(&format!("// {}{}\n", " ".repeat(indent), ascii(text)));
        }
        out.push_str(&format!("{}\n\n", self.protocol));
        if !self.reference.text.is_empty() {
            out.push_str(&self.reference.render_marked("", true));
            out.push('\n');
        }
        out.push_str("targets {\n");
        for t in &self.target_decls {
            out.push_str(&t.render_marked("  ", true));
        }
        out.push_str("}\n\n");
        for d in self
            .table_decl
            .iter()
            .chain(&self.codebook_decls)
            .chain(&self.conditions)
            .chain(&self.sample_decl)
            .chain(&self.experiment_decl)
        {
            out.push_str(&d.render_marked("", true));
            out.push('\n');
        }
        // site = windows(args) with a source per argument.
        out.push_str(&format!("{}extracts.target_region\n", crate::ORIGIN_MARK));
        for c in &self.site.comments {
            out.push_str(&format!("// {}\n", ascii(c)));
        }
        let args: Vec<String> = self
            .site_args
            .iter()
            .map(|a| {
                let mut text = a.text.clone();
                for f in &a.from {
                    text.push_str(&format!(" from {}", quote(f)));
                }
                text
            })
            .collect();
        out.push_str(&format!("site = windows({})", args.join(", ")));
        for f in &self.site.from {
            out.push_str(&format!(" from {}", quote(f)));
        }
        out.push_str("\n\n");
        for d in self
            .parts
            .iter()
            .chain(&self.oligos)
            .chain(&self.modifies)
            .chain(&self.measure_decls)
            .chain(&self.requires)
        {
            out.push_str(&d.render_marked("", true));
        }
        if !self.steps.is_empty() {
            out.push_str("\nselect {\n");
            for s in &self.steps {
                out.push_str(&s.render_marked("  ", true));
            }
            out.push_str("}\n");
        }
        out.push_str(&format!("\nemit {}\n", self.emit.join(", ")));
        if let Some(s) = &self.summary {
            out.push('\n');
            out.push_str(&s.render_marked("", true));
        }
        out
    }
}

/// A short source: parenthesised remarks removed, the first sentence, about 100 characters.
/// One `meta` entry as indented comment lines: scalars after their key (wrapped, continuation
/// lines indented further), maps and lists of maps as nested blocks, short lists of scalars
/// inline.
fn meta_lines(key: &str, value: &Node, indent: usize, out: &mut Vec<String>) {
    let pad = " ".repeat(indent);
    let label = if key.is_empty() {
        String::new()
    } else {
        format!("{key}: ")
    };
    let scalar = |n: &Node| n.as_map().is_none() && n.as_seq().is_none();
    if let Some(map) = value.as_map() {
        if !key.is_empty() {
            out.push(format!("{pad}{key}:"));
        }
        let inner = if key.is_empty() { indent } else { indent + 2 };
        for (k, v) in map {
            meta_lines(&k.key_text(), v, inner, out);
        }
    } else if let Some(seq) = value.as_seq() {
        let inline: Vec<String> = seq.iter().map(Node::key_text).collect();
        if seq.iter().all(scalar) && inline.join(", ").len() <= 60 && !key.is_empty() {
            out.push(format!("{pad}{label}[{}]", inline.join(", ")));
            return;
        }
        if !key.is_empty() {
            out.push(format!("{pad}{key}:"));
        }
        for item in seq {
            let start = out.len();
            meta_lines("", item, indent + 4, out);
            // The first line of the item carries the dash.
            match out.get_mut(start) {
                Some(first) => first.replace_range(indent + 2..indent + 4, "- "),
                None => out.push(format!("{pad}  -")),
            }
        }
    } else {
        let lines = wrap(&format!("{label}{}", value.key_text()), &pad);
        if lines.is_empty() {
            out.push(format!("{pad}{}", label.trim_end()));
        }
        out.extend(lines);
    }
}

fn shorten(source: &str) -> String {
    // Asides in parentheses are left out; a label such as `(2)`, `(a)` or `(iii)` is not an
    // aside (`steps (2)-(3)`) and stays.
    let chars: Vec<char> = source.chars().collect();
    let mut flat = String::new();
    let mut depth = 0;
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        if c == '(' && depth == 0 {
            let close = chars[i + 1..].iter().position(|&x| x == ')' || x == '(');
            if let Some(n) = close.filter(|&n| {
                (1..=3).contains(&n)
                    && chars[i + 1 + n] == ')'
                    && chars[i + 1..i + 1 + n]
                        .iter()
                        .all(char::is_ascii_alphanumeric)
            }) {
                flat.extend(&chars[i..=i + 1 + n]);
                i += n + 2;
                continue;
            }
        }
        match c {
            '(' => depth += 1,
            ')' if depth > 0 => depth -= 1,
            c if depth == 0 => flat.push(c),
            _ => {}
        }
        i += 1;
    }
    let words: Vec<&str> = flat.split_whitespace().collect();
    let abbreviations = [
        "Fig.", "Figs.", "al.", "Supp.", "Suppl.", "No.", "vs.", "e.g.", "i.e.", "Ref.", "Eq.",
        "Tab.", "cf.",
    ];
    let mut out = String::new();
    let mut cut = false;
    for (i, word) in words.iter().enumerate() {
        if *word == "." {
            break;
        }
        if out.chars().count() + word.chars().count() > 100 {
            cut = true;
            break;
        }
        if !out.is_empty() && ![";", ",", "."].contains(word) {
            out.push(' ');
        }
        out.push_str(word);
        // A sentence ends at a full stop that does not close an abbreviation.
        let next_upper = words
            .get(i + 1)
            .and_then(|w| w.chars().next())
            .is_some_and(char::is_uppercase);
        if word.ends_with('.') && !abbreviations.contains(word) && word.len() > 2 && next_upper {
            break;
        }
    }
    let out = out.trim_end_matches(['.', ';', ',', ' ']);
    if cut {
        format!("{out} [...]")
    } else {
        out.to_string()
    }
}
