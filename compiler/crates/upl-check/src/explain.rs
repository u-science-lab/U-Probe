//! `uprobe-upl explain`: the resolved protocol as JSON (schema in `compiler/spec/explain.md`)
//! and as text.

use crate::hir::{self, Cell, DeclRef, ExprKind, Item, Len, Protocol, Type, Value, ValueKind};
use serde_json::{json, Value as Json};
use upl_syntax::ast::BaseType;

/// Version of the JSON schema; raised on every incompatible change.
pub const SCHEMA_VERSION: u32 = 1;

fn len_json(len: Len) -> Json {
    json!({ "min": len.min, "max": len.max })
}

fn value_json(v: &Value) -> Json {
    let mut out = json!({ "value": v.text(), "type": v.ty.to_string() });
    match &v.kind {
        ValueKind::Expr(e) => {
            if let (Type::Seq | Type::SeqName, Some(len)) = (&e.ty, e.len) {
                out["length"] = len_json(len);
            }
            if let ExprKind::Call(c) = &e.kind {
                out["call"] = json!({ "function": c.name, "args": args_json(c) });
            }
        }
        ValueKind::List(items) => out["items"] = items.iter().map(value_json).collect(),
        ValueKind::Map(entries) => {
            out["entries"] = entries
                .iter()
                .map(|(k, v)| json!({ "key": k, "value": value_json(v) }))
                .collect();
        }
        ValueKind::PartSpec { len, .. } => out["length"] = len_json(*len),
        ValueKind::Range(..) | ValueKind::SortKey { .. } | ValueKind::Arith(_) => {}
    }
    out
}

/// The arguments the checker adds to a complex measurement (the sequences of the strands
/// and helices) are shown with the complex, not with every measurement of it.
fn added(call: &hir::Call, a: &hir::Arg) -> bool {
    hir::COMPLEX_MEASURES.contains(&call.name)
        && [
            hir::COMPLEX_STRANDS,
            hir::COMPLEX_HELICES,
            hir::COMPLEX_MODEL,
        ]
        .contains(&a.name)
}

fn complex_json(c: &hir::Complex) -> Json {
    let mut out = complex_json_base(c);
    // Only a complex with copies has these keys: the others are shown as they were.
    if c.copies() > 1 {
        out["copies"] = c
            .strands
            .iter()
            .map(|s| json!({ "strand": s.name, "copies": s.copies }))
            .collect();
        out["sites"] = json!({
            "count": c.copies(),
            "on": c.strands[0].name,
            "pieces": c.sites.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(),
            "adjacent": c.sites_abut(),
            "model": "identical independent sites",
        });
    }
    out
}

fn complex_json_base(c: &hir::Complex) -> Json {
    json!({
        "name": c.name,
        "strands": c.strands.iter().map(|s| s.name.clone()).collect::<Vec<_>>(),
        "anchor": c.strands.first().map(|s| s.name.clone()),
        "target": c.target,
        "helices": c.helices.iter().map(|h| json!({
            "pair": h.text(),
            "strands": [c.strands[h.a.strand].name, c.strands[h.b.strand].name],
            "parameters": helix_set(c, h),
        })).collect::<Vec<_>>(),
        "junctions": c.junctions.iter().map(|j| json!({
            "helices": j.helices,
            "closed": j.closed,
            "kind": j.describe(),
        })).collect::<Vec<_>>(),
        "junction": { "energy_kcal_mol": c.junction, "text": c.junction_text, "from": c.junction_from },
        "index_dependent": c.index_dependent,
        "from": c.from,
    })
}

/// The parameter set a helix is scored with.
fn helix_set(c: &hir::Complex, h: &hir::Helix) -> &'static str {
    let on_target = c.has_target() && (h.a.strand == 0 || h.b.strand == 0);
    if on_target && c.target == Some("rna") {
        "RNA/DNA"
    } else {
        "DNA/DNA"
    }
}

fn complex_text(c: &hir::Complex, out: &mut String) {
    let mut notes = vec![
        format!("{} strands", c.strands.len()),
        format!("{} helices", c.helices.len()),
        format!("{} junction(s) derived", c.junctions.len()),
    ];
    if c.index_dependent {
        notes.push("index-dependent: its measurements are computed after selection".into());
    }
    out.push_str(&format!("complex {}    [{}]\n", c.name, notes.join("; ")));
    let names: Vec<String> = c.strands.iter().map(hir::Strand::text).collect();
    let target = c.target.map_or(String::new(), |t| format!("; target {t}"));
    out.push_str(&format!(
        "    strands: {}    [written; anchor {}{target}]\n",
        names.join(", "),
        c.strands.first().map_or("", |s| s.name.as_str())
    ));
    if c.copies() > 1 {
        let places: Vec<String> = c.sites.iter().map(|(a, _)| (a + 1).to_string()).collect();
        out.push_str(&format!(
            "    sites: {} on {}    [derived: the paired part stands at pieces {} of the \
             strand; identical and independent, one {} on each{}]\n",
            c.copies(),
            c.strands[0].name,
            places.join(", "),
            c.strands[1].name,
            if c.sites_abut() {
                "; adjacent sites touch, and no stacking between bound neighbours is counted"
            } else {
                ""
            }
        ));
    }
    for (i, h) in c.helices.iter().enumerate() {
        out.push_str(&format!(
            "    helix h{i}: {}    [written; {} - {}; {}; reverse complements by construction]\n",
            h.text(),
            c.strands[h.a.strand].name,
            c.strands[h.b.strand].name,
            helix_set(c, h)
        ));
    }
    for j in &c.junctions {
        let helices: Vec<String> = j.helices.iter().map(|h| format!("h{h}")).collect();
        out.push_str(&format!(
            "    junction: {}    [derived: {}; the helix ends meet with 0 nt between them]\n",
            helices.join(" "),
            j.describe()
        ));
    }
    if c.junctions.is_empty() && c.copies() > 1 {
        out.push_str("    junction: none    [derived: the sites are independent; the junction energy is not used]\n");
    } else if c.junctions.is_empty() {
        out.push_str("    junction: none    [derived: no two helix ends meet; the junction energy is not used]\n");
    }
    out.push_str(&format!(
        "    junction energy: {}    [written; user-supplied, once per junction whose helices are all formed; not a parameter of the compiler]\n",
        c.junction_text
    ));
    for source in &c.junction_from {
        out.push_str(&format!("      from {}\n", hir::quote(source)));
    }
    for source in &c.from {
        out.push_str(&format!("    from {}\n", hir::quote(source)));
    }
}

fn args_json(call: &hir::Call) -> Json {
    call.args
        .iter()
        .filter(|a| !added(call, a))
        .map(|a| {
            let mut out = value_json(&a.value);
            out["name"] = json!(a.name);
            out["positional"] = json!(a.positional);
            out["defaulted"] = json!(a.defaulted);
            out["from"] = json!(a.from);
            out
        })
        .collect()
}

fn cell_json(cell: &Cell) -> Json {
    match cell {
        Cell::Seq(s) | Cell::Text(s) => json!(s),
        Cell::Int(v) => json!(v),
        Cell::Float(v, _) => json!(v),
        Cell::List(items) => items.iter().map(cell_json).collect(),
    }
}

/// The `external` object of a call of a plugin function.
fn external_json(x: &hir::External, step: bool) -> Json {
    let mut out = json!({
        "plugin": x.plugin,
        "function": x.function,
        "signature": x.signature,
        "cost": x.cost.as_str(),
        "needs_reference": x.needs_reference,
    });
    if step {
        out["per_target"] = json!(x.per_target);
    } else {
        out["on_error"] = json!(match x.on_error {
            hir::OnError::Drop => "drop",
            hir::OnError::Fail => "fail",
        });
    }
    out
}

fn external_text(x: &hir::External) -> String {
    let mut notes = vec![
        format!("external: plugin {}", x.plugin),
        x.cost.as_str().to_string(),
    ];
    if x.needs_reference {
        notes.push("reads the reference".to_string());
    }
    if x.per_target {
        notes.push("per target".to_string());
    }
    notes.join(", ")
}

fn reads(p: &Protocol, reads: &[DeclRef]) -> Vec<String> {
    reads.iter().map(|d| p.decl_name(*d).to_string()).collect()
}

fn column_type(c: &hir::Column) -> String {
    match c.count {
        Some(hir::ANY_LENGTH) => format!("{}[]", c.base.as_str()),
        Some(n) => format!("{}[{n}]", c.base.as_str()),
        None => c.base.as_str().to_string(),
    }
}

/// The reason of `accept reference_hits` on a table or oligo (`upl.md` 21.8).
fn accepted<'p>(p: &'p Protocol, declaration: &str, name: &str) -> Option<&'p str> {
    p.accepted_reference_hits
        .iter()
        .find(|a| a.declaration == declaration && a.name == name)
        .map(|a| a.reason.as_str())
}

fn item_json(p: &Protocol, item: Item) -> Json {
    match item {
        Item::Decl(DeclRef::Table(i)) => {
            let t = &p.tables[i];
            let mut out = json!({
                "kind": "table",
                "name": t.name,
                "columns": t.columns.iter().map(|c| {
                    let mut out = json!({ "name": c.name, "type": column_type(c) });
                    if let (BaseType::Seq, Some(len)) = (c.base, c.len) {
                        out["length"] = len_json(len);
                    }
                    out
                }).collect::<Vec<_>>(),
                "rows": t.rows.iter().map(|r| json!({
                    "name": r.name,
                    "cells": r.cells.iter().map(cell_json).collect::<Vec<_>>(),
                    "from": r.from,
                })).collect::<Vec<_>>(),
                "from": t.from,
            });
            if let Some(reason) = accepted(p, "table", &t.name) {
                out["accept_reference_hits"] = json!(reason);
            }
            out
        }
        Item::Decl(DeclRef::Conditions(i)) => record_json("conditions", &p.conditions[i]),
        Item::Decl(DeclRef::Sample(i)) => record_json("sample", &p.samples[i]),
        Item::Modify(i) => record_json("modify", &p.modifications[i]),
        Item::Site => json!({
            "kind": "site",
            "function": p.site.call.name,
            "source": p.site.source,
            "args": args_json(&p.site.call),
            "length": len_json(p.site.len),
            "parts": p.site.parts.iter().map(|part| json!({
                "name": part.name,
                "declared": len_json(part.declared),
                "length": len_json(part.len),
            })).collect::<Vec<_>>(),
            "from": p.site.from,
        }),
        Item::Decl(DeclRef::Sequence(i)) => {
            let s = &p.sequences[i];
            let mut out = json!({
                "kind": if s.oligo { "oligo" } else { "part" },
                "name": s.name,
                "expr": s.expr.text(),
                "type": s.expr.ty.to_string(),
                "length": s.len.map(len_json),
                "index_dependent": s.index_dependent,
                "reads": reads(p, &s.reads),
                "from": s.from,
            });
            if s.oligo {
                out["emitted"] = json!(p.emit.contains(&i));
            }
            // Design-level oligos and the parts only they read (`upl.md` 21).
            if let Some(per) = s.per {
                out["per"] = json!(per.text(&p.tables));
            }
            if s.design_only {
                out["design_only"] = json!(true);
            }
            if let Some(reason) = accepted(p, "oligo", &s.name).filter(|_| s.oligo) {
                out["accept_reference_hits"] = json!(reason);
            }
            out
        }
        Item::Decl(DeclRef::Measure(i)) => {
            let m = &p.measures[i];
            let mut out = json!({
                "kind": "measure",
                "name": m.name,
                "function": m.call.name,
                "type": m.ty.to_string(),
                "args": args_json(&m.call),
                "index_dependent": m.index_dependent,
                "reads": reads(p, &m.reads),
                "from": m.from,
            });
            if let Some(x) = &m.call.external {
                out["external"] = external_json(x, false);
            }
            if let Some(a) = m.call.arith() {
                out["expr"] = json!(a.text());
            }
            out
        }
        Item::Require(i) => {
            let r = &p.requires[i];
            json!({
                "kind": "require",
                "condition": r.cond.text(),
                "reads": reads(p, &r.reads),
                "from": r.from,
            })
        }
        Item::Select => json!({
            "kind": "select",
            "steps": p.select.iter().flatten().map(|s| {
                let mut out = json!({
                    "step": s.call.name,
                    "args": args_json(&s.call),
                    "from": s.from,
                });
                if let Some(x) = &s.call.external {
                    out["external"] = external_json(x, true);
                }
                out
            }).collect::<Vec<_>>(),
        }),
        Item::Emit => json!({
            "kind": "emit",
            "oligos": p.emit.iter().map(|i| p.sequences[*i].name.as_str()).collect::<Vec<_>>(),
        }),
        Item::Summary => json!({
            "kind": "summary",
            "written": p.summary_written,
            "args": args_json(&p.summary),
        }),
    }
}

fn record_json(kind: &str, r: &hir::Record) -> Json {
    json!({ "kind": kind, "name": r.name, "args": args_json(&r.call), "from": r.from })
}

/// One fact that only binding to a reference can establish (`upl.md` section 13).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Fact {
    /// Stable identifier of the kind of fact.
    pub fact: &'static str,
    /// What it is about: a target, the reference, a sample, a step.
    pub subject: String,
    pub text: String,
}

fn has_measure(p: &Protocol, function: &str) -> bool {
    p.measures.iter().any(|m| m.call.name == function)
}

fn has_step(p: &Protocol, step: &str) -> bool {
    p.select.iter().flatten().any(|s| s.call.name == step)
}

/// The facts about this protocol that are known only after binding to a reference.
pub fn after_binding(p: &Protocol) -> Vec<Fact> {
    let mut out = Vec::new();
    let mut fact = |fact: &'static str, subject: &str, text: String| {
        out.push(Fact {
            fact,
            subject: subject.to_string(),
            text,
        })
    };
    let reference = p.reference.as_ref().map_or("(none)", |r| r.name.as_str());
    let mut needs = vec!["the sequence and annotation"];
    if has_measure(p, "mapped_genes") {
        needs.push("a transcriptome search index (`mapped_genes`)");
    }
    if has_measure(p, "mapped_sites") || has_step(p, "avoid_clusters") {
        needs.push("a genome search index (`mapped_sites`)");
    }
    if has_measure(p, "kmer_count") {
        needs.push("k-mer counts (`kmer_count`)");
    }
    // The thermodynamic off-target measurements always search the native index of their scope.
    let offtarget = |scope: &str| {
        p.measures.iter().any(|m| {
            crate::builtins::OFFTARGET.contains(&m.call.name) && m.call.word("scope") == Some(scope)
        })
    };
    if offtarget("transcriptome") {
        needs
            .push("a native transcriptome index (`offtarget_dg`, `offtarget_load`, `specificity`)");
    }
    if offtarget("genome") {
        needs.push("a native genome index (`offtarget_dg`, `offtarget_load`, `specificity`)");
    }
    fact(
        "reference_available",
        reference,
        format!(
            "reference `{reference}` {} and has {}",
            if p.reference.as_ref().is_some_and(|r| r.files.is_some()) {
                "has the files the protocol names"
            } else {
                "is in the registry"
            },
            needs.join(", ")
        ),
    );
    let source = p.site.call.arg("source").and_then(|a| a.value.call());
    let transcripts = source
        .and_then(|s| s.arg("transcripts"))
        .map(|a| a.value.text());
    for t in &p.targets {
        let name = t.name.as_str();
        match t.kind {
            hir::TargetKind::Gene => {
                fact("gene_in_annotation", name, format!("gene `{name}` is in the annotation of `{reference}`"));
                let rule = match transcripts.as_deref() {
                    Some("all") | None => None,
                    Some("mane") => Some("a `MANE_Select` transcript, or else an `Ensembl_canonical` one".to_string()),
                    Some("canonical") => Some("an `Ensembl_canonical` transcript".to_string()),
                    Some(list) => Some(format!("exactly one of the transcripts {list}")),
                };
                if let Some(rule) = rule {
                    fact("gene_transcript", name, format!("gene `{name}` has {rule}"));
                }
            }
            hir::TargetKind::Transcript => {
                let (id, gene) = t.transcript.clone().unwrap_or_default();
                fact(
                    "transcript_in_annotation",
                    name,
                    format!("transcript `{id}` (target `{name}`) is in the annotation of `{reference}` and belongs to gene `{gene}`"),
                );
            }
            hir::TargetKind::Region => {
                fact("region_in_chromosome", name, format!("region `{name}` lies inside its chromosome"));
            }
            hir::TargetKind::Sequence => fact(
                "sequence_gene_id",
                name,
                format!("whether `{name}` is a gene id of the annotation (then off-target counting treats that gene as the target)"),
            ),
        }
        let length = if p.site.len.min == p.site.len.max {
            format!("{} nt", p.site.len.min)
        } else {
            format!("{} nt .. {} nt", p.site.len.min, p.site.len.max)
        };
        fact(
            "window_count",
            name,
            format!("the length of `{name}`, hence how many windows of {length} it has and whether it has any"),
        );
    }
    if source.is_some_and(|s| s.word("masked") == Some("drop")) {
        fact(
            "masked_bases",
            reference,
            "whether the reference or `mask` has masked bases on the targets' chromosomes"
                .to_string(),
        );
    }
    for s in &p.samples {
        let arg = |name: &str| s.call.arg(name).map(|a| a.value.text()).unwrap_or_default();
        fact(
            "sample_table",
            &s.name,
            format!(
                "sample file {} exists, has the id columns {} and the value column {}, and its ids are {}",
                arg("file"),
                arg("ids"),
                arg("value"),
                arg("level")
            ),
        );
    }
    if p.measures.iter().any(|m| m.call.arg("exempt").is_some()) {
        fact(
            "gene_biotypes",
            reference,
            "gene biotypes: `exempt` never exempts a protein-coding gene".to_string(),
        );
    }
    if has_step(p, "isoform_coverage") {
        fact(
            "isoform_sets",
            reference,
            "the annotated isoforms of each target (`isoform_coverage`)".to_string(),
        );
    }
    if has_junction_measure(p) {
        fact(
            "exon_junctions",
            reference,
            format!(
                "the exon-exon junctions of each target's transcript, and which of them \
                 `absent_from` leaves (`junction_distance`, `junction_overhang`); a gap \
                 between two exons shorter than `min_intron` ({}) is not a junction",
                min_intron_text(p)
            ),
        );
    }
    if has_step(p, "avoid_clusters") {
        fact(
            "on_target_regions",
            "avoid_clusters",
            "the `on_target` regions of `avoid_clusters` lie inside their chromosomes".to_string(),
        );
    }
    for plugin in &p.plugins {
        let name = plugin.name.as_str();
        fact(
            "plugin_installed",
            name,
            format!("plugin `{name}` is registered on this machine and implements the declared signatures"),
        );
    }
    fact(
        "measurement_values",
        "measure",
        format!(
            "the value of every measurement ({}), hence the outcome of every `require` and the result of `select`",
            p.measures.iter().map(|m| m.name.as_str()).collect::<Vec<_>>().join(", ")
        ),
    );
    out
}

/// The resolved protocol as JSON; the schema is documented in `compiler/spec/explain.md`.
pub fn to_json(p: &Protocol) -> Json {
    let mut out = to_json_base(p);
    if let Some(cdna) = &p.cdna {
        out["experiment"] = json!({
            "target": "cdna",
            "molecule": "dna",
            "strand": "reverse complement of the window",
            // One name: `subject`, as before `hybridize` took several; several: `subjects`.
            "hybridize": cdna.hybridize.as_ref().map(|(subjects, at)| match &subjects[..] {
                [subject] => json!({ "subject": subject, "at": at }),
                _ => json!({ "subjects": subjects, "at": at }),
            }),
        });
    }
    if !p.complexes.is_empty() {
        out["complexes"] = p.complexes.iter().map(complex_json).collect();
    }
    if let Some(relax) = &p.relax {
        out["relax"] = json!({
            "threshold": relax.threshold_text,
            "threshold_per_target": p.targets.iter().zip(&relax.threshold)
                .map(|(t, n)| (t.name.clone(), json!(n)))
                .collect::<serde_json::Map<String, Json>>(),
            "levels": relax.levels.iter().enumerate().map(|(i, level)| json!({
                "level": i + 1,
                "changes": level.changes.iter()
                    .map(|c| json!({ "now": c.now, "was": c.was }))
                    .collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
        });
    }
    out
}

fn to_json_base(p: &Protocol) -> Json {
    json!({
        "explain_version": SCHEMA_VERSION,
        "protocol": { "name": p.name, "description": p.description },
        "reference": p.reference.as_ref().map(|r| {
            let mut out = json!({ "name": r.name, "from": r.from });
            if let Some(files) = &r.files {
                out["files"] = files.json();
            }
            if r.min_intron.is_some() || has_junction_measure(p) {
                out["min_intron"] = json!({
                    "nt": r.min_intron.unwrap_or(crate::builtins::DEFAULT_MIN_INTRON),
                    "defaulted": r.min_intron.is_none(),
                });
            }
            out
        }),
        "plugins": p.plugins.iter().map(|plugin| json!({
            "name": plugin.name,
            "functions": plugin.functions.iter().map(|f| json!({
                "kind": f.kind,
                "name": f.name,
                "signature": f.signature,
                "used": f.used,
            })).collect::<Vec<_>>(),
        })).collect::<Vec<_>>(),
        "targets": p.targets.iter().map(|t| {
            let mut target = json!({
                "kind": t.kind.as_str(),
                "name": t.name,
                "sequence": t.sequence,
                "bindings": t.bindings.iter().map(|(table, row)| json!({
                    "table": p.tables[*table].name,
                    "row": p.tables[*table].rows[*row].name,
                })).collect::<Vec<_>>(),
                "from": t.from,
            });
            // Only on a `transcript` target: the other kinds keep their keys.
            if let Some((id, gene)) = &t.transcript {
                target["transcript"] = json!(id);
                target["gene"] = json!(gene);
            }
            target
        }).collect::<Vec<_>>(),
        "declarations": p.order.iter().map(|item| item_json(p, *item)).collect::<Vec<_>>(),
        "after_binding": after_binding(p).iter().map(|f| json!({
            "fact": f.fact,
            "subject": f.subject,
            "text": f.text,
        })).collect::<Vec<_>>(),
    })
}

fn len_text(len: Len) -> String {
    if len.min == len.max {
        format!("{} nt", len.min)
    } else {
        format!("{} nt .. {} nt", len.min, len.max)
    }
}

fn has_junction_measure(p: &Protocol) -> bool {
    p.measures
        .iter()
        .any(|m| !m.call.is_external() && crate::builtins::JUNCTION_MEASURES.contains(&m.call.name))
}

/// The minimum intron length in force, `20 nt`. Whether it was written is the `defaulted`
/// flag of `reference.min_intron`, not part of a fact (a file and its explicit form state
/// the same facts).
fn min_intron_text(p: &Protocol) -> String {
    let nt = p
        .reference
        .as_ref()
        .and_then(|r| r.min_intron)
        .unwrap_or(crate::builtins::DEFAULT_MIN_INTRON);
    format!("{nt} nt")
}

fn args_text(call: &hir::Call, out: &mut String) {
    for a in call.args.iter().filter(|a| !added(call, a)) {
        let label = if a.positional {
            format!("({})", a.name)
        } else {
            a.name.to_string()
        };
        // `at:`, `target:`, `wash:` and `oligos:` of a thermodynamic call left out: taken from
        // the `experiment` block or the site source.
        let inferred = crate::builtins::THERMO.contains(&call.name)
            && matches!(a.name, "at" | "target" | "wash" | "oligos");
        let mark = match (a.defaulted, inferred) {
            (false, _) => "written",
            (true, true) if a.name == "target" => "from experiment or source",
            (true, true) => "from experiment",
            (true, false) => "default",
        };
        let length = match a.value.expr() {
            Some(e) if e.ty == Type::Seq => e
                .len
                .map(|l| format!(", {}", len_text(l)))
                .unwrap_or_default(),
            _ => String::new(),
        };
        out.push_str(&format!(
            "    {label}: {}    [{mark}; {}{length}]\n",
            a.value.text(),
            a.value.ty
        ));
        for source in &a.from {
            out.push_str(&format!("      from {}\n", hir::quote(source)));
        }
    }
}

/// The resolved protocol as text, in dependency order.
pub fn to_text(p: &Protocol) -> String {
    let mut out = format!("protocol {}\n", p.name);
    if let Some(r) = &p.reference {
        out.push_str(&format!(
            "reference {}{}\n",
            hir::name_text(&r.name),
            r.args_text()
        ));
        if r.min_intron.is_none() && has_junction_measure(p) {
            out.push_str(&format!(
                "    min_intron: {} nt    [default; nt]\n",
                crate::builtins::DEFAULT_MIN_INTRON
            ));
        }
    }
    for plugin in &p.plugins {
        out.push_str(&format!(
            "plugin {}    [external; must be registered: `uprobe-upl plugin add {} -- COMMAND`]\n",
            plugin.name, plugin.name
        ));
        for f in &plugin.functions {
            let mark = if f.used { "called" } else { "not called" };
            out.push_str(&format!("    {}    [{mark}]\n", f.signature));
        }
    }
    out.push_str("targets\n");
    for t in &p.targets {
        out.push_str(&format!(
            "    {} {}",
            t.kind.as_str(),
            hir::name_text(&t.name)
        ));
        for (table, row) in &t.bindings {
            let table = &p.tables[*table];
            out.push_str(&format!(
                " with {} {}",
                table.name,
                hir::name_text(&table.rows[*row].name)
            ));
        }
        out.push('\n');
    }
    // The complexes stand before the first measurement that reads one, or before `emit`.
    let mut complexes_shown = p.complexes.is_empty();
    for item in &p.order {
        let reads_complex = match *item {
            Item::Decl(DeclRef::Measure(i)) => {
                hir::COMPLEX_MEASURES.contains(&p.measures[i].call.name)
            }
            Item::Emit | Item::Summary => true,
            _ => false,
        };
        if reads_complex && !complexes_shown {
            complexes_shown = true;
            for c in &p.complexes {
                complex_text(c, &mut out);
            }
        }
        match *item {
            Item::Decl(DeclRef::Table(i)) => {
                let t = &p.tables[i];
                let columns: Vec<String> = t
                    .columns
                    .iter()
                    .map(|c| {
                        let length = c
                            .len
                            .map(|l| format!(" ({})", len_text(l)))
                            .unwrap_or_default();
                        format!("{}: {}{length}", c.name, column_type(c))
                    })
                    .collect();
                let accepted = accepted(p, "table", &t.name)
                    .map(|r| format!("    [reference hits accepted: {r:?}]"))
                    .unwrap_or_default();
                out.push_str(&format!(
                    "table {}({}), {} rows{accepted}\n",
                    t.name,
                    columns.join(", "),
                    t.rows.len()
                ));
            }
            Item::Decl(DeclRef::Conditions(i)) => {
                out.push_str(&format!("conditions {}\n", p.conditions[i].name));
                args_text(&p.conditions[i].call, &mut out);
            }
            Item::Decl(DeclRef::Sample(i)) => {
                out.push_str(&format!("sample {}\n", p.samples[i].name));
                args_text(&p.samples[i].call, &mut out);
            }
            Item::Modify(i) => {
                out.push_str(&format!("modify {}\n", p.modifications[i].name));
                args_text(&p.modifications[i].call, &mut out);
            }
            Item::Site => {
                out.push_str(&format!(
                    "site = windows    [length {}]\n",
                    len_text(p.site.len)
                ));
                args_text(&p.site.call, &mut out);
                for part in &p.site.parts {
                    out.push_str(&format!(
                        "    site.{}    [length {}]\n",
                        part.name,
                        len_text(part.len)
                    ));
                }
                // Only a first-strand cDNA target is stated here: it turns every strand
                // rule around, and a protocol without a thermodynamic call shows it
                // nowhere else.
                if let Some(cdna) = &p.cdna {
                    out.push_str(
                        "experiment\n    target: cdna    [written; the first-strand cDNA of the \
                         source transcript: DNA/DNA parameters, the reverse complement of the \
                         window, so the probe side is the sense sequence]\n",
                    );
                    if let Some((subjects, at)) = &cdna.hybridize {
                        out.push_str(&format!(
                            "    hybridize: {} at {at}    [written]\n",
                            subjects.join(", ")
                        ));
                    }
                }
            }
            Item::Decl(DeclRef::Sequence(i)) => {
                let s = &p.sequences[i];
                let mut notes = vec![s.len.map_or("length unknown".to_string(), |l| {
                    format!("length {}", len_text(l))
                })];
                if s.index_dependent {
                    notes.push("index-dependent: built after selection".to_string());
                }
                if let Some(per) = s.per {
                    notes.push(format!("design-level: built once {}", per.text(&p.tables)));
                }
                if s.design_only {
                    notes.push("read by design-level oligos only: no column".to_string());
                }
                if let Some(reason) = accepted(p, "oligo", &s.name).filter(|_| s.oligo) {
                    notes.push(format!("reference hits accepted: {reason:?}"));
                }
                out.push_str(&format!(
                    "{} {} = {}    [{}]\n",
                    if s.oligo { "oligo" } else { "part" },
                    s.name,
                    s.expr.text(),
                    notes.join("; ")
                ));
            }
            Item::Decl(DeclRef::Measure(i)) => {
                let m = &p.measures[i];
                let mut note = if m.index_dependent {
                    "; index-dependent".to_string()
                } else {
                    String::new()
                };
                if let Some(x) = &m.call.external {
                    note.push_str(&format!("; {}", external_text(x)));
                }
                if let Some(a) = m.call.arith() {
                    out.push_str(&format!(
                        "measure {} = {}    [{}{note}; derived]\n",
                        m.name,
                        a.text(),
                        m.ty
                    ));
                    continue;
                }
                out.push_str(&format!(
                    "measure {} = {}    [{}{note}]\n",
                    m.name, m.call.name, m.ty
                ));
                args_text(&m.call, &mut out);
            }
            Item::Require(i) => out.push_str(&format!("require {}\n", p.requires[i].cond.text())),
            Item::Select => {
                out.push_str("select\n");
                for s in p.select.iter().flatten() {
                    match &s.call.external {
                        Some(x) => {
                            out.push_str(&format!("  {}    [{}]\n", s.call.name, external_text(x)))
                        }
                        None => out.push_str(&format!("  {}\n", s.call.name)),
                    }
                    args_text(&s.call, &mut out);
                }
            }
            Item::Emit => {
                let names: Vec<&str> = p
                    .emit
                    .iter()
                    .map(|i| p.sequences[*i].name.as_str())
                    .collect();
                out.push_str(&format!("emit {}\n", names.join(", ")));
            }
            Item::Summary => {
                let note = if p.summary_written {
                    ""
                } else {
                    "    [not written: all defaults]"
                };
                out.push_str(&format!("summary{note}\n"));
                args_text(&p.summary, &mut out);
            }
        }
    }
    if let Some(relax) = &p.relax {
        out.push_str(&format!(
            "relax when count < {}    [per target, after select; units of earlier levels \
             are kept]\n",
            relax.threshold_text
        ));
        for (t, n) in p.targets.iter().zip(&relax.threshold) {
            out.push_str(&format!("  threshold {} = {n}\n", t.name));
        }
        for (i, level) in relax.levels.iter().enumerate() {
            out.push_str(&format!("  level {}\n", i + 1));
            for c in &level.changes {
                out.push_str(&format!("    {}    [was: {}]\n", c.now, c.was));
            }
        }
    }
    out.push_str("\nknown only after binding to a reference\n");
    for f in after_binding(p) {
        out.push_str(&format!("  - {}\n", f.text));
    }
    out
}
