//! Lowering of the checked protocol (HIR) to an unoptimised plan.
//!
//! The plan follows the source semantics literally (`upl.md` sections 9-11): every index-free
//! sequence is built and every index-free measurement computed for every candidate, then all
//! requirements are applied as one conjunction, then the select steps run top to bottom, then
//! `Finalize` numbers the units and builds and measures *everything* again (the two-phase build
//! of U-Probe 0.7.0), then `Emit` writes the table. The passes of [`crate::passes`] turn this
//! into an efficient plan without changing the emitted rows.

use crate::ir::*;
use std::collections::HashMap;
use upl_check::builtins::{self, Cost, MapKey, Sig, Ty};
use upl_check::hir::{self, DeclRef, ExprKind, Item, Protocol, ValueKind};
use upl_syntax::ast::{BaseType, CmpOp};
use upl_syntax::Span;

/// The checked protocol uses something the plan cannot express. The checker rejects every such
/// file today; the error exists so that a later language feature fails loudly here.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LowerError(pub String);

impl std::fmt::Display for LowerError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "cannot plan the protocol: {}", self.0)
    }
}

impl std::error::Error for LowerError {}

type Res<T> = Result<T, LowerError>;

fn unsupported<T>(what: impl Into<String>) -> Res<T> {
    Err(LowerError(what.into()))
}

/// The value of an integer expression for one target; `None` when it reads `index`.
pub fn int_value(e: &IntExpr, target: &Target) -> Option<i64> {
    Some(match e {
        IntExpr::Const(v) => *v,
        IntExpr::Param(p) => target.values.get(*p)?.int()?,
        IntExpr::Index | IntExpr::Candidate => return None,
        IntExpr::Add(a, b) => int_value(a, target)?.checked_add(int_value(b, target)?)?,
        IntExpr::Neg(a) => int_value(a, target)?.checked_neg()?,
        IntExpr::Element { list, index } => target
            .values
            .get(*list)?
            .list()
            .get(index.checked_sub(1)?)?
            .int()?,
        IntExpr::Cycle { list, k } => {
            let items = target.values.get(*list)?.list();
            let k = int_value(k, target)?;
            items.get(cycle_position(k, items.len())?)?.int()?
        }
        IntExpr::Mod { value, modulus } => {
            int_value(value, target)?.checked_rem_euclid(*modulus)?
        }
        IntExpr::If {
            cond,
            then,
            otherwise,
        } => match bool_value(cond, target)? {
            true => int_value(then, target)?,
            false => int_value(otherwise, target)?,
        },
    })
}

/// The value of a condition for one target; `None` when it reads `index` or a measurement.
pub fn bool_value(c: &BoolExpr, target: &Target) -> Option<bool> {
    match c {
        BoolExpr::Const(b) => Some(*b),
        BoolExpr::And(items) => {
            let v: Vec<Option<bool>> = items.iter().map(|i| bool_value(i, target)).collect();
            if v.contains(&Some(false)) {
                Some(false)
            } else {
                v.iter().all(|x| *x == Some(true)).then_some(true)
            }
        }
        BoolExpr::Or(items) => {
            let v: Vec<Option<bool>> = items.iter().map(|i| bool_value(i, target)).collect();
            if v.contains(&Some(true)) {
                Some(true)
            } else {
                v.iter().all(|x| *x == Some(false)).then_some(false)
            }
        }
        BoolExpr::Not(a) => bool_value(a, target).map(|b| !b),
        BoolExpr::Int { lhs, op, rhs } => {
            let (a, b) = (int_value(lhs, target)?, int_value(rhs, target)?);
            Some(match op {
                Cmp::Lt => a < b,
                Cmp::Le => a <= b,
                Cmp::Gt => a > b,
                Cmp::Ge => a >= b,
                Cmp::Eq => a == b,
            })
        }
        BoolExpr::Columns(_) => None,
    }
}

/// The 0-based position of `cycle(list, k)` in a list of `n` elements.
pub fn cycle_position(k: i64, n: usize) -> Option<usize> {
    (n > 0).then(|| (k - 1).rem_euclid(n as i64) as usize)
}

/// The static length of a sequence expression for target `t`: exact unless the window, a part
/// of it or a `cycle` over elements of different lengths leaves a range.
pub fn static_len(plan: &Plan, e: &SeqExpr, t: usize) -> Option<Len> {
    let target = plan.targets.get(t)?;
    let seq_len = |v: &ParamValue| v.seq().map(|s| Len::exact(s.len() as u64));
    match e {
        SeqExpr::Lit(s) => Some(Len::exact(s.len() as u64)),
        SeqExpr::Column(c) => plan.columns.get(*c)?.len_by_target.get(t).copied(),
        SeqExpr::Param(p) => seq_len(target.values.get(*p)?),
        SeqExpr::Element { list, index } => seq_len(
            target
                .values
                .get(*list)?
                .list()
                .get(index.checked_sub(1)?)?,
        ),
        SeqExpr::Cycle { list, k } => {
            let items = target.values.get(*list)?.list();
            match int_value(k, target) {
                Some(k) => seq_len(items.get(cycle_position(k, items.len())?)?),
                None => items
                    .iter()
                    .map(seq_len)
                    .collect::<Option<Vec<Len>>>()?
                    .into_iter()
                    .reduce(Len::union),
            }
        }
        SeqExpr::Distinct { list, .. } => target
            .values
            .get(*list)?
            .list()
            .iter()
            .map(seq_len)
            .collect::<Option<Vec<Len>>>()?
            .into_iter()
            .reduce(Len::union),
        SeqExpr::Concat(items) => items
            .iter()
            .map(|i| static_len(plan, i, t))
            .try_fold(Len::exact(0), |acc, l| Some(acc.plus(l?))),
        SeqExpr::Rc(a) | SeqExpr::Reverse(a) => static_len(plan, a, t),
        SeqExpr::Slice { base, from, to } => {
            let l = static_len(plan, base, t)?;
            let (a, b) = (int_value(from, target)?, int_value(to, target)?);
            let at = |len: u64| {
                let len = len as i64;
                let pos = |p: i64| if p > 0 { p } else { len + 1 + p };
                (pos(b) - pos(a) + 1).max(0) as u64
            };
            let (x, y) = (at(l.min), at(l.max));
            Some(Len {
                min: x.min(y),
                max: x.max(y),
            })
        }
        // The branch a target always takes, else the range of the two.
        SeqExpr::If {
            cond,
            then,
            otherwise,
        } => match bool_value(cond, target) {
            Some(true) => static_len(plan, then, t),
            Some(false) => static_len(plan, otherwise, t),
            None => Some(static_len(plan, then, t)?.union(static_len(plan, otherwise, t)?)),
        },
    }
}

/// The decimal of a (possibly negated) number literal as written.
fn exact_of(e: &hir::Expr) -> Option<Exact> {
    let clean = |t: &str| t.replace('_', "");
    match &e.kind {
        ExprKind::Int(_, t) | ExprKind::Float(_, t) => Some(Exact::new(clean(t), None)),
        ExprKind::Quantity { number, unit, .. } => {
            Some(Exact::new(clean(number), Some(unit.as_str())))
        }
        ExprKind::Neg(inner) => exact_of(inner).map(|x| x.negated()),
        _ => None,
    }
}

fn hir_len(l: hir::Len) -> Len {
    Len {
        min: l.min,
        max: l.max,
    }
}

fn cost_class(cost: Cost, external: bool) -> CostClass {
    match (cost, external) {
        (Cost::Cheap, _) => CostClass::Cheap,
        (Cost::Medium, _) => CostClass::Fold,
        (Cost::Heavy, false) => CostClass::Align,
        (Cost::Heavy, true) => CostClass::HeavyExternal,
    }
}

fn scalar_type(t: &hir::Type) -> Res<Type> {
    Ok(match t.scalar() {
        hir::Type::Seq => Type::Seq,
        hir::Type::Int => Type::Int,
        hir::Type::Float => Type::Float,
        hir::Type::Bool => Type::Bool,
        hir::Type::Quantity(d) => Type::Quantity(*d),
        other => return unsupported(format!("a column of type {other}")),
    })
}

struct Lowerer<'a> {
    p: &'a Protocol,
    plan: Plan,
    params: HashMap<(usize, usize), ParamId>,
    /// The columns `distinct` reads design-wide: one list for the whole design.
    pools: HashMap<(usize, usize), ParamId>,
    seq_cols: Vec<Option<ColumnId>>,
    measure_cols: Vec<Option<ColumnId>>,
    site: ColumnId,
    part_cols: Vec<ColumnId>,
    /// Every build in creation order, with whether it is index-dependent.
    builds: Vec<Build>,
    measures: Vec<Measure>,
    /// Lowering a `require` or a select step: an index-dependent name read there (only a
    /// protocol checked with the rules of U-Probe YAML has one) is lowered a second time as
    /// an index-free shadow column that reads `IntExpr::Candidate` for `index`.
    provisional: bool,
    shadow_seqs: Vec<Option<ColumnId>>,
    shadow_measures: Vec<Option<ColumnId>>,
    /// Lowering the design-level oligos of this level (`design_groups`); `None`: the plan
    /// of the candidates.
    design: Option<hir::Per>,
    /// The LNA placements of the protocol (`upl.md` 7.2); `None` when no oligo carries LNA.
    lna: Option<std::rc::Rc<upl_check::lna::Lna<'a>>>,
}

/// The masks of a measurement by argument, and why it scores LNA as DNA when it does.
type LnaOf = (Vec<(String, LnaMask)>, Option<String>);

/// Where the declarations are in the source, for the diagnostics of a run.
fn source_spans(p: &Protocol) -> Spans {
    let mut columns = vec![("site".to_string(), p.site.span)];
    columns.extend(
        p.site
            .parts
            .iter()
            .map(|part| (part.name.clone(), p.site.span)),
    );
    columns.extend(p.sequences.iter().map(|s| (s.name.clone(), s.span)));
    columns.extend(p.measures.iter().map(|m| (m.name.clone(), m.span)));
    Spans {
        reference: p.reference.as_ref().map(|r| r.span).unwrap_or_default(),
        columns,
        steps: p
            .select
            .iter()
            .flatten()
            .map(|s| (s.call.name.to_string(), s.call.span))
            .collect(),
        summary: if p.summary_written {
            p.summary.span
        } else {
            Default::default()
        },
    }
}

/// Lowers a checked protocol to the unoptimised plan.
pub fn lower(p: &Protocol) -> Res<Plan> {
    let mut lw = lowerer(p);
    lw.run()?;
    let mut plan = lw.plan;
    plan.design = design_groups(p)?;
    plan.complexes = complexes(p);
    Ok(plan)
}

/// The complexes a measurement of the protocol reads (`upl.md` 23), in declaration order.
fn complexes(p: &Protocol) -> Vec<crate::ir::Complex> {
    let read = |c: &hir::Complex| {
        p.measures.iter().any(|m| {
            hir::COMPLEX_MEASURES.contains(&m.call.name)
                && m.call.word("complex") == Some(c.name.as_str())
        })
    };
    p.complexes
        .iter()
        .filter(|c| read(c))
        .map(|c| crate::ir::Complex {
            name: c.name.clone(),
            strands: c.strands.iter().map(|s| s.name.clone()).collect(),
            helices: c
                .helices
                .iter()
                .map(|h| crate::ir::ComplexHelix {
                    a: h.a.strand,
                    b: h.b.strand,
                    pair: h.text(),
                    on_target: c.has_target() && (h.a.strand == 0 || h.b.strand == 0),
                })
                .collect(),
            junctions: c
                .junctions
                .iter()
                .map(|j| crate::ir::ComplexJunction {
                    helices: j.helices.clone(),
                    closed: j.closed,
                })
                .collect(),
            junction: c.junction,
            junction_text: c.junction_text.clone(),
            junction_from: c.junction_from.clone(),
            target: c.target.map(str::to_string),
            copies: if c.copies() > 1 {
                c.strands.iter().map(|s| s.copies).collect()
            } else {
                Vec::new()
            },
        })
        .collect()
}

/// The design-level oligos of the protocol (`upl.md` 21), one group per level that has one:
/// the design, the targets, then each table in declaration order. Each group is lowered as
/// a protocol whose targets are its instances, so a table column is a per-instance
/// parameter exactly as it is a per-target parameter in the plan.
fn design_groups(p: &Protocol) -> Res<Vec<DesignGroup>> {
    let mut levels = vec![hir::Per::Design, hir::Per::Target];
    for (t, table) in p.tables.iter().enumerate() {
        levels.push(hir::Per::Row(t));
        levels.extend((0..table.columns.len()).map(|c| hir::Per::Element(t, c)));
    }
    let mut groups = Vec::new();
    for level in levels {
        let members: Vec<usize> = (0..p.sequences.len())
            .filter(|&i| p.sequences[i].per == Some(level))
            .collect();
        if members.is_empty() {
            continue;
        }
        let instance = |name: &str, bindings: Vec<(usize, usize)>| hir::Target {
            span: Span::default(),
            kind: hir::TargetKind::Sequence,
            name: name.to_string(),
            sequence: Some(String::new()),
            transcript: None,
            bindings,
            from: Vec::new(),
        };
        let mut q = p.clone();
        let mut owners: Vec<Vec<String>> = Vec::new();
        match level {
            hir::Per::Design => {
                q.targets = vec![instance("", Vec::new())];
                owners.push(Vec::new());
            }
            hir::Per::Target => {
                owners.extend(p.targets.iter().map(|t| vec![t.name.clone()]));
            }
            hir::Per::Row(table) => {
                q.targets = Vec::new();
                for (row, r) in p.tables[table].rows.iter().enumerate() {
                    q.targets.push(instance(&r.name, vec![(table, row)]));
                    owners.push(
                        p.targets
                            .iter()
                            .filter(|t| t.bindings.contains(&(table, row)))
                            .map(|t| t.name.clone())
                            .collect(),
                    );
                }
            }
            // One instance per sequence of the column. The group is lowered on a copy of
            // the table with one row per element, the column a plain `seq`: the element is
            // then a per-instance parameter like any cell.
            hir::Per::Element(table, column) => {
                q.targets = Vec::new();
                let mut rows = Vec::new();
                for (row, r) in p.tables[table].rows.iter().enumerate() {
                    let elements: Vec<(String, hir::Cell)> = match &r.cells[column] {
                        hir::Cell::List(items) => items
                            .iter()
                            .enumerate()
                            .map(|(k, c)| (format!("{}[{}]", r.name, k + 1), c.clone()))
                            .collect(),
                        cell => vec![(r.name.clone(), cell.clone())],
                    };
                    for (name, cell) in elements {
                        let mut cells = r.cells.clone();
                        cells[column] = cell;
                        q.targets.push(instance(&name, vec![(table, rows.len())]));
                        rows.push(hir::Row {
                            name,
                            cells,
                            from: r.from.clone(),
                        });
                        owners.push(
                            p.targets
                                .iter()
                                .filter(|t| t.bindings.contains(&(table, row)))
                                .map(|t| t.name.clone())
                                .collect(),
                        );
                    }
                }
                q.tables[table].rows = rows;
                q.tables[table].columns[column].count = None;
            }
        }
        let mut lw = lowerer(&q);
        lw.design = Some(level);
        for &i in &members {
            lw.sequence(i)?;
        }
        let of = |m: &hir::Measure| m.of.filter(|o| members.contains(o));
        for (i, m) in q.measures.iter().enumerate() {
            if of(m).is_some() {
                lw.measure(i)?;
            }
        }
        let requires = lw.filter()?;
        let mut oligos = Vec::new();
        for &i in &members {
            let name = &q.sequences[i].name;
            let declared = q.modifications.iter().find(|m| &m.name == name);
            let modification = match declared {
                Some(m) => Some(lw.record("modify", m)?),
                None => None,
            };
            let layout = match declared.and_then(|m| upl_check::modify::layout(&q, m)) {
                Some(l) => Some(Layout {
                    operands: l
                        .leaves
                        .iter()
                        .map(|e| lw.seq_expr(e))
                        .collect::<Res<Vec<_>>>()?,
                    regions: l.regions,
                }),
                None => None,
            };
            let measures = q
                .measures
                .iter()
                .enumerate()
                .filter(|(_, m)| of(m) == Some(i))
                .filter_map(|(mi, m)| {
                    Some(OutColumn {
                        name: m.name.clone(),
                        column: lw.measure_cols[mi]?,
                    })
                })
                .collect();
            oligos.push(DesignOligo {
                name: name.clone(),
                column: lw.seq_cols[i].expect("the oligo was lowered"),
                modification,
                layout,
                measures,
            });
        }
        let builds = std::mem::take(&mut lw.builds);
        let measures = std::mem::take(&mut lw.measures);
        let mut plan = lw.plan;
        for op in crate::passes::in_dependency_order(builds, measures) {
            plan.push(op);
        }
        groups.push(DesignGroup {
            level: level.word(),
            table: match level {
                hir::Per::Row(t) | hir::Per::Element(t, _) => Some(p.tables[t].name.clone()),
                _ => None,
            },
            column: match level {
                hir::Per::Element(t, c) => Some(p.tables[t].columns[c].name.clone()),
                _ => None,
            },
            instances: plan
                .targets
                .into_iter()
                .zip(owners)
                .map(|(t, targets)| DesignInstance {
                    name: t.name,
                    targets,
                    values: t.values,
                })
                .collect(),
            params: plan.params,
            columns: plan.columns,
            nodes: plan.nodes,
            requires,
            oligos,
        });
    }
    Ok(groups)
}

/// The `conditions` declarations of a protocol as values (`Value::Record`, defaults
/// included), in source order, read or not by a measurement: for `uprobe-upl conditions`.
pub fn declared_conditions(p: &Protocol) -> Vec<Value> {
    let mut lw = lowerer(p);
    p.conditions
        .iter()
        .filter_map(|r| lw.record("conditions", r).ok())
        .collect()
}

/// The `sample` declarations of a protocol as values (`Value::Record` named), in source
/// order, read or not by a measurement: for `uprobe-upl conditions --sample NAME`.
pub fn declared_samples(p: &Protocol) -> Vec<Value> {
    let mut lw = lowerer(p);
    p.samples
        .iter()
        .filter_map(|r| lw.record("sample", r).ok())
        .collect()
}

/// A sequence that is no column of the probe table: a design-level oligo, or a part only
/// design-level declarations read (`upl.md` 21).
fn design_seq(s: &hir::Sequence) -> bool {
    s.per.is_some() || s.design_only
}

fn lowerer(p: &Protocol) -> Lowerer<'_> {
    let targets = p
        .targets
        .iter()
        .map(|t| Target {
            name: t.name.clone(),
            kind: t.kind.as_str(),
            sequence: t.sequence.clone(),
            transcript: t.transcript.as_ref().map(|(id, _)| id.clone()),
            gene: t.transcript.as_ref().map(|(_, gene)| gene.clone()),
            rows: t
                .bindings
                .iter()
                .map(|&(table, row)| {
                    let tb = &p.tables[table];
                    (tb.name.clone(), tb.rows[row].name.clone())
                })
                .collect(),
            values: Vec::new(),
        })
        .collect();
    Lowerer {
        p,
        plan: Plan {
            legacy_salt: p.legacy_salt,
            protocol: p.name.clone(),
            description: p.description.clone(),
            reference: p.reference.as_ref().map(|r| r.name.clone()),
            reference_files: p
                .reference
                .as_ref()
                .and_then(|r| r.files.as_ref())
                .map(|f| crate::ir::ReferenceFiles {
                    fasta: f.fasta.clone(),
                    gtf: f.gtf.clone(),
                    index_dir: f.index_dir.clone(),
                }),
            min_intron: p.reference.as_ref().and_then(|r| r.min_intron),
            passes: Vec::new(),
            params: Vec::new(),
            targets,
            columns: Vec::new(),
            nodes: Vec::new(),
            batches: Vec::new(),
            notes: Vec::new(),
            relax: None,
            spans: source_spans(p),
            design: Vec::new(),
            complexes: Vec::new(),
        },
        params: HashMap::new(),
        pools: HashMap::new(),
        seq_cols: vec![None; p.sequences.len()],
        measure_cols: vec![None; p.measures.len()],
        site: 0,
        part_cols: Vec::new(),
        builds: Vec::new(),
        measures: Vec::new(),
        provisional: false,
        shadow_seqs: vec![None; p.sequences.len()],
        shadow_measures: vec![None; p.measures.len()],
        design: None,
        lna: upl_check::lna::Lna::new(p).map(std::rc::Rc::new),
    }
}

impl Lowerer<'_> {
    fn column(
        &mut self,
        name: impl Into<String>,
        ty: Type,
        origin: Origin,
        index_dependent: bool,
        len_by_target: Vec<Len>,
    ) -> ColumnId {
        let id = self.plan.columns.len();
        self.plan.columns.push(Column {
            id,
            name: name.into(),
            ty,
            unit: ty.unit(),
            origin,
            index_dependent,
            len: len_by_target.iter().copied().reduce(Len::union),
            len_by_target,
            aliases: Vec::new(),
        });
        id
    }

    fn same_len(&self, len: Len) -> Vec<Len> {
        vec![len; self.plan.targets.len()]
    }

    fn run(&mut self) -> Res<()> {
        let extract = self.extract()?;
        self.plan.push(Op::Extract(extract));
        let p = self.p;
        for item in &p.order {
            match *item {
                Item::Decl(DeclRef::Sequence(i)) if !design_seq(&p.sequences[i]) => {
                    self.sequence(i)?
                }
                Item::Decl(DeclRef::Measure(i)) if p.measures[i].of.is_none() => self.measure(i)?,
                _ => {}
            }
        }
        // Declarations the order does not list (defensive: the checker lists all of them).
        for i in 0..self.p.sequences.len() {
            if self.seq_cols[i].is_none() && !design_seq(&p.sequences[i]) {
                self.sequence(i)?;
            }
        }
        for i in 0..self.p.measures.len() {
            if self.measure_cols[i].is_none() && p.measures[i].of.is_none() {
                self.measure(i)?;
            }
        }
        self.provisional = true;
        let filter = self.filter()?;
        let steps = match &p.select {
            Some(steps) => steps
                .iter()
                .map(|s| self.step(s))
                .collect::<Res<Vec<_>>>()?,
            None => Vec::new(),
        };
        self.provisional = false;
        let index = self.column("index", Type::Int, Origin::Index, true, Vec::new());
        let emit = self.emit(index, &steps)?;

        let free = |c: &Column| !c.index_dependent;
        let columns = &self.plan.columns;
        let pre_builds: Vec<Build> = self
            .builds
            .iter()
            .filter(|b| free(&columns[b.out]))
            .cloned()
            .collect();
        let pre_measures: Vec<Measure> = self
            .measures
            .iter()
            .filter(|m| free(&columns[m.out]))
            .cloned()
            .collect();
        for op in crate::passes::in_dependency_order(pre_builds, pre_measures) {
            self.plan.push(op);
        }
        if let Some(f) = filter {
            self.plan.push(Op::Filter(f));
        }
        for s in steps {
            self.plan.push(Op::Select(s));
        }
        self.plan.push(Op::Finalize(Finalize {
            index,
            builds: std::mem::take(&mut self.builds),
            measures: std::mem::take(&mut self.measures),
        }));
        self.plan.push(Op::Emit(emit));
        Ok(())
    }

    fn extract(&mut self) -> Res<Extract> {
        let p = self.p;
        let site = &p.site;
        let len = hir_len(site.len);
        self.site = self.column("site", Type::Seq, Origin::Site, false, self.same_len(len));
        let mut parts = Vec::new();
        for part in &site.parts {
            let l = hir_len(part.len);
            let column = self.column(
                format!("site.{}", part.name),
                Type::Seq,
                Origin::SitePart {
                    part: part.name.clone(),
                },
                false,
                self.same_len(l),
            );
            self.part_cols.push(column);
            parts.push(PartLayout {
                name: part.name.clone(),
                column,
                declared: hir_len(part.declared),
                len: l,
            });
        }
        let pos = Type::Quantity(Dim::Length);
        let start = self.column("start", pos, Origin::Position { end: false }, false, vec![]);
        let end = self.column("end", pos, Origin::Position { end: true }, false, vec![]);
        let source = site
            .call
            .arg("source")
            .and_then(|a| a.value.call())
            .ok_or_else(|| LowerError("`windows` without a source".into()))?;
        let step = site
            .call
            .arg("step")
            .and_then(|a| a.value.expr())
            .and_then(hir::Expr::constant)
            .unwrap_or(1.0);
        Ok(Extract {
            source: site.source.to_string(),
            source_args: self.args(source)?,
            length: len,
            step: step as u64,
            parts,
            site: self.site,
            start,
            end,
            from: site.from.clone(),
        })
    }

    fn param(&mut self, table: usize, column: usize) -> Res<ParamId> {
        if let Some(&id) = self.params.get(&(table, column)) {
            return Ok(id);
        }
        let p = self.p;
        let tb = &p.tables[table];
        let col = &tb.columns[column];
        let (ty, scale) = match col.base {
            BaseType::Seq | BaseType::Component(_) => (Type::Seq, 1.0),
            BaseType::Int => (Type::Int, 1.0),
            BaseType::Float => (Type::Float, 1.0),
            BaseType::Text => (Type::Text, 1.0),
            BaseType::Quantity(u) => (
                builtins::Dim::of(u).map_or(Type::Float, Type::Quantity),
                builtins::unit_scale(u),
            ),
        };
        let unit: Option<&'static str> = match col.base {
            BaseType::Quantity(u) => Some(u.as_str()),
            _ => None,
        };
        let _ = scale;
        fn cell(c: &hir::Cell, ty: Type, unit: Option<&'static str>) -> ParamValue {
            let number = |text: String, fallback: f64| {
                let exact = Exact::new(text, unit);
                ParamValue::Number {
                    value: exact.in_unit(None).unwrap_or(fallback),
                    exact: Some(exact),
                }
            };
            match c {
                hir::Cell::Seq(s) => ParamValue::Seq(s.clone()),
                hir::Cell::Text(s) => ParamValue::Text(s.clone()),
                hir::Cell::Int(v) if ty == Type::Int => ParamValue::Int(*v),
                hir::Cell::Int(v) => number(v.to_string(), *v as f64),
                hir::Cell::Float(v, text) => number(text.clone(), *v),
                hir::Cell::List(items) => {
                    ParamValue::List(items.iter().map(|i| cell(i, ty, unit)).collect())
                }
            }
        }
        let id = self.plan.params.len();
        for (t, target) in p.targets.iter().enumerate() {
            let Some(&(_, row)) = target.bindings.iter().find(|b| b.0 == table) else {
                return unsupported(format!(
                    "target `{}` binds no row of table `{}`",
                    target.name, tb.name
                ));
            };
            let value = cell(&tb.rows[row].cells[column], ty, unit);
            self.plan.targets[t].values.push(value);
        }
        self.plan.params.push(Param {
            id,
            name: format!("{}.{}", tb.name, col.name),
            table: tb.name.clone(),
            column: col.name.clone(),
            ty,
            count: col.count,
        });
        self.params.insert((table, column), id);
        Ok(id)
    }

    /// The column of a table no target binds as one list for the whole design, its rows in
    /// order (the elements of a list cell in order): what `distinct` draws from design-wide
    /// (`upl.md` 21.9). Every target carries the same value.
    fn pool_param(&mut self, table: usize, column: usize) -> Res<ParamId> {
        if let Some(&id) = self.pools.get(&(table, column)) {
            return Ok(id);
        }
        let p = self.p;
        let tb = &p.tables[table];
        let col = &tb.columns[column];
        let mut all = Vec::new();
        for row in &tb.rows {
            match &row.cells[column] {
                hir::Cell::Seq(s) => all.push(ParamValue::Seq(s.clone())),
                hir::Cell::List(items) => all.extend(items.iter().filter_map(|c| match c {
                    hir::Cell::Seq(s) => Some(ParamValue::Seq(s.clone())),
                    _ => None,
                })),
                _ => {}
            }
        }
        let id = self.plan.params.len();
        for target in &mut self.plan.targets {
            target.values.push(ParamValue::List(all.clone()));
        }
        self.plan.params.push(Param {
            id,
            name: format!("{}.{}", tb.name, col.name),
            table: tb.name.clone(),
            column: col.name.clone(),
            ty: Type::Seq,
            count: Some(all.len()),
        });
        self.pools.insert((table, column), id);
        Ok(id)
    }

    /// `distinct(list, index)`: the list of the row the target binds, or of the whole
    /// column when no target binds the table.
    fn distinct(&mut self, c: &hir::Call) -> Res<SeqExpr> {
        let list = c
            .arg("list")
            .and_then(|a| a.value.expr())
            .ok_or_else(|| LowerError("`distinct` without `list`".into()))?;
        let ExprKind::Cell { table, column, .. } = &list.kind else {
            return unsupported(format!("the list `{}` (not a table column)", list.text()));
        };
        if self.provisional || self.design.is_some() {
            return unsupported("`distinct` where the units are not numbered".to_string());
        }
        let design_wide = self
            .p
            .targets
            .iter()
            .all(|t| t.bindings.iter().all(|b| b.0 != *table));
        let list = if design_wide {
            self.pool_param(*table, *column)?
        } else {
            self.param(*table, *column)?
        };
        Ok(SeqExpr::Distinct { list, design_wide })
    }

    fn list_param(&mut self, e: &hir::Expr) -> Res<ParamId> {
        match &e.kind {
            ExprKind::Cell { table, column, .. } => self.param(*table, *column),
            _ => unsupported(format!("the list `{}` (not a table column)", e.text())),
        }
    }

    fn pos(&mut self, p: &hir::Pos) -> Res<IntExpr> {
        Ok(match p {
            hir::Pos::Lit(v) => IntExpr::Const(*v),
            hir::Pos::Cell { table, column, .. } => IntExpr::Param(self.param(*table, *column)?),
        })
    }

    fn int_expr(&mut self, e: &hir::Expr) -> Res<IntExpr> {
        Ok(match &e.kind {
            ExprKind::Int(v, _) => IntExpr::Const(*v),
            ExprKind::Cell { table, column, .. } => IntExpr::Param(self.param(*table, *column)?),
            ExprKind::Index if self.provisional => IntExpr::Candidate,
            ExprKind::Index => IntExpr::Index,
            ExprKind::Neg(a) => IntExpr::Neg(Box::new(self.int_expr(a)?)),
            ExprKind::Add(a, b) => {
                IntExpr::Add(Box::new(self.int_expr(a)?), Box::new(self.int_expr(b)?))
            }
            ExprKind::Element(base, i) => IntExpr::Element {
                list: self.list_param(base)?,
                index: *i as usize,
            },
            ExprKind::Call(c) if c.name == "cycle" => {
                let (list, k) = self.cycle(c)?;
                IntExpr::Cycle {
                    list,
                    k: Box::new(k),
                }
            }
            ExprKind::Call(c) if c.name == "mod" => {
                let arg = |name: &str| {
                    c.arg(name)
                        .and_then(|a| a.value.expr())
                        .ok_or_else(|| LowerError(format!("`mod` without `{name}`")))
                };
                let modulus = arg("n")?
                    .constant()
                    .filter(|n| *n >= 1.0)
                    .ok_or_else(|| LowerError("`mod` by a value that is not a constant".into()))?;
                IntExpr::Mod {
                    value: Box::new(self.int_expr(arg("value")?)?),
                    modulus: modulus as i64,
                }
            }
            ExprKind::If(c, a, b) => IntExpr::If {
                cond: Box::new(self.if_cond(c)?),
                then: Box::new(self.int_expr(a)?),
                otherwise: Box::new(self.int_expr(b)?),
            },
            _ => return unsupported(format!("the int expression `{}`", e.text())),
        })
    }

    /// The condition of a conditional expression: comparisons of ints stay integer
    /// expressions, comparisons with a measurement on the left become filter conditions.
    fn if_cond(&mut self, c: &hir::Cond) -> Res<BoolExpr> {
        let measured = |e: &hir::Expr| matches!(e.ty, hir::Type::Measurement(_));
        let cmp = |op: &CmpOp| match op {
            CmpOp::Lt => Cmp::Lt,
            CmpOp::Le => Cmp::Le,
            CmpOp::Gt => Cmp::Gt,
            CmpOp::Ge => Cmp::Ge,
            CmpOp::Eq => Cmp::Eq,
        };
        Ok(match c {
            hir::Cond::And(a, b) => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match self.if_cond(side)? {
                        BoolExpr::And(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                BoolExpr::And(items)
            }
            hir::Cond::Or(a, b) => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match self.if_cond(side)? {
                        BoolExpr::Or(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                BoolExpr::Or(items)
            }
            hir::Cond::Not(c) => BoolExpr::Not(Box::new(self.if_cond(c)?)),
            hir::Cond::Compare(a, _, _) | hir::Cond::In(a, _, _) if measured(a) => {
                BoolExpr::Columns(self.cond(c)?)
            }
            hir::Cond::Test(_) => BoolExpr::Columns(self.cond(c)?),
            hir::Cond::Compare(a, op, b) => BoolExpr::Int {
                lhs: self.int_expr(a)?,
                op: cmp(op),
                rhs: self.int_expr(b)?,
            },
            hir::Cond::In(v, lo, hi) => BoolExpr::And(vec![
                BoolExpr::Int {
                    lhs: self.int_expr(lo)?,
                    op: Cmp::Le,
                    rhs: self.int_expr(v)?,
                },
                BoolExpr::Int {
                    lhs: self.int_expr(v)?,
                    op: Cmp::Le,
                    rhs: self.int_expr(hi)?,
                },
            ]),
        })
    }

    fn cycle(&mut self, c: &hir::Call) -> Res<(ParamId, IntExpr)> {
        let arg = |name: &str| {
            c.arg(name)
                .and_then(|a| a.value.expr())
                .ok_or_else(|| LowerError(format!("`cycle` without `{name}`")))
        };
        Ok((self.list_param(arg("list")?)?, self.int_expr(arg("k")?)?))
    }

    fn seq_expr(&mut self, e: &hir::Expr) -> Res<SeqExpr> {
        Ok(match &e.kind {
            ExprKind::Seq(s) => SeqExpr::Lit(s.clone()),
            // A design-level oligo read by a candidate, and anything a design-level
            // declaration reads that is not a column of its group, is written out: the
            // value is the same wherever it is evaluated (`upl.md` 21.2).
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                ..
            } if self.seq_cols[*i].is_none()
                && (self.design.is_some() || design_seq(&self.p.sequences[*i])) =>
            {
                let p = self.p;
                self.seq_expr(&p.sequences[*i].expr)?
            }
            ExprKind::Ref {
                decl: DeclRef::Sequence(i),
                name,
            } => SeqExpr::Column(self.seq_col(*i, name)?),
            ExprKind::Site => SeqExpr::Column(self.site),
            ExprKind::SitePart(i, _) => SeqExpr::Column(self.part_cols[*i]),
            ExprKind::Cell { table, column, .. } => SeqExpr::Param(self.param(*table, *column)?),
            ExprKind::Add(a, b) => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match self.seq_expr(side)? {
                        SeqExpr::Concat(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                SeqExpr::Concat(items)
            }
            ExprKind::Element(base, i) => SeqExpr::Element {
                list: self.list_param(base)?,
                index: *i as usize,
            },
            ExprKind::Slice(base, a, b) => SeqExpr::Slice {
                base: Box::new(self.seq_expr(base)?),
                from: self.pos(a)?,
                to: self.pos(b)?,
            },
            ExprKind::Call(c) if c.name == "cycle" => {
                let (list, k) = self.cycle(c)?;
                SeqExpr::Cycle { list, k }
            }
            ExprKind::Call(c) if c.name == "distinct" => self.distinct(c)?,
            ExprKind::Call(c) if c.name == "rc" || c.name == "reverse" => {
                let inner = c
                    .args
                    .first()
                    .and_then(|a| a.value.expr())
                    .ok_or_else(|| LowerError(format!("`{}` without an argument", c.name)))?;
                let inner = Box::new(self.seq_expr(inner)?);
                if c.name == "rc" {
                    SeqExpr::Rc(inner)
                } else {
                    SeqExpr::Reverse(inner)
                }
            }
            // `repeat(s, n)` is `s + s + ... + s`: no node kind of its own.
            ExprKind::Call(c) if c.name == "repeat" => {
                let arg = |name: &str| {
                    c.arg(name)
                        .and_then(|a| a.value.expr())
                        .ok_or_else(|| LowerError(format!("`repeat` without `{name}`")))
                };
                let n = arg("n")?
                    .constant()
                    .filter(|n| *n >= 1.0)
                    .ok_or_else(|| LowerError("`repeat` without a constant count".into()))?;
                let mut items = Vec::new();
                match self.seq_expr(arg("s")?)? {
                    SeqExpr::Concat(inner) => {
                        for _ in 0..n as usize {
                            items.extend(inner.iter().cloned());
                        }
                    }
                    other => items = vec![other; n as usize],
                }
                match items.len() {
                    1 => items.pop().expect("one item"),
                    _ => SeqExpr::Concat(items),
                }
            }
            ExprKind::If(c, a, b) => SeqExpr::If {
                cond: self.if_cond(c)?,
                then: Box::new(self.seq_expr(a)?),
                otherwise: Box::new(self.seq_expr(b)?),
            },
            _ => return unsupported(format!("the sequence expression `{}`", e.text())),
        })
    }

    /// Adds a build of `expr` as a new column.
    fn build(
        &mut self,
        name: String,
        origin: Origin,
        expr: SeqExpr,
        index_dependent: bool,
        fallback: Option<hir::Len>,
        from: &[String],
    ) -> Res<ColumnId> {
        let mut lens = Vec::new();
        for t in 0..self.plan.targets.len() {
            match static_len(&self.plan, &expr, t).or(fallback.map(hir_len)) {
                Some(l) => lens.push(l),
                None => return unsupported(format!("`{name}` has no static length")),
            }
        }
        let out = self.column(name, Type::Seq, origin, index_dependent, lens);
        self.builds.push(Build {
            out,
            expr,
            from: from.to_vec(),
        });
        Ok(out)
    }

    /// The column of sequence `i` for the reader being lowered: its shadow when a `require`
    /// or a select step reads an index-dependent sequence.
    fn seq_col(&mut self, i: usize, name: &str) -> Res<ColumnId> {
        if self.provisional && self.p.sequences[i].index_dependent {
            if self.shadow_seqs[i].is_none() {
                self.sequence(i)?;
            }
            return Ok(self.shadow_seqs[i].expect("shadow built"));
        }
        self.seq_cols[i]
            .ok_or_else(|| LowerError(format!("`{name}` is read before it is declared")))
    }

    fn measure_col(&mut self, i: usize, name: &str) -> Res<ColumnId> {
        if self.provisional && self.p.measures[i].index_dependent {
            if self.shadow_measures[i].is_none() {
                self.measure(i)?;
            }
            return Ok(self.shadow_measures[i].expect("shadow measured"));
        }
        self.measure_cols[i]
            .ok_or_else(|| LowerError(format!("`{name}` is read before it is declared")))
    }

    fn sequence(&mut self, i: usize) -> Res<()> {
        let p = self.p;
        let s = &p.sequences[i];
        let expr = self.seq_expr(&s.expr)?;
        if self.provisional && s.index_dependent {
            let name = format!("{} (provisional)", s.name);
            let out = self.build(name, Origin::Temp, expr, false, s.len, &s.from)?;
            self.shadow_seqs[i] = Some(out);
            return Ok(());
        }
        let origin = if s.oligo { Origin::Oligo } else { Origin::Part };
        let out = self.build(
            s.name.clone(),
            origin,
            expr,
            s.index_dependent,
            s.len,
            &s.from,
        )?;
        self.seq_cols[i] = Some(out);
        Ok(())
    }

    /// The plan form of a position rule of an LNA piece: the shape `modify` holds.
    fn lna_rule(rule: &upl_check::lna::Rule) -> Value {
        use upl_check::lna::Rule;
        let record = |function: &str, fields: Vec<(String, Value)>| Value::Record {
            function: function.into(),
            name: None,
            fields,
        };
        match rule {
            Rule::Positions(list) => {
                Value::List(list.iter().map(|n| Value::Int(*n as i64)).collect())
            }
            Rule::Every { n, start } => record(
                "every",
                vec![
                    ("n".into(), Value::Int(*n as i64)),
                    ("start".into(), Value::Int(*start as i64)),
                ],
            ),
            Rule::Each(bases) => record("each", vec![("bases".into(), Value::Str(bases.clone()))]),
        }
    }

    fn lna_piece(
        &mut self,
        oligo: &str,
        seq: SeqExpr,
        operands: &[&hir::Expr],
        items: &[upl_check::lna::Item],
    ) -> Res<LnaMask> {
        // The operands are read only by a rule that counts inside a region.
        let operands = if items.iter().any(|i| i.region.is_some()) {
            operands
                .iter()
                .map(|e| self.seq_expr(e))
                .collect::<Res<Vec<_>>>()?
        } else {
            Vec::new()
        };
        Ok(LnaMask::Piece {
            oligo: oligo.to_string(),
            seq,
            operands,
            items: items
                .iter()
                .map(|i| LnaItem {
                    at: Self::lna_rule(&i.rule),
                    region: i.region,
                })
                .collect(),
        })
    }

    fn lna_mask(&mut self, m: &upl_check::lna::Mask<'_>) -> Res<LnaMask> {
        use upl_check::lna::Mask;
        Ok(match m {
            Mask::Plain(e) => LnaMask::Plain(self.seq_expr(e)?),
            Mask::Piece {
                expr,
                oligo,
                operands,
                items,
            } => {
                let seq = self.seq_expr(expr)?;
                self.lna_piece(oligo, seq, operands, items)?
            }
            Mask::Concat(items) => LnaMask::Concat(
                items
                    .iter()
                    .map(|i| self.lna_mask(i))
                    .collect::<Res<Vec<_>>>()?,
            ),
            Mask::Rc(a) => LnaMask::Rc(Box::new(self.lna_mask(a)?)),
            Mask::Slice(base, a, b) => LnaMask::Slice {
                base: Box::new(self.lna_mask(base)?),
                from: self.pos(a)?,
                to: self.pos(b)?,
            },
            Mask::If(c, a, b) => LnaMask::If {
                cond: self.if_cond(c)?,
                then: Box::new(self.lna_mask(a)?),
                otherwise: Box::new(self.lna_mask(b)?),
            },
        })
    }

    /// The LNA masks of a built-in thermodynamic measurement, and why it scores LNA as DNA
    /// when it does (`upl.md` 7.2). The checker reports from the same analysis.
    fn lna_of(&mut self, c: &hir::Call) -> Res<LnaOf> {
        use upl_check::lna::{scoring, Mask, Scoring};
        let none = (Vec::new(), None);
        let Some(l) = self.lna.clone() else {
            return Ok(none);
        };
        if c.is_external() || !upl_check::builtins::is_thermodynamic(c.name) {
            return Ok(none);
        }
        let how = scoring(c);
        if how == Scoring::Complex {
            let strands = c.arg(hir::COMPLEX_STRANDS).map(|a| a.value.list());
            let carried = strands.unwrap_or_default().iter().any(|v| {
                v.expr()
                    .is_some_and(|e| !matches!(l.mask(e), Ok(m) if m.plain()))
            });
            return Ok((Vec::new(), carried.then(|| "complex".to_string())));
        }
        let lower = |lw: &mut Self, masks: &[(&'static str, Mask<'_>)]| {
            masks
                .iter()
                .map(|(name, m)| Ok((name.to_string(), lw.lna_mask(m)?)))
                .collect::<Res<Vec<_>>>()
        };
        Ok(match (how, l.masks(c)) {
            (Scoring::Lna, Ok(m)) => (lower(self, &m)?, None),
            (Scoring::Lna, Err(_)) => (Vec::new(), Some("not_placed".into())),
            (_, Ok(m)) if m.is_empty() => none,
            (Scoring::Rna, Ok(m)) => (lower(self, &m)?, Some("rna_target".into())),
            (Scoring::Rna, Err(_)) => (Vec::new(), Some("rna_target".into())),
            (Scoring::Hairpin, _) => (Vec::new(), Some("hairpin".into())),
            (Scoring::Formula, _) => (Vec::new(), Some("formula".into())),
            (_, _) => (Vec::new(), Some("search".into())),
        })
    }

    /// The column holding a sequence argument: a named column, or a new unnamed build.
    fn seq_column(&mut self, e: &hir::Expr) -> Res<ColumnId> {
        match self.seq_expr(e)? {
            SeqExpr::Column(c) => Ok(c),
            expr if self.provisional && e.index_dependent => self.build(
                format!("{} (provisional)", e.text()),
                Origin::Temp,
                expr,
                false,
                e.len,
                &[],
            ),
            expr => {
                let name = e.text();
                // In a design group nothing merges builds afterwards (the passes work on
                // the candidates' schedule), and a part that is no column of the group is
                // written out wherever an argument names it (`seq_expr`): two `of: arm`
                // of one `modify` would build `arm` twice. The same unnamed build is one
                // column.
                if self.design.is_some() {
                    let columns = &self.plan.columns;
                    let same = |b: &&Build| {
                        b.expr == expr
                            && columns[b.out].origin == Origin::Temp
                            && columns[b.out].name == name
                    };
                    if let Some(b) = self.builds.iter().find(same) {
                        return Ok(b.out);
                    }
                }
                self.build(name, Origin::Temp, expr, e.index_dependent, e.len, &[])
            }
        }
    }

    fn record(&mut self, function: &str, r: &hir::Record) -> Res<Value> {
        Ok(Value::Record {
            function: function.to_string(),
            name: Some(r.name.clone()),
            fields: self.args(&r.call)?,
        })
    }

    fn expr_value(&mut self, e: &hir::Expr) -> Res<Value> {
        if e.ty == hir::Type::Seq {
            return Ok(Value::Column(self.seq_column(e)?));
        }
        let p = self.p;
        Ok(match &e.kind {
            ExprKind::Ref { decl, name } => match *decl {
                DeclRef::Measure(i) => Value::Column(self.measure_col(i, name)?),
                // An oligo named as an argument (`with:`); a design-level one is written
                // out as a column of its own (`seq_expr`).
                DeclRef::Sequence(i)
                    if self.seq_cols[i].is_none()
                        && (self.design.is_some() || design_seq(&p.sequences[i])) =>
                {
                    Value::Column(self.seq_column(e)?)
                }
                DeclRef::Sequence(i) => Value::Column(self.seq_col(i, name)?),
                DeclRef::Conditions(i) => self.record("conditions", &p.conditions[i])?,
                DeclRef::Sample(i) => self.record("sample", &p.samples[i])?,
                DeclRef::Table(_) => return unsupported(format!("table `{name}` as a value")),
            },
            ExprKind::Str(s) => Value::Str(s.clone()),
            ExprKind::Word(w) if w == "true" || w == "false" => Value::Bool(w == "true"),
            ExprKind::Word(w) => Value::Word(w.clone()),
            ExprKind::Cell { table, column, .. } => Value::Param(self.param(*table, *column)?),
            ExprKind::Call(c) => Value::Record {
                function: c.name.to_string(),
                name: None,
                fields: self.args(c)?,
            },
            _ => match (e.constant(), &e.ty) {
                (Some(v), hir::Type::Int) => Value::Int(v as i64),
                (Some(v), hir::Type::Float) => Value::Float {
                    value: v,
                    exact: exact_of(e),
                },
                (Some(v), hir::Type::Quantity(d)) => Value::Quantity {
                    value: v,
                    dim: *d,
                    exact: exact_of(e),
                },
                _ => return unsupported(format!("the argument `{}`", e.text())),
            },
        })
    }

    fn value(&mut self, v: &hir::Value, measure_keys: bool) -> Res<Value> {
        Ok(match &v.kind {
            ValueKind::Expr(e) => self.expr_value(e)?,
            ValueKind::Range(a, b) => {
                Value::Range(Box::new(self.expr_value(a)?), Box::new(self.expr_value(b)?))
            }
            ValueKind::PartSpec { name, len } => Value::Record {
                function: "part".into(),
                name: Some(name.clone()),
                fields: vec![
                    ("min".into(), Value::Int(len.min as i64)),
                    ("max".into(), Value::Int(len.max as i64)),
                ],
            },
            ValueKind::SortKey {
                measure,
                name,
                descending,
            } => Value::SortKey {
                column: self.measure_col(*measure, name)?,
                descending: *descending,
            },
            ValueKind::List(items) => Value::List(
                items
                    .iter()
                    .map(|i| self.value(i, measure_keys))
                    .collect::<Res<Vec<_>>>()?,
            ),
            ValueKind::Map(entries) => {
                let mut out = Vec::new();
                for (k, item) in entries {
                    let key = if measure_keys {
                        let i = self.p.measures.iter().position(|m| &m.name == k);
                        match i {
                            Some(i) => Key::Column(self.measure_col(i, k)?),
                            None => return unsupported(format!("the map key `{k}`")),
                        }
                    } else {
                        Key::Target(k.clone())
                    };
                    out.push((key, self.value(item, false)?));
                }
                Value::Map(out)
            }
            ValueKind::Arith(a) => Value::Arith(self.arith(a)?),
        })
    }

    /// The expression of a derived measurement (`upl.md` section 22).
    fn arith(&mut self, a: &hir::Arith) -> Res<Arith> {
        Ok(match a {
            hir::Arith::Operand(e) => Arith::Operand(self.operand(e)?),
            hir::Arith::Neg(inner) => Arith::Neg(Box::new(self.arith(inner)?)),
            hir::Arith::Binary(op, l, r) => Arith::Binary {
                op: match op {
                    hir::ArithOp::Add => ArithOp::Add,
                    hir::ArithOp::Sub => ArithOp::Sub,
                    hir::ArithOp::Mul => ArithOp::Mul,
                    hir::ArithOp::Div => ArithOp::Div,
                },
                lhs: Box::new(self.arith(l)?),
                rhs: Box::new(self.arith(r)?),
            },
            hir::Arith::Abs(inner) => Arith::Abs(Box::new(self.arith(inner)?)),
            hir::Arith::Extreme(op, items) => Arith::Extreme {
                op: extreme(*op),
                args: items.iter().map(|i| self.arith(i)).collect::<Res<_>>()?,
            },
            hir::Arith::Reduce {
                op,
                body,
                otherwise,
            } => Arith::Reduce {
                op: extreme(*op),
                body: Box::new(self.arith(body)?),
                otherwise: match otherwise {
                    Some(e) => Some(self.operand(e)?),
                    None => None,
                },
            },
            hir::Arith::Count(conds) => Arith::Count(
                conds
                    .iter()
                    .map(|c| self.cond(c))
                    .collect::<Res<Vec<_>>>()?,
            ),
        })
    }

    /// The arguments of a call in signature order, without `on_error`.
    fn args(&mut self, c: &hir::Call) -> Res<Vec<(String, Value)>> {
        let sig: Option<&'static Sig> = if c.is_external() {
            None
        } else {
            builtins::lookup(c.name)
        };
        let mut out = Vec::new();
        for a in &c.args {
            if c.is_external() && a.name == "on_error" {
                continue;
            }
            let measure_keys = sig
                .and_then(|s| s.param(a.name))
                .is_some_and(|p| matches!(p.ty, Ty::Map(MapKey::Measure, _)));
            // The sequence of a subject (`upl.md` 9.1) is a constant of the target, never a
            // column of the candidates: a literal, or the target's value of a table column.
            let constant = sig
                .and_then(|s| s.param(a.name))
                .is_some_and(|p| matches!(p.ty, Ty::ConstSeq));
            let value = match (constant, a.value.expr().map(|e| &e.kind)) {
                (true, Some(ExprKind::Seq(s))) => Value::Str(s.clone()),
                (true, Some(ExprKind::Cell { table, column, .. })) => {
                    Value::Param(self.param(*table, *column)?)
                }
                _ => self.value(&a.value, measure_keys)?,
            };
            // The keys of a `lookup` table are sequences, not targets.
            let seq_keys = sig
                .and_then(|s| s.param(a.name))
                .is_some_and(|p| matches!(p.ty, Ty::Map(MapKey::Seq, _)));
            // The keys of `strands:` are oligos.
            let strand_keys = sig
                .and_then(|s| s.param(a.name))
                .is_some_and(|p| matches!(p.ty, Ty::Map(MapKey::Oligo, _)));
            let value = match value {
                Value::Map(entries) if strand_keys => Value::Map(
                    entries
                        .into_iter()
                        .map(|(k, v)| match k {
                            Key::Target(k) => (Key::Strand(k), v),
                            other => (other, v),
                        })
                        .collect(),
                ),
                other => other,
            };
            let value = match value {
                Value::Map(entries) if seq_keys => Value::Map(
                    entries
                        .into_iter()
                        .map(|(k, v)| match k {
                            Key::Target(k) => (Key::Seq(k), v),
                            other => (other, v),
                        })
                        .collect(),
                ),
                other => other,
            };
            out.push((a.name.to_string(), value));
        }
        Ok(out)
    }

    fn external(x: &hir::External) -> External {
        let unit = |t: &hir::ExternType| match t {
            hir::ExternType::Unit(u) => (Some(u.as_str()), builtins::unit_scale(*u)),
            _ => (None, 1.0),
        };
        let (result_unit, result_to_base) = x.result.as_ref().map_or((None, 1.0), unit);
        External {
            plugin: x.plugin.clone(),
            function: x.function.clone(),
            signature: x.signature.clone(),
            params: x
                .params
                .iter()
                .map(|p| {
                    let (u, scale) = unit(&p.ty);
                    ExternParam {
                        name: p.name.clone(),
                        ty: match p.ty {
                            hir::ExternType::Seq => "seq",
                            hir::ExternType::Int => "int",
                            hir::ExternType::Float => "float",
                            hir::ExternType::Bool => "bool",
                            hir::ExternType::Unit(_) => "unit",
                            hir::ExternType::Conditions => "conditions",
                            hir::ExternType::Measure => "measure",
                            hir::ExternType::Words(_) => "words",
                        },
                        unit: u,
                        from_base: 1.0 / scale,
                    }
                })
                .collect(),
            result_unit,
            result_to_base,
        }
    }

    fn measure(&mut self, i: usize) -> Res<()> {
        let p = self.p;
        let m = &p.measures[i];
        let c = &m.call;
        let args = self.args(c)?;
        let (lna, lna_as_dna) = self.lna_of(c)?;
        let ty = scalar_type(&m.ty)?;
        let shadow = self.provisional && m.index_dependent;
        let index_dependent = m.index_dependent && !shadow;
        let column_name = if shadow {
            format!("{} (provisional)", m.name)
        } else {
            m.name.clone()
        };
        let out = self.column(
            column_name.clone(),
            ty,
            Origin::Measure,
            index_dependent,
            vec![],
        );
        if shadow {
            self.shadow_measures[i] = Some(out);
        } else {
            self.measure_cols[i] = Some(out);
        }

        let mut detail_names: Vec<&str> = Vec::new();
        if !c.is_external() && c.name == "mapped_genes" {
            detail_names.push("off_targets");
            if c.arg("exempt").is_some() {
                detail_names.push("copies");
            }
            if let Some(Value::Record { fields, .. }) =
                args.iter().find(|(n, _)| n == "expression").map(|(_, v)| v)
            {
                detail_names.push("unexpressed");
                let level = fields.iter().find(|(n, _)| n == "level").map(|(_, v)| v);
                if level == Some(&Value::Word("transcripts".into())) {
                    detail_names.push("hit_transcripts");
                }
            }
        } else if !c.is_external() && matches!(c.name, "mapped_sites" | "offtarget_dg") {
            detail_names.push("sites");
        }
        let details = detail_names
            .into_iter()
            .map(|d| {
                self.column(
                    format!("{column_name}.{d}"),
                    Type::Text,
                    Origin::Detail { of: out },
                    index_dependent,
                    vec![],
                )
            })
            .collect();

        let mut reads = Vec::new();
        args.iter().for_each(|(_, v)| v.columns(&mut reads));
        let is_seq = |c: &ColumnId| self.plan.columns[*c].ty == Type::Seq;
        let mut dedup_key: Vec<ColumnId> = Vec::new();
        for c in reads.iter().filter(|c| is_seq(c)) {
            if !dedup_key.contains(c) {
                dedup_key.push(*c);
            }
        }
        let derived = reads.iter().any(|c| !is_seq(c));
        // The value depends on the LNA of the sequences too: the columns a mask reads.
        let mut masked = Vec::new();
        lna.iter().for_each(|(_, l)| l.columns(&mut masked));
        for c in masked.iter().filter(|c| is_seq(c)) {
            if !dedup_key.contains(c) {
                dedup_key.push(*c);
            }
        }
        let word = |name: &str| match args.iter().find(|(n, _)| n == name) {
            Some((_, Value::Word(w))) => w.clone(),
            Some((_, Value::Quantity { value, .. })) => value.to_string(),
            _ => "default".into(),
        };
        let backend = match (&c.external, c.name) {
            (Some(x), _) => format!("plugin/{}/{}", x.plugin, x.function),
            (None, _) if derived => "derived".into(),
            (None, "tm" | "rna_dna_dg37") => "thermo".into(),
            (None, "fold") => "fold".into(),
            (
                None,
                "duplex_dg" | "hairpin_dg" | "bound_fraction" | "dimer_dg" | "cross_dg"
                | "cross_bound",
            ) => "thermo/nn".into(),
            (None, "complex_fraction" | "complex_dg" | "complex_occupancy") => {
                "thermo/complex".into()
            }
            (None, "offtarget_dg" | "offtarget_load" | "specificity") => {
                format!("thermo/recall/{}", word("scope"))
            }
            (None, "subject_mismatches") => "subject/match".into(),
            (None, "subject_dg" | "subject_bound") => "subject/nn".into(),
            (None, "mapped_genes") => format!("transcriptome/{}", word("method")),
            (None, "mapped_sites") => "genome/local".into(),
            (None, "kmer_count") => format!("kmer/{}", word("k")),
            (None, _) => "native".into(),
        };
        self.measures.push(Measure {
            out,
            function: c.name.to_string(),
            args,
            cost: cost_class(c.cost(), c.is_external()),
            needs_reference: c.needs_reference(),
            external: c.external.as_deref().map(Self::external),
            on_error: c.external.as_ref().map(|x| match x.on_error {
                hir::OnError::Drop => OnError::Drop,
                hir::OnError::Fail => OnError::Fail,
            }),
            details,
            dynamic_details: c.is_external(),
            dedup_key,
            backend,
            batch: None,
            from: m.from.clone(),
            lna,
            lna_as_dna,
        });
        Ok(())
    }

    fn operand(&mut self, e: &hir::Expr) -> Res<Operand> {
        Ok(match &e.kind {
            ExprKind::Ref {
                decl: DeclRef::Measure(i),
                name,
            } => Operand::Column(self.measure_col(*i, name)?),
            ExprKind::Cell { table, column, .. } => Operand::Param(self.param(*table, *column)?),
            _ => match e.constant() {
                Some(value) => Operand::Number {
                    value,
                    ty: scalar_type(&e.ty)?,
                    exact: exact_of(e),
                },
                None => return unsupported(format!("the operand `{}`", e.text())),
            },
        })
    }

    fn cond(&mut self, c: &hir::Cond) -> Res<Cond> {
        Ok(match c {
            hir::Cond::And(a, b) => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match self.cond(side)? {
                        Cond::And(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                Cond::And(items)
            }
            hir::Cond::Or(a, b) => {
                let mut items = Vec::new();
                for side in [a, b] {
                    match self.cond(side)? {
                        Cond::Or(inner) => items.extend(inner),
                        other => items.push(other),
                    }
                }
                Cond::Or(items)
            }
            hir::Cond::Not(c) => Cond::Not(Box::new(self.cond(c)?)),
            hir::Cond::Compare(a, op, b) => Cond::Compare {
                lhs: self.operand(a)?,
                op: match op {
                    CmpOp::Lt => Cmp::Lt,
                    CmpOp::Le => Cmp::Le,
                    CmpOp::Gt => Cmp::Gt,
                    CmpOp::Ge => Cmp::Ge,
                    CmpOp::Eq => Cmp::Eq,
                },
                rhs: self.operand(b)?,
            },
            hir::Cond::In(v, lo, hi) => Cond::In {
                value: self.operand(v)?,
                low: self.operand(lo)?,
                high: self.operand(hi)?,
            },
            hir::Cond::Test(e) => match self.operand(e)? {
                Operand::Column(c) => Cond::Test(c),
                _ => return unsupported(format!("the condition `{}`", e.text())),
            },
        })
    }

    /// All requirements as one conjunction, in source order.
    fn filter(&mut self) -> Res<Option<Filter>> {
        if self.p.requires.is_empty() {
            return Ok(None);
        }
        let p = self.p;
        let mut items = Vec::new();
        let mut requires = Vec::new();
        let level = self.design;
        for r in p.requires.iter().filter(|r| r.design == level) {
            items.push(self.cond(&r.cond)?);
            requires.push(Require {
                text: r.cond.text(),
                span: r.span,
                from: r.from.clone(),
            });
        }
        if items.is_empty() {
            return Ok(None);
        }
        let cond = Cond::And(items);
        Ok(Some(Filter {
            waits_for: cond.columns(),
            cond,
            requires,
        }))
    }

    fn step(&mut self, s: &hir::Step) -> Res<Step> {
        let c = &s.call;
        let mut args = self.args(c)?;
        if !c.is_external()
            && matches!(
                c.name,
                "cross_hybridization" | "dimer_limit" | "isoform_coverage"
            )
        {
            // Both steps identify a unit by its oligos (0.7.0 `collapse_units`): the emitted
            // oligos that exist during selection are read whatever `oligos:` lists.
            let unit = self
                .p
                .emit
                .iter()
                .filter_map(|&i| self.seq_cols[i])
                .filter(|c| !self.plan.columns[*c].index_dependent)
                .map(Value::Column)
                .collect();
            args.push(("unit".to_string(), Value::List(unit)));
        }
        // `dimer_limit` scores the LNA of the emitted oligos it reads (`upl.md` 7.2).
        let mut lna = Vec::new();
        if let (Some(l), false, "dimer_limit") = (self.lna.clone(), c.is_external(), c.name) {
            let p = self.p;
            for &i in &p.emit {
                let Some(column) = self.seq_cols[i] else {
                    continue;
                };
                if self.plan.columns[column].index_dependent {
                    continue;
                }
                if let Some((operands, items)) = l.oligo(i) {
                    let piece = self.lna_piece(
                        &p.sequences[i].name,
                        SeqExpr::Column(column),
                        &operands,
                        &items,
                    )?;
                    lna.push((column, piece));
                }
            }
        }
        let scope = match (&c.external, c.name) {
            (Some(x), _) if x.per_target => Scope::PerTarget,
            (Some(_), _)
            | (None, "order" | "cross_hybridization" | "dimer_limit" | "offtarget_pool") => {
                Scope::Pool
            }
            _ => Scope::PerTarget,
        };
        let effect = match (c.is_external(), c.name) {
            (false, "order") => Effect::Reorder,
            (false, "isoform_coverage") => Effect::Report,
            _ => Effect::Remove,
        };
        let mut adds = Vec::new();
        if !c.is_external() && c.name == "avoid_clusters" {
            for (name, ty) in [
                ("on_target", Type::Int),
                ("off_target", Type::Int),
                ("target_ratio", Type::Float),
            ] {
                let origin = Origin::Step {
                    step: c.name.to_string(),
                };
                adds.push(self.column(name, ty, origin, false, vec![]));
            }
        }
        Ok(Step {
            function: c.name.to_string(),
            args,
            scope,
            effect,
            cost: cost_class(c.cost(), c.is_external()),
            needs_reference: c.needs_reference(),
            external: c.external.as_deref().map(Self::external),
            adds,
            from: s.from.clone(),
            lna,
        })
    }

    fn emit(&mut self, index: ColumnId, steps: &[Step]) -> Res<Emit> {
        let p = self.p;
        let out = |plan: &Plan, column: ColumnId| OutColumn {
            name: plan.columns[column].name.clone(),
            column,
        };
        let seq = |lw: &Self, i: usize| lw.seq_cols[i].expect("every sequence is lowered");
        let mut oligos = Vec::new();
        for &i in &p.emit {
            let name = &p.sequences[i].name;
            let declared = p.modifications.iter().find(|m| &m.name == name);
            let modification = match declared {
                Some(m) => Some(self.record("modify", m)?),
                None => None,
            };
            let layout = match declared.and_then(|m| upl_check::modify::layout(p, m)) {
                Some(l) => Some(Layout {
                    operands: l
                        .leaves
                        .iter()
                        .map(|e| self.seq_expr(e))
                        .collect::<Res<Vec<_>>>()?,
                    regions: l.regions,
                }),
                None => None,
            };
            oligos.push(EmitOligo {
                name: name.clone(),
                column: seq(self, i),
                modification,
                layout,
            });
        }
        let Some(Op::Extract(x)) = self.plan.nodes.first().map(|n| &n.op) else {
            return unsupported("a plan without windows");
        };
        let mut columns = vec![x.start, x.end, index];
        columns.extend(oligos.iter().map(|o| o.column));
        columns.extend(
            (0..p.sequences.len())
                .filter(|&i| !p.sequences[i].oligo && !design_seq(&p.sequences[i]))
                .map(|i| seq(self, i)),
        );
        for (i, _) in p
            .measures
            .iter()
            .enumerate()
            .filter(|(_, m)| m.of.is_none())
        {
            let c = self.measure_cols[i].expect("every measurement is lowered");
            columns.push(c);
            let m = self.measures.iter().find(|m| m.out == c);
            columns.extend(m.into_iter().flat_map(|m| m.details.iter().copied()));
        }
        columns.extend(steps.iter().flat_map(|s| s.adds.iter().copied()));

        let s = &p.summary;
        let summary_columns = match s.arg("columns") {
            Some(a) => {
                let mut cols = Vec::new();
                self.value(&a.value, false)?.columns(&mut cols);
                cols
            }
            None => Vec::new(),
        };
        let stats = s
            .arg("stats")
            .map(|a| {
                a.value
                    .list()
                    .iter()
                    .filter_map(|v| v.word())
                    .map(str::to_string)
                    .collect()
            })
            .unwrap_or_default();
        Ok(Emit {
            oligos,
            columns: columns.into_iter().map(|c| out(&self.plan, c)).collect(),
            summary: Summary {
                columns: summary_columns
                    .into_iter()
                    .map(|c| out(&self.plan, c))
                    .collect(),
                stats,
                report: s.word("report").unwrap_or("none").to_string(),
                embed_raw: s.word("embed_raw") == Some("true"),
            },
        })
    }
}

fn extreme(op: hir::Extreme) -> Extreme {
    match op {
        hir::Extreme::Min => Extreme::Min,
        hir::Extreme::Max => Extreme::Max,
    }
}
