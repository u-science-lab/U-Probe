//! The plan verifier: well-formedness rules every plan must satisfy, checked after lowering
//! and after every pass (always in tests, in debug builds in the driver).
//!
//! | Rule | Meaning |
//! |---|---|
//! | `shape` | `Extract` first, `Emit` last, one `Finalize`; stages never go backwards; ids are positions |
//! | `defined` | every column is defined by exactly one node, before every node that reads it (inside `Finalize` an index-free column may be defined again, by an identical operation) |
//! | `type` | operations get and produce columns of the right type; comparisons have comparable sides |
//! | `filter` | a filter reads only columns computed before it, lists them in `waits_for`, and reads nothing index-dependent |
//! | `selection` | select steps see only surviving candidates: no filter and no measurement stands after the first step, and steps read nothing index-dependent |
//! | `index` | a column is index-dependent exactly when it reads `index` or an index-dependent column, and such a column is defined only inside `Finalize` |
//! | `param` | every parameter reference exists and has the right type; every target has a value of that type; a list parameter of a measure expression stands inside one reduction, whose lists have one length per target |
//! | `length` | sequence columns carry one static length per target, equal to the length of their expression |
//! | `distinct` | `distinct` stands only inside `Finalize` (it reads `index`), over a `seq` list parameter; a design-wide list is the same for every target |
//! | `complex` | a complex measurement names a complex of the plan, with one sequence column per strand and per helix and, in `without`, one of its strands; a complex has 2 to 8 strands, helices between two different strands of it, junctions over its helices and a finite junction energy; copies, `then`, `dilution` and `complex_occupancy` go with `model: sites` on one helix between two oligos, the first strand without copies |
//! | `batch` | batch members share a back end, have no row-removing node between them, and need nothing computed after the first member |

use crate::ir::*;
use crate::lower::static_len;
use std::collections::HashMap;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VerifyError {
    /// The rule that is broken (table in the module documentation).
    pub rule: &'static str,
    pub node: Option<NodeId>,
    pub message: String,
}

impl std::fmt::Display for VerifyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.node {
            Some(n) => write!(f, "[{}] n{n}: {}", self.rule, self.message),
            None => write!(f, "[{}] {}", self.rule, self.message),
        }
    }
}

struct Verifier<'a> {
    plan: &'a Plan,
    errors: Vec<VerifyError>,
    node: Option<NodeId>,
    /// Position of the definition of each column: node and slot inside the node.
    defined: HashMap<ColumnId, (usize, usize)>,
    builds: HashMap<ColumnId, &'a Build>,
    measures: HashMap<ColumnId, &'a Measure>,
    in_finalize: bool,
}

impl Plan {
    /// Checks the well-formedness rules; returns every violation.
    pub fn verify(&self) -> Result<(), Vec<VerifyError>> {
        let mut v = Verifier {
            plan: self,
            errors: Vec::new(),
            node: None,
            defined: HashMap::new(),
            builds: HashMap::new(),
            measures: HashMap::new(),
            in_finalize: false,
        };
        v.tables();
        if v.errors.is_empty() {
            v.nodes();
        }
        if v.errors.is_empty() {
            v.batches();
        }
        if v.errors.is_empty() {
            Ok(())
        } else {
            Err(v.errors)
        }
    }

    /// Panics with the violations; used after lowering and after every pass in debug builds.
    pub fn assert_valid(&self, when: &str) {
        if let Err(errors) = self.verify() {
            let list: Vec<String> = errors.iter().map(ToString::to_string).collect();
            panic!("invalid plan {when}:\n  {}", list.join("\n  "));
        }
    }
}

impl<'a> Verifier<'a> {
    fn err(&mut self, rule: &'static str, message: impl Into<String>) {
        self.errors.push(VerifyError {
            rule,
            node: self.node,
            message: message.into(),
        });
    }

    fn name(&self, c: ColumnId) -> String {
        format!("`{}` (c{c})", self.plan.columns[c].name)
    }

    /// Ids, the parameter table and the references into both tables.
    fn tables(&mut self) {
        let plan = self.plan;
        for (i, c) in plan.columns.iter().enumerate() {
            if c.id != i {
                self.err("shape", format!("column at position {i} has id {}", c.id));
            }
            if c.ty == Type::Seq {
                if c.len_by_target.len() != plan.targets.len() {
                    self.err(
                        "length",
                        format!("`{}` has no static length per target", c.name),
                    );
                } else if c.len != c.len_by_target.iter().copied().reduce(Len::union) {
                    self.err(
                        "length",
                        format!("`{}`: `len` is not the union over targets", c.name),
                    );
                }
                if c.len_by_target.iter().any(|l| l.min > l.max) {
                    self.err(
                        "length",
                        format!("`{}` has a reversed length interval", c.name),
                    );
                }
            }
            if let Origin::Detail { of } = c.origin {
                if of >= plan.columns.len() {
                    self.err(
                        "shape",
                        format!("`{}` is a detail of a missing column", c.name),
                    );
                }
            }
        }
        for (i, p) in plan.params.iter().enumerate() {
            if p.id != i {
                self.err(
                    "shape",
                    format!("parameter at position {i} has id {}", p.id),
                );
            }
        }
        fn fits(v: &ParamValue, ty: Type) -> bool {
            matches!(
                (v, ty),
                (ParamValue::Seq(_), Type::Seq)
                    | (ParamValue::Int(_), Type::Int)
                    | (ParamValue::Text(_), Type::Text)
                    | (ParamValue::Number { .. }, Type::Float | Type::Quantity(_))
            )
        }
        for t in &plan.targets {
            if t.values.len() != plan.params.len() {
                self.err(
                    "param",
                    format!(
                        "target `{}` has {} values for {} parameters",
                        t.name,
                        t.values.len(),
                        plan.params.len()
                    ),
                );
                continue;
            }
            for (p, v) in plan.params.iter().zip(&t.values) {
                let ok = match (p.count, v) {
                    // The count 0 is a list of any length (`T[]`, `upl.md` 22.6).
                    (Some(n), ParamValue::List(items)) => {
                        (n == 0 || items.len() == n) && items.iter().all(|i| fits(i, p.ty))
                    }
                    (None, v) => fits(v, p.ty),
                    _ => false,
                };
                if !ok {
                    self.err(
                        "param",
                        format!(
                            "target `{}`: the value of `{}` is not of its type",
                            t.name, p.name
                        ),
                    );
                }
            }
        }
        for (i, n) in plan.nodes.iter().enumerate() {
            self.node = Some(i);
            if n.id != i {
                self.err("shape", format!("node at position {i} has id {}", n.id));
            }
            if n.stage != n.op.stage() {
                self.err(
                    "shape",
                    format!("a `{}` node in stage `{}`", n.op.name(), n.stage.as_str()),
                );
            }
            let mut columns = n.op.defines();
            let mut params = Vec::new();
            match &n.op {
                Op::Finalize(f) => {
                    for b in &f.builds {
                        b.expr.columns(&mut columns);
                        b.expr.params(&mut params);
                    }
                    for m in &f.measures {
                        columns.extend(m.reads());
                        columns.extend(m.dedup_key.iter().copied());
                        m.args.iter().for_each(|(_, v)| v.params(&mut params));
                    }
                }
                Op::Build(b) => b.expr.params(&mut params),
                Op::Measure(m) => {
                    columns.extend(m.dedup_key.iter().copied());
                    m.args.iter().for_each(|(_, v)| v.params(&mut params));
                }
                Op::Select(s) => s.args.iter().for_each(|(_, v)| v.params(&mut params)),
                Op::Filter(f) => {
                    columns.extend(f.waits_for.iter().copied());
                    for o in f.cond.operands() {
                        if let Operand::Param(p) = o {
                            params.push(*p);
                        }
                    }
                }
                Op::Extract(x) => x
                    .source_args
                    .iter()
                    .for_each(|(_, v)| v.params(&mut params)),
                Op::Emit(_) => {}
            }
            columns.extend(n.op.reads());
            if let Some(c) = columns.iter().find(|c| **c >= plan.columns.len()) {
                self.err("defined", format!("column c{c} does not exist"));
            }
            if let Some(p) = params.iter().find(|p| **p >= plan.params.len()) {
                self.err("param", format!("parameter p{p} does not exist"));
            }
        }
        self.node = None;
    }

    fn define(&mut self, c: ColumnId, slot: usize) {
        let pos = (self.node.unwrap_or(0), slot);
        if self.defined.insert(c, pos).is_some() {
            let name = self.name(c);
            self.err("defined", format!("{name} is defined twice"));
        }
    }

    fn read(&mut self, c: ColumnId, by: &str) {
        if !self.defined.contains_key(&c) {
            let name = self.name(c);
            self.err("defined", format!("{by} reads {name} before it is defined"));
        }
    }

    fn int_expr(&mut self, e: &IntExpr) {
        let plan = self.plan;
        match e {
            IntExpr::Param(p) => {
                if plan.params[*p].ty != Type::Int || plan.params[*p].count.is_some() {
                    self.err(
                        "param",
                        format!("`{}` is used as an int", plan.params[*p].name),
                    );
                }
            }
            IntExpr::Element { list, index } => self.list(*list, Type::Int, Some(*index)),
            IntExpr::Cycle { list, k } => {
                self.list(*list, Type::Int, None);
                self.int_expr(k);
            }
            IntExpr::Add(a, b) => {
                self.int_expr(a);
                self.int_expr(b);
            }
            IntExpr::Neg(a) => self.int_expr(a),
            IntExpr::Mod { value, modulus } => {
                self.int_expr(value);
                if *modulus < 1 {
                    self.err("type", format!("`mod` by {modulus}"));
                }
            }
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                self.bool_expr(cond, "a condition");
                self.int_expr(then);
                self.int_expr(otherwise);
            }
            IntExpr::Index => {
                if !self.in_finalize {
                    self.err("index", "`index` is read outside `Finalize`");
                }
            }
            IntExpr::Const(_) | IntExpr::Candidate => {}
        }
    }

    /// The condition of a conditional expression: its comparisons on columns follow the
    /// rules of a filter.
    fn bool_expr(&mut self, c: &BoolExpr, by: &str) {
        match c {
            BoolExpr::Const(_) => {}
            BoolExpr::And(items) | BoolExpr::Or(items) => {
                items.iter().for_each(|i| self.bool_expr(i, by))
            }
            BoolExpr::Not(a) => self.bool_expr(a, by),
            BoolExpr::Int { lhs, rhs, .. } => {
                self.int_expr(lhs);
                self.int_expr(rhs);
            }
            BoolExpr::Columns(cond) => {
                for c in cond.columns() {
                    self.read(c, by);
                }
                self.cond(cond);
            }
        }
    }

    fn list(&mut self, p: ParamId, ty: Type, index: Option<usize>) {
        let param = &self.plan.params[p];
        match param.count {
            Some(n) if param.ty == ty && index.is_none_or(|i| (1..=n).contains(&i)) => {}
            _ => self.err(
                "param",
                format!(
                    "`{}` is not a list of {} with that element",
                    param.name,
                    ty.name()
                ),
            ),
        }
    }

    fn seq_expr(&mut self, e: &SeqExpr, by: &str) {
        let plan = self.plan;
        match e {
            SeqExpr::Lit(_) => {}
            SeqExpr::Column(c) => {
                self.read(*c, by);
                if plan.columns[*c].ty != Type::Seq {
                    let name = self.name(*c);
                    self.err("type", format!("{by} uses {name} as a sequence"));
                }
            }
            SeqExpr::Param(p) => {
                if plan.params[*p].ty != Type::Seq || plan.params[*p].count.is_some() {
                    self.err(
                        "param",
                        format!("`{}` is used as a sequence", plan.params[*p].name),
                    );
                }
            }
            SeqExpr::Element { list, index } => self.list(*list, Type::Seq, Some(*index)),
            SeqExpr::Cycle { list, k } => {
                self.list(*list, Type::Seq, None);
                self.int_expr(k);
            }
            SeqExpr::Distinct { list, design_wide } => {
                self.list(*list, Type::Seq, None);
                if !self.in_finalize {
                    self.err("distinct", "`distinct` reads `index` outside `Finalize`");
                }
                // One list for the whole design: every target carries the same value.
                let mut values = plan.targets.iter().map(|t| t.values.get(*list));
                let first = values.next().flatten();
                if *design_wide && values.any(|v| v != first) {
                    self.err(
                        "distinct",
                        format!(
                            "`{}` is drawn from design-wide but differs between targets",
                            plan.params[*list].name
                        ),
                    );
                }
            }
            SeqExpr::Concat(items) => items.iter().for_each(|i| self.seq_expr(i, by)),
            SeqExpr::Rc(a) | SeqExpr::Reverse(a) => self.seq_expr(a, by),
            SeqExpr::Slice { base, from, to } => {
                self.seq_expr(base, by);
                self.int_expr(from);
                self.int_expr(to);
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                self.bool_expr(cond, by);
                self.seq_expr(then, by);
                self.seq_expr(otherwise, by);
            }
        }
    }

    /// The index rule for a column defined from `reads`. A build may be marked
    /// index-dependent without reading `index` (`may_overmark`): the mark is that of the
    /// expression as written, and `fold` can remove the branch of a conditional that read
    /// `index`. Evaluating such a column in `Finalize` is sound; the reverse is not.
    fn index_rule(
        &mut self,
        out: ColumnId,
        reads_index: bool,
        reads: &[ColumnId],
        may_overmark: bool,
    ) {
        let plan = self.plan;
        let dependent = reads_index || reads.iter().any(|c| plan.columns[*c].index_dependent);
        let marked = plan.columns[out].index_dependent;
        let name = self.name(out);
        if marked != dependent && !(may_overmark && marked) {
            self.err(
                "index",
                format!(
                    "{name} is marked index-{} but its inputs say otherwise",
                    if dependent { "free" } else { "dependent" }
                ),
            );
        } else if marked && !self.in_finalize {
            self.err(
                "index",
                format!("{name} is index-dependent and built outside `Finalize`"),
            );
        }
    }

    fn build(&mut self, b: &'a Build, slot: usize) {
        let plan = self.plan;
        let col = &plan.columns[b.out];
        let by = format!("the build of `{}`", col.name);
        if col.ty != Type::Seq || !matches!(col.origin, Origin::Part | Origin::Oligo | Origin::Temp)
        {
            self.err("type", format!("{by} does not define a sequence column"));
            return;
        }
        self.seq_expr(&b.expr, &by);
        let mut reads = Vec::new();
        b.expr.columns(&mut reads);
        self.index_rule(b.out, b.expr.reads_index(), &reads, true);
        if self.errors.is_empty() {
            for t in 0..plan.targets.len() {
                let found = static_len(plan, &b.expr, t);
                if found.is_some() && found != col.len_by_target.get(t).copied() {
                    self.err(
                        "length",
                        format!(
                            "`{}`: the static length for target `{}` is not that of its expression",
                            col.name, plan.targets[t].name
                        ),
                    );
                }
            }
        }
        self.define_or_recompute(b.out, slot, |v| {
            v.builds.get(&b.out).is_some_and(|x| *x == b)
        });
        self.builds.entry(b.out).or_insert(b);
    }

    fn define_or_recompute(&mut self, out: ColumnId, slot: usize, same: impl Fn(&Self) -> bool) {
        let earlier = self.defined.get(&out).copied();
        match earlier {
            Some((node, _)) if self.in_finalize && Some(node) != self.node => {
                let name = self.name(out);
                if self.plan.columns[out].index_dependent || !same(self) {
                    self.err(
                        "defined",
                        format!("{name} is defined again in `Finalize` by a different operation"),
                    );
                }
            }
            _ => self.define(out, slot),
        }
    }

    /// A list parameter of an expression stands inside one reduction, whose lists have one
    /// length per target (`upl.md` 22.6).
    fn arith(&mut self, a: &Arith, reduced: bool, by: &str) {
        let plan = self.plan;
        match a {
            Arith::Operand(Operand::Param(p)) => match plan.params.get(*p) {
                None => self.err(
                    "param",
                    format!("{by} reads a parameter that does not exist"),
                ),
                Some(x) if x.count.is_some() && !reduced => self.err(
                    "param",
                    format!("{by} reads the list `{}` outside a reduction", x.name),
                ),
                Some(x) if matches!(x.ty, Type::Seq | Type::Text) => self.err(
                    "param",
                    format!("{by} reads `{}`, which is no number", x.name),
                ),
                Some(_) => {}
            },
            Arith::Operand(_) | Arith::Count(_) => {}
            Arith::Neg(x) | Arith::Abs(x) => self.arith(x, reduced, by),
            Arith::Binary { lhs, rhs, .. } => {
                self.arith(lhs, reduced, by);
                self.arith(rhs, reduced, by);
            }
            Arith::Extreme { args, .. } => {
                if args.len() < 2 {
                    self.err(
                        "type",
                        format!("{by} takes the extreme of fewer than 2 values"),
                    );
                }
                for x in args {
                    self.arith(x, reduced, by);
                }
            }
            Arith::Reduce { body, .. } => {
                let lists = body.list_params(&plan.params);
                if reduced || lists.is_empty() {
                    self.err(
                        "param",
                        format!("{by} has a reduction inside a reduction, or one over no list"),
                    );
                }
                for t in &plan.targets {
                    let mut lengths = lists.iter().map(|p| match t.values.get(*p) {
                        Some(ParamValue::List(items)) => Some(items.len()),
                        _ => None,
                    });
                    let first = lengths.next().flatten();
                    if first.is_none() || lengths.any(|n| n != first) {
                        self.err(
                            "param",
                            format!(
                                "{by}: the lists of a reduction differ in length for target `{}`",
                                t.name
                            ),
                        );
                    }
                }
                self.arith(body, true, by);
            }
        }
    }

    fn measure(&mut self, m: &'a Measure, slot: usize) {
        let plan = self.plan;
        let col = &plan.columns[m.out];
        let by = format!("the measurement `{}`", col.name);
        if matches!(col.ty, Type::Seq | Type::Text) || col.origin != Origin::Measure {
            self.err("type", format!("{by} does not define a measurement column"));
        }
        if let Some(a) = m.arith() {
            self.arith(a, false, &by);
        }
        let reads = m.reads();
        for c in &reads {
            self.read(*c, &by);
            if plan.columns[*c].ty == Type::Text {
                self.err("type", format!("{by} reads a detail column"));
            }
        }
        let seqs: Vec<ColumnId> = reads
            .iter()
            .copied()
            .filter(|c| plan.columns[*c].ty == Type::Seq)
            .collect();
        if seqs.iter().any(|c| !m.dedup_key.contains(c))
            || m.dedup_key.iter().any(|c| !seqs.contains(c))
        {
            self.err(
                "type",
                format!("the dedup key of {by} is not its sequence arguments"),
            );
        }
        if m.external.is_some() != m.on_error.is_some()
            || (m.cost == CostClass::HeavyExternal && m.external.is_none())
        {
            self.err(
                "type",
                format!("{by} mixes built-in and external properties"),
            );
        }
        for d in &m.details {
            let dc = &plan.columns[*d];
            if dc.ty != Type::Text
                || dc.origin != (Origin::Detail { of: m.out })
                || dc.index_dependent != col.index_dependent
            {
                self.err(
                    "type",
                    format!("{by} has a detail column that is not its own"),
                );
            }
        }
        if m.external.is_none()
            && matches!(
                m.function.as_str(),
                "complex_fraction" | "complex_dg" | "complex_occupancy"
            )
        {
            self.complex(m, &by);
        }
        self.index_rule(m.out, false, &reads, false);
        if let Some(b) = m.batch {
            match plan.batches.get(b) {
                Some(batch) if batch.backend == m.backend && batch.measures.contains(&m.out) => {}
                _ => self.err("batch", format!("{by} is not a member of its batch")),
            }
        }
        let same = |v: &Self| {
            v.measures.get(&m.out).is_some_and(|x| {
                let mut x = (*x).clone();
                x.batch = m.batch;
                x == *m
            })
        };
        self.define_or_recompute(m.out, slot, same);
        for d in &m.details {
            if self.defined.get(d).is_none_or(|p| Some(p.0) == self.node) {
                self.define(*d, slot);
            }
        }
        self.measures.entry(m.out).or_insert(m);
    }

    /// Rule `complex` (`upl.md` 23).
    fn complex(&mut self, m: &Measure, by: &str) {
        let plan = self.plan;
        let arg = |name: &str| m.args.iter().find(|(n, _)| n == name).map(|(_, v)| v);
        let Some(Value::Word(name)) = arg("complex") else {
            self.err("complex", format!("{by} names no complex"));
            return;
        };
        let Some(c) = plan.complexes.iter().find(|c| &c.name == name) else {
            self.err(
                "complex",
                format!("{by} names `{name}`, which the plan does not hold"),
            );
            return;
        };
        let columns = |v: Option<&Value>| match v {
            Some(Value::List(items)) => items
                .iter()
                .all(|i| matches!(i, Value::Column(c) if plan.columns[*c].ty == Type::Seq))
                .then_some(items.len()),
            _ => None,
        };
        if columns(arg("strands")) != Some(c.strands.len())
            || columns(arg("helices")) != Some(c.helices.len())
        {
            self.err(
                "complex",
                format!("{by} does not carry one sequence per strand and per helix of `{name}`"),
            );
        }
        match arg("without") {
            None => {}
            Some(Value::Word(w)) if c.strands.contains(w) => {}
            Some(_) => self.err(
                "complex",
                format!("{by}: `without` is no strand of `{name}`"),
            ),
        }
        let n = c.strands.len();
        let helices_ok = c.helices.iter().all(|h| h.a < n && h.b < n && h.a != h.b);
        let junctions_ok = c
            .junctions
            .iter()
            .all(|j| j.helices.len() >= 2 && j.helices.iter().all(|h| *h < c.helices.len()));
        if !(2..=8).contains(&n) || !helices_ok || !junctions_ok || !c.junction.is_finite() {
            self.err("complex", format!("the complex `{name}` is malformed"));
        }
        // Copies and the independent-sites evaluation (`upl.md` 23.5).
        let two_oligos = n == 2 && c.helices.len() == 1 && c.target.is_none();
        let copies_ok = c.copies.is_empty()
            || (c.copies.len() == n && c.copies[0] == 1 && c.copies.iter().all(|k| *k >= 1));
        if !copies_ok || (c.sites() > 1 && !two_oligos) {
            self.err(
                "complex",
                format!("the copies of the complex `{name}` are malformed"),
            );
        }
        let sites = match arg("model") {
            None => false,
            Some(Value::Word(w)) if w == "sites" => true,
            Some(_) => {
                self.err("complex", format!("{by}: `model` is not `sites`"));
                false
            }
        };
        let steps =
            match arg("then") {
                None => true,
                Some(Value::List(items)) => !items.is_empty()
                    && items.iter().all(
                        |i| matches!(i, Value::Record { function, .. } if function == "conditions"),
                    ),
                Some(_) => false,
            };
        let dilution = match arg("dilution") {
            None => true,
            Some(v) => arg("then").is_some() && v.number().is_some_and(|d| d >= 1.0),
        };
        if !steps || !dilution {
            self.err(
                "complex",
                format!("{by}: `then` is not a list of conditions, or `dilution` is not a factor of at least 1 before them"),
            );
        }
        let needs_sites = m.function == "complex_occupancy"
            || c.sites() > 1
            || arg("then").is_some()
            || arg("dilution").is_some();
        if (needs_sites && !sites)
            || (sites && (!two_oligos || arg("without").is_some()))
            || (m.function == "complex_dg" && (sites || c.sites() > 1))
        {
            self.err(
                "complex",
                format!("{by} is not an evaluation of identical sites of one helix between two oligos, or misses `model: sites`"),
            );
        }
    }

    fn operand_type(&self, o: &Operand) -> Type {
        match o {
            Operand::Column(c) => self.plan.columns[*c].ty,
            Operand::Param(p) => self.plan.params[*p].ty,
            Operand::Number { ty, .. } => *ty,
        }
    }

    fn cond(&mut self, c: &Cond) {
        let plan = self.plan;
        match c {
            Cond::Const(_) => {}
            Cond::And(items) | Cond::Or(items) => items.iter().for_each(|i| self.cond(i)),
            Cond::Not(c) => self.cond(c),
            Cond::Test(col) => {
                if plan.columns[*col].ty != Type::Bool {
                    let name = self.name(*col);
                    self.err("type", format!("{name} is tested but is not a bool"));
                }
            }
            Cond::Compare { lhs, rhs, .. } => self.comparable(&[lhs, rhs]),
            Cond::In { value, low, high } => self.comparable(&[value, low, high]),
        }
    }

    fn comparable(&mut self, operands: &[&Operand]) {
        let plan = self.plan;
        let first = self.operand_type(operands[0]);
        for o in operands {
            let ty = self.operand_type(o);
            let scalar_param = match o {
                Operand::Param(p) => plan.params[*p].count.is_none(),
                _ => true,
            };
            if !ty.is_numeric() || !ty.comparable(first) || !scalar_param {
                self.err(
                    "type",
                    format!("a comparison of {} with {}", first.name(), ty.name()),
                );
            }
        }
    }

    fn nodes(&mut self) {
        let plan = self.plan;
        let n = plan.nodes.len();
        let count = |f: fn(&Op) -> bool| plan.nodes.iter().filter(|n| f(&n.op)).count();
        if !matches!(plan.nodes.first().map(|n| &n.op), Some(Op::Extract(_)))
            || !matches!(plan.nodes.last().map(|n| &n.op), Some(Op::Emit(_)))
            || count(|o| matches!(o, Op::Extract(_))) != 1
            || count(|o| matches!(o, Op::Emit(_))) != 1
            || count(|o| matches!(o, Op::Finalize(_))) != 1
        {
            self.err(
                "shape",
                "a plan is one `Extract`, then nodes, one `Finalize`, and one `Emit` at the end",
            );
            return;
        }
        let mut stage = Stage::Candidates;
        for i in 0..n {
            let node = &plan.nodes[i];
            self.node = Some(i);
            if node.stage < stage {
                let rule = if stage == Stage::Select {
                    "selection"
                } else {
                    "shape"
                };
                self.err(
                    rule,
                    format!(
                        "a `{}` node stands after the `{}` stage began",
                        node.op.name(),
                        stage.as_str()
                    ),
                );
            }
            stage = stage.max(node.stage);
            match &node.op {
                Op::Extract(x) => {
                    let lens_ok = x
                        .parts
                        .iter()
                        .all(|p| plan.columns[p.column].ty == Type::Seq)
                        && plan.columns[x.site].ty == Type::Seq;
                    if !lens_ok || x.length.min > x.length.max || x.step == 0 {
                        self.err("type", "the windows are not well formed");
                    }
                    for (slot, c) in node.op.defines().into_iter().enumerate() {
                        if plan.columns[c].index_dependent {
                            self.err("index", "a window column is marked index-dependent");
                        }
                        self.define(c, slot);
                    }
                }
                Op::Build(b) => self.build(b, 0),
                Op::Measure(m) => self.measure(m, 0),
                Op::Filter(f) => {
                    let reads = f.cond.columns();
                    for c in &reads {
                        self.read(*c, "a filter");
                        let col = &plan.columns[*c];
                        if col.index_dependent {
                            let name = self.name(*c);
                            self.err(
                                "filter",
                                format!("a filter reads the index-dependent {name}"),
                            );
                        }
                        if matches!(col.ty, Type::Seq | Type::Text) {
                            let name = self.name(*c);
                            self.err(
                                "type",
                                format!("a filter reads {name}, which is not a measurement value"),
                            );
                        }
                    }
                    if f.waits_for != reads {
                        self.err(
                            "filter",
                            "`waits_for` is not the set of columns the condition reads",
                        );
                    }
                    self.cond(&f.cond);
                }
                Op::Select(s) => {
                    for c in s.reads() {
                        self.read(c, &format!("the step `{}`", s.function));
                        if plan.columns[c].index_dependent {
                            let name = self.name(c);
                            self.err(
                                "selection",
                                format!(
                                    "the step `{}` reads the index-dependent {name}",
                                    s.function
                                ),
                            );
                        }
                    }
                    for (slot, c) in s.adds.iter().enumerate() {
                        self.define(*c, slot);
                    }
                }
                Op::Finalize(f) => {
                    self.in_finalize = true;
                    let col = &plan.columns[f.index];
                    if col.ty != Type::Int || col.origin != Origin::Index || !col.index_dependent {
                        self.err(
                            "index",
                            "the index column of `Finalize` is not an index column",
                        );
                    }
                    self.define(f.index, 0);
                    let mut slot = 1;
                    let mut seen = Vec::new();
                    for b in &f.builds {
                        if seen.contains(&b.out) {
                            self.err(
                                "defined",
                                format!("{} is built twice in `Finalize`", self.name(b.out)),
                            );
                        }
                        seen.push(b.out);
                        self.build(b, slot);
                        slot += 1;
                    }
                    for m in &f.measures {
                        if seen.contains(&m.out) {
                            self.err(
                                "defined",
                                format!("{} is measured twice in `Finalize`", self.name(m.out)),
                            );
                        }
                        seen.push(m.out);
                        self.measure(m, slot);
                        slot += 1;
                    }
                    self.in_finalize = false;
                }
                Op::Emit(e) => {
                    for c in node.op.reads() {
                        self.read(c, "`Emit`");
                    }
                    if e.oligos.is_empty()
                        || e.oligos
                            .iter()
                            .any(|o| plan.columns[o.column].ty != Type::Seq)
                    {
                        self.err(
                            "type",
                            "`Emit` needs at least one oligo, each a sequence column",
                        );
                    }
                    if e.summary
                        .columns
                        .iter()
                        .any(|c| matches!(plan.columns[c.column].ty, Type::Seq | Type::Text))
                    {
                        self.err("type", "`summary` lists a column that is not a measurement");
                    }
                }
            }
        }
        self.node = None;
        for c in 0..plan.columns.len() {
            if !self.defined.contains_key(&c) {
                let name = self.name(c);
                self.err("defined", format!("no node defines {name}"));
            }
        }
    }

    fn batches(&mut self) {
        let plan = self.plan;
        // Every measurement and every row-removing operation by position in execution order;
        // a measurement recomputed in `Finalize` is a second entry, in that stage.
        type Place = (usize, usize);
        let mut measures: HashMap<(ColumnId, Stage), (&Measure, Place)> = HashMap::new();
        let mut removing: Vec<(usize, usize)> = Vec::new();
        for (i, n) in plan.nodes.iter().enumerate() {
            match &n.op {
                Op::Measure(m) => {
                    measures.insert((m.out, Stage::Candidates), (m, (i, 0)));
                    if m.drops() {
                        removing.push((i, 0));
                    }
                }
                Op::Finalize(f) => {
                    for (j, m) in f.measures.iter().enumerate() {
                        let pos = (i, 1 + f.builds.len() + j);
                        measures.insert((m.out, Stage::Finalize), (m, pos));
                        if m.drops() {
                            removing.push(pos);
                        }
                    }
                }
                op if op.removes_rows() => removing.push((i, 0)),
                _ => {}
            }
        }
        for (i, b) in plan.batches.iter().enumerate() {
            if b.id != i {
                self.err("batch", format!("batch at position {i} has id {}", b.id));
            }
            if b.measures.is_empty() {
                self.err("batch", format!("batch b{i} is empty"));
            }
            let mut members: Vec<(&Measure, (usize, usize))> = Vec::new();
            for c in &b.measures {
                match measures.get(&(*c, b.stage)) {
                    Some((m, pos)) if m.batch == Some(i) && m.backend == b.backend => {
                        members.push((*m, *pos));
                    }
                    _ => self.err(
                        "batch",
                        format!("batch b{i} lists a column that is not one of its measurements"),
                    ),
                }
            }
            let places = members.iter().map(|m| m.1);
            let (Some(first), Some(last)) = (places.clone().min(), places.max()) else {
                continue;
            };
            if removing.iter().any(|r| *r >= first && *r < last) {
                self.err(
                    "batch",
                    format!("batch b{i} spans an operation that removes rows"),
                );
            }
            for (m, _) in &members {
                for r in m.reads() {
                    if self.defined.get(&r).is_some_and(|d| *d >= first) {
                        let name = self.name(r);
                        self.err(
                            "batch",
                            format!("batch b{i} needs {name}, computed after its first member"),
                        );
                    }
                }
            }
        }
    }
}
