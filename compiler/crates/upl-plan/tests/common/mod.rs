//! Shared by the plan tests: loading sources, and a tiny abstract interpreter that runs a plan
//! over synthetic candidates with deterministic fake measurements and select steps.
#![allow(dead_code)]

use std::collections::HashMap;
use std::path::PathBuf;
use upl_plan::passes::reverse_complement;
use upl_plan::*;

pub const MIX: &str = include_str!("../data/mix.upl");
/// Derived measurements (`upl.md` section 22) in every position the passes can put them.
pub const ARITH: &str = include_str!("../data/arith.upl");
/// Table columns and reductions in expressions, `per:` and `max_tandem_repeat`.
#[allow(dead_code)]
pub const GROUPS: &str = include_str!("../data/groups.upl");

pub fn examples() -> Vec<(String, String)> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let mut out: Vec<(String, String)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "upl"))
        .map(|p| {
            (
                p.file_stem().unwrap().to_string_lossy().into_owned(),
                std::fs::read_to_string(&p).unwrap(),
            )
        })
        .collect();
    // A protocol with imports needs its files: `upl-front` and the command line test it. The
    // standard library `std:encoding` is compiled in.
    out.retain(|(_, src)| {
        src.lines()
            .filter(|l| l.starts_with("import "))
            .all(|l| l.ends_with("from \"std:encoding\""))
    });
    out.sort();
    assert_eq!(out.len(), 25);
    out
}

/// The unoptimised plan of a source without errors, verified.
pub fn lowered(src: &str) -> Plan {
    let a = upl_check::analyze(src);
    let protocol = a
        .protocol
        .unwrap_or_else(|| panic!("errors: {:#?}", a.diagnostics));
    let plan = lower(&protocol).unwrap();
    plan.assert_valid("after lowering");
    plan
}

/// The plan after the named passes (`None`: all), verified after every pass.
pub fn planned(src: &str, passes: Option<&[&str]>) -> Plan {
    let mut plan = lowered(src);
    for pass in PASSES {
        if passes.is_none_or(|p| p.contains(&pass.name)) {
            plan = (pass.run)(plan);
            plan.assert_valid(&format!("after pass `{}`", pass.name));
        }
    }
    plan
}

/// A protocol around `body`: one gene, 20-nt windows with two 10-nt parts, conditions `hyb`.
pub fn protocol(body: &str) -> String {
    format!(
        "protocol t\nreference hg38\ntargets {{\n  gene GAPDH\n}}\n\
         conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 2.6 nM)\n\
         site = windows(mrna(), length: 20 nt, parts: [left 10 nt, right 10 nt])\n{body}\n"
    )
}

/// Position of the node defining the column called `name` (not inside `Finalize`).
pub fn node_of(plan: &Plan, name: &str) -> usize {
    let c = plan
        .column_named(name)
        .unwrap_or_else(|| panic!("no column `{name}`"))
        .id;
    plan.nodes
        .iter()
        .position(|n| !matches!(n.op, Op::Finalize(_)) && n.op.defines().contains(&c))
        .unwrap_or_else(|| panic!("`{name}` is not defined by a node of its own"))
}

/// Position of the filter whose condition prints as `text`.
pub fn filter_at(plan: &Plan, text: &str) -> usize {
    plan.nodes
        .iter()
        .position(|n| matches!(&n.op, Op::Filter(f) if plan.cond_text(&f.cond) == text))
        .unwrap_or_else(|| panic!("no filter `{text}` in\n{}", plan.to_text()))
}

// ---------------------------------------------------------------------------------------------
// Deterministic randomness

pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

pub fn hash(text: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in text.bytes() {
        h = (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3);
    }
    Rng(h).next()
}

// ---------------------------------------------------------------------------------------------
// Synthetic candidates

#[derive(Debug, Clone)]
pub struct Candidate {
    pub target: usize,
    pub start: u64,
    pub site: String,
    pub parts: Vec<usize>,
}

/// Random windows for every target, respecting the window and part lengths of the plan.
pub fn candidates(plan: &Plan, rng: &mut Rng) -> Vec<Candidate> {
    let Op::Extract(x) = &plan.nodes[0].op else {
        panic!("no extract")
    };
    let mut out = Vec::new();
    for target in 0..plan.targets.len() {
        let n = rng.below(60);
        let mut pool: Vec<String> = Vec::new();
        for i in 0..n {
            // Find a window length and a part layout that fit.
            let (len, parts) = loop {
                let len = x.length.min + rng.below(x.length.max - x.length.min + 1);
                let mut parts = Vec::new();
                let mut rest = len as i64;
                for (k, p) in x.parts.iter().enumerate() {
                    let later = &x.parts[k + 1..];
                    let (lo, hi): (i64, i64) = later.iter().fold((0, 0), |a, p| {
                        (a.0 + p.len.min as i64, a.1 + p.len.max as i64)
                    });
                    let min = (p.len.min as i64).max(rest - hi);
                    let max = (p.len.max as i64).min(rest - lo);
                    if min > max {
                        break;
                    }
                    let l = min + rng.below((max - min + 1) as u64) as i64;
                    parts.push(l as usize);
                    rest -= l;
                }
                if parts.len() == x.parts.len() && (rest == 0 || x.parts.is_empty()) {
                    break (len as usize, parts);
                }
            };
            // Now and then a sequence seen before: equal sequences must get equal values.
            let site = match pool.iter().find(|s| s.len() == len) {
                Some(s) if rng.below(4) == 0 => s.clone(),
                _ => (0..len)
                    .map(|_| b"ACGT"[rng.below(4) as usize] as char)
                    .collect(),
            };
            pool.push(site.clone());
            out.push(Candidate {
                target,
                start: 1 + i * x.step + rng.below(2),
                site,
                parts,
            });
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// The interpreter

#[derive(Debug, Clone, PartialEq)]
pub enum Val {
    Seq(String),
    Num(f64),
    Bool(bool),
    Text(String),
    /// An undefined measurement: fails every comparison.
    Undef,
}

impl Val {
    fn repr(&self) -> String {
        match self {
            Val::Seq(s) | Val::Text(s) => s.clone(),
            Val::Num(v) => format!("{v:.6}"),
            Val::Bool(b) => b.to_string(),
            Val::Undef => "undefined".into(),
        }
    }
    fn num(&self) -> Option<f64> {
        match self {
            Val::Num(v) => Some(*v),
            _ => None,
        }
    }
}

struct Row {
    id: usize,
    target: usize,
    cells: Vec<Option<Val>>,
}

/// One emitted row: the candidate, and its output columns by name.
pub type Emitted = (usize, Vec<(String, String)>);

/// Per measurement signature: values that pass the requirements on it and values that fail,
/// so that requirements pass and fail in a healthy mix.
pub type Pool = HashMap<String, (Vec<f64>, Vec<f64>)>;

pub fn value_pool(plan: &Plan) -> Pool {
    let probe = Machine {
        plan,
        pool: &Pool::new(),
        rows: Vec::new(),
        index: None,
    };
    let signature: HashMap<ColumnId, String> = plan
        .measures()
        .into_iter()
        .map(|m| (m.out, probe.args(&m.function, &m.args, None)))
        .collect();
    let numbers = |o: &Operand| -> Vec<f64> {
        match o {
            Operand::Number { value, .. } => vec![*value],
            Operand::Param(p) => plan
                .targets
                .iter()
                .filter_map(|t| t.values[*p].number())
                .collect(),
            Operand::Column(_) => Vec::new(),
        }
    };
    let mut pool = Pool::new();
    let mut visit = |c: &Cond| match c {
        Cond::Compare {
            lhs: Operand::Column(col),
            op,
            rhs,
        } => {
            let entry = pool.entry(signature[col].clone()).or_default();
            for v in numbers(rhs) {
                let (below, above) = (v - 1.0, v + 1.0);
                match op {
                    Cmp::Lt | Cmp::Le => {
                        entry.0.push(below);
                        entry.1.push(above);
                    }
                    Cmp::Gt | Cmp::Ge => {
                        entry.0.push(above);
                        entry.1.push(below);
                    }
                    Cmp::Eq => {
                        entry.0.push(v);
                        entry.1.push(above);
                    }
                }
            }
        }
        Cond::In {
            value: Operand::Column(col),
            low,
            high,
        } => {
            let entry = pool.entry(signature[col].clone()).or_default();
            for (lo, hi) in numbers(low).into_iter().zip(numbers(high)) {
                entry.0.extend([lo, (lo + hi) / 2.0, hi]);
                entry.1.extend([lo - 1.0, hi + 1.0]);
            }
        }
        _ => {}
    };
    fn walk(c: &Cond, f: &mut dyn FnMut(&Cond)) {
        f(c);
        match c {
            Cond::And(items) | Cond::Or(items) => items.iter().for_each(|i| walk(i, f)),
            Cond::Not(c) => walk(c, f),
            _ => {}
        }
    }
    for n in &plan.nodes {
        if let Op::Filter(f) = &n.op {
            walk(&f.cond, &mut visit);
        }
    }
    pool
}

struct Machine<'a> {
    plan: &'a Plan,
    pool: &'a Pool,
    rows: Vec<Row>,
    index: Option<ColumnId>,
}

impl Machine<'_> {
    fn int(&self, e: &IntExpr, row: &Row) -> i64 {
        let values = &self.plan.targets[row.target].values;
        match e {
            IntExpr::Const(v) => *v,
            IntExpr::Param(p) => values[*p].int().unwrap(),
            IntExpr::Candidate => panic!("the reference machine has no provisional numbering"),
            IntExpr::Index => {
                let c = self.index.expect("index read before Finalize");
                row.cells[c]
                    .as_ref()
                    .and_then(Val::num)
                    .expect("index is assigned") as i64
            }
            IntExpr::Add(a, b) => self.int(a, row) + self.int(b, row),
            IntExpr::Neg(a) => -self.int(a, row),
            IntExpr::Element { list, index } => values[*list].list()[index - 1].int().unwrap(),
            IntExpr::Cycle { list, k } => {
                let items = values[*list].list();
                items[cycle_position(self.int(k, row), items.len()).unwrap()]
                    .int()
                    .unwrap()
            }
            IntExpr::Mod { value, modulus } => self.int(value, row).rem_euclid(*modulus),
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => {
                if self.bool(cond, row) {
                    self.int(then, row)
                } else {
                    self.int(otherwise, row)
                }
            }
        }
    }

    fn bool(&self, c: &BoolExpr, row: &Row) -> bool {
        match c {
            BoolExpr::Const(b) => *b,
            BoolExpr::And(items) => items.iter().all(|i| self.bool(i, row)),
            BoolExpr::Or(items) => items.iter().any(|i| self.bool(i, row)),
            BoolExpr::Not(a) => !self.bool(a, row),
            BoolExpr::Int { lhs, op, rhs } => {
                op.holds(self.int(lhs, row) as f64, self.int(rhs, row) as f64)
            }
            BoolExpr::Columns(c) => self.cond(c, row),
        }
    }

    fn seq(&self, e: &SeqExpr, row: &Row) -> String {
        let values = &self.plan.targets[row.target].values;
        match e {
            SeqExpr::Lit(s) => s.clone(),
            SeqExpr::Column(c) => match &row.cells[*c] {
                Some(Val::Seq(s)) => s.clone(),
                other => panic!("column {c} is not a built sequence: {other:?}"),
            },
            SeqExpr::Param(p) => values[*p].seq().unwrap().to_string(),
            SeqExpr::Element { list, index } => {
                values[*list].list()[index - 1].seq().unwrap().to_string()
            }
            SeqExpr::Cycle { list, k } => {
                let items = values[*list].list();
                let at = cycle_position(self.int(k, row), items.len()).unwrap();
                items[at].seq().unwrap().to_string()
            }
            SeqExpr::Distinct { list, design_wide } => {
                let items = values[*list].list();
                let mut k = self.int(&IntExpr::Index, row);
                if *design_wide {
                    k += self.rows.iter().filter(|r| r.target < row.target).count() as i64;
                }
                items[(k - 1) as usize].seq().unwrap().to_string()
            }
            SeqExpr::Concat(items) => items.iter().map(|i| self.seq(i, row)).collect(),
            SeqExpr::Rc(a) => reverse_complement(&self.seq(a, row)).unwrap(),
            SeqExpr::Reverse(a) => self.seq(a, row).chars().rev().collect(),
            SeqExpr::Slice { base, from, to } => {
                let s = self.seq(base, row);
                let n = s.len() as i64;
                let pos = |p: i64| if p > 0 { p } else { n + 1 + p };
                let (a, b) = (pos(self.int(from, row)), pos(self.int(to, row)));
                assert!(1 <= a && a <= b && b <= n, "slice {a}..{b} of {n} nt");
                s[(a - 1) as usize..b as usize].to_string()
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => {
                if self.bool(cond, row) {
                    self.seq(then, row)
                } else {
                    self.seq(otherwise, row)
                }
            }
        }
    }

    /// An argument as text: what a pure function may depend on.
    fn arg(&self, v: &Value, row: Option<&Row>) -> String {
        match v {
            Value::Column(c) => match row {
                Some(row) => row.cells[*c].as_ref().expect("argument is computed").repr(),
                None => "column".into(),
            },
            Value::Param(p) => match row {
                Some(row) => format!("{:?}", self.plan.targets[row.target].values[*p]),
                None => "param".into(),
            },
            Value::SortKey { descending, .. } => format!("key {descending}"),
            Value::Range(a, b) => format!("{}..{}", self.arg(a, row), self.arg(b, row)),
            Value::List(items) => {
                let items: Vec<String> = items.iter().map(|i| self.arg(i, row)).collect();
                format!("[{}]", items.join(","))
            }
            Value::Map(entries) => {
                let items: Vec<String> = entries
                    .iter()
                    .map(|(k, v)| {
                        let k = match (k, row) {
                            (Key::Target(t), _) | (Key::Seq(t), _) | (Key::Strand(t), _) => {
                                t.clone()
                            }
                            (Key::Column(c), Some(row)) => row.cells[*c].as_ref().unwrap().repr(),
                            (Key::Column(_), None) => "column".into(),
                        };
                        format!("{k}:{}", self.arg(v, row))
                    })
                    .collect();
                format!("{{{}}}", items.join(","))
            }
            Value::Record {
                function,
                name,
                fields,
            } => {
                let items: Vec<String> = fields
                    .iter()
                    .map(|(n, v)| format!("{n}:{}", self.arg(v, row)))
                    .collect();
                format!("{function} {name:?}({})", items.join(","))
            }
            other => format!("{other:?}"),
        }
    }

    fn args(&self, function: &str, args: &[(String, Value)], row: Option<&Row>) -> String {
        let items: Vec<String> = args
            .iter()
            .map(|(n, v)| format!("{n}={}", self.arg(v, row)))
            .collect();
        format!("{function}({})", items.join(";"))
    }

    fn build(&mut self, b: &Build) {
        for i in 0..self.rows.len() {
            let s = self.seq(&b.expr, &self.rows[i]);
            let len = self.plan.columns[b.out].len_by_target[self.rows[i].target];
            assert!(
                (len.min..=len.max).contains(&(s.len() as u64)),
                "`{}` is {} nt, outside its static length {}",
                self.plan.columns[b.out].name,
                s.len(),
                len.text()
            );
            self.rows[i].cells[b.out] = Some(Val::Seq(s));
        }
    }

    /// A fake measurement: a pure function of the function, the constants and the argument
    /// values. `length` is the real one, because the compiler reasons about it.
    fn measure(&mut self, m: &Measure) {
        let ty = self.plan.columns[m.out].ty;
        // A derived measurement (`upl.md` section 22) is computed for real: the compiler
        // may reorder it, and its value must follow from its inputs wherever it stands.
        if let Some(a) = m.arith() {
            for i in 0..self.rows.len() {
                let value = match self.arith(a, &self.rows[i]) {
                    Some(v) if v.is_finite() => Val::Num(v),
                    _ => Val::Undef,
                };
                self.rows[i].cells[m.out] = Some(value);
            }
            return;
        }
        let mut failed = Vec::new();
        for i in 0..self.rows.len() {
            let row = &self.rows[i];
            let h = hash(&self.args(&m.function, &m.args, Some(row)));
            let value = if m.function == "length" {
                Val::Num(row.cells[m.dedup_key[0]].as_ref().unwrap().repr().len() as f64)
            } else if m.external.is_some() && m.drops() && h.is_multiple_of(13) {
                failed.push(row.id);
                Val::Undef
            } else if m.external.is_none() && h.is_multiple_of(23) && ty != Type::Bool {
                Val::Undef
            } else {
                let default = (vec![0.0, 1.0, 2.0], vec![50.0]);
                let (good, bad) = self
                    .pool
                    .get(&self.args(&m.function, &m.args, None))
                    .unwrap_or(&default);
                let from = if (h >> 20) % 8 < 7 && !good.is_empty() {
                    good
                } else {
                    bad
                };
                let base = from
                    .get((h >> 8) as usize % from.len().max(1))
                    .copied()
                    .unwrap_or(0.0);
                match ty {
                    Type::Bool => Val::Bool(h & 3 != 0),
                    Type::Int => Val::Num(base.round()),
                    _ => Val::Num(base),
                }
            };
            for d in &m.details {
                self.rows[i].cells[*d] = Some(Val::Text(format!("detail-{:x}", h % 4096)));
            }
            self.rows[i].cells[m.out] = Some(value);
        }
        self.rows.retain(|r| !failed.contains(&r.id));
    }

    fn operand(&self, o: &Operand, row: &Row) -> Option<f64> {
        match o {
            Operand::Column(c) => row.cells[*c]
                .as_ref()
                .expect("filter input is computed")
                .num(),
            Operand::Param(p) => self.plan.targets[row.target].values[*p].number(),
            Operand::Number { value, .. } => Some(*value),
        }
    }

    fn arith(&self, a: &Arith, row: &Row) -> Option<f64> {
        self.arith_at(a, row, None)
    }

    /// `element`: the element of the list parameters a reduction is at (`upl.md` 22.6).
    fn arith_at(&self, a: &Arith, row: &Row, element: Option<usize>) -> Option<f64> {
        let values = &self.plan.targets[row.target].values;
        match a {
            Arith::Operand(Operand::Param(p)) => match (&values[*p], element) {
                (ParamValue::List(items), Some(i)) => items[i].number(),
                (v, _) => v.number(),
            },
            Arith::Operand(o) => self.operand(o, row),
            Arith::Neg(inner) => self.arith_at(inner, row, element).map(|v| -v),
            Arith::Binary { op, lhs, rhs } => Some(op.apply(
                self.arith_at(lhs, row, element)?,
                self.arith_at(rhs, row, element)?,
            )),
            Arith::Count(conds) => Some(conds.iter().filter(|c| self.cond(c, row)).count() as f64),
            Arith::Abs(inner) => self.arith_at(inner, row, element).map(f64::abs),
            Arith::Extreme { op, args } => {
                let mut best: Option<f64> = None;
                for x in args {
                    let v = self.arith_at(x, row, element)?;
                    best = Some(best.map_or(v, |b| op.apply(b, v)));
                }
                best
            }
            Arith::Reduce {
                op,
                body,
                otherwise,
            } => {
                let lists = body.list_params(&self.plan.params);
                let ParamValue::List(items) = &values[lists[0]] else {
                    panic!("a reduction reads a list")
                };
                let mut best: Option<f64> = None;
                for i in 0..items.len() {
                    let v = self.arith_at(body, row, Some(i))?;
                    best = Some(best.map_or(v, |b| op.apply(b, v)));
                }
                best.or_else(|| otherwise.as_ref().and_then(|o| self.operand(o, row)))
            }
        }
    }

    fn cond(&self, c: &Cond, row: &Row) -> bool {
        match c {
            Cond::Const(b) => *b,
            Cond::And(items) => items.iter().all(|i| self.cond(i, row)),
            Cond::Or(items) => items.iter().any(|i| self.cond(i, row)),
            Cond::Not(c) => !self.cond(c, row),
            Cond::Compare { lhs, op, rhs } => {
                match (self.operand(lhs, row), self.operand(rhs, row)) {
                    (Some(a), Some(b)) => op.holds(a, b),
                    _ => false,
                }
            }
            Cond::In { value, low, high } => match (
                self.operand(value, row),
                self.operand(low, row),
                self.operand(high, row),
            ) {
                (Some(v), Some(lo), Some(hi)) => lo <= v && v <= hi,
                _ => false,
            },
            Cond::Test(col) => row.cells[*col] == Some(Val::Bool(true)),
        }
    }

    /// A fake select step: deterministic in its arguments and in the rows it receives (their
    /// identity, order and the values of the columns it reads), per target or for the pool.
    fn select(&mut self, s: &Step) {
        let reads = s.reads();
        if s.effect == Effect::Report {
            return;
        }
        if s.effect == Effect::Reorder {
            let keys: Vec<(ColumnId, bool)> = s
                .args
                .iter()
                .filter_map(|(_, v)| match v {
                    Value::SortKey { column, descending } => Some((*column, *descending)),
                    _ => None,
                })
                .collect();
            self.rows.sort_by(|a, b| {
                for (c, descending) in &keys {
                    let (x, y) = (a.cells[*c].as_ref().unwrap(), b.cells[*c].as_ref().unwrap());
                    let (x, y) = (x.num().unwrap_or(f64::MAX), y.num().unwrap_or(f64::MAX));
                    let o = x.partial_cmp(&y).unwrap();
                    let o = if *descending { o.reverse() } else { o };
                    if o.is_ne() {
                        return o;
                    }
                }
                std::cmp::Ordering::Equal
            });
            return;
        }
        let groups: Vec<Option<usize>> = match s.scope {
            Scope::PerTarget => (0..self.plan.targets.len()).map(Some).collect(),
            Scope::Pool => vec![None],
        };
        let mut keep: Vec<usize> = Vec::new();
        for g in groups {
            let members: Vec<&Row> = self
                .rows
                .iter()
                .filter(|r| g.is_none_or(|t| r.target == t))
                .collect();
            // The step depends on everything it is given: its arguments (per-target ones
            // included), the members, their order and the columns it reads.
            let mut seen = self.args(&s.function, &s.args, members.first().copied());
            let limit = 2 + (hash(&self.args(&s.function, &s.args, None)) % 5) as usize;
            let mut kept = 0;
            for r in members {
                let values: Vec<String> = reads
                    .iter()
                    .map(|c| r.cells[*c].as_ref().unwrap().repr())
                    .collect();
                seen = format!("{:x} {} {}", hash(&seen), r.id, values.join(","));
                if !hash(&seen).is_multiple_of(3) && kept < limit {
                    keep.push(r.id);
                    kept += 1;
                }
            }
        }
        self.rows.retain(|r| keep.contains(&r.id));
        for r in &mut self.rows {
            for (k, c) in s.adds.iter().enumerate() {
                r.cells[*c] = Some(Val::Num(((r.id + k) % 7) as f64));
            }
        }
    }
}

/// Runs a plan over the candidates and returns the emitted rows in order.
pub fn run(plan: &Plan, candidates: &[Candidate], pool: &Pool) -> Vec<Emitted> {
    let mut m = Machine {
        plan,
        pool,
        rows: Vec::new(),
        index: None,
    };
    let mut emitted = Vec::new();
    for step in plan.schedule() {
        // Nothing reads a column that is not alive.
        for c in &step.reads {
            assert!(
                m.rows.iter().all(|r| r.cells[*c].is_some()),
                "step {} reads column {c}, which is not computed",
                step.seq
            );
        }
        match plan.action(&step) {
            Action::Extract(x) => {
                for (id, c) in candidates.iter().enumerate() {
                    let mut cells = vec![None; plan.columns.len()];
                    cells[x.site] = Some(Val::Seq(c.site.clone()));
                    cells[x.start] = Some(Val::Num(c.start as f64));
                    cells[x.end] = Some(Val::Num((c.start + c.site.len() as u64 - 1) as f64));
                    let mut at = 0;
                    for (p, len) in x.parts.iter().zip(&c.parts) {
                        cells[p.column] = Some(Val::Seq(c.site[at..at + len].to_string()));
                        at += len;
                    }
                    m.rows.push(Row {
                        id,
                        target: c.target,
                        cells,
                    });
                }
            }
            Action::Build(b) => m.build(b),
            Action::Measure(x) => m.measure(x),
            Action::Filter(f) => {
                let keep: Vec<bool> = m.rows.iter().map(|r| m.cond(&f.cond, r)).collect();
                let mut keep = keep.into_iter();
                m.rows.retain(|_| keep.next().unwrap());
            }
            Action::Select(s) => m.select(s),
            Action::AssignIndex(c) => {
                let mut next: HashMap<usize, u64> = HashMap::new();
                for r in &mut m.rows {
                    let n = next.entry(r.target).or_insert(0);
                    *n += 1;
                    r.cells[c] = Some(Val::Num(*n as f64));
                }
                m.index = Some(c);
            }
            Action::Emit(e) => {
                for r in &m.rows {
                    let mut out: Vec<(String, String)> = e
                        .columns
                        .iter()
                        .map(|c| (c.name.clone(), r.cells[c.column].as_ref().unwrap().repr()))
                        .collect();
                    out.extend(e.oligos.iter().map(|o| {
                        (
                            format!("oligo {}", o.name),
                            r.cells[o.column].as_ref().unwrap().repr(),
                        )
                    }));
                    emitted.push((r.id, out));
                }
            }
        }
        // Columns that are not alive may be dropped: do so, to catch a wrong liveness.
        for r in &mut m.rows {
            for (c, cell) in r.cells.iter_mut().enumerate() {
                if !step.alive.contains(&c) {
                    *cell = None;
                }
            }
        }
    }
    emitted
}

/// Asserts that `optimised` emits the rows of `literal` in the same order, with the same value
/// in every column it still has.
pub fn assert_same_output(what: &str, literal: &[Emitted], optimised: &[Emitted]) {
    let ids = |rows: &[Emitted]| rows.iter().map(|r| r.0).collect::<Vec<_>>();
    assert_eq!(
        ids(literal),
        ids(optimised),
        "{what}: different rows or order"
    );
    for (a, b) in literal.iter().zip(optimised) {
        let a: HashMap<&str, &str> = a.1.iter().map(|(k, v)| (k.as_str(), v.as_str())).collect();
        for (name, value) in &b.1 {
            assert_eq!(
                a.get(name.as_str()),
                Some(&value.as_str()),
                "{what}: column `{name}`"
            );
        }
    }
}
