//! The plan as text (one node per line, indented by stage) and as JSON (`spec/plan.md`).

use crate::ir::*;
use crate::schedule::ScheduleStep;
use std::fmt::Write;
use upl_check::builtins;

/// A number without trailing zeros (at most six decimals).
pub fn number(v: f64) -> String {
    let s = format!("{v:.6}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" || s.is_empty() {
        "0".into()
    } else {
        s.into()
    }
}

/// A value of type `ty` held in base units, with its unit.
pub fn quantity(v: f64, ty: Type) -> String {
    match ty {
        Type::Quantity(Dim::Concentration) => {
            let (scale, unit) = match v.abs() {
                a if a >= 1.0 || a == 0.0 => (1.0, "M"),
                a if a >= 1e-3 => (1e3, "mM"),
                a if a >= 1e-6 => (1e6, "uM"),
                _ => (1e9, "nM"),
            };
            format!("{} {unit}", number(v * scale))
        }
        _ => match ty.unit() {
            Some(unit) => format!("{} {unit}", number(v)),
            None => number(v),
        },
    }
}

fn quote(s: &str) -> String {
    format!("\"{}\"", s.replace('\\', "\\\\").replace('"', "\\\""))
}

impl Plan {
    fn col(&self, c: ColumnId) -> &str {
        self.columns.get(c).map_or("?", |c| c.name.as_str())
    }
    fn par(&self, p: ParamId) -> &str {
        self.params.get(p).map_or("?", |p| p.name.as_str())
    }

    pub fn int_text(&self, e: &IntExpr) -> String {
        match e {
            IntExpr::Const(v) => v.to_string(),
            IntExpr::Param(p) => self.par(*p).to_string(),
            IntExpr::Index => "index".into(),
            IntExpr::Candidate => "candidate".into(),
            IntExpr::Add(a, b) => format!("{} + {}", self.int_text(a), self.int_text(b)),
            IntExpr::Neg(a) => match **a {
                IntExpr::Add(..) => format!("-({})", self.int_text(a)),
                _ => format!("-{}", self.int_text(a)),
            },
            IntExpr::Element { list, index } => format!("{}[{index}]", self.par(*list)),
            IntExpr::Cycle { list, k } => {
                format!("cycle({}, {})", self.par(*list), self.int_text(k))
            }
            IntExpr::Mod { value, modulus } => {
                format!("mod({}, {modulus})", self.int_text(value))
            }
            IntExpr::If {
                cond,
                then,
                otherwise,
            } => format!(
                "(if {} then {} else {})",
                self.bool_text(cond),
                self.int_text(then),
                self.int_text(otherwise)
            ),
        }
    }

    /// The condition of a conditional expression.
    pub fn bool_text(&self, c: &BoolExpr) -> String {
        let group = |c: &BoolExpr| match c {
            BoolExpr::And(_) | BoolExpr::Or(_) => format!("({})", self.bool_text(c)),
            BoolExpr::Columns(Cond::And(_) | Cond::Or(_)) => format!("({})", self.bool_text(c)),
            _ => self.bool_text(c),
        };
        match c {
            BoolExpr::Const(b) => b.to_string(),
            BoolExpr::And(items) => items.iter().map(group).collect::<Vec<_>>().join(" and "),
            BoolExpr::Or(items) => items.iter().map(group).collect::<Vec<_>>().join(" or "),
            BoolExpr::Not(c) => format!("not {}", group(c)),
            BoolExpr::Int { lhs, op, rhs } => format!(
                "{} {} {}",
                self.int_text(lhs),
                op.as_str(),
                self.int_text(rhs)
            ),
            BoolExpr::Columns(c) => self.cond_text(c),
        }
    }

    pub fn seq_text(&self, e: &SeqExpr) -> String {
        match e {
            SeqExpr::Lit(s) => quote(s),
            SeqExpr::Column(c) => self.col(*c).to_string(),
            SeqExpr::Param(p) => self.par(*p).to_string(),
            SeqExpr::Element { list, index } => format!("{}[{index}]", self.par(*list)),
            SeqExpr::Cycle { list, k } => {
                format!("cycle({}, {})", self.par(*list), self.int_text(k))
            }
            SeqExpr::Distinct { list, design_wide } => format!(
                "distinct({}, {})",
                self.par(*list),
                if *design_wide {
                    "index of the design"
                } else {
                    "index"
                }
            ),
            SeqExpr::Concat(items) => {
                let items: Vec<String> = items
                    .iter()
                    .map(|i| match i {
                        SeqExpr::If { .. } => format!("({})", self.seq_text(i)),
                        _ => self.seq_text(i),
                    })
                    .collect();
                items.join(" + ")
            }
            SeqExpr::Rc(a) => format!("rc({})", self.seq_text(a)),
            SeqExpr::Reverse(a) => format!("reverse({})", self.seq_text(a)),
            SeqExpr::Slice { base, from, to } => {
                let b = match **base {
                    SeqExpr::Concat(_) | SeqExpr::If { .. } => {
                        format!("({})", self.seq_text(base))
                    }
                    _ => self.seq_text(base),
                };
                format!("{b}[{} .. {}]", self.int_text(from), self.int_text(to))
            }
            SeqExpr::If {
                cond,
                then,
                otherwise,
            } => format!(
                "if {} then {} else {}",
                self.bool_text(cond),
                self.seq_text(then),
                self.seq_text(otherwise)
            ),
        }
    }

    pub fn value_text(&self, v: &Value) -> String {
        match v {
            Value::Column(c) => self.col(*c).to_string(),
            Value::Param(p) => self.par(*p).to_string(),
            Value::Int(v) => v.to_string(),
            Value::Float { value, .. } => number(*value),
            Value::Quantity { value, dim, .. } => quantity(*value, Type::Quantity(*dim)),
            Value::Bool(b) => b.to_string(),
            Value::Word(w) => w.clone(),
            Value::Str(s) => quote(s),
            Value::Range(a, b) => format!("{} .. {}", self.value_text(a), self.value_text(b)),
            Value::List(items) => {
                let items: Vec<String> = items.iter().map(|i| self.value_text(i)).collect();
                format!("[{}]", items.join(", "))
            }
            Value::Map(entries) => {
                let entries: Vec<String> = entries
                    .iter()
                    .map(|(k, v)| {
                        let k = match k {
                            Key::Target(t) => t.clone(),
                            Key::Column(c) => self.col(*c).to_string(),
                            Key::Seq(s) => quote(s),
                            Key::Strand(s) => s.clone(),
                        };
                        format!("{k}: {}", self.value_text(v))
                    })
                    .collect();
                format!("{{{}}}", entries.join(", "))
            }
            Value::Record {
                name: Some(name), ..
            } => name.clone(),
            Value::Record {
                function, fields, ..
            } => format!("{function}({})", self.args_text(function, fields, false)),
            Value::SortKey { column, descending } => format!(
                "{} {}",
                self.col(*column),
                if *descending {
                    "descending"
                } else {
                    "ascending"
                }
            ),
            Value::Arith(a) => self.arith_text(a),
        }
    }

    /// A derived measurement as written: parentheses only where the tree needs them.
    pub fn arith_text(&self, a: &Arith) -> String {
        fn level(a: &Arith) -> u8 {
            match a {
                Arith::Binary {
                    op: ArithOp::Add | ArithOp::Sub,
                    ..
                } => 1,
                Arith::Binary { .. } => 2,
                Arith::Neg(_) => 3,
                Arith::Operand(Operand::Number { value, .. }) if *value < 0.0 => 3,
                Arith::Operand(_)
                | Arith::Count(_)
                | Arith::Abs(_)
                | Arith::Extreme { .. }
                | Arith::Reduce { .. } => 4,
            }
        }
        let wrap = |a: &Arith, min: u8| {
            if level(a) < min {
                format!("({})", self.arith_text(a))
            } else {
                self.arith_text(a)
            }
        };
        match a {
            Arith::Operand(o) => self.operand_text(o),
            Arith::Neg(inner) => format!("-{}", wrap(inner, 4)),
            Arith::Binary { op, lhs, rhs } => {
                let l = level(a);
                format!("{} {} {}", wrap(lhs, l), op.as_str(), wrap(rhs, l + 1))
            }
            Arith::Count(conds) => {
                let conds: Vec<String> = conds.iter().map(|c| self.cond_text(c)).collect();
                format!("count({})", conds.join(", "))
            }
            Arith::Abs(inner) => format!("abs({})", self.arith_text(inner)),
            Arith::Extreme { op, args } => {
                let args: Vec<String> = args.iter().map(|x| self.arith_text(x)).collect();
                format!("{}({})", op.as_str(), args.join(", "))
            }
            Arith::Reduce {
                op,
                body,
                otherwise,
            } => match otherwise {
                Some(o) => format!(
                    "{}({}, otherwise: {})",
                    op.as_str(),
                    self.arith_text(body),
                    self.operand_text(o)
                ),
                None => format!("{}({})", op.as_str(), self.arith_text(body)),
            },
        }
    }

    /// The arguments of a record as written in canonical form, without its name: the
    /// `modify` of an oligo as `three_prime: fluorophore("Cy5")`.
    pub fn record_args(&self, v: &Value) -> String {
        match v {
            Value::Record {
                function, fields, ..
            } => self.args_text(function, fields, false),
            other => self.value_text(other),
        }
    }

    fn args_text(&self, function: &str, args: &[(String, Value)], external: bool) -> String {
        let sig = builtins::lookup(function);
        let items: Vec<String> = args
            .iter()
            .map(|(name, v)| {
                let positional = match sig {
                    Some(s) if !external => s.param(name).is_some_and(|p| p.positional),
                    _ => matches!(v, Value::Column(c) if self.columns.get(*c).is_some_and(|c| c.ty == Type::Seq)),
                };
                if positional {
                    self.value_text(v)
                } else {
                    format!("{name}: {}", self.value_text(v))
                }
            })
            .collect();
        items.join(", ")
    }

    pub fn operand_text(&self, o: &Operand) -> String {
        match o {
            Operand::Column(c) => self.col(*c).to_string(),
            Operand::Param(p) => self.par(*p).to_string(),
            Operand::Number { value, ty, .. } => quantity(*value, *ty),
        }
    }

    pub fn cond_text(&self, c: &Cond) -> String {
        let group = |c: &Cond| match c {
            Cond::And(_) | Cond::Or(_) => format!("({})", self.cond_text(c)),
            _ => self.cond_text(c),
        };
        match c {
            Cond::Const(b) => b.to_string(),
            Cond::And(items) => items.iter().map(group).collect::<Vec<_>>().join(" and "),
            Cond::Or(items) => items.iter().map(group).collect::<Vec<_>>().join(" or "),
            Cond::Not(c) => format!("not {}", group(c)),
            Cond::Compare { lhs, op, rhs } => format!(
                "{} {} {}",
                self.operand_text(lhs),
                op.as_str(),
                self.operand_text(rhs)
            ),
            Cond::In { value, low, high } => format!(
                "{} in {} .. {}",
                self.operand_text(value),
                self.operand_text(low),
                self.operand_text(high)
            ),
            Cond::Test(c) => self.col(*c).to_string(),
        }
    }

    /// `name[len]`, with the length per target where the targets differ.
    fn seq_label(&self, c: ColumnId) -> String {
        let col = &self.columns[c];
        let uniform = col.len_by_target.windows(2).all(|w| w[0] == w[1]);
        match (col.len, uniform) {
            (Some(l), true) => format!("{}[{}]", col.name, l.text()),
            (Some(_), false) => {
                let per: Vec<String> = self
                    .targets
                    .iter()
                    .zip(&col.len_by_target)
                    .map(|(t, l)| format!("{}: {}", t.name, l.text()))
                    .collect();
                format!("{}[{}]", col.name, per.join(", "))
            }
            (None, _) => col.name.clone(),
        }
    }

    fn aliases(&self, c: ColumnId) -> String {
        match self.columns[c].aliases.as_slice() {
            [] => String::new(),
            a => format!("  (merged: {})", a.join(", ")),
        }
    }

    fn build_text(&self, b: &Build) -> String {
        format!(
            "{} = {}{}",
            self.seq_label(b.out),
            self.seq_text(&b.expr),
            self.aliases(b.out)
        )
    }

    fn measure_text(&self, m: &Measure) -> String {
        let col = &self.columns[m.out];
        let mut notes = vec![m.cost.as_str().to_string(), m.backend.clone()];
        if m.needs_reference {
            notes.push("reference".into());
        }
        if m.external.is_none() && matches!(m.function.as_str(), "cross_dg" | "cross_bound") {
            notes.push("every instance against the others".into());
        } else if !m.dedup_key.is_empty() {
            let key: Vec<&str> = m.dedup_key.iter().map(|c| self.col(*c)).collect();
            notes.push(format!("once per distinct ({})", key.join(", ")));
        }
        if let Some(b) = m.batch {
            let n = self.batches.get(b).map_or(1, |b| b.measures.len());
            notes.push(format!("batch b{b} of {n}"));
        }
        match m.on_error {
            Some(OnError::Drop) => notes.push("on_error: drop, removes rows".into()),
            Some(OnError::Fail) => notes.push("on_error: fail".into()),
            None => {}
        }
        if !m.lna.is_empty() {
            let mut oligos = Vec::new();
            m.lna.iter().for_each(|(_, l)| l.oligos(&mut oligos));
            notes.push(format!("LNA of {} placed", oligos.join(", ")));
        }
        if let Some(reason) = &m.lna_as_dna {
            notes.push(format!("LNA scored as DNA ({reason})"));
        }
        if !m.details.is_empty() {
            let d: Vec<&str> = m.details.iter().map(|c| self.col(*c)).collect();
            notes.push(format!("details {}", d.join(", ")));
        }
        if let Some(a) = m.arith() {
            return format!(
                "{}: {} = {}  [{}]{}",
                col.name,
                col.ty.name(),
                self.arith_text(a),
                notes.join("; "),
                self.aliases(m.out)
            );
        }
        format!(
            "{}: {} = {}({})  [{}]{}",
            col.name,
            col.ty.name(),
            m.function,
            self.args_text(&m.function, &m.args, m.external.is_some()),
            notes.join("; "),
            self.aliases(m.out)
        )
    }

    /// The plan as text: one node per line, indented by stage.
    pub fn to_text(&self) -> String {
        let mut out = String::new();
        let passes = if self.passes.is_empty() {
            "unoptimised".to_string()
        } else {
            format!("passes {}", self.passes.join(", "))
        };
        let _ = writeln!(
            out,
            "plan {}: reference {}{}{}, {} target(s), {passes}",
            self.protocol,
            self.reference.as_deref().unwrap_or("none"),
            if self.reference_files.is_some() {
                " (inline)"
            } else {
                ""
            },
            self.min_intron
                .map_or(String::new(), |nt| format!(", min_intron {nt} nt")),
            self.targets.len()
        );
        if !self.params.is_empty() {
            let _ = writeln!(out, "parameters (one value per target)");
            for p in &self.params {
                let ty = match p.count {
                    Some(0) => format!("{}[]", p.ty.name()),
                    Some(n) => format!("{}[{n}]", p.ty.name()),
                    None => p.ty.name().to_string(),
                };
                let values: Vec<String> = self
                    .targets
                    .iter()
                    .map(|t| format!("{} = {}", t.name, self.param_value(&t.values[p.id], p.ty)))
                    .collect();
                let _ = writeln!(out, "  {}: {ty}  {}", p.name, values.join("; "));
            }
        }
        let mut stage = None;
        let mut where_defined = vec![0; self.columns.len()];
        for n in &self.nodes {
            if stage != Some(n.stage) {
                stage = Some(n.stage);
                let _ = writeln!(out, "{}", n.stage.as_str());
            }
            for c in n.op.defines() {
                if !matches!(n.op, Op::Finalize(_)) {
                    where_defined[c] = n.id;
                }
            }
            let line = match &n.op {
                Op::Extract(x) => {
                    let parts: Vec<String> =
                        x.parts.iter().map(|p| self.seq_label(p.column)).collect();
                    let parts = if parts.is_empty() {
                        String::new()
                    } else {
                        format!("; parts {}", parts.join(", "))
                    };
                    format!(
                        "{} = windows({}({}), length: {} nt, step: {} nt){parts}",
                        self.seq_label(x.site),
                        x.source,
                        self.args_text(&x.source, &x.source_args, false),
                        x.length.text(),
                        x.step
                    )
                }
                Op::Build(b) => self.build_text(b),
                Op::Measure(m) => self.measure_text(m),
                Op::Filter(f) => {
                    let waits: Vec<String> = f
                        .waits_for
                        .iter()
                        .map(|c| format!("{} (n{})", self.col(*c), where_defined[*c]))
                        .collect();
                    let waits = if waits.is_empty() {
                        "waits for nothing".to_string()
                    } else {
                        format!("waits for {}", waits.join(", "))
                    };
                    format!("{}  [{waits}]", self.cond_text(&f.cond))
                }
                Op::Select(s) => {
                    let mut notes = vec![match s.scope {
                        Scope::PerTarget => "per target".to_string(),
                        Scope::Pool => "pool".to_string(),
                    }];
                    notes.push(s.cost.as_str().into());
                    if s.needs_reference {
                        notes.push("reference".into());
                    }
                    match s.effect {
                        Effect::Remove => {}
                        Effect::Reorder => notes.push("reorders".into()),
                        Effect::Report => notes.push("report only".into()),
                    }
                    if !s.adds.is_empty() {
                        let a: Vec<&str> = s.adds.iter().map(|c| self.col(*c)).collect();
                        notes.push(format!("adds {}", a.join(", ")));
                    }
                    format!(
                        "{}({})  [{}]",
                        s.function,
                        self.args_text(&s.function, &s.args, s.external.is_some()),
                        notes.join("; ")
                    )
                }
                Op::Finalize(f) => {
                    let mut text = format!(
                        "index = 1.. per target in the current order; {} build(s), {} measurement(s)",
                        f.builds.len(),
                        f.measures.len()
                    );
                    for b in &f.builds {
                        let again = if self.columns[b.out].index_dependent {
                            ""
                        } else {
                            "  (again)"
                        };
                        let _ = write!(text, "\n         build    {}{again}", self.build_text(b));
                    }
                    for m in &f.measures {
                        let again = if self.columns[m.out].index_dependent {
                            ""
                        } else {
                            "  (again)"
                        };
                        let _ = write!(text, "\n         measure  {}{again}", self.measure_text(m));
                    }
                    text
                }
                Op::Emit(e) => {
                    let oligos: Vec<String> =
                        e.oligos.iter().map(|o| self.seq_label(o.column)).collect();
                    let columns: Vec<&str> = e.columns.iter().map(|c| c.name.as_str()).collect();
                    let summary: Vec<&str> =
                        e.summary.columns.iter().map(|c| c.name.as_str()).collect();
                    format!(
                        "oligos {}\n         columns  {}\n         summary  [{}] stats [{}] report {}{}",
                        oligos.join(", "),
                        columns.join(", "),
                        summary.join(", "),
                        e.summary.stats.join(", "),
                        e.summary.report,
                        if e.summary.embed_raw { " embed_raw" } else { "" }
                    )
                }
            };
            let _ = writeln!(
                out,
                "  {:<4} {:<8} {line}",
                format!("n{}", n.id),
                n.op.name()
            );
        }
        if !self.batches.is_empty() {
            let _ = writeln!(out, "batches (one call per batch)");
            for b in &self.batches {
                let m: Vec<&str> = b.measures.iter().map(|c| self.col(*c)).collect();
                let s: Vec<&str> = b.sequences.iter().map(|c| self.col(*c)).collect();
                let over = if s.is_empty() {
                    String::new()
                } else {
                    format!(" over {}", s.join(", "))
                };
                let _ = writeln!(
                    out,
                    "  b{} {} ({}): {}{over}",
                    b.id,
                    b.backend,
                    b.stage.as_str(),
                    m.join(", ")
                );
            }
        }
        if let Some(relax) = &self.relax {
            let _ = writeln!(
                out,
                "relax when count < {} (per target after select; kept units stay, \
                 computed measurements are reused)",
                relax.threshold_text
            );
            let mut seen: Vec<String> = out.lines().map(str::to_string).collect();
            for (i, level) in relax.levels.iter().enumerate() {
                let _ = writeln!(out, "  level {}: targets still below the count", i + 1);
                for (now, was) in &level.changes {
                    let _ = writeln!(out, "    {now}  (was: {was})");
                }
                let text = level.plan.to_text();
                for line in text.lines().skip(1) {
                    if !seen.iter().any(|s| s == line) {
                        let _ = writeln!(out, "    {}", line.trim_start());
                    }
                }
                seen = text.lines().map(str::to_string).collect();
            }
        }
        if !self.complexes.is_empty() {
            // A complex with copies is evaluated as identical independent sites: it has no
            // assembly states and no junction energy in its value.
            let sites = self.complexes.iter().filter(|c| c.sites() > 1).count();
            let header = if sites == 0 {
                "complexes (declared assembly states; junction energy supplied, uncalibrated)"
            } else if sites == self.complexes.len() {
                "complexes (identical independent sites of one helix; no junction energy, uncalibrated)"
            } else {
                "complexes (declared assembly states with the junction energy supplied, or identical independent sites of one helix; uncalibrated)"
            };
            let _ = writeln!(out, "{header}");
        }
        for c in &self.complexes {
            let _ = writeln!(out, "  {}", c.name);
            for line in c.lines() {
                let _ = writeln!(out, "    {line}");
            }
        }
        if !self.design.is_empty() {
            let _ = writeln!(
                out,
                "design-level oligos (built and checked once, before any window is cut)"
            );
        }
        for g in &self.design {
            let sub = g.as_plan(self);
            let names: Vec<&str> = g
                .instances
                .iter()
                .map(|i| i.name.as_str())
                .filter(|n| !n.is_empty())
                .collect();
            let instances = if names.is_empty() {
                String::new()
            } else {
                format!(": {}", names.join(", "))
            };
            let _ = writeln!(
                out,
                "  {} ({} instance(s){instances})",
                g.per(),
                g.instances.len()
            );
            for p in &g.params {
                let ty = match p.count {
                    Some(0) => format!("{}[]", p.ty.name()),
                    Some(n) => format!("{}[{n}]", p.ty.name()),
                    None => p.ty.name().to_string(),
                };
                let values: Vec<String> = g
                    .instances
                    .iter()
                    .map(|i| format!("{} = {}", i.name, sub.param_value(&i.values[p.id], p.ty)))
                    .collect();
                let _ = writeln!(out, "    param    {}: {ty}  {}", p.name, values.join("; "));
            }
            for n in &g.nodes {
                match &n.op {
                    Op::Build(b) => {
                        let _ = writeln!(out, "    build    {}", sub.build_text(b));
                    }
                    Op::Measure(m) => {
                        let _ = writeln!(out, "    measure  {}", sub.measure_text(m));
                    }
                    _ => {}
                }
            }
            for r in g.requires.iter().flat_map(|f| &f.requires) {
                let _ = writeln!(
                    out,
                    "    require  {}  [every instance; a failure stops the run]",
                    r.text
                );
            }
            for o in &g.oligos {
                let modification = match &o.modification {
                    Some(m) => format!("  modify({})", sub.record_args(m)),
                    None => String::new(),
                };
                let _ = writeln!(
                    out,
                    "    oligo    {}{modification}",
                    sub.seq_label(o.column)
                );
            }
        }
        out
    }

    fn param_value(&self, v: &ParamValue, ty: Type) -> String {
        match v {
            ParamValue::Seq(s) | ParamValue::Text(s) => quote(s),
            ParamValue::Int(v) => v.to_string(),
            ParamValue::Number { value, .. } => quantity(*value, ty),
            ParamValue::List(items) => {
                let items: Vec<String> = items.iter().map(|i| self.param_value(i, ty)).collect();
                format!("[{}]", items.join(", "))
            }
        }
    }

    /// The plan as JSON (`compiler/spec/plan.md`): the plan itself plus its `schedule`.
    pub fn to_json(&self) -> serde_json::Value {
        let mut json = serde_json::to_value(self).expect("a plan serialises");
        let schedule: Vec<ScheduleStep> = self.schedule();
        json["schedule"] = serde_json::to_value(schedule).expect("a schedule serialises");
        json["plan_version"] = serde_json::json!(1);
        json
    }
}
