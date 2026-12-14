//! The linear execution order of a plan, with the columns alive after every step.
//!
//! The executor walks [`Plan::schedule`] top to bottom. A step is one node, except that
//! `Finalize` is unfolded into `assign_index`, its builds and its measurements. `alive` lists
//! the columns that a later step still reads: every other column may be freed (or never
//! materialised) once the step is done.

use crate::ir::*;
use serde::Serialize;

/// Which operation of the plan a step stands for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Slot {
    /// The node itself.
    Node,
    /// `Finalize`: number the rows of each target from 1 in their current order.
    AssignIndex,
    /// `Finalize::builds[i]`.
    FinalBuild(usize),
    /// `Finalize::measures[i]`.
    FinalMeasure(usize),
}

/// What a step does to the rows of the candidate table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Rows {
    Create,
    /// Adds columns; rows and their order unchanged.
    Keep,
    /// Returns a subset of the rows, in their current order (a select step may reorder).
    Remove,
    Reorder,
    Write,
}

#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ScheduleStep {
    /// Position in the schedule.
    pub seq: usize,
    pub node: NodeId,
    pub slot: Slot,
    pub stage: Stage,
    /// `extract`, `build`, `measure`, `filter`, `select`, `assign_index` or `emit`.
    pub action: &'static str,
    pub rows: Rows,
    pub reads: Vec<ColumnId>,
    pub defines: Vec<ColumnId>,
    /// The batch of a measurement: the whole batch may be evaluated at its first member.
    pub batch: Option<BatchId>,
    /// Columns that must be held after this step, in column order.
    pub alive: Vec<ColumnId>,
}

/// A borrowed view of the operation of a schedule step.
#[derive(Debug, Clone, Copy)]
pub enum Action<'a> {
    Extract(&'a Extract),
    Build(&'a Build),
    Measure(&'a Measure),
    Filter(&'a Filter),
    Select(&'a Step),
    AssignIndex(ColumnId),
    Emit(&'a Emit),
}

impl Plan {
    /// The operation a schedule step stands for.
    pub fn action(&self, step: &ScheduleStep) -> Action<'_> {
        match (&self.nodes[step.node].op, step.slot) {
            (Op::Extract(x), _) => Action::Extract(x),
            (Op::Build(b), _) => Action::Build(b),
            (Op::Measure(m), _) => Action::Measure(m),
            (Op::Filter(f), _) => Action::Filter(f),
            (Op::Select(s), _) => Action::Select(s),
            (Op::Emit(e), _) => Action::Emit(e),
            (Op::Finalize(f), Slot::FinalBuild(i)) => Action::Build(&f.builds[i]),
            (Op::Finalize(f), Slot::FinalMeasure(i)) => Action::Measure(&f.measures[i]),
            (Op::Finalize(f), _) => Action::AssignIndex(f.index),
        }
    }

    /// The linear execution order with, per step, the columns alive after it.
    pub fn schedule(&self) -> Vec<ScheduleStep> {
        let mut steps: Vec<ScheduleStep> = Vec::new();
        let mut push = |node: &Node, slot, action, rows, reads: Vec<ColumnId>, defines, batch| {
            steps.push(ScheduleStep {
                seq: 0,
                node: node.id,
                slot,
                stage: node.stage,
                action,
                rows,
                reads,
                defines,
                batch,
                alive: Vec::new(),
            });
        };
        let measure_rows = |m: &Measure| if m.drops() { Rows::Remove } else { Rows::Keep };
        let measure_defs = |m: &Measure| {
            std::iter::once(m.out)
                .chain(m.details.iter().copied())
                .collect()
        };
        for n in &self.nodes {
            let (reads, defines) = (n.op.reads(), n.op.defines());
            match &n.op {
                Op::Extract(_) => {
                    push(n, Slot::Node, "extract", Rows::Create, reads, defines, None)
                }
                Op::Build(_) => push(n, Slot::Node, "build", Rows::Keep, reads, defines, None),
                Op::Measure(m) => push(
                    n,
                    Slot::Node,
                    "measure",
                    measure_rows(m),
                    reads,
                    defines,
                    m.batch,
                ),
                Op::Filter(_) => push(n, Slot::Node, "filter", Rows::Remove, reads, defines, None),
                Op::Select(s) => {
                    let rows = match s.effect {
                        Effect::Remove => Rows::Remove,
                        Effect::Reorder => Rows::Reorder,
                        Effect::Report => Rows::Keep,
                    };
                    push(n, Slot::Node, "select", rows, reads, defines, None)
                }
                Op::Finalize(f) => {
                    push(
                        n,
                        Slot::AssignIndex,
                        "assign_index",
                        Rows::Keep,
                        vec![],
                        vec![f.index],
                        None,
                    );
                    for (i, b) in f.builds.iter().enumerate() {
                        let mut r = Vec::new();
                        b.expr.columns(&mut r);
                        if b.expr.reads_index() {
                            r.push(f.index);
                        }
                        push(
                            n,
                            Slot::FinalBuild(i),
                            "build",
                            Rows::Keep,
                            r,
                            vec![b.out],
                            None,
                        );
                    }
                    for (i, m) in f.measures.iter().enumerate() {
                        push(
                            n,
                            Slot::FinalMeasure(i),
                            "measure",
                            measure_rows(m),
                            m.reads(),
                            measure_defs(m),
                            m.batch,
                        );
                    }
                }
                Op::Emit(_) => push(n, Slot::Node, "emit", Rows::Write, reads, defines, None),
            }
        }
        // A column is alive from its first definition until its last reader.
        let mut first_def = vec![usize::MAX; self.columns.len()];
        let mut last_use = vec![0usize; self.columns.len()];
        for (i, s) in steps.iter_mut().enumerate() {
            s.seq = i;
            for c in &s.defines {
                first_def[*c] = first_def[*c].min(i);
            }
            for c in &s.reads {
                last_use[*c] = i;
            }
        }
        for (i, s) in steps.iter_mut().enumerate() {
            s.alive = (0..self.columns.len())
                .filter(|c| first_def[*c] <= i && last_use[*c] > i)
                .collect();
        }
        steps
    }
}
