//! The design plan of the U-Probe compiler (`compiler/DESIGN.md` section 4, `spec/plan.md`).
//!
//! [`lower`] turns a checked protocol ([`upl_check::hir::Protocol`]) into an unoptimised
//! [`Plan`] that follows the source semantics literally; [`optimise`] applies the passes of
//! [`passes::PASSES`]; [`Plan::verify`] checks well-formedness; [`Plan::schedule`] gives the
//! executor the linear order of work with the columns alive at every step; [`Plan::to_text`]
//! and [`Plan::to_json`] print the plan.
//!
//! # Per-target constants: one plan and a parameter table
//!
//! Targets differ only in constants: the table rows they bind with `with` (sequences such as
//! an amplifier's initiator, numbers such as a Tm floor or a slice position). There are two
//! ways to represent that: specialise the plan per target (one copy of the graph per target,
//! constants inlined), or keep one plan and carry a per-target parameter table. This crate
//! keeps **one plan and a parameter table** ([`Plan::params`], [`Target::values`]):
//!
//! - The language guarantees that the *structure* is the same for every target: windows
//!   take no per-target argument (`E0411`), measurement arguments are constants (`E0412`),
//!   and every target binds every table that is read (`E0407`). Specialisation would copy an
//!   identical graph once per target; panels have hundreds of targets.
//! - Several operations span targets: `order` and `cross_hybridization` see the whole pool,
//!   and one aligner or plugin call serves the sequences of all targets (batching). In a
//!   specialised plan these would need nodes that join the copies again.
//! - Deduplication is per distinct sequence across the table, not per target.
//! - A parameter read is a lookup `values[target][param]`; nothing is gained by inlining it.
//!
//! What specialisation would give for free, exact static lengths, is kept explicitly: every
//! sequence column carries [`Column::len_by_target`], computed from the cells of each target's
//! own row (the checked protocol only has the range over all rows), and the static-length
//! checks of the `fold` pass evaluate every requirement once per target.
//!
//! ```
//! let a = upl_check::analyze("protocol p reference hg38 targets { gene GAPDH }
//!   site = windows(mrna(), length: 20 nt) oligo probe = rc(site) + \"AC\"
//!   measure g = gc(site) require g <= 0.6 emit probe");
//! let plan = upl_plan::lower(&a.protocol.unwrap()).unwrap();
//! plan.verify().unwrap();
//! let plan = upl_plan::optimise(plan, None).unwrap();
//! assert_eq!(plan.column_named("probe").unwrap().len.unwrap().min, 22);
//! ```

pub mod ir;
pub mod lower;
pub mod passes;
mod print;
pub mod schedule;
mod verify;

pub use ir::*;
pub use lower::{
    cycle_position, declared_conditions, declared_samples, int_value, lower, static_len, LowerError,
};
pub use passes::{optimise, Pass, PASSES};
pub use print::{number, quantity};
pub use schedule::{Action, Rows, ScheduleStep, Slot};
pub use verify::VerifyError;

/// Lowers a checked protocol and applies the named passes (`None`: all; `Some(&[])`: none).
/// The plan is verified after lowering and after every pass in debug builds.
fn compile_one(
    protocol: &upl_check::hir::Protocol,
    passes: Option<&[&str]>,
) -> Result<Plan, String> {
    let mut plan = lower(protocol).map_err(|e| e.to_string())?;
    if cfg!(debug_assertions) {
        plan.assert_valid("after lowering");
    }
    let gaps: Vec<String> = plan
        .finalize()
        .into_iter()
        .flat_map(|f| &f.measures)
        .filter(|m| m.drops() && plan.columns[m.out].index_dependent)
        .map(|m| plan.columns[m.out].name.clone())
        .collect();
    for name in gaps {
        plan.notes.push(upl_syntax::Diagnostic::warning(
            passes::DROP_AFTER_INDEX,
            upl_syntax::Span::default(),
            format!(
                "`{name}` is measured after numbering with `on_error: drop`: a dropped unit \
                 leaves a gap in `index`"
            ),
        ));
    }
    optimise(plan, passes)
}

/// The note that a protocol with `relax` is planned without passes.
pub const RELAX_UNOPTIMISED: &str = "W0104";

/// Whether two plans have the same columns and the same node order: what staged
/// re-evaluation needs to reuse the columns of one in the other.
fn same_shape(a: &Plan, b: &Plan) -> bool {
    a.columns.len() == b.columns.len()
        && a.columns
            .iter()
            .zip(&b.columns)
            .all(|(x, y)| x.name == y.name && x.ty == y.ty)
        && a.nodes.len() == b.nodes.len()
        && a.nodes
            .iter()
            .zip(&b.nodes)
            .all(|(x, y)| x.op.name() == y.op.name() && x.op.defines() == y.op.defines())
}

fn compile_relaxed(
    protocol: &upl_check::hir::Protocol,
    relax: &upl_check::hir::Relax,
    passes: Option<&[&str]>,
) -> Result<Option<Plan>, String> {
    let mut plan = compile_one(protocol, passes)?;
    let mut levels = Vec::new();
    for level in &relax.levels {
        let mut level_plan = compile_one(&level.protocol, passes)?;
        // The design-level oligos are those of the plan: a level relaxes candidates only.
        level_plan.design.clear();
        if !same_shape(&plan, &level_plan) {
            return Ok(None);
        }
        levels.push(RelaxLevel {
            changes: level
                .changes
                .iter()
                .map(|c| (c.now.clone(), c.was.clone()))
                .collect(),
            plan: level_plan,
        });
    }
    plan.relax = Some(Relax {
        threshold: relax.threshold.clone(),
        threshold_text: relax.threshold_text.clone(),
        levels,
    });
    Ok(Some(plan))
}

/// Lowers a checked protocol and applies the passes (`None`: all of them, in order). A
/// protocol with `relax` gets one plan per level (`Plan::relax`); when a pass gives a level
/// another shape than the plan (a relaxed requirement that folds away), all of them are
/// planned without passes and the plan carries the note `W0104`.
pub fn compile(
    protocol: &upl_check::hir::Protocol,
    passes: Option<&[&str]>,
) -> Result<Plan, String> {
    let Some(relax) = &protocol.relax else {
        return compile_one(protocol, passes);
    };
    if let Some(plan) = compile_relaxed(protocol, relax, passes)? {
        return Ok(plan);
    }
    let mut plan = compile_relaxed(protocol, relax, Some(&[]))?
        .ok_or("the levels of `relax` do not lower to plans of one shape")?;
    plan.notes.push(upl_syntax::Diagnostic::warning(
        RELAX_UNOPTIMISED,
        relax.span,
        "a level of `relax` changes the shape of the optimised plan (a relaxed requirement \
         is always true): the plan is not optimised",
    ));
    Ok(plan)
}
