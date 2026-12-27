//! Optimisation preserves the result, tested at the plan level: an abstract interpreter
//! (`common`) runs the unoptimised and the optimised plan over the same synthetic candidates,
//! with deterministic fake measurements (a hash of their arguments; undefined now and then;
//! external ones fail now and then) and fake select steps (deterministic in the rows they
//! receive and their order). Both must emit identical rows in identical order.

mod common;
use common::*;
use upl_plan::PASSES;

fn sources() -> Vec<(String, String)> {
    let mut all = examples();
    all.push(("mix".into(), MIX.into()));
    all.push(("arith".into(), ARITH.into()));
    all.push(("groups".into(), GROUPS.into()));
    all
}

#[test]
fn every_example_emits_the_same_rows_optimised() {
    let mut nonempty = 0;
    for (name, src) in sources() {
        let literal = lowered(&src);
        let optimised = planned(&src, None);
        let pool = value_pool(&literal);
        for seed in 0..25 {
            let cands = candidates(&literal, &mut Rng(hash(&name) ^ seed));
            let a = run(&literal, &cands, &pool);
            let b = run(&optimised, &cands, &pool);
            assert_same_output(&format!("{name}, seed {seed}"), &a, &b);
            nonempty += usize::from(!a.is_empty());
        }
    }
    // The comparison is not vacuous: most runs emit something.
    assert!(nonempty > 200, "only {nonempty} runs emitted rows");
}

#[test]
fn two_hundred_random_inputs_and_pass_subsets() {
    let sources = sources();
    let mut emitted = 0;
    for seed in 0..200u64 {
        let mut rng = Rng(seed.wrapping_mul(7919) + 17);
        let (name, src) = &sources[rng.below(sources.len() as u64) as usize];
        // Every fourth input runs all passes; the others a random subset.
        let mask = if seed % 4 == 0 { u64::MAX } else { rng.next() };
        let passes: Vec<&str> = PASSES
            .iter()
            .enumerate()
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, p)| p.name)
            .collect();
        let literal = lowered(src);
        let optimised = planned(src, Some(&passes));
        let pool = value_pool(&literal);
        let cands = candidates(&literal, &mut rng);
        let a = run(&literal, &cands, &pool);
        let b = run(&optimised, &cands, &pool);
        assert_same_output(&format!("{name}, seed {seed}, passes {passes:?}"), &a, &b);
        emitted += a.len();
    }
    assert!(emitted > 400, "only {emitted} rows emitted over all inputs");
}

#[test]
fn each_pass_alone_preserves_the_rows() {
    for pass in PASSES {
        for (name, src) in sources() {
            let literal = lowered(&src);
            let optimised = planned(&src, Some(&[pass.name]));
            let pool = value_pool(&literal);
            for seed in 0..5 {
                let cands = candidates(&literal, &mut Rng(seed * 31 + 5));
                let a = run(&literal, &cands, &pool);
                let b = run(&optimised, &cands, &pool);
                assert_same_output(&format!("{name}, pass {}, seed {seed}", pass.name), &a, &b);
            }
        }
    }
}
