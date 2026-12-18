//! Sizes of the constant-weight codes `constant_weight` builds, with the construction, whether
//! the size is proven maximal, the Johnson bound and the time: `cargo run --release -p upl-code
//! --example sizes`.

fn main() {
    let cases = [
        (8, 4, 4),
        (9, 4, 4),
        (10, 4, 4),
        (11, 4, 4),
        (12, 4, 4),
        (13, 4, 4),
        (14, 4, 4),
        (15, 4, 4),
        (16, 4, 4),
        (18, 4, 4),
        (22, 4, 4),
        (24, 4, 4),
        (7, 4, 3),
        (9, 4, 3),
        (10, 4, 3),
        (12, 6, 4),
        (16, 6, 4),
        (16, 8, 8),
    ];
    for (n, d, w) in cases {
        let t = std::time::Instant::now();
        let c = upl_code::constant_weight(n, w, d, upl_code::Search::default()).unwrap();
        println!(
            "A({n},{d},{w}) >= {:4}  {:?}  optimal {}  Johnson {}  {:.2?}",
            c.code.len(),
            c.construction,
            c.optimal,
            c.upper_bound,
            t.elapsed()
        );
    }
}
