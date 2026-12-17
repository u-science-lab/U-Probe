//! In-process RNA folding of the U-Probe compiler (`compiler/spec/native-fold.md`).
//!
//! [`Model::mfe`] is the minimum free energy of a sequence folded as RNA under the model of
//! `RNAfold` with its default settings (ViennaRNA 2.8.0): Turner 2004 nearest-neighbour
//! parameters, `dangles = 2`, lonely pairs allowed, no G-quadruplexes, a linear molecule,
//! canonical and GU pairs, hairpins of at least 3 unpaired bases, interior loops of at most
//! 30, at any temperature (`-T`). Energies are integers of 0.01 kcal/mol and equal those of
//! `RNAfold`, not merely close.
//!
//! The recursion is a Zuker-style dynamic programme written from the published model; the
//! parameters ([`params`]) come from the public tables of the Nearest Neighbor Database, with
//! the few values where `RNAfold` was found to differ listed in the specification.
//!
//! The crate knows nothing of U-Probe: `upl-align` puts it behind the `fold` back end.

mod energy;
mod mfe;
#[rustfmt::skip]
pub mod params;

pub use energy::Model;

/// Larger than any energy: a structure that cannot exist.
pub const INF: i32 = 10_000_000;

/// The order of base pairs in the tables of [`params`].
pub const PAIRS: [&str; 6] = ["CG", "GC", "GU", "UG", "AU", "UA"];

/// The sequence as the folder reads it: bases `A C G U` as 0..=3, `T` as `U`, either case;
/// every other byte as `A` (what U-Probe 0.7.0 gives ViennaRNA).
pub fn encode(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|b| match b.to_ascii_uppercase() {
            b'C' => 1,
            b'G' => 2,
            b'U' | b'T' => 3,
            _ => 0,
        })
        .collect()
}

/// The minimum free energies of many sequences at one temperature, in input order, on up to
/// `threads` threads.
pub fn mfe_many(seqs: &[&[u8]], temperature_c: f64, threads: usize) -> Vec<i32> {
    let model = Model::new(temperature_c);
    let mut out = vec![0; seqs.len()];
    let threads = threads.clamp(1, seqs.len().max(1));
    if threads == 1 {
        for (o, s) in out.iter_mut().zip(seqs) {
            *o = model.mfe(s);
        }
        return out;
    }
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results = std::sync::Mutex::new(&mut out);
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| {
                let mut work = mfe::Work::default();
                loop {
                    // Small chunks: lengths vary, and long sequences dominate.
                    let start = next.fetch_add(8, std::sync::atomic::Ordering::Relaxed);
                    if start >= seqs.len() {
                        break;
                    }
                    let end = (start + 8).min(seqs.len());
                    let done: Vec<i32> = seqs[start..end]
                        .iter()
                        .map(|s| model.mfe_with(s, &mut work))
                        .collect();
                    let mut out = results.lock().expect("no thread panics holding the lock");
                    out[start..end].copy_from_slice(&done);
                }
            });
        }
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn letters_are_read_as_0_7_0_gives_them() {
        assert_eq!(
            encode(b"ACGTUacgtuN-"),
            vec![0, 1, 2, 3, 3, 0, 1, 2, 3, 3, 0, 0]
        );
    }

    #[test]
    fn known_energies_at_37() {
        // RNAfold 2.8.0 --noPS.
        let m = Model::new(37.0);
        assert_eq!(m.mfe(b""), 0);
        assert_eq!(m.mfe(b"ACGU"), 0);
        assert_eq!(m.mfe(b"GGGAAACCCAGGGAAACCCAUUUCCC"), -840);
        assert_eq!(m.mfe(b"GGGGAAAACCCC"), -540);
    }

    #[test]
    fn many_equals_one_by_one() {
        let seqs: Vec<Vec<u8>> = (0..50)
            .map(|i| {
                (0..(20 + i * 3))
                    .map(|k| b"ACGU"[(k * 7 + i * 13 + k * k) % 4])
                    .collect()
            })
            .collect();
        let refs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let m = Model::new(42.0);
        let one: Vec<i32> = refs.iter().map(|s| m.mfe(s)).collect();
        assert_eq!(mfe_many(&refs, 42.0, 4), one);
        assert_eq!(mfe_many(&refs, 42.0, 1), one);
    }
}
