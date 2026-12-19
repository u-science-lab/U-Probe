//! Orthogonal auxiliary sequences (readouts, barcodes, primers) and the orthogonality check
//! between given ones (`spec/encoding.md` 4.5 and 7).
//!
//! **Generation** absorbs `uprobe generate-barcodes` of U-Probe 0.7.0, which called seqwalk
//! (`design.max_orthogonality`, `design.max_size`): a set of sequences in which no k-mer occurs
//! twice, counting every sequence, the k-mers of `avoid`, and (with `rc_free`) the reverse
//! complement of every k-mer (so no k-mer is its own reverse complement and no two sequences can
//! pair over k bases). Any two sequences then share at most `k - 1` contiguous bases in either
//! orientation. Sequences are built base by base, depth first, trying the bases of the alphabet
//! in an order drawn from SplitMix64 at each position, with backtracking bounded by
//! `budget` steps per sequence; GC limits prune the search, forbidden patterns (and their
//! reverse complements) are rejected as soon as they appear. The output is deterministic for a
//! seed, but not the output of seqwalk (whose de Bruijn walk is not reproduced).
//!
//! `max_orthogonality(n, length)` finds the smallest `k` for which `n` sequences exist (seqwalk's
//! strategy of the same name); `generate(n, length, k)` is seqwalk's `max_size` with a count.

use crate::rng::SplitMix64;
use std::collections::HashSet;

/// What to generate, after presets and the 0.7.0 configuration are resolved.
#[derive(Debug, Clone, PartialEq)]
pub struct Request {
    pub count: Option<usize>,
    pub length: usize,
    pub alphabet: String,
    pub k: Option<usize>,
    pub gc: Option<(f64, f64)>,
    pub forbid: Vec<String>,
    pub rc_free: bool,
}

/// The GC fractions of the presets: 0.7.0 took `length // 4 .. 3 * length // 4` (pcr) or
/// `length // 3 .. 2 * length // 3` (sequencing) bases, rounded them to whole percents
/// (Python `round`, half to even) and converted those back to counts with floor and ceil.
fn preset_gc(length: usize, lo_count: usize, hi_count: usize) -> (f64, f64) {
    let pct = |c: usize| (100.0 * c as f64 / length as f64).round_ties_even();
    (pct(lo_count) / 100.0, pct(hi_count) / 100.0)
}

/// The request of a preset (0.7.0 strategies `pcr` and `sequencing`).
pub fn preset(name: &str, count: Option<usize>, length: Option<usize>) -> Result<Request, String> {
    let (default_len, runs) = match name {
        "pcr" => (8, 4),
        "sequencing" => (12, 3),
        other => return Err(format!("unknown preset `{other}` (pcr, sequencing)")),
    };
    let Some(count) = count else {
        return Err(format!("preset `{name}` needs a count of sequences"));
    };
    let length = length.unwrap_or(default_len);
    if length == 0 {
        return Err("the length must be at least 1".into());
    }
    let gc = if name == "pcr" {
        preset_gc(length, length / 4, 3 * length / 4)
    } else {
        preset_gc(length, length / 3, 2 * length / 3)
    };
    Ok(Request {
        count: Some(count),
        length,
        alphabet: "ACGT".into(),
        k: None,
        gc: Some(gc),
        forbid: ["A", "C", "G", "T"]
            .iter()
            .map(|b| b.repeat(runs))
            .collect(),
        rc_free: true,
    })
}

/// Resolve fixed k, searched k, or max_size without a count.
pub fn resolve(
    req: &Request,
    avoid: Vec<Vec<u8>>,
    seed: u64,
) -> Result<(usize, Vec<Vec<u8>>), OrthoError> {
    let opts = &OrthoOptions {
        alphabet: req.alphabet.to_ascii_uppercase().into_bytes(),
        rc_free: req.rc_free,
        gc: req.gc,
        forbidden: req.forbid.iter().map(|f| f.as_bytes().to_vec()).collect(),
        avoid,
        seed,
        ..OrthoOptions::default()
    };
    match (req.count, req.k) {
        (Some(n), None) => max_orthogonality(n, req.length, opts),
        (Some(n), Some(k)) => generate(n, req.length, k, opts).map(|s| (k, s)),
        (None, Some(k)) => {
            // As many as fit: the k-mer space bounds the count; generation is a prefix of
            // itself with a larger count, so the sequences found are made again.
            let space = (opts.alphabet.len() as f64).powi(k.min(31) as i32)
                / if opts.rc_free { 2.0 } else { 1.0 };
            let per = req.length.saturating_sub(k) + 1;
            let bound = ((space / per as f64).floor() as usize).clamp(1, 1_000_000);
            match generate(bound, req.length, k, opts) {
                Ok(s) => Ok((k, s)),
                Err(OrthoError::NotEnough { found, .. }) if found > 0 => {
                    generate(found, req.length, k, opts).map(|s| (k, s))
                }
                Err(e) => Err(e),
            }
        }
        (None, None) => Err(OrthoError::Arguments("give count or k".into())),
    }
}

/// Canonical bytes shared by generated table checksums and CLI output.
pub fn tsv(seqs: &[Vec<u8>]) -> String {
    let mut t = String::from("name\tsequence\n");
    for (i, s) in seqs.iter().enumerate() {
        t.push_str(&format!("R{}\t{}\n", i + 1, String::from_utf8_lossy(s)));
    }
    t
}

#[derive(Debug, Clone)]
pub struct OrthoOptions {
    /// Bases to use, from `ACGT` (0.7.0 default `ACT`: readouts without G avoid G-quadruplexes
    /// and pair only with sequences that contain G).
    pub alphabet: Vec<u8>,
    /// No k-mer may be the reverse complement of another (0.7.0: always on).
    pub rc_free: bool,
    /// GC fraction range of each sequence; the counts are `floor(lo * L)` to `ceil(hi * L)`,
    /// as 0.7.0 converted its percentage limits.
    pub gc: Option<(f64, f64)>,
    /// Substrings that must not occur in a sequence or its reverse complement (0.7.0
    /// `prevent_patterns`).
    pub forbidden: Vec<Vec<u8>>,
    /// Sequences whose k-mers are taken already (existing readouts, the stdlib, primers).
    pub avoid: Vec<Vec<u8>>,
    pub seed: u64,
    /// Search steps per sequence before the generation stops.
    pub budget: u64,
}

impl Default for OrthoOptions {
    fn default() -> Self {
        OrthoOptions {
            alphabet: b"ACT".to_vec(),
            rc_free: true,
            gc: None,
            forbidden: Vec::new(),
            avoid: Vec::new(),
            seed: 0,
            budget: 200_000,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum OrthoError {
    /// `k` must be 1..=31 and at most the length; the alphabet a non-empty subset of ACGT.
    Arguments(String),
    /// Fewer sequences than asked: the k-mer space (or the budget) ran out.
    NotEnough {
        found: usize,
        wanted: usize,
        k: usize,
    },
}

impl std::fmt::Display for OrthoError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            OrthoError::Arguments(m) => f.write_str(m),
            OrthoError::NotEnough { found, wanted, k } => write!(
                f,
                "found {found} of {wanted} sequences with no shared {k}-mer; allow a larger k, longer sequences or a larger alphabet"
            ),
        }
    }
}

impl std::error::Error for OrthoError {}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn rc_kmer(mut x: u64, k: usize) -> u64 {
    let mut r = 0;
    for _ in 0..k {
        r = (r << 2) | (3 - (x & 3));
        x >>= 2;
    }
    r
}

/// Reverse complement of an ACGT text (other bytes are kept).
pub fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => o,
        })
        .collect()
}

fn kmers(s: &[u8], k: usize) -> Vec<u64> {
    let mut out = Vec::new();
    if s.len() < k {
        return out;
    }
    for w in s.windows(k) {
        if let Some(x) = w
            .iter()
            .try_fold(0u64, |a, &b| code(b).map(|c| (a << 2) | c))
        {
            out.push(x);
        }
    }
    out
}

struct Walk<'a> {
    k: usize,
    len: usize,
    opts: &'a OrthoOptions,
    forbidden: Vec<Vec<u8>>,
    gc_lo: usize,
    gc_hi: usize,
    used: &'a HashSet<u64>,
    local: HashSet<u64>,
    seq: Vec<u8>,
    steps: u64,
    rng: SplitMix64,
}

impl Walk<'_> {
    fn ok_kmer(&self, x: u64) -> bool {
        if self.used.contains(&x) || self.local.contains(&x) {
            return false;
        }
        if self.opts.rc_free {
            let r = rc_kmer(x, self.k);
            if r == x || self.used.contains(&r) || self.local.contains(&r) {
                return false;
            }
        }
        true
    }

    fn dfs(&mut self, gc: usize) -> bool {
        let p = self.seq.len();
        if p == self.len {
            return true;
        }
        self.steps += 1;
        if self.steps > self.opts.budget {
            return false;
        }
        let mut order = self.opts.alphabet.clone();
        self.rng.shuffle(&mut order);
        for b in order {
            let g = gc + usize::from(b == b'G' || b == b'C');
            let remaining = self.len - p - 1;
            if g > self.gc_hi || g + remaining < self.gc_lo {
                continue;
            }
            self.seq.push(b);
            let mut new_kmer = None;
            let mut fine = true;
            if self.seq.len() >= self.k {
                let x = kmers(&self.seq[self.seq.len() - self.k..], self.k)[0];
                if self.ok_kmer(x) {
                    new_kmer = Some(x);
                } else {
                    fine = false;
                }
            }
            if fine && self.forbidden.iter().any(|f| self.seq.ends_with(f)) {
                fine = false;
            }
            if fine {
                if let Some(x) = new_kmer {
                    self.local.insert(x);
                }
                if self.dfs(g) {
                    return true;
                }
                if let Some(x) = new_kmer {
                    self.local.remove(&x);
                }
            }
            self.seq.pop();
            if self.steps > self.opts.budget {
                return false;
            }
        }
        false
    }
}

fn check_args(length: usize, k: usize, opts: &OrthoOptions) -> Result<(), OrthoError> {
    if k == 0 || k > 31 || k > length {
        return Err(OrthoError::Arguments(format!(
            "k must be from 1 to 31 and at most the length {length}; got {k}"
        )));
    }
    if opts.alphabet.is_empty() || opts.alphabet.iter().any(|b| code(*b).is_none()) {
        return Err(OrthoError::Arguments(
            "the alphabet must be a non-empty subset of ACGT".into(),
        ));
    }
    Ok(())
}

/// Up to `n` sequences of `length` bases sharing no `k`-mer (module documentation). Returns
/// what it found with `NotEnough` when fewer than `n` exist within the budget.
pub fn generate(
    n: usize,
    length: usize,
    k: usize,
    opts: &OrthoOptions,
) -> Result<Vec<Vec<u8>>, OrthoError> {
    check_args(length, k, opts)?;
    let mut used: HashSet<u64> = HashSet::new();
    for a in &opts.avoid {
        for x in kmers(a, k) {
            used.insert(x);
            if opts.rc_free {
                used.insert(rc_kmer(x, k));
            }
        }
    }
    let mut forbidden: Vec<Vec<u8>> = Vec::new();
    for f in &opts.forbidden {
        forbidden.push(f.clone());
        forbidden.push(reverse_complement(f));
    }
    let (gc_lo, gc_hi) = match opts.gc {
        Some((lo, hi)) => (
            (lo * length as f64).floor().max(0.0) as usize,
            ((hi * length as f64).ceil() as usize).min(length),
        ),
        None => (0, length),
    };
    let mut rng = SplitMix64::new(opts.seed);
    let mut out = Vec::new();
    while out.len() < n {
        let mut w = Walk {
            k,
            len: length,
            opts,
            forbidden: forbidden.clone(),
            gc_lo,
            gc_hi,
            used: &used,
            local: HashSet::new(),
            seq: Vec::with_capacity(length),
            steps: 0,
            rng: SplitMix64::new(rng.next_u64()),
        };
        if !w.dfs(0) {
            return Err(OrthoError::NotEnough {
                found: out.len(),
                wanted: n,
                k,
            });
        }
        let s = w.seq;
        for x in kmers(&s, k) {
            used.insert(x);
            if opts.rc_free {
                used.insert(rc_kmer(x, k));
            }
        }
        out.push(s);
    }
    Ok(out)
}

/// The smallest `k` for which [`generate`] finds `n` sequences, and the sequences. The search
/// starts at the smallest `k` whose k-mer space can hold `n * (length - k + 1)` k-mers.
pub fn max_orthogonality(
    n: usize,
    length: usize,
    opts: &OrthoOptions,
) -> Result<(usize, Vec<Vec<u8>>), OrthoError> {
    let a = opts.alphabet.len().max(1) as f64;
    let mut best = 0;
    let mut best_k = length.min(31);
    for k in 1..=length.min(31) {
        let space = a.powi(k as i32) / if opts.rc_free { 2.0 } else { 1.0 };
        // Try the final k even when the bound rules out a full set. In that case
        // the diagnostic should still say how many sequences the search produced.
        if k != length.min(31) && n as f64 * (length - k + 1) as f64 > space {
            continue;
        }
        match generate(n, length, k, opts) {
            Ok(s) => return Ok((k, s)),
            Err(OrthoError::NotEnough { found, .. }) => {
                if found > best {
                    best = found;
                    best_k = k;
                }
            }
            Err(e) => return Err(e),
        }
    }
    Err(OrthoError::NotEnough {
        found: best,
        wanted: n,
        k: best_k,
    })
}

/// Longest run of bases shared by `a` and `b` (`rc: false`) or by `a` and the reverse
/// complement of `b` (`rc: true`, the run over which they can pair), with its start in `a` and
/// in the compared strand. O(|a| |b|).
pub fn longest_shared(a: &[u8], b: &[u8], rc: bool) -> (usize, usize, usize) {
    let bb = if rc {
        reverse_complement(b)
    } else {
        b.to_vec()
    };
    let mut prev = vec![0usize; bb.len() + 1];
    let mut best = (0, 0, 0);
    for i in 1..=a.len() {
        let mut cur = vec![0usize; bb.len() + 1];
        for j in 1..=bb.len() {
            if a[i - 1] == bb[j - 1] {
                cur[j] = prev[j - 1] + 1;
                if cur[j] > best.0 {
                    best = (cur[j], i - cur[j], j - cur[j]);
                }
            }
        }
        prev = cur;
    }
    best
}

/// A pair of auxiliary sequences that share a run of `run` bases (`E0854`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Overlap {
    pub a: usize,
    pub b: usize,
    pub run: usize,
    /// The run pairs `a` with the reverse complement of `b` (they can hybridise).
    pub complementary: bool,
}

/// Orthogonality check: every pair `(i, j)`, `i <= j`, sharing at least `max_run` contiguous
/// bases in the same orientation (`i < j` only) or pairing over `max_run` bases (including a
/// sequence with itself: a self-complementary stretch). The reference side of the check (an
/// auxiliary sequence against the genome or transcriptome) is done by the executor with the
/// alignment back end.
pub fn overlaps(seqs: &[&[u8]], max_run: usize) -> Vec<Overlap> {
    let mut out = Vec::new();
    for i in 0..seqs.len() {
        for j in i..seqs.len() {
            if i < j {
                let (run, _, _) = longest_shared(seqs[i], seqs[j], false);
                if run >= max_run {
                    out.push(Overlap {
                        a: i,
                        b: j,
                        run,
                        complementary: false,
                    });
                }
            }
            let (run, _, _) = longest_shared(seqs[i], seqs[j], true);
            if run >= max_run {
                out.push(Overlap {
                    a: i,
                    b: j,
                    run,
                    complementary: true,
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all_kmers_unique(seqs: &[Vec<u8>], k: usize, rc: bool) -> bool {
        let mut seen = HashSet::new();
        for s in seqs {
            for x in kmers(s, k) {
                if !seen.insert(x) {
                    return false;
                }
                if rc {
                    let r = rc_kmer(x, k);
                    if r == x || seen.contains(&r) {
                        return false;
                    }
                }
            }
        }
        true
    }

    #[test]
    fn readout_like_set() {
        let opts = OrthoOptions {
            gc: Some((0.4, 0.6)),
            forbidden: vec![b"AAAA".to_vec(), b"CCCC".to_vec()],
            ..OrthoOptions::default()
        };
        let s = generate(20, 20, 8, &opts).unwrap();
        assert_eq!(s.len(), 20);
        assert!(all_kmers_unique(&s, 8, true));
        for x in &s {
            assert_eq!(x.len(), 20);
            let gc = x.iter().filter(|&&b| b == b'C').count();
            assert!((8..=12).contains(&gc), "{}", String::from_utf8_lossy(x));
            assert!(x.iter().all(|b| b"ACT".contains(b)));
            let r = reverse_complement(x);
            for f in [&b"AAAA"[..], b"CCCC", b"TTTT", b"GGGG"] {
                assert!(!x.windows(4).any(|w| w == f) && !r.windows(4).any(|w| w == f));
            }
        }
        // Any two share fewer than 8 bases in either orientation.
        let refs: Vec<&[u8]> = s.iter().map(|x| x.as_slice()).collect();
        assert!(overlaps(&refs, 8).is_empty());
        // Deterministic for a seed.
        assert_eq!(generate(20, 20, 8, &opts).unwrap(), s);
    }

    #[test]
    fn avoid_existing() {
        let existing = b"ATCCTCCTTCAATACATCCC".to_vec();
        let opts = OrthoOptions {
            avoid: vec![existing.clone()],
            ..OrthoOptions::default()
        };
        let s = generate(5, 20, 7, &opts).unwrap();
        for x in &s {
            assert!(longest_shared(x, &existing, false).0 < 7);
            assert!(longest_shared(x, &existing, true).0 < 7);
        }
    }

    #[test]
    fn smallest_k() {
        let opts = OrthoOptions::default();
        let (k, s) = max_orthogonality(10, 12, &opts).unwrap();
        assert_eq!(s.len(), 10);
        assert!(all_kmers_unique(&s, k, true));
        // One less is impossible or not found: 3^(k-1)/2 cannot hold the k-mers.
        assert!(k >= 4, "k {k}");
    }

    #[test]
    fn not_enough() {
        let opts = OrthoOptions {
            budget: 10_000,
            ..OrthoOptions::default()
        };
        assert!(matches!(
            generate(100, 20, 3, &opts),
            Err(OrthoError::NotEnough { .. })
        ));
        assert!(generate(1, 5, 6, &opts).is_err());
    }

    #[test]
    fn overlap_check() {
        let a = b"ACGTACGTTTGCA".as_slice();
        let b = reverse_complement(b"ACGTACGT");
        let f = overlaps(&[a, &b], 8);
        assert!(f.iter().any(|o| o.a == 0 && o.b == 1 && o.complementary));
        assert_eq!(longest_shared(b"AAACCC", b"TTCCC", false).0, 3);
    }
}
