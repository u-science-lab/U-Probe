//! The pieces of NumPy 1.26 that U-Probe 0.7.0's selection steps depend on, reproduced bit
//! for bit: the `default_rng(seed)` stream (SeedSequence, PCG64) and `Generator.permutation`,
//! pairwise summation, the unstable `argsort(kind="quicksort")` and `linspace(..., dtype=int)`.

/// `numpy.random.SeedSequence(seed).generate_state(8)` (32-bit words).
fn seed_sequence(seed: u64) -> [u32; 8] {
    const XSHIFT: u32 = 16;
    const INIT_A: u32 = 0x43b0_d7e5;
    const MULT_A: u32 = 0x931e_8875;
    const INIT_B: u32 = 0x8b51_f9dd;
    const MULT_B: u32 = 0x58f3_8ded;
    const MIX_MULT_L: u32 = 0xca01_f9dd;
    const MIX_MULT_R: u32 = 0x4973_f715;
    fn hashmix(mut value: u32, hash_const: &mut u32) -> u32 {
        value ^= *hash_const;
        *hash_const = hash_const.wrapping_mul(MULT_A);
        value = value.wrapping_mul(*hash_const);
        value ^ (value >> XSHIFT)
    }
    fn mix(x: u32, y: u32) -> u32 {
        let r = MIX_MULT_L
            .wrapping_mul(x)
            .wrapping_sub(MIX_MULT_R.wrapping_mul(y));
        r ^ (r >> XSHIFT)
    }
    // The entropy as little-endian 32-bit words, at least one.
    let mut entropy = vec![seed as u32];
    if seed >> 32 != 0 {
        entropy.push((seed >> 32) as u32);
    }
    let mut pool = [0u32; 4];
    let mut hash_const = INIT_A;
    for (i, slot) in pool.iter_mut().enumerate() {
        *slot = hashmix(entropy.get(i).copied().unwrap_or(0), &mut hash_const);
    }
    for src in 0..4 {
        for dst in 0..4 {
            if src != dst {
                pool[dst] = mix(pool[dst], hashmix(pool[src], &mut hash_const));
            }
        }
    }
    let mut state = [0u32; 8];
    let mut hash_const = INIT_B;
    for (i, out) in state.iter_mut().enumerate() {
        let mut v = pool[i % 4] ^ hash_const;
        hash_const = hash_const.wrapping_mul(MULT_B);
        v = v.wrapping_mul(hash_const);
        *out = v ^ (v >> XSHIFT);
    }
    state
}

/// `numpy.random.default_rng(seed)`: PCG64 (XSL-RR 128/64) seeded through `SeedSequence`.
#[derive(Debug, Clone)]
pub struct Pcg64 {
    state: u128,
    inc: u128,
    buffered: Option<u32>,
}

const PCG_MULT: u128 = 0x2360_ED05_1FC6_5DA4_4385_DF64_9FCC_F645;

impl Pcg64 {
    pub fn new(seed: u64) -> Pcg64 {
        let w = seed_sequence(seed);
        let word = |i: usize| (w[2 * i] as u64) | ((w[2 * i + 1] as u64) << 32);
        let init_state = ((word(0) as u128) << 64) | word(1) as u128;
        let init_seq = ((word(2) as u128) << 64) | word(3) as u128;
        let mut rng = Pcg64 {
            state: 0,
            inc: (init_seq << 1) | 1,
            buffered: None,
        };
        rng.step();
        rng.state = rng.state.wrapping_add(init_state);
        rng.step();
        rng
    }
    fn step(&mut self) {
        self.state = self.state.wrapping_mul(PCG_MULT).wrapping_add(self.inc);
    }
    /// The raw state `(state, inc)`, as `bit_generator.state` shows it.
    pub fn state(&self) -> (u128, u128) {
        (self.state, self.inc)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.step();
        let x = ((self.state >> 64) as u64) ^ (self.state as u64);
        x.rotate_right((self.state >> 122) as u32)
    }
    /// Low half of a fresh 64-bit draw first, then its high half.
    pub fn next_u32(&mut self) -> u32 {
        if let Some(v) = self.buffered.take() {
            return v;
        }
        let next = self.next_u64();
        self.buffered = Some((next >> 32) as u32);
        next as u32
    }
    /// `random_interval`: uniform in `0 ..= max` by masked rejection.
    fn interval(&mut self, max: u64) -> u64 {
        if max == 0 {
            return 0;
        }
        let mut mask = max;
        for s in [1, 2, 4, 8, 16, 32] {
            mask |= mask >> s;
        }
        loop {
            let v = if max <= 0xffff_ffff {
                self.next_u32() as u64 & mask
            } else {
                self.next_u64() & mask
            };
            if v <= max {
                return v;
            }
        }
    }
    /// `Generator.permutation(n)`: Fisher-Yates from the last position down.
    pub fn permutation(&mut self, n: usize) -> Vec<usize> {
        let mut a: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            let j = self.interval(i as u64) as usize;
            a.swap(i, j);
        }
        a
    }
}

/// `numpy.add.reduce` over a contiguous run of doubles: plain left-to-right below 8 elements,
/// eight interleaved partial sums up to 128, halves (cut at a multiple of 8) above.
pub fn pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        // The reduction starts from the identity 0.0 (`-0.0` alone sums to `0.0`).
        let mut res = 0.0;
        for v in a {
            res += v;
        }
        res
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - (n % 8) {
            for k in 0..8 {
                r[k] += a[i + k];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
    }
}

/// `numpy.argsort(v, kind="quicksort")` for doubles without NaN on a build without a
/// vectorised argsort (every platform but x86 with AVX2/AVX-512): introsort with a median of
/// three, insertion sort for partitions of at most 16 elements and heapsort beyond depth
/// `2 * floor(log2(n))`. Not stable: equal keys come out in an order that depends on `n`.
pub fn argsort_quick(v: &[f64]) -> Vec<usize> {
    const SMALL: isize = 16;
    let n = v.len();
    let mut t: Vec<usize> = (0..n).collect();
    if n < 2 {
        return t;
    }
    let lt = |a: f64, b: f64| a < b;
    let mut stack: Vec<(isize, isize, i32)> = Vec::new();
    let (mut pl, mut pr) = (0isize, n as isize - 1);
    let mut cdepth = 2 * (usize::BITS - 1 - n.leading_zeros()) as i32;
    loop {
        if cdepth < 0 {
            heap_argsort(v, &mut t[pl as usize..=pr as usize]);
        } else {
            // Verified against NumPy 1.26.4: 17 elements are still partitioned.
            while pr - pl >= SMALL {
                let pm = pl + ((pr - pl) >> 1);
                if lt(v[t[pm as usize]], v[t[pl as usize]]) {
                    t.swap(pm as usize, pl as usize);
                }
                if lt(v[t[pr as usize]], v[t[pm as usize]]) {
                    t.swap(pr as usize, pm as usize);
                }
                if lt(v[t[pm as usize]], v[t[pl as usize]]) {
                    t.swap(pm as usize, pl as usize);
                }
                let vp = v[t[pm as usize]];
                let mut pi = pl;
                let mut pj = pr - 1;
                t.swap(pm as usize, pj as usize);
                loop {
                    loop {
                        pi += 1;
                        if !lt(v[t[pi as usize]], vp) {
                            break;
                        }
                    }
                    loop {
                        pj -= 1;
                        if !lt(vp, v[t[pj as usize]]) {
                            break;
                        }
                    }
                    if pi >= pj {
                        break;
                    }
                    t.swap(pi as usize, pj as usize);
                }
                t.swap(pi as usize, (pr - 1) as usize);
                // The larger partition waits on the stack.
                cdepth -= 1;
                if pi - pl < pr - pi {
                    stack.push((pi + 1, pr, cdepth));
                    pr = pi - 1;
                } else {
                    stack.push((pl, pi - 1, cdepth));
                    pl = pi + 1;
                }
            }
            for pi in (pl + 1)..=pr {
                let vi = t[pi as usize];
                let vp = v[vi];
                let mut pj = pi;
                while pj > pl && lt(vp, v[t[(pj - 1) as usize]]) {
                    t[pj as usize] = t[(pj - 1) as usize];
                    pj -= 1;
                }
                t[pj as usize] = vi;
            }
        }
        match stack.pop() {
            Some((l, r, d)) => {
                pl = l;
                pr = r;
                cdepth = d;
            }
            None => break,
        }
    }
    t
}

/// NumPy's `aheapsort` on a slice of indexes.
fn heap_argsort(v: &[f64], t: &mut [usize]) {
    let n = t.len();
    // 1-based heap as in the C source.
    let at = |t: &[usize], i: usize| t[i - 1];
    let mut l = n >> 1;
    while l > 0 {
        let tmp = at(t, l);
        let (mut i, mut j) = (l, l << 1);
        while j <= n {
            if j < n && v[at(t, j)] < v[at(t, j + 1)] {
                j += 1;
            }
            if v[tmp] < v[at(t, j)] {
                t[i - 1] = at(t, j);
                i = j;
                j += j;
            } else {
                break;
            }
        }
        t[i - 1] = tmp;
        l -= 1;
    }
    let mut m = n;
    while m > 1 {
        let tmp = at(t, m);
        t[m - 1] = at(t, 1);
        m -= 1;
        let (mut i, mut j) = (1, 2);
        while j <= m {
            if j < m && v[at(t, j)] < v[at(t, j + 1)] {
                j += 1;
            }
            if v[tmp] < v[at(t, j)] {
                t[i - 1] = at(t, j);
                i = j;
                j += j;
            } else {
                break;
            }
        }
        t[i - 1] = tmp;
    }
}

/// `numpy.linspace(0, n - 1, count, dtype=int)`: evenly spaced ranks, both ends included.
pub fn linspace_ranks(n: usize, count: usize) -> Vec<usize> {
    if count == 0 || n == 0 {
        return Vec::new();
    }
    let stop = (n - 1) as f64;
    if count == 1 {
        return vec![0];
    }
    let step = stop / (count - 1) as f64;
    let mut out: Vec<usize> = (0..count)
        .map(|i| (i as f64 * step).floor() as usize)
        .collect();
    out[count - 1] = n - 1;
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_rng_state_and_permutation() {
        // numpy 1.26.4: np.random.default_rng(7).bit_generator.state
        let rng = Pcg64::new(7);
        assert_eq!(
            rng.state(),
            (
                208745520555909116978795849195383758904,
                261136684632268670825940853076396136793
            )
        );
        assert_eq!(
            Pcg64::new(7).permutation(10),
            [8, 0, 7, 1, 3, 6, 2, 4, 5, 9]
        );
        assert_eq!(Pcg64::new(0).permutation(5), [2, 4, 3, 0, 1]);
    }

    #[test]
    fn quicksort_ties_as_numpy() {
        // v = [1.0] * 40; v[::3] = 0.5; np.argsort(v, kind="quicksort")
        let mut v = vec![1.0; 40];
        for i in (0..40).step_by(3) {
            v[i] = 0.5;
        }
        assert_eq!(
            argsort_quick(&v),
            [
                0, 36, 33, 30, 27, 24, 21, 18, 15, 12, 39, 9, 3, 6, 11, 37, 1, 35, 34, 2, 32, 31,
                29, 28, 4, 26, 25, 5, 23, 22, 20, 38, 7, 17, 16, 8, 14, 13, 10, 19
            ]
        );
    }

    #[test]
    fn quicksort_partitions_seventeen() {
        // np.argsort([1,1,1,2,2,2,3,3,3,4,4,4,4,5,5,4,4], kind="quicksort")
        let v = [
            1., 1., 1., 2., 2., 2., 3., 3., 3., 4., 4., 4., 4., 5., 5., 4., 4.,
        ];
        assert_eq!(
            argsort_quick(&v),
            [0, 1, 2, 3, 4, 5, 7, 8, 6, 15, 9, 10, 11, 12, 16, 13, 14]
        );
    }

    #[test]
    fn linspace_as_numpy() {
        assert_eq!(linspace_ranks(10, 4), [0, 3, 6, 9]);
        assert_eq!(linspace_ranks(23, 7), [0, 3, 7, 11, 14, 18, 22]);
        assert_eq!(linspace_ranks(5, 1), [0]);
    }

    #[test]
    fn pairwise() {
        assert_eq!(pairwise_sum(&[1e16, 1.0, 1.0]), 1e16);
        let a: Vec<f64> = (0..300).map(|i| 0.1 * i as f64).collect();
        assert!((pairwise_sum(&a) - 4485.0).abs() < 1e-9);
    }
}
