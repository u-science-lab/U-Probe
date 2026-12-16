//! The energy model at one temperature, and the energy of each kind of loop
//! (`native-fold.md` 2 and 3).

use crate::params as p;
use crate::INF;

/// The pair index of bases `a`, `b` (0..=3) in the order of [`crate::PAIRS`], or -1.
const PAIR: [[i8; 4]; 4] = [
    // A: AU
    [-1, -1, -1, 4],
    // C: CG
    [-1, -1, 0, -1],
    // G: GC, GU
    [-1, 1, -1, 2],
    // U: UA, UG
    [5, -1, 3, -1],
];

/// The pair index of bases `a`, `b`, if they pair.
#[inline]
pub(crate) fn pair(a: u8, b: u8) -> Option<usize> {
    let t = PAIR[a as usize][b as usize];
    (t >= 0).then_some(t as usize)
}

/// Pairs GU, UG, AU, UA take the terminal AU/GU penalty.
#[inline]
fn is_au(t: usize) -> bool {
    t >= 2
}

/// `dH - (dH - dG37) * T / 310.15 K`, truncated toward zero: the free energy at temperature
/// `T` from the free energy at 37 C and the enthalpy (`native-fold.md` 3).
fn rescale(dg: i32, dh: i32, factor: f64) -> i32 {
    (dh as f64 - (dh - dg) as f64 * factor) as i32
}

fn table<const N: usize>(dg: &[i16; N], dh: &[i16; N], factor: f64) -> Box<[i32; N]> {
    let mut out = Box::new([0; N]);
    for (o, (g, h)) in out.iter_mut().zip(dg.iter().zip(dh)) {
        *o = rescale(*g as i32, *h as i32, factor);
    }
    out
}

/// Clamped to at most 0: dangles and exterior / multibranch mismatches never destabilise.
fn at_most_zero<const N: usize>(mut t: Box<[i32; N]>) -> Box<[i32; N]> {
    for v in t.iter_mut() {
        *v = (*v).min(0);
    }
    t
}

fn sizes(dg: &[i32; 31], dh: &[i32; 31], factor: f64) -> [i32; 31] {
    let mut out = [INF; 31];
    for n in 0..31 {
        if dg[n] != INF {
            out[n] = rescale(dg[n], dh[n], factor);
        }
    }
    out
}

/// The parameters rescaled to one temperature.
pub struct Model {
    temperature_c: f64,
    stack: Box<[i32; 36]>,
    mm_hairpin: Box<[i32; 96]>,
    mm_interior: Box<[i32; 96]>,
    mm_1n: Box<[i32; 96]>,
    mm_23: Box<[i32; 96]>,
    mm_exterior: Box<[i32; 96]>,
    dangle5: Box<[i32; 24]>,
    dangle3: Box<[i32; 24]>,
    int11: Box<[i32; 576]>,
    int21: Box<[i32; 2304]>,
    int22: Box<[i32; 9216]>,
    hairpin: [i32; 31],
    bulge: [i32; 31],
    interior: [i32; 31],
    /// Special hairpins: the bases of the loop with its closing pair (0..=3), and the energy.
    special: Vec<(Vec<u8>, i32)>,
    terminal_au: i32,
    ninio: i32,
    max_ninio: i32,
    pub(crate) ml_closing: i32,
    pub(crate) ml_intern: i32,
    /// Extrapolation of loops longer than 30: `lxc * ln(n / 30)`.
    lxc: f64,
}

/// `1.75 RT` at 37 C in 0.01 kcal/mol (R = 1.98717 cal/mol/K): the Jacobson-Stockmayer
/// coefficient of loops longer than the tables.
const LXC37: f64 = 107.856;

/// The largest asymmetry penalty of an interior loop, at any temperature.
const MAX_NINIO: i32 = 300;

impl Model {
    /// The model at `temperature_c` degrees Celsius.
    pub fn new(temperature_c: f64) -> Model {
        const K0: f64 = 273.15;
        let f = (temperature_c + K0) / (37.0 + K0);
        let scalar = |(g, h): (i32, i32)| rescale(g, h, f);
        let mut special = Vec::new();
        for list in [p::TRILOOP, p::TETRALOOP, p::HEXALOOP] {
            for (seq, g, h) in list {
                special.push((crate::encode(seq), rescale(*g, *h, f)));
            }
        }
        Model {
            temperature_c,
            stack: table(&p::STACK_DG, &p::STACK_DH, f),
            mm_hairpin: table(&p::MM_HAIRPIN_DG, &p::MM_HAIRPIN_DH, f),
            mm_interior: table(&p::MM_INTERIOR_DG, &p::MM_INTERIOR_DH, f),
            mm_1n: table(&p::MM_1N_DG, &p::MM_1N_DH, f),
            mm_23: table(&p::MM_23_DG, &p::MM_23_DH, f),
            mm_exterior: at_most_zero(table(&p::MM_EXTERIOR_DG, &p::MM_EXTERIOR_DH, f)),
            dangle5: at_most_zero(table(&p::DANGLE5_DG, &p::DANGLE5_DH, f)),
            dangle3: at_most_zero(table(&p::DANGLE3_DG, &p::DANGLE3_DH, f)),
            int11: table(&p::INT11_DG, &p::INT11_DH, f),
            int21: table(&p::INT21_DG, &p::INT21_DH, f),
            int22: table(&p::INT22_DG, &p::INT22_DH, f),
            hairpin: sizes(&p::HAIRPIN_DG, &p::HAIRPIN_DH, f),
            bulge: sizes(&p::BULGE_DG, &p::BULGE_DH, f),
            interior: sizes(&p::INTERIOR_DG, &p::INTERIOR_DH, f),
            special,
            terminal_au: scalar(p::TERMINAL_AU),
            ninio: scalar(p::NINIO),
            max_ninio: MAX_NINIO,
            ml_closing: scalar(p::ML_CLOSING),
            ml_intern: scalar(p::ML_INTERN),
            lxc: LXC37 * f,
        }
    }

    pub fn temperature_c(&self) -> f64 {
        self.temperature_c
    }

    #[inline]
    fn au(&self, t: usize) -> i32 {
        if is_au(t) {
            self.terminal_au
        } else {
            0
        }
    }

    /// The initiation of a loop of `u` unpaired bases from `table`, extrapolated past 30.
    #[inline]
    fn initiation(&self, table: &[i32; 31], u: usize) -> i32 {
        if u <= 30 {
            table[u]
        } else {
            table[30] + (self.lxc * (u as f64 / 30.0).ln()) as i32
        }
    }

    /// A hairpin loop closed by `(i, j)`, of type `t`.
    pub(crate) fn hairpin(&self, s: &[u8], i: usize, j: usize, t: usize) -> i32 {
        let u = j - i - 1;
        if u == 3 || u == 4 || u == 6 {
            let loop_ = &s[i..=j];
            if let Some((_, e)) = self.special.iter().find(|(seq, _)| seq[..] == *loop_) {
                return *e;
            }
        }
        let e = self.initiation(&self.hairpin, u);
        if u == 3 {
            return e + self.au(t);
        }
        e + self.mm_hairpin[t * 16 + s[i + 1] as usize * 4 + s[j - 1] as usize]
    }

    /// An interior loop (stack, bulge or interior loop) closed by `(i, j)` of type `t` with
    /// the inner pair `(k, l)` of type `t2` (as `k`, `l`).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn interior(
        &self,
        s: &[u8],
        i: usize,
        j: usize,
        k: usize,
        l: usize,
        t: usize,
        t2: usize,
    ) -> i32 {
        let u1 = k - i - 1;
        let u2 = j - l - 1;
        if u1 == 0 && u2 == 0 {
            return self.stack[t * 6 + t2];
        }
        if u1 == 0 || u2 == 0 {
            let u = u1 + u2;
            let e = self.initiation(&self.bulge, u);
            return if u == 1 {
                e + self.stack[t * 6 + t2]
            } else {
                e + self.au(t) + self.au(t2)
            };
        }
        let b = |x: usize| s[x] as usize;
        match (u1, u2) {
            (1, 1) => return self.int11[(t * 6 + t2) * 16 + b(i + 1) * 4 + b(j - 1)],
            (1, 2) => {
                return self.int21[(t * 6 + t2) * 64 + b(i + 1) * 16 + b(j - 1) * 4 + b(j - 2)]
            }
            (2, 1) => {
                // Seen from the inner pair: (l, k) closes, (j, i) is inside.
                let q = pair(s[l], s[k]).expect("a pair");
                let o = pair(s[j], s[i]).expect("a pair");
                return self.int21[(q * 6 + o) * 64 + b(l + 1) * 16 + b(k - 1) * 4 + b(k - 2)];
            }
            (2, 2) => {
                return self.int22
                    [(t * 6 + t2) * 256 + b(i + 1) * 64 + b(j - 1) * 16 + b(i + 2) * 4 + b(j - 2)]
            }
            _ => {}
        }
        let e = self.initiation(&self.interior, u1 + u2)
            + (u1.abs_diff(u2) as i32 * self.ninio).min(self.max_ninio);
        let mm = if u1 == 1 || u2 == 1 {
            &self.mm_1n
        } else if (u1 == 2 && u2 == 3) || (u1 == 3 && u2 == 2) {
            &self.mm_23
        } else {
            &self.mm_interior
        };
        let q = pair(s[l], s[k]).expect("a pair");
        e + mm[t * 16 + b(i + 1) * 4 + b(j - 1)] + mm[q * 16 + b(l + 1) * 4 + b(k - 1)]
    }

    /// A helix `(i, j)` of type `t` in the exterior loop: its AU/GU penalty and its mismatch
    /// or dangles with the neighbours that exist (`n`: length of the sequence).
    pub(crate) fn exterior_stem(&self, s: &[u8], i: usize, j: usize, n: usize) -> i32 {
        let t = pair(s[i], s[j]).expect("a pair");
        let r = pair(s[j], s[i]).expect("a pair");
        let mut e = self.au(t);
        match (i > 0, j + 1 < n) {
            (true, true) => {
                e += self.mm_exterior[r * 16 + s[j + 1] as usize * 4 + s[i - 1] as usize]
            }
            (true, false) => e += self.dangle5[r * 4 + s[i - 1] as usize],
            (false, true) => e += self.dangle3[r * 4 + s[j + 1] as usize],
            (false, false) => {}
        }
        e
    }

    /// A helix `(i, j)` that is a branch of a multibranch loop (both neighbours exist).
    pub(crate) fn ml_stem(&self, s: &[u8], i: usize, j: usize) -> i32 {
        let t = pair(s[i], s[j]).expect("a pair");
        let r = pair(s[j], s[i]).expect("a pair");
        self.ml_intern
            + self.au(t)
            + self.mm_exterior[r * 16 + s[j + 1] as usize * 4 + s[i - 1] as usize]
    }

    /// The closing pair `(i, j)` of type `t` of a multibranch loop: initiation, its branch
    /// term, AU/GU penalty and mismatch inside the loop.
    pub(crate) fn ml_closing(&self, s: &[u8], i: usize, j: usize, t: usize) -> i32 {
        self.ml_closing
            + self.ml_intern
            + self.au(t)
            + self.mm_exterior[t * 16 + s[i + 1] as usize * 4 + s[j - 1] as usize]
    }

    /// The energy of `structure` (dot-bracket) on `seq`, loop by loop as `RNAeval -d2`
    /// computes it; an error for unbalanced brackets, a pair that is not canonical or GU, or
    /// a hairpin of fewer than 3 bases.
    pub fn eval(&self, seq: &[u8], structure: &[u8]) -> Result<i32, String> {
        let s = crate::encode(seq);
        let n = s.len();
        if structure.len() != n {
            return Err("structure and sequence differ in length".into());
        }
        let mut partner = vec![usize::MAX; n];
        let mut open = Vec::new();
        for (x, c) in structure.iter().enumerate() {
            match c {
                b'(' => open.push(x),
                b')' => {
                    let i = open.pop().ok_or("unbalanced brackets")?;
                    if pair(s[i], s[x]).is_none() {
                        return Err(format!("bases {} and {} cannot pair", i + 1, x + 1));
                    }
                    if x - i - 1 < 3 {
                        return Err(format!("hairpin of fewer than 3 at {}", i + 1));
                    }
                    partner[i] = x;
                    partner[x] = i;
                }
                b'.' => {}
                _ => return Err(format!("unexpected byte {:?} in the structure", *c as char)),
            }
        }
        if !open.is_empty() {
            return Err("unbalanced brackets".into());
        }
        let branches = |from: usize, to: usize| {
            let mut out = Vec::new();
            let mut x = from;
            while x < to {
                if partner[x] != usize::MAX && partner[x] > x {
                    out.push((x, partner[x]));
                    x = partner[x] + 1;
                } else {
                    x += 1;
                }
            }
            out
        };
        let mut total: i32 = branches(0, n)
            .iter()
            .map(|&(i, j)| self.exterior_stem(&s, i, j, n))
            .sum();
        for i in 0..n {
            let j = partner[i];
            if j == usize::MAX || j < i {
                continue;
            }
            let t = pair(s[i], s[j]).expect("checked");
            let inside = branches(i + 1, j);
            total += match inside.len() {
                0 => self.hairpin(&s, i, j, t),
                1 => {
                    let (k, l) = inside[0];
                    self.interior(&s, i, j, k, l, t, pair(s[k], s[l]).expect("checked"))
                }
                _ => {
                    self.ml_closing(&s, i, j, t)
                        + inside
                            .iter()
                            .map(|&(k, l)| self.ml_stem(&s, k, l))
                            .sum::<i32>()
                }
            };
        }
        Ok(total)
    }
}
