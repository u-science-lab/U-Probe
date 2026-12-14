//! Properties of the sequence operations and kernels on generated sequences (a small seeded
//! generator; no golden data).

use upl_seq::{
    base_fraction, gc, max_homopolymer, max_window_count, rna_dna_dg37, self_match, spread, tm,
    Bases, Conditions, Pattern, Positions, Seq, TmMethod,
};

/// xorshift64*: enough for test data, and the same on every platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    /// A number in `low ..= high`.
    fn range(&mut self, low: i64, high: i64) -> i64 {
        low + (self.next() % (high - low + 1) as u64) as i64
    }

    fn seq(&mut self, alphabet: &[u8], min: i64, max: i64) -> Seq {
        let length = self.range(min, max);
        let bytes: Vec<u8> = (0..length)
            .map(|_| alphabet[self.range(0, alphabet.len() as i64 - 1) as usize])
            .collect();
        Seq::from_bytes(&bytes).unwrap()
    }
}

const CASES: usize = 3000;
const IUPAC: &[u8] = b"ACGTACGTACGTRYSWKMBDHVN";
const DNA: &[u8] = b"ACGT";

#[test]
fn reverse_complement_identities() {
    let mut rng = Rng(0x5EED_0001);
    for _ in 0..CASES {
        let s = rng.seq(IUPAC, 0, 150);
        let t = rng.seq(IUPAC, 0, 40);
        assert_eq!(s.rc().rc(), s);
        assert_eq!(s.reverse().reverse(), s);
        assert_eq!(s.rc().len(), s.len());
        assert_eq!(s.rc().reverse(), s.reverse().rc());
        // rc(a + b) = rc(b) + rc(a)
        assert_eq!(s.concat(&t).rc(), t.rc().concat(&s.rc()));
        assert_eq!(s.concat(&t).reverse(), t.reverse().concat(&s.reverse()));
        assert_eq!(s.is_definite(), s.rc().is_definite());
    }
}

#[test]
fn slice_and_concat_identities() {
    let mut rng = Rng(0x5EED_0002);
    for _ in 0..CASES {
        let s = rng.seq(IUPAC, 1, 150);
        let n = s.len() as i64;
        assert_eq!(s.slice(1, n).unwrap(), s);
        assert_eq!(s.slice(1, -1).unwrap(), s);
        assert_eq!(s.slice(-n, -1).unwrap(), s);
        assert!(s.slice(1, n + 1).is_err() && s.slice(-n - 1, 1).is_err());
        assert!(s.slice(0, 1).is_err() && s.slice(1, 0).is_err());

        let a = rng.range(1, n);
        let b = rng.range(a, n);
        let part = s.slice(a, b).unwrap();
        assert_eq!(part.len() as i64, b - a + 1);
        // A position and its negative form name the same base.
        assert_eq!(s.slice(a - n - 1, b - n - 1).unwrap(), part);
        assert_eq!(s.slice(a, b - n - 1).unwrap(), part);
        assert_eq!(part.as_bytes(), &s.as_bytes()[a as usize - 1..b as usize]);
        // Cutting at k and joining gives the sequence back.
        if n >= 2 {
            let k = rng.range(1, n - 1);
            let joined = s.slice(1, k).unwrap().concat(&s.slice(k + 1, n).unwrap());
            assert_eq!(joined, s);
        }
        // A slice of the reverse complement is the reverse complement of the mirrored slice.
        assert_eq!(s.rc().slice(a, b).unwrap(), s.slice(-b, -a).unwrap().rc());
        if a < b {
            assert!(s.slice(b, a).is_err());
        }

        let t = rng.seq(IUPAC, 0, 40);
        let joined = s.concat(&t);
        assert_eq!(joined.len(), s.len() + t.len());
        assert_eq!(joined.slice(1, n).unwrap(), s);
        if !t.is_empty() {
            assert_eq!(joined.slice(-(t.len() as i64), -1).unwrap(), t);
        }
        assert_eq!(s.concat(&Seq::default()), s);
        assert_eq!(joined.as_str().parse::<Seq>().unwrap(), joined);
    }
}

#[test]
fn composition_bounds() {
    let mut rng = Rng(0x5EED_0003);
    let gc_bases = Bases::parse("GC").unwrap();
    let sets = ["A", "C", "G", "T", "GC", "AT", "ACGT", "AGT"].map(|b| Bases::parse(b).unwrap());
    for _ in 0..CASES {
        let s = rng.seq(IUPAC, 1, 150);
        let bytes = s.as_bytes();
        let n = bytes.len();
        let value = gc(bytes);
        assert!((0.0..=1.0).contains(&value), "{s}: {value}");
        assert_eq!(value, base_fraction(bytes, gc_bases, None));
        assert_eq!(value, gc(s.rc().as_bytes()));
        assert_eq!(value, gc(s.reverse().as_bytes()));

        let bases = sets[rng.range(0, sets.len() as i64 - 1) as usize];
        let window = rng.range(1, 20) as usize;
        let limit = n as i64 + 3;
        let (a, b) = (rng.range(1, limit), rng.range(1, limit));
        let positions = Positions::new(a.min(b), a.max(b));
        assert!(positions.is_some());
        for positions in [None, positions] {
            let fraction = base_fraction(bytes, bases, positions);
            assert!(fraction.is_nan() || (0.0..=1.0).contains(&fraction));
            let run = max_homopolymer(bytes, bases, positions);
            let count = max_window_count(bytes, bases, window, positions);
            assert!(run <= n && count <= window.min(n));
            // A run of r bases of the set lies in some window of r bases.
            assert!(max_window_count(bytes, bases, run.max(1), positions) >= run);
            // Positions inside the sequence select the slice.
            if let Some(p) = positions.filter(|p| p.end() <= n as i64) {
                let part = s.slice(p.start(), p.end()).unwrap();
                assert_eq!(run, max_homopolymer(part.as_bytes(), bases, None));
                assert_eq!(
                    count,
                    max_window_count(part.as_bytes(), bases, window, None)
                );
            }
        }
        // All four bases: the fraction of definite bases; one window as long as the sequence
        // counts them.
        let definite = bytes.iter().filter(|b| DNA.contains(b)).count();
        assert_eq!(max_window_count(bytes, Bases::ALL, n, None), definite);
        // self_match counts the same pairs from either strand (definite bases: 0.7.0 has
        // no complement for an ambiguity code other than N).
        let d = rng.seq(DNA, 0, 80);
        assert_eq!(self_match(d.as_bytes()), self_match(d.rc().as_bytes()));
        assert_eq!(
            d.rc().as_bytes(),
            upl_seq::reverse_complement_0_7(d.as_bytes())
        );
    }
    assert!(gc(b"").is_nan());
}

#[test]
fn thermodynamics() {
    let mut rng = Rng(0x5EED_0004);
    let conditions = Conditions {
        sodium_mm: 390.0,
        magnesium_mm: 0.0,
        dntp_mm: 0.0,
        probe_nm: 25.0,
        formamide_pct: 30.0,
    };
    for _ in 0..CASES {
        let s = rng.seq(DNA, 2, 120);
        let bytes = s.as_bytes();
        let lower = s.as_str().to_ascii_lowercase();
        let saltier = Conditions {
            sodium_mm: 1000.0,
            ..conditions
        };
        let no_formamide = Conditions {
            formamide_pct: 0.0,
            ..conditions
        };
        for method in TmMethod::ALL {
            let value = tm(bytes, method, &conditions).unwrap();
            assert!(value.is_finite(), "{s} {method:?}");
            // Case does not matter; more salt and less formamide raise Tm.
            assert_eq!(tm(lower.as_bytes(), method, &conditions).unwrap(), value);
            assert!(
                tm(bytes, method, &saltier).unwrap() > value,
                "{s} {method:?}"
            );
            let without = tm(bytes, method, &no_formamide).unwrap();
            if method == TmMethod::MerfishDesign {
                assert_eq!(without, value);
            } else {
                assert!(without > value, "{s} {method:?}");
            }
        }
        let dg = rna_dna_dg37(bytes);
        assert!(dg.is_finite() && dg < 0.2);
        assert_eq!(rna_dna_dg37(lower.as_bytes()), dg);

        let values: Vec<f64> = (0..rng.range(2, 5))
            .map(|_| rng.range(-500, 900) as f64 / 8.0)
            .collect();
        let d = spread(&values);
        assert!(d >= 0.0);
        let mut reversed = values.clone();
        reversed.reverse();
        assert_eq!(spread(&reversed), d);
    }
}

#[test]
fn base_patterns() {
    let mut rng = Rng(0x5EED_0005);
    let definite = Pattern::parse("^N{1,}$").unwrap();
    let any = Pattern::parse("N").unwrap();
    for _ in 0..CASES {
        let s = rng.seq(IUPAC, 1, 80);
        assert_eq!(definite.occurs_in(s.as_bytes()), s.is_definite());
        assert_eq!(
            any.occurs_in(s.as_bytes()),
            s.as_bytes().iter().any(|b| DNA.contains(b))
        );

        // A definite sequence occurs in itself, at both anchors, and inside a longer one.
        let d = rng.seq(DNA, 1, 30);
        let literal = Pattern::parse(d.as_str()).unwrap();
        let anchored = Pattern::parse(&format!("^{d}$")).unwrap();
        let (left, right) = (rng.seq(IUPAC, 0, 10), rng.seq(IUPAC, 0, 10));
        let around = left.concat(&d).concat(&right);
        assert!(literal.occurs_in(d.as_bytes()) && anchored.occurs_in(d.as_bytes()));
        assert!(literal.occurs_in(around.as_bytes()));
        assert_eq!(
            anchored.occurs_in(around.as_bytes()),
            left.is_empty() && right.is_empty()
        );
        // A run of n of one base: `B{n}` holds exactly when max_homopolymer reaches n.
        let n = rng.range(2, 5) as usize;
        let base = DNA[rng.range(0, 3) as usize] as char;
        let run = Pattern::parse(&format!("{base}{{{n}}}")).unwrap();
        let longest = max_homopolymer(s.as_bytes(), Bases::parse(&base.to_string()).unwrap(), None);
        assert_eq!(run.occurs_in(s.as_bytes()), longest >= n, "{s} {base}{n}");
        // A pattern and its one-branch group are the same.
        let grouped = Pattern::parse(&format!("({d}){{1}}")).unwrap();
        assert_eq!(
            grouped.occurs_in(around.as_bytes()),
            literal.occurs_in(around.as_bytes())
        );
    }
}
