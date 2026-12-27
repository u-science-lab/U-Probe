//! LNA nucleotides in one strand of a DNA/DNA duplex (`thermo.md` 18): the tables of
//! Owczarzy et al. 2011 as increments on the DNA stacks of the model, and the masks that say
//! which nucleotides of a duplex are LNA.
//!
//! A mask is optional everywhere. Without one (and with a mask that marks nothing) every
//! result is the DNA result, bit for bit.

use crate::energy::Alignment;
use crate::model::{ix4, P};
use crate::params::db;
use crate::{ThermoError, GAP, T37};

/// The Watson-Crick doublets with LNA in one strand (Owczarzy 2011 Tables 1 and 2).
pub const LNA_NN_SET: &str = "lna_dna_nn_owczarzy2011";
/// The doublets next to an LNA.DNA mismatch inside three consecutive LNAs (Table 3).
pub const LNA_MISMATCH_SET: &str = "lna_dna_mismatch_owczarzy2011";
/// The DNA set the increments are defined on.
const BASE: &str = "dna_nn_santalucia1998";

/// Which nucleotides of an [`Alignment`] are LNA, column by column (`false` in a gap).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct LnaColumns {
    pub top: Vec<bool>,
    pub bottom: Vec<bool>,
}

impl LnaColumns {
    /// The masks of two strands, each in the order of its row (`top` 5'->3', `bottom` 3'->5'),
    /// spread over the columns of `aln` that hold a nucleotide of that row.
    pub fn along(
        aln: &Alignment,
        top: &[bool],
        bottom: &[bool],
    ) -> Result<LnaColumns, ThermoError> {
        let spread = |row: &[u8], mask: &[bool], name: &str| -> Result<Vec<bool>, ThermoError> {
            let n = row.iter().filter(|&&c| c != GAP).count();
            if n != mask.len() {
                return Err(ThermoError::LnaMask(format!(
                    "the {name} row has {n} nucleotides and its mask {}",
                    mask.len()
                )));
            }
            let mut next = mask.iter();
            Ok(row
                .iter()
                .map(|&c| c != GAP && *next.next().expect("counted above"))
                .collect())
        };
        Ok(LnaColumns {
            top: spread(&aln.top, top, "top")?,
            bottom: spread(&aln.bottom, bottom, "bottom")?,
        })
    }

    /// For [`Alignment::antiparallel`]`(target, probe)`: both masks 5'->3' like the strands.
    pub fn antiparallel(target: &[bool], probe: &[bool]) -> LnaColumns {
        LnaColumns {
            top: target.to_vec(),
            bottom: probe.iter().rev().copied().collect(),
        }
    }

    /// For [`Alignment::perfect`]`(probe)`: the probe carries the LNAs of `probe` (5'->3'), its
    /// complement none.
    pub fn perfect(probe: &[bool]) -> LnaColumns {
        LnaColumns::antiparallel(&vec![false; probe.len()], probe)
    }

    /// True when some nucleotide is LNA.
    pub fn any(&self) -> bool {
        self.top.iter().chain(&self.bottom).any(|&l| l)
    }

    /// The masks fit the alignment: one entry per column, none in a gap.
    pub(crate) fn check(&self, aln: &Alignment) -> Result<(), ThermoError> {
        let n = aln.top.len();
        if self.top.len() != n || self.bottom.len() != n {
            return Err(ThermoError::LnaMask(format!(
                "the alignment has {n} columns and the masks {} and {}",
                self.top.len(),
                self.bottom.len()
            )));
        }
        for i in 0..n {
            if (self.top[i] && aln.top[i] == GAP) || (self.bottom[i] && aln.bottom[i] == GAP) {
                return Err(ThermoError::LnaMask(format!("column {i}: an LNA in a gap")));
            }
        }
        Ok(())
    }

    /// The same LNAs on both strands of a symmetric duplex.
    pub(crate) fn symmetric(&self) -> bool {
        self.top.iter().eq(self.bottom.iter().rev())
    }
}

/// A strand written as in Owczarzy 2011, `+` before each LNA nucleotide (`"TA+C+AGG"`): its
/// letters and its mask, both 5'->3'.
pub fn parse_lna(text: &str) -> Result<(Vec<u8>, Vec<bool>), ThermoError> {
    let (mut seq, mut mask) = (Vec::new(), Vec::new());
    let mut plus = false;
    for c in text.bytes() {
        if c == b'+' {
            if plus {
                return Err(ThermoError::LnaMask("'+' before '+'".to_string()));
            }
            plus = true;
            continue;
        }
        if crate::base(c)? == GAP {
            return Err(ThermoError::BadBase('-'));
        }
        seq.push(c);
        mask.push(plus);
        plus = false;
    }
    if plus {
        return Err(ThermoError::LnaMask("'+' before no nucleotide".to_string()));
    }
    Ok((seq, mask))
}

/// The slot of a doublet of the LNA strand, 5'-x y-3': `first` and `second` say which of the
/// two is LNA.
#[inline]
pub(crate) fn slot(first: bool, second: bool, x: u8, y: u8) -> usize {
    ((first as usize) << 5) | ((second as usize) << 4) | ((x as usize) << 2) | y as usize
}

/// The LNA tables of a model.
pub(crate) struct LnaTables {
    /// A Watson-Crick doublet with LNA in one strand, by [`slot`]: the DNA stack of the
    /// model plus the increment.
    pub stack: Vec<Option<P>>,
    /// A doublet next to an LNA.DNA mismatch inside three consecutive LNAs, by
    /// `ix4(x, y, x', y')` with the LNA strand on top: the matched DNA stack of the LNA
    /// strand's two bases, of the model, plus the increment.
    pub mismatch: Vec<Option<P>>,
    /// The increments alone, by the same indices (`dg` is ddH - 310.15 ddS).
    pub stack_increment: Vec<Option<P>>,
    pub mismatch_increment: Vec<Option<P>>,
}

/// `+X+Y/X'Y'`, `+XY/X'Y'`, `X+Y/X'Y'`: the four base codes and the two LNA marks.
pub(crate) fn parse_key(key: &str) -> ([u8; 4], [bool; 2]) {
    let (top, bottom) = key.split_once('/').expect("a doublet key");
    let (seq, mask) = parse_lna(top).expect("a doublet key");
    let b: Vec<u8> = bottom
        .bytes()
        .map(|c| crate::base(c).expect("a doublet key"))
        .collect();
    assert!(seq.len() == 2 && b.len() == 2, "a doublet key: {key}");
    let c = |x: u8| crate::base(x).expect("a doublet key");
    ([c(seq[0]), c(seq[1]), b[0], b[1]], [mask[0], mask[1]])
}

/// The printed dH (kcal/mol) and dS (cal/(mol K)) of the SantaLucia 1998 stack 5'-x y-3'
/// with its complement.
pub(crate) fn base_stack(x: u8, y: u8) -> (f64, f64) {
    let l = |c: u8| b"ACGT"[c as usize] as char;
    let key = format!("{}{}/{}{}", l(x), l(y), l(3 - x), l(3 - y));
    let rotated = format!("{}{}/{}{}", l(3 - y), l(3 - x), l(y), l(x));
    let v = db()
        .value(BASE, &key)
        .or_else(|| db().value(BASE, &rotated))
        .unwrap_or_else(|| panic!("{BASE} has no stack {key}"));
    (v.dh().expect("dH"), v.get("dS").expect("dS"))
}

impl LnaTables {
    /// `dna`: the DNA/DNA stacks of the model (`Model::dna`).
    pub fn new(dna: &[Option<P>]) -> LnaTables {
        let d = db();
        // An increment as the model holds a parameter: dH, and the free energy at 37 C that
        // dH and dS give. The sets are used as dH and dS (their files say why).
        let p = |set: &'static str, key: &'static str, ddh: f64, dds: f64| P {
            dh: ddh,
            dg: ddh - T37 * dds * 1e-3,
            set,
            key,
        };
        let on = |inc: &P, x: u8, y: u8| {
            let s = dna[ix4(x, y, 3 - x, 3 - y)].expect("every Watson-Crick stack is tabulated");
            P {
                dh: s.dh + inc.dh,
                dg: s.dg + inc.dg,
                ..*inc
            }
        };
        let mut t = LnaTables {
            stack: vec![None; 64],
            mismatch: vec![None; 256],
            stack_increment: vec![None; 64],
            mismatch_increment: vec![None; 256],
        };
        let nn = d.set(LNA_NN_SET).expect("the LNA set is embedded");
        let nn_id: &'static str = &nn.id;
        for v in &nn.values {
            let ([x, y, c, e], [first, second]) = parse_key(&v.key);
            assert!(c == 3 - x && e == 3 - y, "{}: not Watson-Crick", v.key);
            let need = |f: &str| {
                v.get(f)
                    .unwrap_or_else(|| panic!("{nn_id}:{} has no {f}", v.key))
            };
            let inc = match v.kind.as_str() {
                // Two consecutive LNAs: the increments of Table 1.
                "lna_stack" => p(nn_id, &v.key, need("ddH"), need("ddS")),
                // An LNA next to a DNA nucleotide: only the full value is printed. The
                // increment is what is left over the SantaLucia 1998 stack.
                "lna_stack_isolated" => {
                    let (h, s) = base_stack(x, y);
                    p(nn_id, &v.key, need("dH") - h, need("dS") - s)
                }
                other => panic!("{nn_id}:{}: unknown type {other}", v.key),
            };
            let k = slot(first, second, x, y);
            assert!(t.stack[k].is_none(), "{nn_id}:{} twice", v.key);
            t.stack[k] = Some(on(&inc, x, y));
            t.stack_increment[k] = Some(inc);
        }
        let mm = d.set(LNA_MISMATCH_SET).expect("the LNA set is embedded");
        let mm_id: &'static str = &mm.id;
        for v in &mm.values {
            let ([x, y, c, e], lna) = parse_key(&v.key);
            assert!(lna == [true, true], "{mm_id}:{}", v.key);
            let need = |f: &str| {
                v.get(f)
                    .unwrap_or_else(|| panic!("{mm_id}:{} has no {f}", v.key))
            };
            let inc = p(mm_id, &v.key, need("ddH"), need("ddS"));
            let k = ix4(x, y, c, e);
            assert!(t.mismatch[k].is_none(), "{mm_id}:{} twice", v.key);
            t.mismatch[k] = Some(on(&inc, x, y));
            t.mismatch_increment[k] = Some(inc);
        }
        t
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DnaSet, Model, Spec};

    #[test]
    fn keys_and_masks() {
        assert_eq!(parse_key("+A+C/TG"), ([0, 1, 3, 2], [true, true]));
        assert_eq!(parse_key("+AC/TG"), ([0, 1, 3, 2], [true, false]));
        assert_eq!(parse_key("A+C/TG"), ([0, 1, 3, 2], [false, true]));
        let (s, m) = parse_lna("TA+C+AGG").unwrap();
        assert_eq!(s, b"TACAGG");
        assert_eq!(m, [false, false, true, true, false, false]);
        assert!(parse_lna("A++C").is_err() && parse_lna("AC+").is_err());
        assert_eq!(parse_lna("A+N"), Err(ThermoError::BadBase('N')));
        let aln = Alignment::parse("AC-GT", "TGAC-").unwrap();
        let c = LnaColumns::along(
            &aln,
            &[true, false, false, true],
            &[false, true, true, false],
        )
        .unwrap();
        assert_eq!(c.top, [true, false, false, false, true]);
        assert_eq!(c.bottom, [false, true, true, false, false]);
        assert!(c.check(&aln).is_ok() && c.any());
        assert!(LnaColumns::along(&aln, &[true], &[false; 4]).is_err());
        let p = LnaColumns::perfect(&[true, false, false]);
        assert_eq!(p.bottom, [false, false, true]);
        assert!(!p.symmetric() && !LnaColumns::perfect(&[false; 3]).any());
    }

    #[test]
    fn the_tables_are_complete() {
        let m = Model::new(Spec::dna());
        // 16 doublets of two LNAs, 16 of an LNA then a DNA nucleotide, 16 the other way.
        for (first, second) in [(true, true), (true, false), (false, true)] {
            for x in 0..4 {
                for y in 0..4 {
                    assert!(m.lna.stack[slot(first, second, x, y)].is_some());
                }
            }
        }
        assert_eq!(m.lna.stack.iter().filter(|p| p.is_some()).count(), 48);
        // Every single mismatch inside three LNAs: 4 x 4 neighbours on each side, 12 types.
        assert_eq!(m.lna.mismatch.iter().filter(|p| p.is_some()).count(), 96);
        for x in 0..4u8 {
            for y in (0..4u8).filter(|&y| y != 3 - x) {
                for n in 0..4u8 {
                    assert!(m.lna.mismatch[ix4(n, x, 3 - n, y)].is_some());
                    assert!(m.lna.mismatch[ix4(x, n, y, 3 - n)].is_some());
                }
            }
        }
    }

    #[test]
    fn table3_is_differential_plus_santalucia1998() {
        let set = db().set(LNA_MISMATCH_SET).unwrap();
        assert_eq!(set.values.len(), 96);
        for v in &set.values {
            let ([x, y, c, e], _) = parse_key(&v.key);
            let (h, s) = base_stack(x, y);
            assert!(
                (v.get("ddH").unwrap() + h - v.dh().unwrap()).abs() < 5e-4,
                "{}",
                v.key
            );
            assert!(
                (v.get("ddS").unwrap() + s - v.get("dS").unwrap()).abs() < 5e-4,
                "{}",
                v.key
            );
            // The column the file marks is the one that does not pair, and it is the type.
            let col = v.get("mismatch_column").unwrap() as usize;
            let pairs = [c == 3 - x, e == 3 - y];
            assert_eq!(pairs, [col != 1, col != 2], "{}", v.key);
            let l = |c: u8| b"ACGT"[c as usize] as char;
            let (top, bottom) = if col == 1 { (x, c) } else { (y, e) };
            assert_eq!(v.strings["mismatch"], format!("+{}.{}", l(top), l(bottom)));
        }
    }

    #[test]
    fn increments_do_not_depend_on_the_dna_set_at_37() {
        // The free energy at 37 C of an LNA doublet is the DNA value plus the increment, and
        // the two DNA sets print the same dG37: the LNA doublets agree too. With SantaLucia
        // 1998 the enthalpy is the printed Table 2 value.
        let a = Model::new(Spec::dna());
        let b = Model::new(Spec {
            dna: DnaSet::SantaLucia1998,
            ..Spec::dna()
        });
        let nn = db().set(LNA_NN_SET).unwrap();
        for v in &nn.values {
            let ([x, y, ..], [f, s]) = parse_key(&v.key);
            let k = slot(f, s, x, y);
            let (pa, pb) = (a.lna.stack[k].unwrap(), b.lna.stack[k].unwrap());
            assert!((pa.dg - pb.dg).abs() < 1e-9, "{}", v.key);
            assert!((pb.dh - v.dh().unwrap()).abs() < 5e-4, "{}", v.key);
            assert_eq!(pb.key, v.key);
        }
    }

    #[test]
    fn two_consecutive_lnas_always_stabilise() {
        // The text under Table 1: ddG37 is negative for all 16 doublets. The isolated
        // doublets are not all stabilising on their own (reported, not asserted).
        let m = Model::new(Spec::dna());
        let mut positive = vec![];
        for (k, p) in m.lna.stack_increment.iter().enumerate() {
            let Some(p) = p else { continue };
            if k >> 4 == 3 {
                assert!(p.dg < 0.0, "{}", p.key);
            } else if p.dg > 0.0 {
                positive.push(format!("{} {:+.2}", p.key, p.dg));
            }
        }
        eprintln!(
            "isolated LNA doublets with a positive increment at 37 C: {}",
            positive.join(", ")
        );
    }
}
