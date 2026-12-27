//! The choice of parameter sets ([`Spec`]), the tables built from them ([`Model`]) and a model
//! at given conditions ([`Engine`]).

use std::collections::HashMap;

use crate::conditions::Conditions;
use crate::params::{db, Value};
use crate::{ThermoError, R, T37};

/// The target strand of a duplex (the probe is always DNA).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Target {
    /// DNA/DNA: DNA FISH, probe-probe dimers, DNA hairpins.
    Dna,
    /// RNA/DNA hybrid: RNA FISH.
    Rna,
}

/// DNA/DNA Watson-Crick set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DnaSet {
    /// SantaLucia 1998 unified parameters: one initiation term per helix end, by the terminal
    /// pair (`init_GC`, `init_AT`).
    SantaLucia1998,
    /// SantaLucia & Hicks 2004: one initiation term plus a terminal AT penalty per A-T end.
    SantaLuciaHicks2004,
}

/// RNA/DNA Watson-Crick set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HybridSet {
    /// Sugimoto et al. 1995, 1 M NaCl, one initiation term.
    Sugimoto1995,
    /// Banerjee et al. 2020 with the 2021 correction, 100 mM NaCl; initiation by terminal pairs.
    Banerjee2020,
    /// Banerjee et al. 2020 Supplementary Table S3: the 1995 data refitted, 1 M NaCl.
    Banerjee2020OneMolar,
}

/// RNA/DNA single mismatches.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum HybridMismatches {
    /// Watkins et al. 2011 for rA.dA, rC.dC, rG.dG and rU.dT; the DNA/DNA value of the same
    /// mismatch for the other eight types (flagged).
    Watkins2011,
    /// The DNA/DNA value for every mismatch (flagged).
    DnaStandIn,
}

/// Single-nucleotide bulges (DNA/DNA).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Bulge1 {
    /// Tanaka et al. 2004 for its 40 measured contexts, the SantaLucia & Hicks 2004 rule for the
    /// other 24.
    Tanaka2004,
    /// SantaLucia & Hicks 2004 Eq. 13 everywhere: bulge of 1 + intervening stack + closing AT.
    LoopRule,
}

/// Salt correction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SaltModel {
    /// Owczarzy for DNA duplexes in Mg buffers, SantaLucia otherwise.
    Auto,
    /// SantaLucia 1998 Eq. 8 / SantaLucia & Hicks 2004 Eq. 5: dS += 0.368 ln[Na+] per
    /// nearest-neighbour stack; Mg2+ is ignored (flagged when present).
    SantaLucia1998,
    /// Owczarzy et al. 2004 Eq. 22 (monovalent) and 2008 Eq. 16 (Mg2+, with the regime rule
    /// and free Mg2+ after dNTP chelation), turned into an entropy term dS += dH d(1/Tm).
    Owczarzy,
}

/// Formamide term: dG(FA) = dG + m [FA %], always flagged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum FormamideModel {
    /// m = 0.173 kcal/mol per % (model M3; fitted with the paper's microarray NN energies).
    YilmazM3,
    /// m = 0.522 kcal/mol per % (model M1; fitted with in-solution SantaLucia 1998 energies).
    YilmazM1,
    /// Experimental solution Tm-shift fit for 20–22 nt (section 14.4).
    /// Overestimates the measured change in dG37.
    SolutionTm,
}

impl FormamideModel {
    fn parameter(self) -> (&'static str, &'static str) {
        match self {
            Self::YilmazM3 => ("formamide_yilmaz2012", "m"),
            Self::YilmazM1 => ("formamide_yilmaz2012", "m_M1"),
            Self::SolutionTm => ("formamide_solution_tm", "m"),
        }
    }
}

/// A choice of parameter sets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Spec {
    pub target: Target,
    pub dna: DnaSet,
    pub hybrid: HybridSet,
    pub hybrid_mismatches: HybridMismatches,
    pub bulge1: Bulge1,
    pub salt: SaltModel,
    pub formamide: FormamideModel,
    /// The most unpaired bases (both strands together) of a bulge or internal loop that the
    /// duplex and hairpin searches consider.
    pub max_loop: usize,
}

impl Spec {
    /// DNA/DNA: SantaLucia & Hicks 2004, Tanaka bulges, buffer-dependent salt, Yilmaz M3 formamide.
    pub fn dna() -> Spec {
        Spec {
            target: Target::Dna,
            dna: DnaSet::SantaLuciaHicks2004,
            hybrid: HybridSet::Sugimoto1995,
            hybrid_mismatches: HybridMismatches::Watkins2011,
            bulge1: Bulge1::Tanaka2004,
            salt: SaltModel::Auto,
            formamide: FormamideModel::YilmazM3,
            max_loop: 30,
        }
    }

    /// RNA/DNA: Banerjee 2020 Supplementary Table S3 (1 M NaCl) with Watkins 2011 mismatches:
    /// the set that fits the measured Watkins 2011 duplexes best (`thermo.md` 7.2).
    pub fn rna() -> Spec {
        Spec {
            target: Target::Rna,
            salt: SaltModel::SantaLucia1998,
            hybrid: HybridSet::Banerjee2020OneMolar,
            ..Spec::dna()
        }
    }

    /// Resolve the duplex correction for one buffer. Hairpins always use SantaLucia.
    pub fn duplex_salt(&self, magnesium_m: f64) -> SaltModel {
        match self.salt {
            SaltModel::Auto if self.target == Target::Dna && magnesium_m > 0.0 => {
                SaltModel::Owczarzy
            }
            SaltModel::Auto => SaltModel::SantaLucia1998,
            salt => salt,
        }
    }

    /// The parameter set ids an evaluation with LNA masks adds to [`Spec::set_ids`]
    /// (`thermo.md` 18): the two LNA sets and the DNA set their increments are defined on.
    /// Nothing without a mask uses them, so [`Spec::set_ids`] does not list them.
    pub fn lna_set_ids(&self) -> Vec<&'static str> {
        vec![
            crate::lna::LNA_NN_SET,
            crate::lna::LNA_MISMATCH_SET,
            "dna_nn_santalucia1998",
        ]
    }

    /// True when the DNA/DNA Watson-Crick set is the one the LNA increments are defined on
    /// (SantaLucia 1998); otherwise an energy that uses an LNA parameter is flagged
    /// `LNA_BASE_SET_DIFFERS`.
    pub fn lna_on_reference_set(&self) -> bool {
        self.dna == DnaSet::SantaLucia1998
    }

    /// The parameter set ids this spec uses, for the lock file.
    pub fn set_ids(&self) -> Vec<&'static str> {
        let mut v = vec![];
        match self.target {
            Target::Dna => v.push(match self.dna {
                DnaSet::SantaLucia1998 => "dna_nn_santalucia1998",
                DnaSet::SantaLuciaHicks2004 => "dna_santaluciahicks2004",
            }),
            Target::Rna => {
                v.push(match self.hybrid {
                    HybridSet::Sugimoto1995 => "rnadna_nn_sugimoto1995",
                    HybridSet::Banerjee2020 => "rnadna_nn_banerjee2020",
                    HybridSet::Banerjee2020OneMolar => "rnadna_nn_banerjee2020_1M",
                });
                if self.hybrid_mismatches == HybridMismatches::Watkins2011 {
                    v.push("rnadna_mismatch_watkins2011");
                }
            }
        }
        v.extend([
            "dna_mismatch_gt_allawi1997",
            "dna_mismatch_ga_allawi1998a",
            "dna_mismatch_ac_allawi1998b",
            "dna_mismatch_ct_allawi1998c",
            "dna_mismatch_homo_peyret1999",
            "dna_dangle_bommarito2000",
        ]);
        if self.target == Target::Dna && self.bulge1 == Bulge1::Tanaka2004 {
            v.push("dna_bulge1_tanaka2004");
        }
        v.extend([
            "dna_santaluciahicks2004",
            "dna_loops_santaluciahicks2004_supp",
        ]);
        if self.salt != SaltModel::SantaLucia1998 {
            v.push("salt_owczarzy");
        }
        v.push(self.formamide.parameter().0);
        v.dedup();
        let mut seen = std::collections::HashSet::new();
        v.retain(|x| seen.insert(*x));
        v
    }
}

/// One parameter as the model uses it: enthalpy and free energy at 37 C (kcal/mol), and the
/// set and key it comes from. The entropy is (dh - dg) / 310.15, so that the free energy at
/// 37 C is the published sum.
#[derive(Debug, Clone, Copy)]
pub(crate) struct P {
    pub dh: f64,
    pub dg: f64,
    pub set: &'static str,
    pub key: &'static str,
}

impl P {
    fn from(set: &'static str, v: &'static Value) -> P {
        P {
            dh: v.dh().unwrap_or(0.0),
            dg: v
                .dg37()
                .unwrap_or_else(|| panic!("{set}:{} has no dG37", v.key)),
            set,
            key: &v.key,
        }
    }

    fn get(set: &'static str, key: &str) -> P {
        P::from(set, db().need(set, key))
    }

    /// A scalar of an equation (`value` field), taken as a free energy with no enthalpy
    /// (loop terms: SantaLucia & Hicks 2004 assume loop dH = 0).
    fn scalar(set: &'static str, key: &str) -> P {
        let v = db().need(set, key);
        P {
            dh: 0.0,
            dg: v.number().expect("a value field"),
            set,
            key: &v.key,
        }
    }
}

/// 4-letter index `top 5'-ab-3' / bottom 3'-cd-5'`.
#[inline]
pub(crate) fn ix4(a: u8, b: u8, c: u8, d: u8) -> usize {
    ((a as usize) << 6) | ((b as usize) << 4) | ((c as usize) << 2) | d as usize
}

/// 3-letter index.
#[inline]
pub(crate) fn ix3(a: u8, b: u8, c: u8) -> usize {
    ((a as usize) << 4) | ((b as usize) << 2) | c as usize
}

fn code(c: u8) -> u8 {
    crate::base(c).expect("parameter keys hold nucleotides")
}

/// Parse `XY/X'Y'` into codes.
fn key4(k: &str) -> [u8; 4] {
    let b = k.as_bytes();
    assert!(b.len() == 5 && b[2] == b'/', "a 2/2 key: {k}");
    [code(b[0]), code(b[1]), code(b[3]), code(b[4])]
}

pub(crate) enum Init {
    /// SantaLucia 1998: one term per end by the terminal pair.
    PerEnd { gc: P, at: P },
    /// SantaLucia & Hicks 2004: one term, plus the terminal AT penalty per A-T end.
    PlusTerminalAt { init: P, at: P },
    /// Sugimoto 1995, Banerjee 2020 1 M: one term.
    Single(P),
    /// Banerjee 2020: `gc` when at least one terminal pair is G-C, else `at`.
    ByTerminals { gc: P, at: P },
}

/// The tables of one [`Spec`].
pub struct Model {
    pub spec: Spec,
    /// DNA/DNA stacks: Watson-Crick (of the chosen set), single mismatches, tandem G.T.
    pub(crate) dna: Vec<Option<P>>,
    /// RNA/DNA stacks (RNA on top): Watson-Crick and the Watkins mismatches.
    pub(crate) hyb: Vec<Option<P>>,
    pub(crate) init: Init,
    /// SantaLucia & Hicks 2004 terminal AT penalty (hairpin helix ends).
    pub(crate) terminal_at: P,
    pub(crate) symmetry: P,
    /// 5' dangle `x` on the top strand next to pair a/c: index ix3(x, a, c).
    pub(crate) dangle5: Vec<Option<P>>,
    /// 3' dangle `x` on the top strand next to pair a/c: index ix3(a, x, c).
    pub(crate) dangle3: Vec<Option<P>>,
    /// Tanaka single bulges, bulged strand top 5'-x b y-3': index ix3(x, b, y).
    pub(crate) bulge1: Vec<Option<P>>,
    pub(crate) bulge_loop: Vec<Option<P>>,
    pub(crate) internal_loop: Vec<Option<P>>,
    pub(crate) hairpin_loop: Vec<Option<P>>,
    /// Jacobson-Stockmayer coefficient (Eq. 7) in kcal/mol: 2.44 R 310.15.
    pub(crate) js: f64,
    pub(crate) closing_at: P,
    pub(crate) asymmetry: P,
    pub(crate) triloop: HashMap<[u8; 5], P>,
    pub(crate) tetraloop: HashMap<[u8; 6], P>,
    /// Salt reference [Na+] of the Watson-Crick set, mol/L.
    pub(crate) na_ref: f64,
    pub(crate) salt_ds: P,
    pub(crate) owczarzy: Owczarzy,
    pub(crate) formamide_m: P,
    /// LNA in one strand of a DNA/DNA duplex (`lna.rs`); read only when a mask is given.
    pub(crate) lna: crate::lna::LnaTables,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Owczarzy {
    pub a1: f64,
    pub a0: f64,
    pub a2: f64,
    pub mg: [f64; 7],
    pub a_mon: [f64; 3],
    pub d_mon: [f64; 4],
    pub g_mon: [f64; 4],
    pub r_mg: f64,
    pub r_mon: f64,
    pub ka: f64,
}

const SH: &str = "dna_santaluciahicks2004";
const SL98: &str = "dna_nn_santalucia1998";

impl Model {
    /// Build the tables of `spec` (parses the embedded data on first use).
    pub fn new(spec: Spec) -> Model {
        let d = db();
        // DNA stacks: a value and its 180-degree rotation are the same parameter.
        let mut dna: Vec<Option<P>> = vec![None; 256];
        let put = |t: &mut Vec<Option<P>>, k: [u8; 4], p: P, rotate: bool| {
            let mut slots = vec![ix4(k[0], k[1], k[2], k[3])];
            if rotate {
                slots.push(ix4(k[3], k[2], k[1], k[0]));
            }
            for s in slots {
                if let Some(old) = &t[s] {
                    assert!(
                        old.dh == p.dh && old.dg == p.dg,
                        "conflicting values for one stack: {}:{} and {}:{}",
                        old.set,
                        old.key,
                        p.set,
                        p.key
                    );
                }
                t[s] = Some(p);
            }
        };
        let wc_set: &'static str = match spec.dna {
            DnaSet::SantaLucia1998 => SL98,
            DnaSet::SantaLuciaHicks2004 => SH,
        };
        for set in [
            wc_set,
            "dna_mismatch_gt_allawi1997",
            "dna_mismatch_ga_allawi1998a",
            "dna_mismatch_ac_allawi1998b",
            "dna_mismatch_ct_allawi1998c",
            "dna_mismatch_homo_peyret1999",
        ] {
            let s: &'static str = d.set(set).map(|s| s.id.as_str()).unwrap();
            for v in &d.set(set).unwrap().values {
                let ok = if set == wc_set {
                    v.kind == "stack"
                } else {
                    v.kind == "mismatch_stack"
                };
                if ok {
                    put(&mut dna, key4(&v.key), P::from(s, v), true);
                }
            }
        }
        // Hybrid stacks: no rotation (the RNA is always on top).
        let mut hyb: Vec<Option<P>> = vec![None; 256];
        let hset: &'static str = match spec.hybrid {
            HybridSet::Sugimoto1995 => "rnadna_nn_sugimoto1995",
            HybridSet::Banerjee2020 => "rnadna_nn_banerjee2020",
            HybridSet::Banerjee2020OneMolar => "rnadna_nn_banerjee2020_1M",
        };
        for v in &d.set(hset).unwrap().values {
            if v.kind == "stack" {
                put(&mut hyb, key4(&v.key), P::from(hset, v), false);
            }
        }
        if spec.hybrid_mismatches == HybridMismatches::Watkins2011 {
            let w = "rnadna_mismatch_watkins2011";
            for v in &d.set(w).unwrap().values {
                put(&mut hyb, key4(&v.key), P::from(w, v), false);
            }
        }
        let init = match spec.target {
            Target::Dna => match spec.dna {
                DnaSet::SantaLucia1998 => Init::PerEnd {
                    gc: P::get(SL98, "init_GC"),
                    at: P::get(SL98, "init_AT"),
                },
                DnaSet::SantaLuciaHicks2004 => Init::PlusTerminalAt {
                    init: P::get(SH, "init"),
                    at: P::get(SH, "terminal_AT"),
                },
            },
            Target::Rna => match spec.hybrid {
                HybridSet::Banerjee2020 => Init::ByTerminals {
                    gc: P::get(hset, "init_GC"),
                    at: P::get(hset, "init_AT"),
                },
                _ => Init::Single(P::get(hset, "init")),
            },
        };
        let symmetry = match spec.dna {
            DnaSet::SantaLucia1998 => P::get(SL98, "symmetry"),
            DnaSet::SantaLuciaHicks2004 => P::get(SH, "symmetry"),
        };
        // Dangling ends (Bommarito 2000: dH, dS and dG37 for all 32).
        let bom = "dna_dangle_bommarito2000";
        let mut dangle5 = vec![None; 64];
        let mut dangle3 = vec![None; 64];
        for v in &d.set(bom).unwrap().values {
            let p = P::from(bom, v);
            match v.kind.as_str() {
                "dangle5" => {
                    // "XY/.Y'"
                    let b = v.key.as_bytes();
                    dangle5[ix3(code(b[0]), code(b[1]), code(b[4]))] = Some(p);
                }
                "dangle3" => {
                    // key_top3 "YX/Z.": top 5'-Y X-3' over 3'-Z-5'.
                    let k = v.strings.get("key_top3").expect("dangle3 has key_top3");
                    let b = k.as_bytes();
                    dangle3[ix3(code(b[0]), code(b[1]), code(b[3]))] = Some(p);
                }
                _ => {}
            }
        }
        let tan = "dna_bulge1_tanaka2004";
        let mut bulge1 = vec![None; 64];
        for v in &d.set(tan).unwrap().values {
            let b = v.key.as_bytes();
            bulge1[ix3(code(b[0]), code(b[1]), code(b[2]))] = Some(P::from(tan, v));
        }
        let mut bulge_loop = vec![None; 31];
        let mut internal_loop = vec![None; 31];
        let mut hairpin_loop = vec![None; 31];
        for v in &d.set(SH).unwrap().values {
            let t = match v.kind.as_str() {
                "bulge_loop" => &mut bulge_loop,
                "internal_loop" => &mut internal_loop,
                "hairpin_loop" => &mut hairpin_loop,
                _ => continue,
            };
            let n: usize = v.key.rsplit('_').next().unwrap().parse().unwrap();
            t[n] = Some(P::from(SH, v));
        }
        let js = P::scalar(SH, "js_coef").dg * R * T37;
        let supp = "dna_loops_santaluciahicks2004_supp";
        let mut triloop = HashMap::new();
        let mut tetraloop = HashMap::new();
        for v in &d.set(supp).unwrap().values {
            if !v.kind.ends_with("loop_bonus") {
                continue;
            }
            let c: Vec<u8> = v.key.bytes().map(code).collect();
            match v.kind.as_str() {
                "triloop_bonus" => {
                    triloop.insert(c.try_into().unwrap(), P::from(supp, v));
                }
                "tetraloop_bonus" => {
                    tetraloop.insert(c.try_into().unwrap(), P::from(supp, v));
                }
                _ => {}
            }
        }
        let na_ref = match (spec.target, spec.hybrid) {
            (Target::Rna, HybridSet::Banerjee2020) => 0.1,
            _ => 1.0,
        };
        let ow = "salt_owczarzy";
        let n = |k: &str| d.need(ow, k).number().unwrap();
        let coefs = |k: &str| -> Vec<f64> { d.need(ow, k).arrays["coefficients"].clone() };
        let owczarzy = Owczarzy {
            a1: n("mono_a1"),
            a0: n("mono_a0"),
            a2: n("mono_a2"),
            mg: [
                n("mg_a"),
                n("mg_b"),
                n("mg_c"),
                n("mg_d"),
                n("mg_e"),
                n("mg_f"),
                n("mg_g"),
            ],
            a_mon: coefs("mg_a_mon").try_into().unwrap(),
            d_mon: coefs("mg_d_mon").try_into().unwrap(),
            g_mon: coefs("mg_g_mon").try_into().unwrap(),
            r_mg: n("regime_R_mg_dominant"),
            r_mon: n("regime_R_mon_independent"),
            ka: n("ka_mg_dntp"),
        };
        let (set, key) = spec.formamide.parameter();
        let formamide_m = P::scalar(set, key);
        let lna = crate::lna::LnaTables::new(&dna);
        Model {
            spec,
            dna,
            hyb,
            init,
            terminal_at: P::get(SH, "terminal_AT"),
            symmetry,
            dangle5,
            dangle3,
            bulge1,
            bulge_loop,
            internal_loop,
            hairpin_loop,
            js,
            closing_at: P::scalar(SH, "closing_AT_penalty"),
            asymmetry: P::scalar(SH, "internal_asymmetry"),
            triloop,
            tetraloop,
            na_ref,
            salt_ds: P::scalar(SH, "salt_dS_coef"),
            owczarzy,
            formamide_m,
            lna,
        }
    }

    /// This model at the given conditions.
    pub fn at(&self, cond: Conditions) -> Result<Engine<'_>, ThermoError> {
        cond.validate()?;
        let t = cond.temperature_c + crate::KELVIN;
        let ratio = t / T37;
        // SantaLucia entropy salt term per stack, as a free energy at T.
        let salt_g_per_stack = -t * self.salt_ds.dg * 1e-3 * (cond.monovalent_m / self.na_ref).ln();
        Ok(Engine {
            model: self,
            cond,
            t,
            ratio,
            salt_g_per_stack,
        })
    }

    /// A loop initiation by length (SantaLucia & Hicks 2004 Table 4 and Eq. 7): the tabulated
    /// value, else Jacobson-Stockmayer from the next shorter tabulated length (and from 30
    /// beyond the table, flagged as extrapolated).
    pub(crate) fn loop_init(&self, table: &[Option<P>], n: usize) -> (P, bool) {
        if n < table.len() {
            if let Some(p) = table[n] {
                return (p, false);
            }
        }
        let mut x = n.min(table.len() - 1);
        while x > 0 && table[x].is_none() {
            x -= 1;
        }
        let base = table[x].expect("a tabulated loop length");
        let dg = base.dg + self.js * (n as f64 / x as f64).ln();
        (
            P {
                dh: 0.0,
                dg,
                set: base.set,
                key: base.key,
            },
            n >= table.len(),
        )
    }
}

/// A [`Model`] at fixed [`Conditions`].
pub struct Engine<'m> {
    pub model: &'m Model,
    pub cond: Conditions,
    /// Temperature in kelvin.
    pub(crate) t: f64,
    /// T / 310.15.
    pub(crate) ratio: f64,
    /// The SantaLucia salt term of one stack at T (kcal/mol).
    pub(crate) salt_g_per_stack: f64,
}

impl Engine<'_> {
    /// The free energy of a parameter at the temperature of the conditions.
    #[inline]
    pub(crate) fn g(&self, p: &P) -> f64 {
        p.dh - self.ratio * (p.dh - p.dg)
    }

    /// RT in kcal/mol.
    pub fn rt(&self) -> f64 {
        R * self.t
    }
}
