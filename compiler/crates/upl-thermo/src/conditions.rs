//! Conditions, the salt and formamide terms, melting temperature and bound fraction.

use crate::energy::{Energy, Flags, Term, TermKind};
use crate::model::{Model, Owczarzy, SaltModel, Target};
use crate::{ThermoError, KELVIN, R, T37};

/// Hybridisation conditions. Concentrations in mol/L.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conditions {
    pub temperature_c: f64,
    /// Monovalent cations (Na+ + K+ + Tris+), mol/L.
    pub monovalent_m: f64,
    /// Total Mg2+, mol/L.
    pub magnesium_m: f64,
    /// Total dNTP (chelates Mg2+), mol/L.
    pub dntp_m: f64,
    /// Formamide, % (v/v).
    pub formamide_pct: f64,
    /// Strand (probe) concentration, mol/L: [P] of the bound fraction; the total strand
    /// concentration of [`tm`].
    pub strand_m: f64,
}

impl Default for Conditions {
    /// 37 C, 1 M Na+, no Mg2+, no formamide, 1 uM strands.
    fn default() -> Self {
        Conditions {
            temperature_c: 37.0,
            monovalent_m: 1.0,
            magnesium_m: 0.0,
            dntp_m: 0.0,
            formamide_pct: 0.0,
            strand_m: 1e-6,
        }
    }
}

impl Conditions {
    pub(crate) fn validate(&self) -> Result<(), ThermoError> {
        let bad = |m: &str| Err(ThermoError::BadConditions(m.to_string()));
        if !self.temperature_c.is_finite() || self.temperature_c <= -KELVIN {
            return bad("temperature below absolute zero");
        }
        if self.monovalent_m.is_nan() || self.monovalent_m <= 0.0 {
            return bad("monovalent cation concentration must be > 0");
        }
        if self.magnesium_m < 0.0 || self.dntp_m < 0.0 || self.formamide_pct < 0.0 {
            return bad("negative concentration");
        }
        if self.strand_m.is_nan() || self.strand_m <= 0.0 {
            return bad("strand concentration must be > 0");
        }
        Ok(())
    }
}

/// Free Mg2+ after chelation by dNTPs (Owczarzy et al. 2008 Eq. 17, Ka = 3e4 /M), mol/L.
pub fn free_magnesium(total_mg: f64, dntp: f64, ka: f64) -> f64 {
    if total_mg <= 0.0 {
        return 0.0;
    }
    if dntp <= 0.0 {
        return total_mg;
    }
    // Ka Mg^2 + (Ka (dNTP - cMg) + 1) Mg - cMg = 0, positive root.
    let b = ka * (dntp - total_mg) + 1.0;
    let disc = b * b + 4.0 * ka * total_mg;
    (-b + disc.sqrt()) / (2.0 * ka)
}

impl Owczarzy {
    /// Monovalent: 1/Tm(Na) - 1/Tm(1 M) (Owczarzy 2004 Eq. 22), 1/K.
    pub(crate) fn mono(&self, na: f64, fgc: f64) -> f64 {
        let l = na.ln();
        (self.a1 * fgc + self.a0) * l + self.a2 * l * l
    }

    /// Mg2+: 1/Tm(Mg, Mon) - 1/Tm(1 M Na+) (Owczarzy 2008 Eq. 16, with Eqs. 18-20 when
    /// 0.22 <= R < 6), or the monovalent equation when R < 0.22.
    pub(crate) fn mixed(&self, mon: f64, mg: f64, fgc: f64, nbp: f64) -> f64 {
        if mg <= 0.0 {
            return self.mono(mon, fgc);
        }
        let ratio = if mon > 0.0 {
            mg.sqrt() / mon
        } else {
            f64::INFINITY
        };
        if ratio < self.r_mg {
            return self.mono(mon, fgc);
        }
        let [mut a, b, c, mut d, e, f, mut g] = self.mg;
        if ratio < self.r_mon {
            let lm = mon.ln();
            a = self.a_mon[0] * (self.a_mon[1] + self.a_mon[2] * mon.sqrt() * lm);
            d = self.d_mon[0] * (self.d_mon[1] + self.d_mon[2] * lm + self.d_mon[3] * lm * lm);
            g = self.g_mon[0] * (self.g_mon[1] + self.g_mon[2] * lm + self.g_mon[3] * lm.powi(3));
        }
        let lmg = mg.ln();
        a + b * lmg + fgc * (c + d * lmg) + (e + f * lmg + g * lmg * lmg) / (2.0 * (nbp - 1.0))
    }
}

/// What the salt term needs to know about a duplex.
pub(crate) struct SaltInput {
    /// Nearest-neighbour stacks (Watson-Crick and mismatch).
    pub stacks: f64,
    /// Watson-Crick pairs and the fraction of them that are G-C.
    pub pairs: f64,
    pub fgc: f64,
    /// Duplex length in base pairs (pairs and mismatch columns).
    pub nbp: f64,
}

impl Model {
    /// The salt entropy term (kcal/(mol K)) of a duplex with enthalpy `dh` (kcal/mol), its
    /// term and flags. `duplex = false` (hairpins) always uses the per-stack SantaLucia form.
    pub(crate) fn salt(
        &self,
        cond: &Conditions,
        s: &SaltInput,
        dh: f64,
        duplex: bool,
    ) -> (f64, Option<Term>, Flags) {
        let mut flags = Flags::NONE;
        let na = cond.monovalent_m;
        if self.spec.target == Target::Rna && duplex {
            let at_reference = (na - self.na_ref).abs() < 1e-12 && cond.magnesium_m == 0.0;
            if !at_reference {
                flags |= Flags::HYBRID_SALT_STANDIN;
            }
        }
        let use_owczarzy = self.spec.duplex_salt(cond.magnesium_m) == SaltModel::Owczarzy
            && duplex
            && s.pairs > 1.0;
        let (ds, term) = if use_owczarzy {
            let mg = free_magnesium(cond.magnesium_m, cond.dntp_m, self.owczarzy.ka);
            let d_inv =
                self.owczarzy.mixed(na, mg, s.fgc, s.nbp) - self.owczarzy.mono(self.na_ref, s.fgc);
            if !(0.069..=1.02).contains(&na) && mg == 0.0 {
                flags |= Flags::SALT_OUT_OF_RANGE;
            }
            let ds = dh * d_inv;
            let key = if mg > 0.0 { "mg_a" } else { "mono_a1" };
            (
                ds,
                Term {
                    kind: TermKind::Salt,
                    set: "salt_owczarzy",
                    key: &crate::params::db().need("salt_owczarzy", key).key,
                    dh: 0.0,
                    dg37: -T37 * ds,
                    n: 0,
                    stand_in: flags.contains(Flags::HYBRID_SALT_STANDIN),
                },
            )
        } else {
            if cond.magnesium_m > 0.0 {
                flags |= Flags::MAGNESIUM_IGNORED;
            }
            if !(0.05..=1.1).contains(&na) {
                flags |= Flags::SALT_OUT_OF_RANGE;
            }
            let ds = self.salt_ds.dg * 1e-3 * s.stacks * (na / self.na_ref).ln();
            (
                ds,
                Term {
                    kind: TermKind::Salt,
                    set: self.salt_ds.set,
                    key: self.salt_ds.key,
                    dh: 0.0,
                    dg37: -T37 * ds,
                    n: 0,
                    stand_in: flags.contains(Flags::HYBRID_SALT_STANDIN),
                },
            )
        };
        let term = if ds != 0.0 { Some(term) } else { None };
        (ds, term, flags)
    }
}

/// Two-state melting temperature (C) of a duplex of two strands at total strand concentration
/// `ct` (mol/L): Tm = dH / (dS + R ln(ct / x)), x = 4 for two different strands at equal
/// concentrations, 1 for a self-complementary duplex (SantaLucia 1998 Eq. 3). The formamide
/// term counts as temperature independent.
pub fn tm(e: &Energy, ct: f64) -> f64 {
    let x = if e.self_complementary { 1.0 } else { 4.0 };
    (e.dh + e.dg_formamide) / (e.ds + R * (ct / x).ln()) - KELVIN
}

/// The temperature (C) at which half of the target sites are bound by a probe in excess at
/// `probe` mol/L: K [P] = 1.
pub fn tm_probe_excess(e: &Energy, probe: f64) -> f64 {
    (e.dh + e.dg_formamide) / (e.ds + R * probe.ln()) - KELVIN
}

/// Site occupancy in probe excess (`thermo-design.md` 3.4): theta = K[P] / (1 + K[P]),
/// K = exp(-(dG_duplex - dG_probe_fold) / RT), with `dg_probe_fold` <= 0 the probe's own
/// structure (0 when ignored), at `temperature_c` and `probe` mol/L.
pub fn bound_fraction(dg_duplex: f64, dg_probe_fold: f64, temperature_c: f64, probe: f64) -> f64 {
    let rt = R * (temperature_c + KELVIN);
    let dg_eff = dg_duplex - dg_probe_fold.min(0.0);
    // K[P] / (1 + K[P]) = 1 / (1 + exp((dG - RT ln P) / RT)), stable for any magnitude.
    let x = (dg_eff - rt * probe.ln()) / rt;
    1.0 / (1.0 + x.exp())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Spec;

    #[test]
    fn free_mg_is_total_minus_chelated() {
        assert_eq!(free_magnesium(0.0015, 0.0, 3e4), 0.0015);
        let f = free_magnesium(0.003, 0.0008, 3e4);
        assert!(f < 0.003 && f > 0.0022 - 1e-4, "{f}");
        // Ka (cMg - Mg) / ... balance of Eq. 17.
        let lhs = (0.003 - f) / (f * (0.0008 - 0.003 + f));
        assert!((lhs - 3e4).abs() < 1e-6 * 3e4);
    }

    #[test]
    fn bound_fraction_limits() {
        // K[P] = 1 at dG = RT ln P.
        let rt = R * (37.0 + KELVIN);
        let p: f64 = 2.6e-9;
        assert!((bound_fraction(rt * p.ln(), 0.0, 37.0, p) - 0.5).abs() < 1e-12);
        // thermo-design.md 3.4: 1 % at -9.35, 50 % at -12.2 kcal/mol (37 C, 2.6 nM).
        assert!((bound_fraction(-9.35, 0.0, 37.0, p) - 0.01).abs() < 0.001);
        assert!((bound_fraction(-12.2, 0.0, 37.0, p) - 0.5).abs() < 0.02);
        // A folded probe competes.
        assert!(bound_fraction(-12.2, -2.0, 37.0, p) < bound_fraction(-12.2, 0.0, 37.0, p));
        assert_eq!(bound_fraction(-1e6, 0.0, 37.0, p), 1.0);
        assert_eq!(bound_fraction(1e6, 0.0, 37.0, p), 0.0);
    }

    #[test]
    fn owczarzy_worked_example() {
        // salt_owczarzy check owczarzy2008_worked_example: 1.5 mM Mg2+, 5 mM Mon+, 20 bp,
        // fGC 0.6: correction 7.0537e-5 /K, Tm 76.3 -> 67.9 C.
        let m = Model::new(Spec::dna());
        let corr = m.owczarzy.mixed(0.005, 0.0015, 0.6, 20.0);
        assert!((corr - 7.0537e-5).abs() < 0.0001e-5, "{corr:e}");
        let tm = 1.0 / (1.0 / (76.3 + KELVIN) + corr) - KELVIN;
        assert!((tm - 67.9).abs() < 0.05, "{tm}");
    }
}
