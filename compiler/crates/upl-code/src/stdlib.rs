//! The encoding standard library: published components with their sources
//! (`compiler/stdlib/encoding/components.tsv`, `spec/encoding.md` 3).

use std::sync::OnceLock;

/// The library file, compiled in.
pub const COMPONENTS_TSV: &str = include_str!("../../../stdlib/encoding/components.tsv");

/// Version of the library file; a lock file records it.
pub const VERSION: u32 = 1;

/// Notice printed when a protocol uses an HCR component.
pub const HCR_NOTICE: &str = "HCR (hybridization chain reaction) is subject to patents of the California Institute of Technology; commercial use may need a licence (Molecular Instruments). U-Probe gives no licence.";

/// Notice printed when a protocol uses a SABER component.
pub const SABER_NOTICE: &str = "SABER (signal amplification by exchange reaction) is subject to patent filings of Harvard College (Wyss Institute); check the licensing terms before use. U-Probe gives no licence.";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComponentKind {
    ReadoutProbe,
    HcrInitiatorOdd,
    HcrInitiatorEven,
    HcrSpacerOdd,
    HcrSpacerEven,
    HcrHairpinH1,
    HcrHairpinH2,
    SaberPrimer,
    SaberImager,
    SaberHairpin,
}

impl ComponentKind {
    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "readout_probe" => ComponentKind::ReadoutProbe,
            "hcr_initiator_odd" => ComponentKind::HcrInitiatorOdd,
            "hcr_initiator_even" => ComponentKind::HcrInitiatorEven,
            "hcr_spacer_odd" => ComponentKind::HcrSpacerOdd,
            "hcr_spacer_even" => ComponentKind::HcrSpacerEven,
            "hcr_hairpin_h1" => ComponentKind::HcrHairpinH1,
            "hcr_hairpin_h2" => ComponentKind::HcrHairpinH2,
            "saber_primer" => ComponentKind::SaberPrimer,
            "saber_imager" => ComponentKind::SaberImager,
            "saber_hairpin" => ComponentKind::SaberHairpin,
            _ => return None,
        })
    }

    /// The amplifier family whose patent notice applies, if any.
    pub fn notice(self) -> Option<&'static str> {
        match self {
            ComponentKind::HcrInitiatorOdd
            | ComponentKind::HcrInitiatorEven
            | ComponentKind::HcrSpacerOdd
            | ComponentKind::HcrSpacerEven
            | ComponentKind::HcrHairpinH1
            | ComponentKind::HcrHairpinH2 => Some(HCR_NOTICE),
            ComponentKind::SaberPrimer
            | ComponentKind::SaberImager
            | ComponentKind::SaberHairpin => Some(SABER_NOTICE),
            ComponentKind::ReadoutProbe => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub name: String,
    pub kind: ComponentKind,
    /// The system the component belongs to (`hcr_B1`, `merfish_moffitt2016`, `saber`): the
    /// unit of the pairing check.
    pub system: String,
    /// `None` for a placeholder (`TODO` in the file).
    pub sequence: Option<String>,
    pub source: String,
    pub transcribed: String,
}

/// Parse a library file. Lines starting with `#` are comments; the first other line is the
/// header.
pub fn parse(text: &str) -> Result<Vec<Component>, String> {
    let mut lines = text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.starts_with('#') && !l.trim().is_empty());
    let (_, header) = lines.next().ok_or("empty library")?;
    if header != "name\tkind\tsystem\tsequence\tsource\ttranscribed" {
        return Err(format!("unexpected header: {header}"));
    }
    let mut out: Vec<Component> = Vec::new();
    for (i, l) in lines {
        let mut f: Vec<&str> = l.split('\t').collect();
        // An empty last field (a placeholder's `transcribed`) may lose its tab to an editor.
        if f.len() == 5 {
            f.push("");
        }
        if f.len() != 6 {
            return Err(format!("line {}: {} fields, expected 6", i + 1, f.len()));
        }
        let kind = ComponentKind::parse(f[1])
            .ok_or_else(|| format!("line {}: unknown kind `{}`", i + 1, f[1]))?;
        let sequence = match f[3] {
            "TODO" => None,
            s if !s.is_empty() && s.bytes().all(|b| b"ACGT".contains(&b)) => Some(s.to_string()),
            s => {
                return Err(format!(
                    "line {}: sequence `{s}` is not ACGT or TODO",
                    i + 1
                ))
            }
        };
        if f[4].is_empty() {
            return Err(format!("line {}: no source", i + 1));
        }
        if sequence.is_some() && f[5].is_empty() {
            return Err(format!(
                "line {}: a sequence without the place it was transcribed from",
                i + 1
            ));
        }
        if out.iter().any(|c| c.name == f[0]) {
            return Err(format!("line {}: duplicate name `{}`", i + 1, f[0]));
        }
        out.push(Component {
            name: f[0].to_string(),
            kind,
            system: f[2].to_string(),
            sequence,
            source: f[4].to_string(),
            transcribed: f[5].to_string(),
        });
    }
    Ok(out)
}

/// The compiled-in library.
pub fn library() -> &'static [Component] {
    static LIB: OnceLock<Vec<Component>> = OnceLock::new();
    LIB.get_or_init(|| parse(COMPONENTS_TSV).expect("the shipped library parses"))
}

pub fn get(name: &str) -> Option<&'static Component> {
    library().iter().find(|c| c.name == name)
}

/// The 36-nt HCR initiator of an amplifier (`B1` .. `B5`): odd half + even half.
pub fn hcr_initiator(amplifier: &str) -> Option<String> {
    let odd = get(&format!("{amplifier}.odd"))?.sequence.as_ref()?;
    let even = get(&format!("{amplifier}.even"))?.sequence.as_ref()?;
    Some(format!("{odd}{even}"))
}

/// A problem of the pairing check (`spec/encoding.md` 7).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Pairing {
    /// `E0855`: a component used without the partner its system needs (an HCR initiator
    /// without both hairpins of its system in the experiment, a SABER primer without an
    /// imager, an initiator half without the other half).
    MissingPartner { used: String, needs: String },
    /// `E0856`: a component whose sequence is still a placeholder.
    Placeholder { name: String },
}

/// Check a set of components used by a protocol: every placeholder, and every component whose
/// system partner is not in the set.
pub fn check_pairing(used: &[&Component]) -> Vec<Pairing> {
    let has = |system: &str, kind: ComponentKind| {
        used.iter().any(|c| c.system == system && c.kind == kind)
    };
    let mut out = Vec::new();
    for c in used {
        if c.sequence.is_none() {
            out.push(Pairing::Placeholder {
                name: c.name.clone(),
            });
        }
        let needs: &[ComponentKind] = match c.kind {
            ComponentKind::HcrInitiatorOdd => &[
                ComponentKind::HcrInitiatorEven,
                ComponentKind::HcrHairpinH1,
                ComponentKind::HcrHairpinH2,
            ],
            ComponentKind::HcrInitiatorEven => &[
                ComponentKind::HcrInitiatorOdd,
                ComponentKind::HcrHairpinH1,
                ComponentKind::HcrHairpinH2,
            ],
            ComponentKind::SaberPrimer => &[ComponentKind::SaberImager],
            _ => &[],
        };
        for &k in needs {
            if !has(&c.system, k) {
                out.push(Pairing::MissingPartner {
                    used: c.name.clone(),
                    needs: format!("{:?} of {}", k, c.system),
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn library_parses_and_counts() {
        let lib = library();
        let count = |k| lib.iter().filter(|c| c.kind == k).count();
        // 16 Chen 2015, 16 Moffitt 2016, 64 Takei 2025, the Eng 2019 placeholder.
        assert_eq!(count(ComponentKind::ReadoutProbe), 97);
        assert_eq!(count(ComponentKind::HcrInitiatorOdd), 5);
        assert_eq!(count(ComponentKind::HcrHairpinH1), 5);
        // Every readout is 20 nt (Moffitt 2016), 30 nt (Chen 2015) or 15 nt (Takei 2025).
        for c in lib.iter().filter(|c| c.kind == ComponentKind::ReadoutProbe) {
            let Some(s) = &c.sequence else {
                assert_eq!(c.system, "seqfish_eng2019");
                continue;
            };
            let n = s.len();
            let expected = match c.system.as_str() {
                "merfish_moffitt2016" => 20,
                "merfish_chen2015" => 30,
                "seqfish_takei2025" => 15,
                other => panic!("unexpected readout system {other}"),
            };
            assert_eq!(n, expected, "{}", c.name);
        }
        // No B6-B20 (decision 2026-12-16).
        assert!(lib.iter().all(|c| !c.system.starts_with("hcr_B")
            || ["hcr_B1", "hcr_B2", "hcr_B3", "hcr_B4", "hcr_B5"].contains(&c.system.as_str())));
    }

    #[test]
    fn b1_initiator_matches_the_template() {
        // uprobe/templates/hcr_v3.yaml quotes the full B1 initiator (Choi 2018 SI Table S1) as
        // gAggAgggCAgCAAACgggAAgAgTCTTCCTTTACg.
        assert_eq!(
            hcr_initiator("B1").unwrap(),
            "gAggAgggCAgCAAACgggAAgAgTCTTCCTTTACg".to_uppercase()
        );
        for b in ["B1", "B2", "B3", "B4", "B5"] {
            assert_eq!(hcr_initiator(b).unwrap().len(), 36);
        }
        assert_eq!(hcr_initiator("B6"), None);
    }

    #[test]
    fn hcr_hairpins_pair_with_their_initiator() {
        // Choi 2014 SI S6: H2 begins with the initiator I1, H1 with its reverse complement (the
        // toehold and stem I1 opens); both hairpins are 72 nt. A transcription error in either
        // hairpin, or a hairpin filed under the wrong amplifier, breaks one of these.
        let rc = |s: &str| -> String {
            s.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    b'T' => 'A',
                    other => other as char,
                })
                .collect()
        };
        for b in ["B1", "B2", "B3", "B4", "B5"] {
            let i1 = hcr_initiator(b).unwrap();
            let h1 = get(&format!("{b}.h1")).unwrap().sequence.clone().unwrap();
            let h2 = get(&format!("{b}.h2")).unwrap().sequence.clone().unwrap();
            assert_eq!((h1.len(), h2.len()), (72, 72), "{b}");
            assert_eq!(h1[..36], rc(&i1), "{b}: H1 must open on I1");
            assert_eq!(h2[..36], i1, "{b}: H2 must begin with I1");
            // H1's 3' half is the second initiator I2; H2's 3' half is its reverse complement.
            assert_eq!(h2[36..], rc(&h1[36..]), "{b}");
        }
    }

    #[test]
    fn readouts_are_distinct_and_moffitt_set_is_orthogonal() {
        use crate::orthogonal::overlaps;
        let rs: Vec<&[u8]> = library()
            .iter()
            .filter(|c| c.system == "merfish_moffitt2016")
            .map(|c| c.sequence.as_ref().unwrap().as_bytes())
            .collect();
        assert_eq!(rs.len(), 16);
        // Moffitt 2016: no cross-homology over 11 contiguous nt between readouts (SI).
        let o = overlaps(&rs, 12);
        assert!(o.is_empty(), "{o:?}");
    }

    #[test]
    fn takei_readouts_are_the_reverse_complement_of_the_recovery_file() {
        // recovery/seqfish_plus_2025_1194gene/readouts.csv lists the probe-body sites; the
        // library stores the readout probes (spec/encoding.md 2).
        let csv = include_str!("../../../../recovery/seqfish_plus_2025_1194gene/readouts.csv");
        let mut rows: Vec<(u32, u32, &str, &str)> = csv
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split(',').collect();
                (f[2].parse().unwrap(), f[3].parse().unwrap(), f[0], f[1])
            })
            .collect();
        rows.sort();
        let lib: Vec<&Component> = library()
            .iter()
            .filter(|c| c.system == "seqfish_takei2025")
            .collect();
        assert_eq!(lib.len(), 64);
        for (c, (_, _, id, site)) in lib.iter().zip(&rows) {
            assert_eq!(c.name, format!("seqFISH_Takei2025_{id}"));
            let rc =
                String::from_utf8(crate::orthogonal::reverse_complement(site.as_bytes())).unwrap();
            assert_eq!(c.sequence.as_deref(), Some(rc.as_str()));
        }
    }

    #[test]
    fn pairing() {
        let b1o = get("B1.odd").unwrap();
        let b1e = get("B1.even").unwrap();
        let f = check_pairing(&[b1o, b1e]);
        // Hairpins missing for both halves.
        assert_eq!(
            f.iter()
                .filter(|p| matches!(p, Pairing::MissingPartner { .. }))
                .count(),
            4
        );
        let h1 = get("B1.h1").unwrap();
        let h2 = get("B1.h2").unwrap();
        // Complete: initiator halves and both hairpins (Choi 2014 SI S6).
        assert_eq!(check_pairing(&[b1o, b1e, h1, h2]), vec![]);
        // SABER sequences are still placeholders (Kishi 2019 Supplementary Table 1).
        let primers = get("SABER.primers").unwrap();
        let imagers = get("SABER.imagers").unwrap();
        assert_eq!(
            check_pairing(&[primers, imagers]),
            vec![
                Pairing::Placeholder {
                    name: "SABER.primers".into()
                },
                Pairing::Placeholder {
                    name: "SABER.imagers".into()
                }
            ]
        );
        assert_eq!(b1o.kind.notice(), Some(HCR_NOTICE));
        assert_eq!(get("RS0015").unwrap().kind.notice(), None);
    }

    #[test]
    fn parse_errors() {
        let h = "name\tkind\tsystem\tsequence\tsource\ttranscribed\n";
        assert!(parse(&format!("{h}x\treadout_probe\ts\tACGU\tsrc\there\n")).is_err());
        assert!(parse(&format!("{h}x\tdye\ts\tACGT\tsrc\there\n")).is_err());
        assert!(parse(&format!("{h}x\treadout_probe\ts\tACGT\t\there\n")).is_err());
        assert!(parse(&format!("{h}x\treadout_probe\ts\tACGT\tsrc\t\n")).is_err());
        assert!(parse(&format!("{h}x\treadout_probe\ts\tTODO\tsrc\t\n")).is_ok());
    }
}
