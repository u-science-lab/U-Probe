# Padlock probes for in situ sequencing (ISS, HybISS)

> Read this when: designing single padlock probes (PLPs) that are circularized by ligation and read out by
> rolling-circle amplification (Ke 2013 ISS, HybISS, direct-RNA padlocks), choosing cDNA vs RNA as the ligation
> template, or editing the `padlock_iss` template. For padlock + primer pairs see `starmap.md`, `mip-seq.md`, `double-hyb-rca.md`;
> general rules in `references/concepts/probe-architecture.md` (padlocks) and `references/concepts/specificity.md`.

## 1. What it is and when to choose it

A padlock is one linear oligo whose two ends (arms) hybridize side by side on the target. A ligase joins the
probe's 3'-OH to its own 5'-phosphate only when both termini are base-paired, so the probe becomes a circle
locked on the target. Phi29 polymerase copies the circle by RCA into a rolling-circle product (RCP) with
hundreds of copies of the backbone (Banér 1998), visible at 20x. One ligated probe gives one spot.

| Generation | Template | Readout of the backbone | Source |
| --- | --- | --- | --- |
| In situ padlock genotyping | cDNA (LNA RT primer), target-primed RCA | fluorescent detection oligo | Larsson 2010 |
| ISS, barcoded padlock | cDNA | 4-nt barcode by sequencing-by-ligation (SBL), 4^4 = 256 codes | Ke 2013 |
| ISS, gap-fill padlock | cDNA | target bases copied into the gap, read by SBL | Ke 2013; Mignardi 2015 (oligo gap-fill) |
| HybISS | cDNA (random decamers) | 20-nt ID read by bridge probes + 4 dye-labelled readout oligos | Gyllborg 2020 |
| Direct-RNA (dRNA) ISS | mRNA itself (PBCV-1 / SplintR ligase, or a commercial kit) | as HybISS | Schneider 2017; Lee 2022 |

Choose padlocks for single-nucleotide discrimination (SNVs, paralogs, splice junctions), large tissue areas at low
magnification, and panels of ~100-200 genes decoded combinatorially. The weakness is detection efficiency (RT,
hybridization and ligation each lose molecules; Lee 2022 gained fivefold by skipping RT); prefer smFISH/MERFISH-type probes when counting nearly every molecule matters more.

## 2. Probe architecture

HybISS PLP, 70 nt (Gyllborg 2020; all 1,195 published PLPs in Supp. Table 1 fit this layout exactly):

```text
5'-P-[arm_5: mRNA nt 16-30, 15][ID, 20][anchor, 20][arm_3: mRNA nt 1-15, 15]-OH-3'
Pvalb:  CTCGCGGCCCTCCTG  TAGACGTAGTGAGCATGACT  TCTACGAGTTTGCAGTCACG  CCCATCTCAGTCCTT
        (target window, mRNA sense: CCCATCTCAGTCCTT|CTCGCGGCCCTCCTG = nt 1-15|16-30)
```

On the cDNA template the arms carry the mRNA (sense) sequence. Ends of the bound PLP (backbone loops away):

```text
               arm_3 = mRNA 1-15  arm_5 = mRNA 16-30
PLP ends  5'-..CCCATCTCAGTCCTT|CTCGCGGCCCTCCTG..-3'   (3'-OH of arm_3 | 5'-P of arm_5)
cDNA      3'-..GGGTAGAGTCAGGAA GAGCGCCGGGAGGAC..-5'
                              ^ ligation junction = mRNA nt 15|16
```

- The 5' arm (5'-P donor) binds the upstream half of the cDNA window (complement of mRNA 16-30), the 3' arm (3'-OH
  acceptor) the downstream half (complement of mRNA 1-15). Check: arm_3 + arm_5 = the mRNA window (cDNA design).
- Direct-RNA PLP (template = mRNA): arms are reverse complements, 5'-P-[rc(mRNA 1-15)][backbone][rc(mRNA 16-30)]-OH-3';
  arm_3 + arm_5 = rc(window); junction still at mRNA nt 15|16.

```text
               arm_3 = rc(16-30)  arm_5 = rc(1-15)
PLP ends  5'-..CAGGAGGGCCGCGAG|AAGGACTGAGATGGG..-3'   (3'-OH of arm_3 | 5'-P of arm_5)
mRNA      3'-..GTCCTCCCGGCGCTC TTCCTGACTCTACCC..-5'   (nt 30..16 | 15..1)
                              ^ ligation junction = mRNA nt 15|16
```

Ke 2013 barcoded PLP (~89 nt; arm lengths obtained by mapping Supp. Table 5 probes onto RefSeq mRNAs):

```text
5'-P-[arm_5 ~18][TCCTCTATGATTACTGAC 18][TGCGTCTATTTAGTGGAGCC 20 = anchor/SBL primer site][NNNN 4 = barcode][CTATCTTCTTT 11][arm_3 ~18]-3'
```

Ke 2013 gap-fill PLP (ACTB, NM_001101.3): 3' arm on mRNA nt 117-136 (20), 4-nt gap at nt 137-140, 5' arm from nt 141
(~20). A polymerase extends the 3' arm across the gap and the ligase closes the circle; the anchor primer equals
the 3'-arm end (the beta-actin anchor primer of Supp. Table 4), so SBL reads into the copied gap bases. Oligo gap-fill (Mignardi 2015) instead
ligates a 5'-phosphorylated hexamer into a 6-nt gap (two ligations).

Readout oligos. Bridge probes, anchor oligos and SBL primers have the PLP's sense because they pair with the
RCP = rc(PLP); dye-labelled readout oligos pair with the bridge probe.

| Oligo | Layout | Source |
| --- | --- | --- |
| HybISS bridge probe (39 nt) | [ID nt 2-18, 17][2-nt linker][rc(readout oligo), 20] | Gyllborg 2020 + Supp. Table 1 |
| HybISS readout (detection) oligo | 19-20 nt, 5' dye; 4 sequences, one per colour | Supp. Table 1 |
| HybISS anchor oligo | 17-nt 3' end of the anchor, 3'-AF750, stains all RCPs | Supp. Table 1 |
| Ke 2013 anchor primer + interrogation nonamers | anchor primer's 3' end abuts the barcode; T4 ligase joins p-N(9)-dye nonamers, one queried position per cycle | Ke 2013 Supp. Table 4; protocols.io s8vehw6 |

In UPL these reagents are design-level oligos (`upl.md` 21): built once, written to `<protocol>_design_oligos.tsv`,
checked against the reference by `run` (`W0610`), the dye stated with `modify`. E.g. the anchor oligo:
`oligo anchor_oligo per design = "TCTACGAGTTTGCAGTCACG"[4 .. 20]`, `modify anchor_oligo(three_prime: fluorophore("AF750"))`;
one readout oligo per colour: `oligo readout_oligo per row of readout = readout.arm`,
`modify readout_oligo(five_prime: fluorophore(readout.dye))` (`dye: text` column). The template declares none.

## 3. Design parameters

| Parameter | Value | Unit | Source |
| --- | --- | --- | --- |
| Arm length, HybISS | 15 + 15 (30-nt site) | nt | Gyllborg 2020, doi:10.1093/nar/gkaa792 |
| Arm length, Ke 2013 barcoded | 15-20 each, mostly 18 + 18 | nt | Ke 2013 Supp. Table 5 (mapped here), doi:10.1038/nmeth.2563 |
| Arm length, pciSeq | two arms totalling 40 | nt | Qian 2020, doi:10.1038/s41592-019-0631-4 |
| Gap, gap-fill ISS / oligo gap-fill | 4 / 6 | nt | Ke 2013 Supp. Table 4 (mapped here); Mignardi 2015, doi:10.1093/nar/gkv772 |
| Target Tm window (30-nt arm pair) | 65-75 | °C | Gyllborg 2020 |
| Tm conditions | 0.1 µM probe, 75 mM monovalent, 10 mM Mg2+, 20% formamide | - | multi_padlock_design readme.txt |
| Tm formula (repo) | Sugimoto 1996 NN; +16.6 log10([Na+] + 3.795 sqrt[Mg2+]); -0.72 °C per % formamide; in U-Probe `method: multi_padlock_design` of `tm` (same values to 1e-12 °C) | - | multi_padlock_design lib/screenseq.py |
| Space between targets | 15 | nt | Gyllborg 2020 |
| PLPs per gene | 5, chosen at random among passing targets | - | Gyllborg 2020 |
| ID / anchor | 20 (Affymetrix GenFlex Tag 16K) / 20 (6 shared variants, linker only) | nt | Gyllborg 2020 |
| Ke 2013 barcode / anchor site | 4 / 20 | nt | Ke 2013; Ke 2016 review, doi:10.1002/humu.23051 |
| HybISS decoding | 5 cycles, 4 colours, min. Hamming distance 2 | - | Gyllborg 2020 |
| GC | none stated; published HybISS targets span 43-83% (computed here) | % | Gyllborg 2020 Supp. Table 1 |
| Homopolymers | repo prefers PLPs without AAAA/CCCC/GGGG/TTTT, drops 6-nt runs and low-complexity targets | - | multi_padlock_design lib/finalizeprobes.py |
| PLP concentration | 10 each | nM | Gyllborg 2020; protocols.io xy4fpyw |
| cDNA ligation | Tth ligase 0.5 U/µl + RNase H 0.4 U/µl, 1x Tth buffer + 50 mM KCl (75 mM K+, 10 mM Mg2+), 20% formamide; 37 °C 30 min, then 45 °C 1.5 h | - | protocols.io xy4fpyw |
| Ke-era ligation | Ampligase 0.5 U/µl, 45 °C | - | Mignardi 2015 |
| RT primers | LNA-modified gene-specific (Ke 2013) / random decamers 5 µM (HybISS) | - | Ke 2013 Supp. Table 4; protocols.io xy4fpyw |
| RCA | phi29 1 U/µl + Exonuclease I 0.4 U/µl; 37 °C up to 4 h, then 30 °C overnight | - | protocols.io xy4fpyw |
| Direct-RNA ligation | PBCV-1 ligase 200 nM, PLP 1 µM + RCA primer 1 µM, 37 °C 30 min | - | Schneider 2017, doi:10.1261/rna.057836.116 |
| Bridge / readout hybridization | 10 nM bridge, 1 h RT; 100 nM readout, 2 h RT; 2x SSC, 20% formamide | - | Gyllborg 2020 |

**Protocols disagree:** arm length (15 + 15 in HybISS vs ~18 + 18 in Ke 2013 vs 40 nt total in pciSeq); RT priming
(gene-specific LNA primers vs random decamers); ligase (Ampligase vs Tth on cDNA; PBCV-1 on RNA).

## 4. Target region and template

| | cDNA template (Ke 2013, HybISS) | Direct RNA (SplintR, dRNA kits) |
| --- | --- | --- |
| Arms | mRNA sense | reverse complement of mRNA |
| Ligase, fidelity | thermostable NAD ligase (Tth, Ampligase) at 45 °C on DNA: high | PBCV-1 (SplintR): efficient on RNA (Lohman 2014), limited fidelity at both termini (Krzywkowski 2017) |
| RCA priming | target-primed: phi29's 3'->5' exonuclease trims the cDNA until it primes on the circle (Larsson 2010; Schneider 2017) | needs an RCA primer: Schneider 2017 used 44 nt = 20 nt on the RNA next to the PLP + 4-nt linker + 20 nt on the PLP backbone at its 3' end |
| Efficiency | limited by in situ RT | about 5x more RCPs than cDNA-HybISS (Lee 2022, commercial kit) |

- Region: HybISS took sites anywhere on the mRNA; multi_padlock_design designs on RefSeq NM/NR mRNAs, in the
  sequence common to all transcript variants (ClustalW alignment, lib/parmsa.py). Published sites include 3'-UTR
  sites, e.g. the two Pvalb sites shown here lie at nt 449 and 522 of NM_013645.4 (CDS 72-404).
- With gene-specific RT primers the PLP site must lie 5' of the primer on the mRNA, inside the cDNA it makes
  (Ke 2013 ACTB: primer on nt 207-231, gap-fill site on nt 117-161). Random priming removes this constraint.
- Isoforms: for gene-level counts put sites in exons shared by all variants; to tell isoforms apart, place
  the site, ideally the junction, on an isoform-specific exon or exon-exon junction. In UPL: one
  `transcript NAME = "ENST..." of GENE` target per isoform, `mrna()` with `parts: [arm_3_site 15 nt, arm_5_site 15 nt]`,
  `measure nick = junction_distance(site.arm_3_site, absent_from: sibling_targets())` and `require nick == 0 nt`
  (ligation junction on an exon-exon junction the other isoform lacks);
  `subject_bound(padlock_arm_3, on: sibling_targets())` measures an arm on the other isoform's cDNA
  (`upl.md` 5.1, 9.1, 9.2; ligation itself is not modelled).
- Direct RNA: site accessibility matters. Moving a PBCV-1 PLP 500 nt changed RCP counts threefold, and Lohman 2014
  reports faster RNA-templated ligation with A/T than with G/C at the donor (Schneider 2017). Test several sites.

## 5. Specificity

- One ligated PLP gives one RCP and one decoded spot. Nothing requires several probes to coincide, so every
  off-target ligation is a false spot carrying the gene's code. Filter per probe: `require target_mapped_genes <= 1`.
  Do not use the smFISH-style `pool_limit`.
- An off-target site needs (1) both arms to hybridize at the ligation temperature (a 15-nt arm alone is weak:
  the Pvalb arms compute to 35.5 and 48.1 °C under the HybISS ligation buffer with U-Probe's primer3), and
  (2) base-paired termini at the junction. Ligases discriminate most at the 3'-OH acceptor base
  (Schneider 2017: a 3'-terminal mismatch cut RCPs from 94 to 3 per cell). RNA-templated PBCV-1 ligation tolerates
  more mismatches (Krzywkowski 2017), so direct-RNA designs depend more on hybridization specificity (iLock improves it).
- multi_padlock_design rule: BLAST (word size 7, plus strand) of the 30-mer against RefSeq mRNAs, predicted
  XM/XR ignored. A hit in another gene rejects the target when it is longer than one arm (>50% coverage),
  more than 80% identical, and covers the ligation site +-5 nt. The target must also align perfectly to its own gene.
  In BLAST's output columns (lib/readblast.py): length > 15, pident > 80, qstart <= 10 and qend >= 21, so the hit
  spans nt 10-21 around the junction at nt 15|16. BLAST reports only hits below its default e-value of 10.
- The template approximates the rule with two Bowtie 1 searches, both filtered `<= 1`: `target_mapped_genes`
  (the whole 30-mer, within 2 substitutions) and `junction_mapped_genes` (nt 6-25, the 20 nt around the junction,
  the part `site.junction` of `parts: [...]`, so no helper oligo; within 1 substitution). Both kinds of hit meet the repo rule, and by an
  estimate with blastn's default 1/-2 scoring on a RefSeq-sized database BLAST reports them (E < 10). Not
  searched: hits of 16-19 nt, gapped hits, and more divergent hits that BLAST still reports. With 2 substitutions
  the 20-nt search would also flag hits BLAST does not report (it keeps 863 of the 1,195 published targets, 1,143
  with 1). On the Ensembl 113 transcriptomes 1,155 published targets pass the 30-mer search and 1,138 pass both;
  the 17 more removed hit genes such as Dtnbp1, Lrrc58, NFYC, WDR82, CNTNAP3 and DUSP14, or lncRNAs, retained
  introns and processed pseudogenes, many of which RefSeq (the repo's database) lacks.
- Expression: an off-target RNA that is absent cannot ligate. Add a `sample` and name it in `expression:` of each
  `mapped_genes` (`min_value`, e.g. TPM >= 1). A `min_fraction_of_target` threshold accepts false spots at roughly
  that fraction. `exempt: copies(...)` means that pseudogene or retrocopy signal counts as the target's.
- Not seen by `mapped_genes`: intronic or unannotated RNA (random-primed RT copies them too). Genomic DNA is a
  minor concern because it is double-stranded; in situ DNA detection needs restriction digestion and exonucleolysis (Mignardi 2015).

## 6. U-Probe template

Copy `templates/padlock_iss.upl` to `protocol.upl` (HybISS design, cDNA template). Key lines:

```upl
site = windows(
  mrna(transcripts: mane),     // whole mRNA, UTRs included; MANE Select, else Ensembl canonical
  length: 30 nt,               // 2 x 15-nt arms
  parts: [arm_3_end 5 nt, junction 20 nt, arm_5_end 5 nt]   // only for the junction search: nt 6-25 of the window
)
experiment {
  target cdna                  // the padlock binds first-strand cDNA: arms in sense, DNA/DNA
  hybridize padlock at hyb
}
part padlock_arm_5 = site[16 .. 30]     // mRNA sense (binds cDNA)
part padlock_arm_3 = site[1 .. 15]
oligo padlock = padlock_arm_5 + encoding.ID + "TCTACGAGTTTGCAGTCACG" + padlock_arm_3   // ID + anchor
conditions hyb_target_tm(sodium: 75 mM, magnesium: 10 mM, probe: 100 nM, formamide: 20 %)
measure target_tm = tm(site, at: hyb_target_tm, method: multi_padlock_design)   // 30-mer, repo formula and conditions
measure target_mapped_genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense)
measure junction_mapped_genes = mapped_genes(site.junction, method: end_to_end, mismatches: 1, strand: sense)
require target_tm in 65 C .. 75 C
require target_mapped_genes <= 1
require junction_mapped_genes <= 1
select {
  spacing(15 nt)
  take_evenly(5)
}
```

1. Replace the items listed under "Replace" in the template: `reference` (the reference needs its Bowtie 1
   transcriptome index (`uprobe-upl reference build`), or run with `--backend native`, which needs no Bowtie 1),
   `targets`, and one unique 20-nt `ID` per gene in the table `encoding`, taken from an orthogonal tag set. The
   anchor is a literal in `oligo padlock`; choose one of the six published anchors.
2. Optionally add a `sample` with an expression table (commented block in the template).
3. `uprobe-upl check protocol.upl`, then `uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 -t 8` (the targets
   are checked against the annotation when `run` binds the reference, error E0603).
4. Order the PLPs 5'-phosphorylated, or treat them with T4 PNK. For PLPs synthesised phosphorylated, declare it:
   `modify padlock(five_prime: phosphate)` (adds the column `padlock.modifications`; the template leaves it
   out to keep the table of the YAML template).

Variants (each checked with `uprobe-upl check`):

| Variant | Edit |
| --- | --- |
| Direct RNA (SplintR) | `part padlock_arm_5 = rc(site[1 .. 15])`, `part padlock_arm_3 = rc(site[16 .. 30])`; `target rna` in `experiment` (else `W0023`); set `conditions hyb` to the 37 °C ligation; an RCA primer next to the PLP is needed (see `mip-seq.md` for a padlock + primer layout) |
| Ke 2013 barcoded | `length: 36 nt`; `oligo padlock = padlock_arm_5 + "TCCTCTATGATTACTGACTGCGTCTATTTAGTGGAGCC" + encoding.bc + "CTATCTTCTTT" + padlock_arm_3`, `part padlock_arm_5 = site[19 .. 36]`, `part padlock_arm_3 = site[1 .. 18]`, 4-nt `bc` in the table `encoding`; parts `arm_3_end` and `arm_5_end` 8 nt each, so the junction part stays centred (18\|19) |
| Gap-fill | `length: 44 nt` + `parts: [arm3_site 20 nt, gap 4 nt, arm5_site 20 nt]`; `part padlock_arm_5 = site.arm5_site`, `part padlock_arm_3 = site.arm3_site`; these parts replace the junction one, so drop `junction_mapped_genes` and its `require` (and its name in `order(...)` and `summary(columns:)`) |

**U-Probe departs:**
- Tm model: none left. `target_tm` uses the repo formula (`method: multi_padlock_design`), so all 1,195
  published HybISS targets pass 65-75 °C; with primer3, the default, 327 (27%) did. Primer3 under the same
  conditions is 3.4 +- 1.5 °C lower (-3.2 to +7.5 °C, larger for AT-rich targets; correlation with GC -0.71),
  so no primer3 window is equivalent: the best 10-°C one (59.1-69.1 °C) keeps 1,110, and 60-73 °C keeps 1,121.
  Mouse Pvalb: 70.5 °C (primer3 67.2). All filters together (Tm, both specificity searches on Ensembl 113) keep
  1,138 of the 1,195 published targets; the previous template kept 314.
- Selection. HybISS picked 5 sites at random; the template spreads 5 sites evenly along the mRNA with `take_evenly`.
- Region. The repo uses the region common to all RefSeq variants; the template uses one reference transcript.
- Specificity. Two Bowtie 1 searches (30-mer, <= 2 substitutions; junction 20-mer, <= 1) approximate the BLAST
  junction rule (section 5), against the transcriptome of your reference instead of RefSeq mRNAs.
- Sequence filters. No homopolymer or low-complexity preference; add a `matches(...)` measure with `require not`
  excluding AAAA/CCCC/GGGG/TTTT if wanted (`measure homopolymers = matches(site, "A{4}|C{4}|G{4}|T{4}")`,
  `require not homopolymers`).
- Template. The arms suit a cDNA template only, and the template says so: `target cdna`. With it,
  `check` warns if an arm is written `rc(...)` (`W0023`), an added `duplex_dg`, `bound_fraction`
  or `offtarget_*` measurement of an arm is scored DNA/DNA against the cDNA strand, and
  `subject_bound(padlock_arm_3, on: transcript(...))` reads the transcript as its cDNA. For a
  direct-RNA padlock (SplintR, section 4) write `target rna` and build the arms from `rc(site)`:
  `padlock_arm_5 = rc(site[1 .. 15])`, `padlock_arm_3 = rc(site[16 .. 30])`. `uprobe-upl
  conditions` does not sweep a cDNA protocol yet. `arm_5_tm`/`arm_3_tm` are reported, not filtered.

## 7. Pitfalls

- Arm orientation: sense arms for a cDNA template (`target cdna`), rc arms for an RNA template (`target rna`); a
  swapped design binds nothing, and `check` reports it (`W0023`) when the `experiment` block names the padlock.
  In cDNA designs the 5' arm is the downstream half of the mRNA window. Without a 5' phosphate nothing ligates.
- Tm windows: apply 65-75 °C to the 30-nt arm pair under 75 mM K+ / 10 mM Mg2+ / 20% formamide, never to one arm
  or under 2x SSC, and with `method: multi_padlock_design`: under primer3 the window rejects most published
  targets (section 6).
- Gene-specific RT: a PLP site 3' of the RT primer on the mRNA lies outside the cDNA and is never detected.
- Direct RNA without an RCA primer: no target-primed RCA, no signal (Schneider 2017).
- Reusing IDs or anchors that pair with transcripts or with each other gives background RCPs and false codes.
  Check the backbone with `mapped_genes`/BLAST and the bridge set for cross-hybridization.
- `cds(...)` misses the 3'-UTR sites HybISS used. Keep `mrna(...)` unless the CDS is required.
- Fewer than 5 passing sites gives a `partial` run (`summary.json`); acceptable, HybISS also kept fewer.

## 8. Verification checklist

- [ ] Each PLP = arm_5 (15) + ID (20) + anchor (20) + arm_3 (15) = 70 nt (HybISS), with a 5' phosphate.
- [ ] arm_3 + arm_5 equals the target window in the reference mRNA (cDNA design), or its reverse complement (RNA design).
- [ ] The window lies on the intended transcript, in exons shared by the isoforms you want to count.
- [ ] `target_tm` in the chosen window under the stated conditions; the model (primer3 vs repo formula) is recorded.
- [ ] `target_mapped_genes == 1` with Bowtie 1 (<= 2 substitutions) and `junction_mapped_genes == 1` (<= 1 in the
      20 nt around the junction), with empty `.off_targets` columns; the off-targets of any exempted copies or
      unexpressed genes were reviewed.
- [ ] Sites at least 15 nt apart, up to 5 per gene; with gene-specific RT, every site within its primer's cDNA.
- [ ] IDs unique per gene; bridge probe = ID nt 2-18 + 2-nt linker + rc(readout); codes at Hamming distance >= 2.
- [ ] Backbone (ID + anchor) has no transcriptome hit and no strong hairpin with the arms.
- [ ] Arms are 15 + 15 as published; no Tm is derived per arm (`arm_5_tm`/`arm_3_tm` are reported only) and no extra Tm band is added: the window is the 30-nt `target_tm` under the repo's formula and conditions (75 mM monovalent, 10 mM Mg2+, 20 % formamide, 0.1 uM).
- [ ] Run last, with the file's own values (Gyllborg 2020: Tm 65-75 C, space between targets 15 nt, 5 per gene; no GC is published):

```bash
python <skill>/scripts/check_probes.py out/run1/<name>_probes.tsv --summary out/run1/summary.json \
    --transcripts <index dir>/transcript.fa \
    --sense padlock_arm_5 --sense padlock_arm_3 --tm 65 75 --tm-column target_tm --min-gap 15 --min-probes 5
```

## 9. References

- Nilsson 1994, Science. Padlock probes: circularizing oligonucleotides for localized DNA detection. doi:10.1126/science.7522346
- Banér 1998, Nucleic Acids Res. Signal amplification of padlock probes by rolling circle replication. doi:10.1093/nar/26.22.5073
- Larsson 2004, Nat Methods. In situ genotyping individual DNA molecules by target-primed rolling-circle amplification of padlock probes. doi:10.1038/nmeth723
- Larsson 2010, Nat Methods. In situ detection and genotyping of individual mRNA molecules. doi:10.1038/nmeth.1448
- Ke 2013, Nat Methods. In situ sequencing for RNA analysis in preserved tissue and cells. doi:10.1038/nmeth.2563 (Supp. Tables 4-6 used; Online Methods paywalled)
- Lohman 2014, Nucleic Acids Res. Efficient DNA ligation in DNA-RNA hybrid helices by Chlorella virus DNA ligase. doi:10.1093/nar/gkt1032
- Mignardi 2015, Nucleic Acids Res. Oligonucleotide gap-fill ligation for mutation detection and sequencing in situ. doi:10.1093/nar/gkv772
- Ke 2016, Hum Mutat. Fourth generation of next-generation sequencing technologies: promise and consequences. doi:10.1002/humu.23051
- Schneider 2017, RNA. Efficient in situ detection of mRNAs using the Chlorella virus DNA ligase for padlock probe ligation. doi:10.1261/rna.057836.116
- Krzywkowski 2017, Nucleic Acids Res. Fidelity of RNA templated end-joining by chlorella virus DNA ligase and a novel iLock assay with improved direct RNA detection accuracy. doi:10.1093/nar/gkx708
- Qian 2020, Nat Methods. Probabilistic cell typing enables fine mapping of closely related cell types in situ. doi:10.1038/s41592-019-0631-4
- Gyllborg 2020, Nucleic Acids Res. Hybridization-based in situ sequencing (HybISS) for spatially resolved transcriptomics in human and mouse brain tissue. doi:10.1093/nar/gkaa792
- Gyllborg & Nilsson, protocols.io. HybISS: Hybridization-based In Situ Sequencing. doi:10.17504/protocols.io.xy4fpyw
- Gyllborg, Yokota & Nilsson, protocols.io. In situ sequencing for RNA analysis in tissue sections. doi:10.17504/protocols.io.s8vehw6
- Lee 2022, Sci Rep. Direct RNA targeted in situ sequencing for transcriptomic profiling in tissue. doi:10.1038/s41598-022-11534-9
- Moldia/multi_padlock_design (readme.txt; lib/screenseq.py, readblast.py, distributeprobes.py, finalizeprobes.py, parmsa.py). https://github.com/Moldia/multi_padlock_design
