# Targeted ExSeq: barcoded padlocks ligated on RNA in expanded tissue

> Read this when: designing or checking targeted expansion sequencing (ExSeq) padlocks, 2 x 16-nt
> arms joined by SplintR on the RNA, gene barcodes read by in situ sequencing in an expanded gel.
> Related: `padlock-iss-hybiss.md` (direct-RNA padlocks, section 6), `mip-seq.md` (SplintR padlock
> plus an RNA-bound primer); rules in `references/concepts/probe-architecture.md`, `specificity.md`.

## 1. What it is and when to choose it

Alon 2021: tissue RNA is anchored to a swellable gel with LabelX, the sample is expanded,
re-embedded in a non-expanding gel (3.3x linear, Tissue Preparation Step 17) and its carboxylates
passivated so enzymes work in the gel. Targeted ExSeq hybridizes barcoded padlocks to the
anchored RNA, ligates them on the RNA with SplintR (PBCV-1 DNA ligase; no RT), primes Phi29 RCA
with a universal primer on the padlock backbone, and reads the gene barcode by in situ sequencing
(Illumina SBS or SOLiD). Yield: ~62% of HCRv3.0-ExFISH for the same gene in the same cells
(slope 0.62, r = 0.991, 60 HeLa cells, 8 padlocks/gene; main text, Fig. 4B, SM).

Untargeted ExSeq (random-primed RT, cDNA circularization, reads matched to ex situ sequencing)
designs no probes; U-Probe has nothing to do there.

Choose it for subcellular maps of tens to ~300 genes (panels of 42, 35 and 297 genes) in intact
tissue. Without expansion, see `padlock_iss` (HybISS) or `mipseq`.

## 2. Probe architecture

```text
RNA window 5'->3':  [nt 1-16][nt 17-32]           ligation junction between nt 16 and 17
Padlock, 74 nt, 5' phosphate (/5Phos/):
5'P-[arm_5 16][AAA][SOLiD BC 7][TCTCGGGAACGCTGAAGACGGC 22][Illumina BC 7][AAA][arm_3 16]-OH 3'
    rc(nt 1-16)                 backbone: RCA primer site                       rc(nt 17-32)
RCA primer, 18 nt:   TCTTCAGCGTTCCCGA*G*A   = rc(backbone nt 1-18), * phosphorothioate
SBS primer, 22 nt:   TCTCGGGAACGCTGAAGACGGC = backbone; binds the amplicon, reads the Illumina BC
QC detection oligo:  /5Cy3/TCTCGGGAACGCTGAAGA
AKT1, NM_001014432 nt 264-295 (repo worked example, 5' UTR site):
5'P-tcggccttccctaagc AAA AGAACCA TCTCGGGAACGCTGAAGACGGC TGCGACA AAA tttgacccaggctggc-3'
```

- Arms are rc(RNA): rc(arm_5) + rc(arm_3) is the window, contiguous; the 5'-P pairs nt 16, the
  3'-OH nt 17. Checked here: all 5,259 panel padlocks of Table S10 map so to their RefSeq mRNA.
- Arms are target-dependent, barcodes gene-dependent; spacers and backbone are constant. The RCA
  primer binds the padlock only (unlike MiP-seq's RNA-bound primer). The ligated circle is wound
  around the gel-anchored RNA (32 bp; Library Prep Step 9), so no post-fixation (SM).

## 3. Design parameters

| Parameter | Value | Unit | Source |
| --- | --- | --- | --- |
| Homology region | 32 = 2 x 16, no gap | nt | SM "Probe Design - Homology"; Fig. S12 |
| Probe length | 74 = 2n + 10 (n = 32); AAA spacers fill it | nt | Probe Generation Step 13.2 |
| Arm GC | 40-65 each | % | SM; Step 9.2 `GC_RANGE` |
| Arm Tm | both arms above a per-gene floor: cortex 55, lowered to >= 52 for genes with < 6 probes; hippocampus 50; repo example 55/53/52 | C | SM; Step 7; example_genelist.xlsx |
| Tm model | MATLAB oligoprop, mean of Tm methods 2-6, DNA/DNA, 0.3 M salt, 100 nM | - | screen_homology_physical.m l.34-35, 59-62 |
| Arm Tm difference | <= 8 (repo only) | C | Step 9.2 `MAX_TM_SEPARATION` |
| Sequence | no run of >= 5 identical bases; repo: all 4 bases present | - | SM; screen_homology_complexity.m |
| Structure | no hairpin (stem >= 7, loop 6) or dimer >= 10 in the 32-mer | - | SM; screen_homology_physical.m l.71 |
| Gap between windows | brain >= 5; repo and cancer panel >= 0 | nt | SM; Homology.m `SPACER_LENGTH`; cancer gaps from 0 (computed here) |
| Probes per gene | cortex <= 8, hippocampus <= 16 (random picks); cancer 9-16 stated (Table S10: 7-16, 212/297 genes at 16); repo <= 16, first passing from the 5' end | - | SM; Assembly.m l.461 |
| Hybridization | 2x SSC, 20% formamide, 37 C overnight; 100 nM/probe suggested (paper: ~162, 100, ~32) | - | SM; Library Prep Step 8 |
| Ligation | SplintR 1.25 U/uL, 1x SplintR buffer, 4 C 6 h, then fresh mix 37 C overnight (protocol: 6 h) | - | SM; Step 9 |
| RCA | primer 500 nM, wash buffer, 37 C 2 h; Phi29 1 U/uL, 4 C 6 h, then 30 C overnight + 40 uM aminoallyl-dUTP; BS(PEG)9 cross-link | - | SM; Steps 10-12 |

The SM lists "melting temperature for both 16-mer halves > threshold" among exclusion criteria;
the code and the published arms (primer3 medians 55-57 C at 0.3 M Na+, 100 nM; computed here)
show it is a floor.

## 4. Barcodes and readout

- One logical code (digits 0-3) per gene, shared by all its padlocks.
- Brain (Illumina SBS, 4 rounds): R4 = (R1 + R2 + R3) mod 4; only perfect 4-base matches kept.
  Illumina BC = code mapped 0/1/2/3 -> A/C/G/T (padlock sense) + 3 unread bases that vary between
  a gene's probes (Table S10). Code 2222 (Rgs5) was dropped in silico as a simple repeat.
- Cancer (SOLiD, 5 primers): DNABarcodes, length 7, Hamming distance 3 (one error corrected);
  the same logical code in colour space (SOLiD BC) and base space (Illumina BC).
- Repo: `utilities/prioritizedBarcodeLibrary.csv`, 326 length-7 codes, distance 3; its 58
  priority-1/2 codes keep distance 2 in positions 1-4 (4-round runs). Full code: 7 SBS rounds.
  Assign codes so each round's colours are balanced, weighted by expression (Step 6).
- SOLiD BC depends on the dibase specification (default `embedded_len4`; the cancer panel used the
  sequential one): compute it with the repo, never by hand.

## 5. Target region and specificity

- Window search on the whole RefSeq mRNA, UTRs included (Homology.m l.154-159). For several
  variants take the one sharing most exons (Step 2); > 1.5 kb usually yields 16 probes.
- SM rule: reject a window whose BLAST hit in another transcript is > 12 nt and spans the
  junction by >= 3 nt each side. Repo: blastn plus strand, E <= 0.05, species RefSeq mRNAs; reject
  on an HSP with >= 13 identities covering nt 13-20 (>= 4 nt each side); hits naming "(GENE" or
  the accession (own pseudogenes, e.g. KRT17P1) pass; Step 10 re-BLASTs for manual review.
- One ligated padlock gives one read: filter each probe (`<= 1`), never pool off-targets.

## 6. U-Probe

Nearest template: `padlock_iss` in its direct-RNA form (`padlock-iss-hybiss.md` section 6). Not
`mipseq`: no primer binds the RNA. Copy `templates/padlock_iss.upl`, set `reference` and `targets`, then replace
these declarations (the copy checked with no error and no warning):

```upl
table encoding(SOLiD: seq, Illumina: seq) {
  AKT1 = ["AGAACCA", "TGCGACA"]   // code 3212010, repo worked example
}                                 // and: gene AKT1 with encoding AKT1
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 100 nM, formamide: 20 %)
conditions hyb_arm_tm(sodium: 300 mM, probe: 100 nM)   // replaces hyb_target_tm
experiment {
  target rna                      // replaces `target cdna`: ligated on the RNA
  hybridize padlock at hyb
}
site = windows(
  mrna(transcripts: mane),
  length: 32 nt,
  parts: [flank_5 6 nt, junction 20 nt, flank_3 6 nt]   // junction search only: nt 7-26
)
part padlock_arm_5 = rc(site[1 .. 16])
part padlock_arm_3 = rc(site[17 .. 32])
oligo padlock = padlock_arm_5
  + "AAA"
  + encoding.SOLiD
  + "TCTCGGGAACGCTGAAGACGGC"
  + encoding.Illumina
  + "AAA"
  + padlock_arm_3
modify padlock(five_prime: phosphate)   // synthesised phosphorylated; column `padlock.modifications`
// measure: replace all but target_mapped_genes, junction_mapped_genes
measure arm_5_gc = gc(padlock_arm_5)
measure arm_3_gc = gc(padlock_arm_3)
measure arm_5_tm = tm(padlock_arm_5, at: hyb_arm_tm)
measure arm_3_tm = tm(padlock_arm_3, at: hyb_arm_tm)
measure arm_tm_diff = spread(arm_5_tm, arm_3_tm)
measure homopolymers = matches(site, "A{5}|C{5}|G{5}|T{5}")
// require: drop target_tm; keep the two mapped_genes requirements (<= 1)
require arm_5_gc >= 0.40
require arm_5_gc <= 0.65
require arm_3_gc >= 0.40
require arm_3_gc <= 0.65
require arm_5_tm >= 50 C
require arm_3_tm >= 50 C
require arm_tm_diff <= 8 C
require not homopolymers
select {
  spacing(0 nt)      // 5 nt for the brain panels
  take_evenly(16)    // 8 for the cortex panel
  order(target_mapped_genes ascending, junction_mapped_genes ascending)
}
// no target_gc, target_tm left
summary(
  columns: [arm_5_tm, arm_3_tm, arm_tm_diff, target_mapped_genes, junction_mapped_genes],
  report: rna
)
```

Run on a toy genome of the repo's three example mRNAs (Bowtie2 there), it rebuilt the published
AKT1 padlocks at nt 264, 629 and 980 base for base. Use Bowtie 1 (the reference needs its Bowtie 1
transcriptome index (`uprobe-upl reference build`), or run with `--backend native`, which needs no
Bowtie 1).

**U-Probe departs:** Tm: primer3 floor 50 C at 300 mM Na+/100 nM stands in for oligoprop's 52-55;
it keeps all 334 cortex, 4,348/4,353 cancer and 486/540 hippocampus padlocks (48 keeps all;
computed here). Specificity: Bowtie 1 on the transcriptome (32-mer <= 2, junction 20-mer <= 1
substitutions), not BLAST on RefSeq; add `exempt: copies(...)` to tolerate own pseudogenes. Selection:
`take_evenly` spreads sites; the repo takes the first 16 from the 5' end, the brain panels random
ones. No hairpin/dimer screen, no all-four-bases test.

**Stated, not designed:** the 5' phosphate is the `modify` line above (order /5Phos/). The RCA
primer and the QC oligo exist once: `oligo rca_primer per design = "TCTTCAGCGTTCCCGAGA"` with
`modify rca_primer(internal: [phosphorothioate(after: [16, 17])])`, `oligo qc_oligo per design =
"TCTCGGGAACGCTGAAGA"` with `modify qc_oligo(five_prime: fluorophore("Cy3"))`; they are not emitted
and go to `<protocol>_design_oligos.tsv`. ExSeq's per-gene Tm floor (section 3): `require arm_5_tm
>= 55 C` (and `arm_3_tm`) with `relax when count < 6 { level { require arm_5_tm >= 52 C  require
arm_3_tm >= 52 C } }`, or a `min_tm: C` column of `encoding` read as `require arm_5_tm >=
encoding.min_tm` (a column bound cannot be relaxed, `E0525`).

**U-Probe cannot:** generate or assign these codes (base-4 with checksum, DNABarcodes, colour
balance; `codebook` builds binary and pseudocolour readout codes, not barcode bases); convert
codes to SOLiD dibase barcodes; anything of expansion (LabelX, gels, passivation), sequencing
or decoding (ExSeqProcessing).

## 7. Pitfalls

- Sense arms (HybISS cDNA layout) bind nothing on RNA; arm_5 is rc of the upstream half. Targeted
  ExSeq padlocks are ligated on the RNA (SplintR): an RNA design. `padlock_iss` says `target cdna`
  in its `experiment` block; left in, `check` warns (`W0023`): write `target rna` (section 6).
- No 5' phosphate, no circle. Missing RCA primer, no amplicon.
- Codes: low-complexity codes look like artefacts (2222); 4-round codes need the checksum or the
  58-code subset (distance 2); the SOLiD BC must match the specification the sequencing uses.
- Short mRNAs give few probes (3 of 300 cancer genes dropped as too short).

## 8. Verification checklist

- [ ] Each padlock = 16 + AAA + 7 + backbone 22 + 7 + AAA + 16 = 74 nt, ordered /5Phos/.
- [ ] rc(arm_5) + rc(arm_3) equals the 32-nt window on the intended transcript.
- [ ] Arm GC 40-65%, arm Tm floor met with its model and conditions recorded, |dTm| <= 8.
- [ ] `target_mapped_genes` and `junction_mapped_genes` = 1 with Bowtie 1; off-targets reviewed.
- [ ] Codes unique, distance >= 3 (7 rounds) or checksum/distance 2 (4 rounds); Illumina BC =
      code mapped A/C/G/T; SOLiD BC from the repo; all padlocks of a gene share the code.
- [ ] Probes per gene (8-16) and spacing recorded; shortfalls named.
- [ ] Run last, with the file's own values (arm GC 40-65 %; the Tm 50 C floor is U-Probe's stand-in at 300 mM Na+, 100 nM, for oligoprop's 52-55; gap 0, or 5 for the brain panels):

```bash
python <skill>/scripts/check_probes.py out/run1/<name>_probes.tsv --summary out/run1/summary.json \
    --transcripts <index dir>/transcript.fa \
    --binding padlock_arm_5 --binding padlock_arm_3 --gc 0.40 0.65 --tm 50 100 --tm-column arm_5_tm --tm-column arm_3_tm \
    --min-gap 0 --min-probes 8
```

## 9. References

- Alon S, Goodwin DR, Sinha A, et al. 2021, Science 371:eaax2656. Expansion sequencing: spatially
  precise in situ transcriptomics in intact biological systems. doi:10.1126/science.aax2656 (PMC
  author manuscript PMC7900882 with Supplementary Materials (SM) text and Tables S9/S10 used).
- Sinha A, Chen F, Alon S, Boyden E 2021, protocols.io. Targeted ExSeq -- Probe Generation V.2.
  doi:10.17504/protocols.io.byrbpv2n
- Sinha A, Wassie AT, Chen F, Cui Y, Boyden E 2021, protocols.io. Targeted ExSeq -- Sequencing
  Library Preparation. doi:10.17504/protocols.io.bgp7jvrn
- Cui Y, Sinha A, Boyden E 2021, protocols.io. Targeted ExSeq -- In Situ Sequencing (Illumina
  Chemistry). doi:10.17504/protocols.io.bgs4jwgw; collection doi:10.17504/protocols.io.b2e4qbgw
- Sinha A, Cui Y, Alon S, Wassie AT, Chen F, Boyden E 2021, protocols.io. Targeted ExSeq --
  Tissue Preparation V.2. doi:10.17504/protocols.io.b2emqbc6
- anusinha/TargetedExSeqProbeGen, commit 2fe7748 (Homology.m, Assembly.m, screen_homology_*.m,
  utilities/). https://github.com/anusinha/TargetedExSeqProbeGen
