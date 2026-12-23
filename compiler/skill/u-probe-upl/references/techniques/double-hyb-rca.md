# Double-hybridization RCA (circle probe + amplification primer)

> Read this when: using or adapting U-Probe's `double_hyb_rca` template, deciding between it,
> `mipseq` (mip-seq.md) and `starmap` (starmap.md), or checking which way round the amplification
> primer must be built (its 3' end must sit on the circle, not on the RNA). General rules:
> `references/concepts/probe-architecture.md` (several probes per window), `references/concepts/specificity.md`.

## 1. What it is and when to choose it

`double_hyb_rca` is the RCA probe configuration of the U-Probe preprint (Zhang et al. 2026, which
shares authors with MiP-seq), shipped as `tests/data/double_hyb_rca.yaml` and
ported to a template. The preprint describes it as "a circle probe with target-complementary arms
flanking barcodes, plus an amplification probe referencing both the circle probe and target region".
Both oligos hybridize to the RNA ("double hybridization"):
- the **circle probe** (padlock) has two 13-nt arms that meet on the RNA and two 17-nt barcodes;
- the **amplification probe** (primer) binds the RNA next to the circle with its 5' part and binds
  barcode 2 of the circle with its 3' part, so it can prime rolling circle amplification (RCA).

The two-oligo geometry (13 + 13 arms, one skipped nt, 13-nt primer site in a 40-nt window) is that of
MiP-seq; the backbone is not. No published experiment, readout scheme or protocol is attached to
this exact layout (as far as could be checked), so treat it as a **design scaffold**, not a
validated protocol.

| Design | Ligation template / ligase | What the primer's 3' end binds | RNA sites | Readout |
| --- | --- | --- | --- | --- |
| STARmap SNAIL | primer tail (DNA splint, 6 + 6 nt) / T4 DNA ligase | padlock ends it just splinted | padlock 19-25 + primer 19-25 nt, gap 0-2 | SEDAL sequencing of a gene code |
| MiP-seq | RNA (13 + 13 arms) / SplintR | constant 11-nt backbone site TAGTGGAGCCT | 26 + 13 nt, gap 0-1 | pairwise SBL of B1/B2 (3 nt) |
| double_hyb_rca | RNA (13 + 13 arms) / not stated (needs an RNA-templated ligase, e.g. SplintR) | gene-specific barcode 2 (17 nt) | 26 + 13 nt, gap 1 | not stated (17-nt barcodes) |
| PLAYR | two probe tails template a backbone + insert / T4 DNA ligase | circle, from the 3'-OH of one of the two probes | two adjacent probes | insert-specific detection oligo |

Decision rule:
- Validated chemistry and SBL decoding with few rounds -> `mipseq`.
- Ligation templated by DNA (T4 ligase), longer 19-25-nt sites, STARmap workflow -> `starmap`.
- Single padlock on cDNA (RT first), HybISS readout -> `padlock_iss` (padlock-iss-hybiss.md), the
  one template that states `target cdna`; `double_hyb_rca` binds the RNA and stays an RNA design.
- `double_hyb_rca` only when you want this 17-nt-barcode layout (e.g. your own hybridization
  readout sequences) or a starting point for a custom two-oligo RCA design; then fix the items in
  sections 6-7 first.

## 2. Probe architecture

```text
RNA window (sense), nt 1..40, 5'->3':
  [arm site A: nt 1-13][arm site B: nt 14-26][nt 27, unbound][primer site: nt 28-40]

(a) Oligos, 5'->3'
circle_probe, 61 nt (needs a 5' phosphate for ligation; `modify`, section 7; not in the template):
5'-[part1 13]-[barcode1 17]-N-[barcode2 17]-[part3 13]-3'
   rc(nt 1-13)                                rc(nt 14-26)
amp_probe (template order amp_probe_part2 + "N" + rc(barcode2)), 31 nt:
5'-[part2 13]-N-[part1 17]-3'
   rc(nt 28-40)  rc(barcode2): pairs with the circle

(b) Bound (RNA written 3'<-5' so the oligos read 5'->3' above it)
      amp_probe                               circle 3' arm          circle 5' arm
 5'-[rc nt 28-40]-N-[rc(barcode2)]-3'    5'-[rc nt 14-26]-OH3' ^ 5'P-[rc nt 1-13]-3'
    |||||||||||||    (to barcode2)           |||||||||||||   junction  |||||||||||||
 3'-[nt 40 .. 28]-[27]------------------- [nt 26 ....... 14]---------[nt 13 ..... 1]-5'  RNA

(c) Old order in tests/data/double_hyb_rca.yaml ("{part1}N{part2}") -- do not use:
 5'-[rc(barcode2) 17]-N-[rc(nt 28-40) 13]-3'      3' end on the RNA, circle part at the 5' end
```

- part1 (the circle's 5' arm, `circle_probe_part1`) binds the 5' segment nt 1-13; part3 (3' arm,
  `circle_probe_part3`) binds nt 14-26. The 5'
  end sits on nt 13 and the 3'-OH on nt 14: **ligation junction between nt 13 and 14**.
- barcode2 (`circle_probe_part2_barcode2`) lies directly 5' of part3, so it leaves the RNA at nt 26,
  next to the primer's RNA part (`amp_probe_part2`,
  nt 28-40). The primer's 3' part pairs with it; Phi29 extends the **primer's 3' end around the
  circle**.
- Why the old order fails: a polymerase extends only a 3'-OH. With rc(barcode2) at the 5' end, the
  part paired with the circle cannot be extended, and the 3' end is paired with RNA nt 28, where any
  extension would copy RNA (and run into the circle's arm), never the circle. MiP-seq states the
  rule: "The 5' end of the RCA initiator primer is complementary to the 3' end of the targeting
  sequence (12-16 bp), and the 3' end is complementary to the padlock probe" (Wu 2023), and its
  published primers (e.g. Th-1-RCA-2 GCCTCTGGGCAGG-C-AGGCTCCACTA) and U-Probe's
  `tests/data/RNA_format.yaml` put the RNA part at the 5' end. The template uses that order.

## 3. Design parameters

| Parameter | Value | Unit | Source |
| --- | --- | --- | --- |
| Window | 40, step 20 | nt | U-Probe test protocol (overlap 20); U-Probe preprint, doi:10.64898/2026.04.12.717982 |
| Circle arms | 13 + 13, adjacent | nt | test protocol; same as MiP-seq (Wu 2024, doi:10.1038/s41551-024-01205-7) |
| Barcodes | 17 + N + 17 (placeholders) | nt | test protocol barcode lengths; sequences (unverified) |
| Primer | 13 (RNA) + N + 17 (rc barcode2) = 31 | nt | test protocol; orientation per Wu 2023, doi:10.1101/2023.01.07.523058 |
| Unbound nt between sites | 1 (nt 27) | nt | test protocol (primer site = `site[-13 .. -1]`) |
| Arm / primer-site Tm | 35-45 under 50 mM Na+, 50 nM, 0% formamide (the legacy 0.6 mM dNTP changes no Tm without Mg2+; the template sets 0) | C | test protocol (legacy U-Probe Tm conditions); criterion (unverified) |
| Same window, MiP-seq conditions | about +1.5 to +2.3 C vs legacy, i.e. ~37-47 | C | primer3 estimate (2x SSC, 10% FA, 30 nM) |
| Off-target genes | <= 1 on the 40-nt window (`n_mapped_genes`, Bowtie2) and <= 1 on the 26-nt arm site (`arm_mapped_genes`, Bowtie 1, 2 substitutions); both include the target | genes | template (U-Probe choice; the test protocol allowed <= 4) |
| Circle fold filter | none; `circle_fold_score` only orders (ascending) | kcal/mol | template (U-Probe choice; the test protocol's `<= 80` removed nothing, section 7) |
| Hybridization | 2x SSC, 10% formamide, 37 C | - | borrowed from MiP-seq (Wu 2023); (unverified) for this design |
| Ligation / RCA | SplintR 37 C; Phi29 30 C | - | borrowed from MiP-seq; (unverified) for this design |
| Region | CDS of MANE/canonical transcript | - | U-Probe choice; no published source |

## 4. Target region and template

- Template molecule: the RNA itself (both oligos are rc(RNA)); ligation on an RNA splint needs
  SplintR or another RNA-templated ligase (T4 DNA ligase is inefficient there, Lohman 2014).
- Region: `cds(...)` (U-Probe choice; the test protocol used `exon`, which in U-Probe means CDS).
  Switch to `mrna(...)` to include UTRs, as the `mipseq` template does.
- Isoforms: `transcripts: mane` designs on one reference transcript; windows may span its exon
  junctions and then bind only spliced RNA.

## 5. Specificity

- One ligated circle plus a primer gives one RCP, which is counted as a molecule: each unit must be
  free of expressed off-targets. The template requires `n_mapped_genes <= 1` and `arm_mapped_genes <= 1`
  (the test protocol's `<= 4` left up to 3 off-target genes per unit).
- An off-target needs the circle's 26-nt arm site ligated on one molecule; the primer must then
  reach the circle. In MiP-seq the 11-nt tail alone (Tm ~30 C under the hybridization conditions,
  primer3 estimate) needs the primer's RNA part, so the AND gate covers the whole 40-nt window. Here
  the 17-nt barcode2 duplex (Tm ~44-50 C for typical 17-mers, same estimate) may hold the primer on
  any ligated circle by itself, so specificity rests mostly on the **26-nt arm site and the junction**.
  The template therefore searches the arm site separately: `parts:` of `windows` splits `site` into
  `arm_site` (26 nt), `gap` (1) and `primer_site` (13), and `arm_mapped_genes` searches `site.arm_site`
  with Bowtie 1 (exhaustive within 2 substitutions; no helper oligo, so nothing extra is ordered).
- Bowtie2 on 40-nt windows flagged 97% of random windows with a site within 2 substitutions in
  another gene and listed 87% of those genes; its local alignment also reports partial hits of about
  25 nt or more, which covers an arm-site-only match. For an exhaustive search of the whole window
  set `n_mapped_genes` to `method: end_to_end, mismatches: 2` (the reference needs its Bowtie 1
  transcriptome index (`uprobe-upl reference build`), or run with `--backend native`, which needs
  no Bowtie 1; `arm_mapped_genes` needs it anyway).
- Add a `sample` named in `expression:` on each `mapped_genes` (unexpressed off-targets not counted)
  and `exempt: copies(...)` if needed.

## 6. U-Probe template

Copy `templates/double_hyb_rca.upl` to `protocol.upl`, then:

```bash
uprobe-upl check protocol.upl
uprobe-upl run protocol.upl -g genomes.yaml -o out/run1 -t 8
```

(`check` is static; the targets are checked against the annotation when `run` binds the reference,
error E0603.)

Key lines (`templates/double_hyb_rca.upl`):

```upl
targets {
  gene GAPDH with encoding GAPDH
}
table encoding(barcode1: seq, barcode2: seq) {
  GAPDH = ["NNNNNNNNNNNNNNNNN", "NNNNNNNNNNNNNNNNN"]   // 17-nt placeholders
}
conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 30 nM, formamide: 10 %)   // from MiP-seq
conditions hyb_tm1(sodium: 50 mM, probe: 50 nM)
site = windows(
  cds(transcripts: mane),
  length: 40 nt,
  step: 20 nt,
  parts: [arm_site 26 nt, gap 1 nt, primer_site 13 nt]   // only for the arm-site off-target search
)
part circle_probe_part1 = rc(site[1 .. 13])
part circle_probe_part2_barcode2 = encoding.barcode2
part circle_probe_part3 = rc(site[14 .. 26])
part amp_probe_part2 = rc(site[-13 .. -1])
oligo circle_probe = circle_probe_part1
  + encoding.barcode1
  + "N"
  + circle_probe_part2_barcode2
  + circle_probe_part3
// was "{part1}N{part2}" (rc(barcode2) first) in tests/data
oligo amp_probe = amp_probe_part2 + "N" + rc(circle_probe_part2_barcode2)
measure tm1 = tm(circle_probe_part1, at: hyb_tm1)
measure n_mapped_genes = mapped_genes(site, method: local, strand: sense)
measure arm_mapped_genes = mapped_genes(
  site.arm_site,
  method: end_to_end,
  mismatches: 2,
  strand: sense
)
require tm1 in 35 C .. 45 C          // tm2 (circle_probe_part3), tm3 (amp_probe_part2) alike
require n_mapped_genes <= 1
require arm_mapped_genes <= 1
select {
  spacing(0 nt)
  // least structured first
  order(circle_fold_score ascending, amp_fold_score ascending, tm1 ascending)
}
emit circle_probe, amp_probe
```

What to edit:
1. `table encoding`: real barcode1/barcode2 per gene (17 nt each, or your readout lengths).
2. Replace the literal `"N"` spacers in `circle_probe` and `amp_probe` with defined bases (a synthesized N is
   a degenerate mix; `check` does not warn here: `W0022` exempts a literal of `N` only, and table cells).
3. Optional `sample` with `expression:` on the `mapped_genes` measurements; `method: end_to_end`,
   `mismatches: 2` on `n_mapped_genes` too for an exhaustive search of the whole window.
4. `step: 1 nt` for more candidates (the `mipseq` template uses 1); keep `spacing`.
5. Decide sites per gene (`take_evenly(N)` after `spacing`) and region (`mrna(...)` if UTRs
   are allowed).
6. Once the barcodes are final, add a `circle_fold_score` threshold if you want one (section 7).

**U-Probe departs** (template vs its own test protocol): primer order reversed (the fix above);
`step: 20 nt` instead of `overlap: 20` (same windows); `cds(transcripts: mane)` instead
of `exon` on all transcripts; Bowtie2 (`method: local`) with `strand: sense` (the test used
`similarity_threshold_ratio: 0.75`) plus the Bowtie 1 search of the arm site; `n_mapped_genes <= 1`
instead of `<= 4`; no fold filter; `conditions hyb` borrowed from MiP-seq while
tm1-tm3 keep the legacy conditions (`hyb_tm1`) under which the 35-45 C window was set.
**U-Probe departs** (template vs MiP-seq): 17-nt gene-specific primer tail on barcode2 instead of
the constant 11-nt TAGTGGAGCCT site; a fixed 13-nt primer site; Tm and fold filters MiP-seq does not
state; `step: 20 nt` (the `mipseq` template scans every position).

## 7. Pitfalls

- `fold` in U-Probe is **-MFE** (ViennaRNA, RNA parameters, kcal/mol, at the `temperature` of its
  conditions), so
  it is >= 0 and higher means more structure, and `order(...)` lists it ascending: least structured first.
  The old `circle_fold_score <= 80` removed nothing: on 4,375 circle probes (875 human CDS windows x 5
  random 17-nt barcode pairs) the score was 14.3 (median), 21.0 (p90) and 37.2 at most. The template
  now requires nothing on it, because a threshold depends on the barcodes you choose;
  `require circle_fold_score <= 21 kcal/mol` would
  keep 90% of those probes. `order` runs last, so it changes only the output order, not which units
  are kept.
- Fold scores replace non-ACGU characters with A: with placeholder barcodes (all N) or literal N
  spacers, `circle_fold_score` and `amp_fold_score` describe poly-A, not your probe.
- `fold_score` (unsuffixed) measures `circle_probe_part1`, a 13-nt arm; nothing reads it, so the
  template leaves it commented out (it is not a column of the table).
- Tm windows are on the legacy conditions (`hyb_tm1`); do not compare them with Tm computed under
  `conditions hyb` (they differ by ~2 C here, more for other buffers).
- The circle needs a 5'-phosphate (order it or use T4 PNK). For a circle probe synthesised phosphorylated,
  declare it with `modify circle_probe(five_prime: phosphate)` (column `circle_probe.modifications`); the
  template leaves it out to keep the table of the YAML template.
- Do not loosen `n_mapped_genes` or `arm_mapped_genes` beyond 1: one unit makes one spot, so every
  off-target unit is a false molecule (the test protocol's `<= 4` kept units with 3 off-target genes).
- A gene-specific primer tail means one primer sequence per gene and barcode; barcode2 must also be
  unique enough that one gene's primer does not prime another gene's circle.

## 8. Verification checklist

- [ ] amp_probe = rc(RNA nt 28-40) + spacer + rc(barcode2), 5'->3' (RNA part at the 5' end).
- [ ] rc(part1) + rc(part3) = RNA nt 1-26, contiguous; junction 13|14; circle 5'-phosphorylated.
- [ ] barcode2 in the circle is immediately 5' of part3; primer tail = its exact reverse complement.
- [ ] No literal N left; barcodes are the intended readout sequences, not placeholders.
- [ ] `n_mapped_genes` and `arm_mapped_genes` = 1 per unit with the intended search method/expression table.
- [ ] Fold/Tm filters recomputed after barcodes are final; arm Tm near the hybridization temperature.
- [ ] Ligase (RNA-templated), hybridization and RCA conditions stated, and marked as borrowed.
- [ ] Run last (arm Tm 35-45 C under 50 mM Na+, 50 nM, no formamide is the unverified test-protocol criterion; windows overlap by design at `step: 20 nt`, so `--min-gap 0` flags them):

```bash
python <skill>/scripts/check_probes.py out/run1/<name>_probes.tsv --summary out/run1/summary.json \
    --transcripts <index dir>/transcript.fa \
    --binding circle_probe_part1 --binding circle_probe_part3 --binding amp_probe_part2 --tm 35 45 --min-gap 0
```

## 9. References

- Zhang Q, Cai H, Zhang J, et al. 2026, openRxiv (bioRxiv). Universal agentic probe design for
  imaging-based spatial-omics (U-Probe). doi:10.64898/2026.04.12.717982
- Wu X, Xu W, Deng L, et al. 2024, Nature Biomedical Engineering. Spatial multi-omics at subcellular
  resolution via high-throughput in situ pairwise sequencing. doi:10.1038/s41551-024-01205-7
- Wu X, Xu W, Deng L, et al. 2023, bioRxiv. Development of Multiomics in situ Pairwise Sequencing
  (MiP-Seq) for Single-cell Resolution Multidimensional Spatial Omics. doi:10.1101/2023.01.07.523058
- Wang X, Allen WE, Wright MA, et al. 2018, Science. Three-dimensional intact-tissue sequencing of
  single-cell transcriptional states (STARmap, SNAIL). doi:10.1126/science.aat5691
- Frei AP, Bava F-A, Zunder ER, et al. 2016, Nature Methods. Highly multiplexed simultaneous
  detection of RNAs and proteins in single cells (PLAYR). doi:10.1038/nmeth.3742
- Lohman GJS, Zhang Y, Zhelkovsky AM, Cantor EJ, et al. 2014, Nucleic Acids Research. Efficient DNA
  ligation in DNA-RNA hybrid helices by Chlorella virus DNA ligase. doi:10.1093/nar/gkt1032
