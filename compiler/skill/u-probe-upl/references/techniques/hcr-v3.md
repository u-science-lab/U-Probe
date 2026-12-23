# HCR v3.0 split-initiator probe pairs

Read this when a user asks for HCR / HCR v3 / HCR RNA-FISH probes, needs enzyme-free signal
amplification (embryos, thick or autofluorescent tissue, flow cytometry), or must assign B1-B5
amplifiers. Covers pair geometry, initiator halves and spacers, pair counts and buffers.

## 1. Method and when to choose it

- Each probe pair binds a 52-nt RNA window: two 25-nt sites with a 2-nt gap. Each probe carries half
  of a 36-nt HCR initiator; only when both bind side by side is the full initiator formed, which
  triggers polymerization of two dye-labelled 72-nt hairpins (H1, H2; 60 nM each).
- Split initiators give "automatic background suppression": a probe bound alone cannot amplify.
  Choi 2018 measured ~50-fold suppression in situ (~60-fold in gels).
- Choose it for: whole-mount embryos, thick or autofluorescent tissue, low-abundance RNA, 1-5 targets
  at once (one amplifier each; 10-plex with spectral imaging, Schulte 2024), quantitative relative
  expression (qHCR, overnight amplification) or single-molecule dots (dHCR, 45-90 min amplification).
- Do not choose it for >~10 genes in the same sample (see `merfish.md`, `seqfish-plus.md`).

## 2. Probe architecture (5' -> 3')

```
odd probe  (45 nt): 5'-[initiator half 1, 18][spacer, 2][rc(window nt 1-25), 25]-3'
even probe (45 nt): 5'-[rc(window nt 28-52), 25][spacer, 2][initiator half 2, 18]-3'

bound on the RNA (initiator halves meet over the 2-nt gap):
mRNA      5'-[ nt 1 .............. 25 ][26-27][ nt 28 ............. 52 ]-3'
odd        3'-[ binding 25            ]-sp-+  +-sp-[ binding 25       ]-5'   even
                            init half 1 (18)    init half 2 (18)
```

- The odd probe binds the 5' (upstream) segment of the window and carries the FIRST 18 nt of the
  initiator at its 5' end; the even probe binds the 3' segment and carries the LAST 18 nt at its
  3' end (Choi 2018 SI S4 probe-table headers; confirmed on all published human pairs).
- Pairs are numbered along the mRNA (1/2, 3/4, ...). Amplifier halves and spacers (Choi 2014 SI S6
  initiators, split 18/18; spacers as in every Choi 2018 probe set):

| Amplifier | Half 1 (odd, 5' end) | Odd spacer | Even spacer | Half 2 (even, 3' end) |
| --- | --- | --- | --- | --- |
| B1 | GAGGAGGGCAGCAAACGG | AA | TA | GAAGAGTCTTCCTTTACG |
| B2 | CCTCGTAAATCCTCATCA | AA | AA | ATCATCCAGTAAACCGCC |
| B3 | GTCCCTGCCTCTATATCT | TT | TT | CCACTCAACTTTAACCCG |
| B4 | CCTCAACCTACCTCCAAC | AA | AT | TCTCACCATATTCGCTTC |
| B5 | CTCACTCCCAATCTCTAT | AA | AA | CTACCCTACAAATCCAAT |

## 3. Design parameters

| Parameter | Value | Conditions / note | Source |
| --- | --- | --- | --- |
| Binding length | 25 nt per probe | | Choi 2018, doi:10.1242/dev.165753 |
| Gap within a pair | 2 nt (pair footprint 52 nt) | Table S1 model target; all published pairs | Choi 2018 SI |
| Initiator | 36 nt, split 18 + 18 | B1-B5 orthogonal | Choi 2014, doi:10.1021/nn405717p |
| Spacer | 2 nt, amplifier-specific (table above) | | Choi 2018 SI S4 |
| GC / Tm / homopolymer | none stated | published sets: GC 8-96 % (median 52 %), runs up to 13 nt | Choi 2018 SI (parsed) |
| Spacing between pairs | 2 nt in the published sets (54-nt grid) | not stated as a rule | Choi 2018 SI (parsed) |
| Pairs per target, qHCR | 20 ("we recommend using 20 split-initiator probe pairs") | Fig. 3 tested 5, 10, 20 | Choi 2018 Discussion |
| Pairs per target, dHCR | >= 25 preferred (Choi 2018); >= 30 (Molecular Technologies FAQ) | maximize for single molecules | Choi 2018; moleculartechnologies.org/info/faq |
| Probe hyb. buffer | 30 % formamide, 5x SSC, 9 mM citric acid pH 6.0, 0.1 % Tween 20, 50 ug/mL heparin, 1x Denhardt's, 10 % dextran sulfate | | Choi 2018 SI S2.1.4 |
| Probe concentration | 4 nM each probe (qHCR); 10 nM (dHCR, Choi 2018) vs 16 nM (MI RNA-FISH Rev11) | e.g. 1.2 pmol / 300 uL, 0.4 pmol / 100 uL, 4 pmol / 1 mL | Choi 2018; MI protocols |
| Hybridization | 37 C, overnight (12-16 h); prehyb 30 min 37 C | | Choi 2018 |
| Probe wash | buffer above minus Denhardt's and dextran; 37 C, 4 x 5 min (cells) / 4 x 15 min (embryos); then 5x SSCT RT | FFPE (MI): graded 75/50/25/0 % wash buffer in 5x SSCT, 15 min each | Choi 2018; MI FFPE Rev1 |
| Amplification | 5x SSC, 0.1 % Tween 20, 10 % dextran sulfate; hairpins 60 nM each, snap-cooled (95 C 90 s, 30 min RT, separate tubes) | RT, overnight (qHCR) or 45-90 min (dHCR) | Choi 2018; MI |

Signal versus probe-set size (Choi 2018 Tables S10-S11, chick Sox10): v3 background stays flat
(29, 26, 28 for 5, 10, 20 pairs) while signal-to-background rises 28 -> 42 -> 65; v2 standard probes
(full initiator on each probe) lose S/B as probes are added (7.8 -> 2.0).

Community tools disagree on filters Choi 2018 never set; none is canonical:

| Tool | GC | Spacing | Pairs | Specificity |
| --- | --- | --- | --- | --- |
| insitu_probe_generator (Kuehn 2022) | none | >= 3 nt in code ("skips >= 2 bp" in paper) | all, or cap 33 | optional blastn-short of the 52-mer |
| HCRProbeMakerCL | optional, default 0-100 % | >= 3 nt | cap 36 | BLAST flags only |
| gofflab HCRProbeDesign | 45-55 % | 0 nt | 20 | Bowtie2 genome, 1 hit |
| JeffLeeLab HCRv3_probe_design | 40-60 %, Tm 60-90 C | 3 nt | max 33 | blastn, 1 gene |
| Easy_HCR (Elagoz 2022) | ends not GC/CG | as insitu_probe_generator | >= 20, cap 33 | |

## 4. Target region

- Whole mRNA, UTRs included: Choi 2018 designed on NCBI mRNAs; 9 of the 10 human ACTB pairs lie in
  the 5' or 3' UTR (likely to avoid the other actin isoforms), GAPDH/PGK1/BRAF sets reach the 3' UTR.
- Use the reference transcript (`transcripts: mane`). Isoform-specific set: make the isoforms
  `transcript` targets (`transcript RAC1_b = "ENST00000356142" of RAC1 with amplifier B1`; source
  `mrna()`: `transcripts:` is for `gene` targets, `E0537`) and keep
  pairs on what the others lack: `junction_overhang(site, absent_from: sibling_targets()) >= 10 nt`,
  or a low `subject_bound(probe_odd_binding, on: sibling_targets(), at: hyb)` for one half
  (`references/concepts/targets-and-isoforms.md`).
- Short RNAs: a 20-pair set needs >= 20 x 54 = ~1,080 nt of usable sequence; 5-10 pairs still work
  but with lower S/B.
- Introns / nascent RNA: same pair design on `genome()` intervals (not covered by the template).

## 5. Specificity

- Unit of specificity = the pair. One probe alone does not amplify, so a 25-nt off-target match of
  one probe matters little. A pair that binds an off-target RNA side by side DOES amplify, and every
  amplified pair is a bright dot in dHCR, so no expressed off-target RNA may hold both halves, each
  within 2 substitutions. The template searches each 25-nt half on its own (`binding: [site.left, site.right]`):
  a search of the whole 52-nt window within 2 substitutions would count the mismatches of both halves
  together and pass an RNA where each half has 2. This is stricter than smFISH, where one off-target
  probe is invisible.
- Paralogs and pseudogenes: put pairs in UTRs or divergent regions; check `target_mapped_genes.off_targets`.
- Cross-talk between targets: only through amplifier choice; B1-B5 are orthogonal.

## 6. U-Probe template: `hcr_v3`

```bash
cp <skill>/templates/hcr_v3.upl protocol.upl
```

```upl
targets {
  gene GAPDH with amplifier B1
}
table amplifier(init_odd: seq, spacer_odd: seq, spacer_even: seq, init_even: seq) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
}
site = windows(mrna(transcripts: mane), length: 52 nt, parts: [left 25 nt, gap 2 nt, right 25 nt])
part probe_odd_binding = rc(site.left)
part probe_even_binding = rc(site.right)
oligo probe_odd = amplifier.init_odd + amplifier.spacer_odd + probe_odd_binding
oligo probe_even = probe_even_binding + amplifier.spacer_even + amplifier.init_even
conditions hyb(temperature: 37 C, sodium: 975 mM, probe: 4 nM, formamide: 30 %)   // 5x SSC
measure odd_tm = tm(probe_odd_binding, at: hyb)
measure even_tm = tm(probe_even_binding, at: hyb)
measure target_mapped_genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense,
                                           binding: [site.left, site.right])   // each half within 2 substitutions
require target_mapped_genes <= 1
require odd_tm >= 37 C    // each half: at least the hybridization temperature
require even_tm >= 37 C
select {
  spacing(2 nt)     // pairs 2 nt apart, as the Choi 2018 sets
  take_evenly(20)
}
```

What to edit:
- `targets` and the `amplifier` table (`with amplifier ROW`): one amplifier per target imaged together; copy halves and spacers from
  the table in section 2 (the template ships B1 and B2 only). Or `import hcr from "std:encoding"`:
  rows B1-B5 with columns `odd`, `spacer_odd`, `spacer_even`, `even` and the hairpins `h1`, `h2`
  (72 nt, Choi 2014 SI S6, dyes omitted); then `gene X with hcr B3`, `hcr.odd + hcr.spacer_odd +
  probe_odd_binding`, and `experiment { hybridize probe_odd, probe_even at hyb  amplify hcr }` (without `amplify
  hcr`: `E0855`; `check` prints the patent notice `W0850`).
- `take_evenly(N)`: 20 for qHCR; 25-30+ for dHCR (all passing pairs if fewer).
- Add a `sample` and `expression: NAME` on `target_mapped_genes` so only expressed off-target genes remove pairs.
- Off-target search: the reference needs its Bowtie 1 transcriptome index (`uprobe-upl reference
  build`), or run with `--backend native`, which needs no Bowtie 1 (the search is exhaustive within 2
  substitutions per half). A pair amplifies only when both halves bind, so the per-half search
  (`binding:`) is the check that matters; `max_gap: N nt` additionally requires the two sites to lie
  next to each other on the off-target RNA (unset: anywhere on one transcript, the conservative
  choice). A second `mapped_genes` measurement with `method: local` (Bowtie2) on the whole window can add indels and partial matches.

Template departures:
- Spacing: not a departure; `spacing(2 nt)` keeps pairs at least 2 nt apart, as in the Choi
  2018 sets (the community tools in section 3 use 3 nt).
- Off-targets: each half searched with Bowtie 1 within 2 substitutions; an off-target gene counts
  when both halves have a site on one of its transcripts (Choi 2018 states no search criterion).
- No GC or homopolymer filter (as Choi 2018); `odd_tm` and `even_tm` have a floor at the 37 C
  hybridization temperature under the template's conditions (5x SSC, 30 % formamide, 4 nM). The 224
  halves of the Choi 2018 human sets have 29.7-73.0 C under them (5th percentile 37.8 C); the floor
  rejects 9 of the 112 published pairs (6 at 35 C, 3 at 33 C).

## 7. Pitfalls

- Swapped halves: half 1 always on the odd (5'-window) probe's 5' end, half 2 on the even probe's
  3' end. Mixing halves of different amplifiers in one pair gives no signal.
- Spacers are amplifier-specific (B1 even = TA, B4 even = AT); do not reuse B1 spacers for B4.
- Amplifier names beyond B5 (B7, B9-B17 from Wang et al. 2018 bioRxiv; B6-B10 from Molecular
  Technologies) may not denote the same sequences; get sequences from the supplier's documentation.
- Molecular Instruments' current "HCR Gold" amplifiers (X1-X10) are proprietary; custom pairs need
  matching public initiators (B1-B5) and hairpins (both in `std:encoding`, section 6).
- Ordering: tool caps (33/36 pairs) follow IDT oPool price tiers, not biology.
- Repeats in 3' UTRs (Alu, poly(A)-rich stretches) give windows with many hits; they are filtered,
  which can leave short UTR-rich genes with few pairs.

## 8. Checklist

- [ ] Odd = 45 nt `half1 + spacer + rc(left 25)`; even = 45 nt `rc(right 25) + spacer + half2`.
- [ ] Windows 52 nt, pairs non-overlapping, gap 2 nt inside each pair.
- [ ] Each target has its own amplifier; halves and spacers match that amplifier's row.
- [ ] 20 pairs (qHCR) or >= 25-30 (dHCR) per target, or the shortfall reported.
- [ ] `target_mapped_genes` = 1 for every pair (or off-targets unexpressed / copies of the target).
- [ ] Buffer plan: 30 % formamide, 5x SSC, 4 nM per probe, 37 C overnight; hairpins 60 nM snap-cooled.
- [ ] No GC, Tm or homopolymer filter beyond the published sets (section 3); do not add one without comparing the yield.
- [ ] Run last (Choi 2018 states no GC or Tm window; the Tm floor is U-Probe's, the 2-nt spacing that of its sets):

```bash
python <skill>/scripts/check_probes.py out/run1/<name>_probes.tsv --summary out/run1/summary.json \
    --transcripts <index dir>/transcript.fa --min-gap 2 --min-probes 20 --tm 37 100
```

## 9. References

- Choi HMT et al. 2018. Third-generation in situ hybridization chain reaction: multiplexed, quantitative, sensitive, versatile, robust. Development 145:dev165753. doi:10.1242/dev.165753
- Choi HMT, Beck VA, Pierce NA. 2014. Next-generation in situ hybridization chain reaction: higher gain, lower cost, greater durability. ACS Nano 8:4284-4294. doi:10.1021/nn405717p
- Schwarzkopf M et al. 2021. Hybridization chain reaction enables a unified approach to multiplexed, quantitative, high-resolution immunohistochemistry and in situ hybridization. Development 148:dev199847. doi:10.1242/dev.199847
- Schulte SJ et al. 2024. HCR spectral imaging: 10-plex, quantitative, high-resolution RNA and protein imaging in highly autofluorescent samples. Development 151:dev202307. doi:10.1242/dev.202307
- Kuehn E et al. 2022. Segment number threshold determines juvenile onset of germline cluster expansion in Platynereis dumerilii (insitu_probe_generator). J Exp Zool B 338:225-240. doi:10.1002/jez.b.23100
- Elagoz AM et al. 2022. Optimization of whole mount RNA multiplexed in situ HCR ... octopus embryonic neurogenesis (Easy_HCR). Front Physiol 13:882413. doi:10.3389/fphys.2022.882413
- Molecular Instruments protocols (mammalian cells on slide Rev6/Rev11, zebrafish Rev7, FFPE Rev1): files.molecularinstruments.com
