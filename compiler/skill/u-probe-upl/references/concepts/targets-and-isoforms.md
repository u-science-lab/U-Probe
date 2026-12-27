# Targets, regions and isoforms

Read this when you decide *where* on a gene the probes go: mature mRNA vs CDS vs UTR vs intron,
which transcript (MANE Select, Ensembl canonical, a listed isoform), isoform-specific designs, exon
junction windows, and short targets. UPL options: the source of `site = windows(...)` and its `transcripts:`,
`transcript` targets, and the `junction_*` and `subject_*` measurements (`references/upl/language.md`,
`references/upl/catalogue.md`).

## Region choices

| Region | UPL | Binds | Use when | Caveats |
| --- | --- | --- | --- | --- |
| Mature mRNA (5' UTR + CDS + 3' UTR) | `mrna(...)` | spliced RNA (and the exonic part of pre-mRNA) | counting mRNA molecules; most room for probes | 3' UTR length varies (alternative polyadenylation) |
| Coding sequence | `cds(...)` | CDS of coding genes; all exons of non-coding genes | reproducing a protocol that tiled the CDS (Raj et al. 2008 smFISH; seqFISH+, STARmap templates) | fewer sites; CDS is shared most with paralogs and processed pseudogenes |
| UTRs | `utr(...)` | 5'/3' UTR features | separating paralogs that share CDS; adding sites | no windows across junctions; genes without UTR features give none |
| Introns / pre-mRNA | `genome(...)` with the intron coordinates (a `region` target), or a literal `sequence` | nascent transcripts at the transcription site | transcription activity, nascent RNA, splicing kinetics | orientation and specificity need care (below) |
| Genomic locus (DNA FISH) | `genome(...)` | denatured DNA, either strand | chromatin tracing, Oligopaint | repeats; see `references/concepts/specificity.md` |

Evidence for these uses:
- smFISH on the coding region of one reference mRNA: Raj A et al. 2008 Nat Methods 5:877,
  doi:10.1038/nmeth.1253. U-Probe's smFISH template uses the whole mRNA instead, because paralogs and
  pseudogenes share coding sequence more than UTRs (README, measured on Ensembl 113: the reference mRNA
  gave six housekeeping genes 119 probes, the CDS of all isoforms 11, without an expression table).
- Isotype-specific actin 3' UTRs ("isotype specific but ... conserved in evolution"), used as
  isotype-specific probes: Ponte P, Gunning P, Blau H, Kedes L 1983 Mol Cell Biol 3:1783,
  doi:10.1128/mcb.3.10.1783-1791.1983.
- The opposite trade-off: an smFISH tissue protocol asks for about 1,054 nt of target for 48 x 20-nt
  probes and advises avoiding UTRs (Lyubimova A et al. 2013 Nat Protoc 8:1743, doi:10.1038/nprot.2013.109);
  UTRs vary between isoforms and can carry repeats. Check `.off_targets` when you include them.
- Regions shared by all spliced isoforms: seqFISH designs used "consensus regions of all spliced
  isoforms" (Eng CHL et al. 2017 Nat Methods 14:1153, doi:10.1038/nmeth.4500), U-Probe's seqFISH+
  template approximates them with the reference transcript's CDS.
- Alternative polyadenylation: ~54% of human and ~32% of mouse genes have alternative poly(A) sites
  (Tian B et al. 2005 Nucleic Acids Res 33:201, doi:10.1093/nar/gki158); proliferating cells shorten 3'
  UTRs (Sandberg R et al. 2008 Science 320:1643, doi:10.1126/science.1155390). Probes only in the distal
  3' UTR miss short-UTR isoforms.
- Intron probes label nascent RNA at transcription sites: "the intron spot marked the site of
  transcriptionally active genes" (about 16 x 20-nt probes in the first intron; Levesque MJ & Raj A 2013
  Nat Methods 10:246, doi:10.1038/nmeth.2372); exon + intron probe sets separate co- and
  post-transcriptional splicing (Vargas DY et al. 2011 Cell 147:1054, doi:10.1016/j.cell.2011.10.024);
  intron seqFISH used 25 probes on 5' introns (Shah S et al. 2018 Cell 174:363,
  doi:10.1016/j.cell.2018.05.035).

## Which transcript

Most human multi-exon genes are alternatively spliced (~92-95%; Wang ET et al. 2008 Nature 456:470,
doi:10.1038/nature07509; Pan Q et al. 2008 Nat Genet 40:1413, doi:10.1038/ng.259). The transcript
set decides which windows exist.

| `transcripts:` | Windows from | Pick it when |
| --- | --- | --- |
| `mane` | MANE Select (human); Ensembl canonical where there is none (other species, most ncRNAs) | default for human mRNA counting |
| `canonical` | GTF tag `Ensembl_canonical` (one per gene, all species in Ensembl) | non-human, or to match Ensembl's display |
| `["ENST..."]` | the listed transcripts (one per target needs to be listed) | a transcript the user names for a `gene` target (an isoform as a target of its own: `transcript NAME = "ENST..." of GENE`, below) |
| `all` (default) | union of every annotated transcript's exons | the most windows; input for the isoform analysis below (not a "shared by all isoforms" filter) |

- MANE Select: "a representative transcript for each human protein-coding gene", matched end to end
  between RefSeq and Ensembl/GENCODE (UTRs included) and aligned perfectly to GRCh38 (Morales J et al.
  2022 Nature 604:310, doi:10.1038/s41586-022-04558-8; v0.95 covered 18,584 genes, 97%; MANE v1.0 has
  19,062 MANE Select transcripts per NCBI's release file).
- Ensembl canonical: a single representative transcript per locus, replaced by MANE Select where
  available (Yates AD et al. 2020 Nucleic Acids Res 48:D682, doi:10.1093/nar/gkz966). Exists for all
  Ensembl species and non-coding genes.
- `all` includes retained-intron, NMD and fragmentary transcripts: windows can lie in sequence the
  reference mRNA does not have. README (Ensembl 113): with `all`, only 16-38% of the final probes of six
  housekeeping genes lay on the reference mRNA.
- `summary.json -> targets.<t>.transcripts` (`chosen_by`: `MANE_Select`, `Ensembl_canonical`, `listed`,
  `all`) records what was used; report it.
- The reference transcript and the method's windows come first; coverage of other isoforms only breaks
  ties between windows that both satisfy the method. Do not shorten probes, move off the reference or add
  requirements to reach isoforms the user did not ask for.

### Reference transcript with ~0 TPM

A transcript-level expression table can give the reference transcript (MANE Select or Ensembl canonical)
about 0 TPM while the gene is well expressed. That is weak evidence, not a reason to leave it: transcript
TPM of overlapping isoforms is an estimate. Salmon, for instance, infers abundances "given the collection of
ambiguously mapping sequenced fragments" with an EM algorithm (Patro R et al. 2017 Nat Methods 14:417,
doi:10.1038/nmeth.4197; kallisto and RSEM do the same), so reads that the isoforms share are split between
them by the model, not observed. MANE Select is by design one representative transcript per protein-coding
gene, an exact match between the Ensembl/GENCODE and RefSeq annotations (Morales J et al. 2022 Nature 604:310,
doi:10.1038/s41586-022-04558-8).
- Keep the units on sequence of the reference transcript. If the table suggests that another isoform carries
  the signal, choose windows the reference shares with the expressed isoforms: run on the reference, then
  check which units also lie on the expressed isoform with `check_probes.py --transcript TARGET=ID
  --transcripts transcript.fa` (units not on it fail).
- If the shared sequence holds fewer units than requested, keep the units it does hold and report the
  shortfall. Add units on other isoforms only as labelled extras, never in place of a unit that satisfies
  both; do not switch the whole design to another transcript.
- Do not add coverage requirements (for example a minimum share of the expressed isoforms' TPM) or arm-Tm floors
  the method does not publish to force the choice (SKILL.md rule 10).
- For the off-target rule the gene's total still counts: `min_fraction_of_target` uses the sum over all the
  target's transcripts, so a ~0 reference transcript does not make the relative threshold zero.

## Isoform-specific designs

A probe set is isoform-specific only if its windows lie in sequence that the other isoforms lack:
an isoform-unique exon (or exon part), or an exon-exon junction only that isoform has.
- Unique exons: tile them with a full probe set if long enough. Waks Z, Klein AM, Silver PA 2011 Mol
  Syst Biol 7:506, doi:10.1038/msb.2011.32 measured alternative splicing in single cells with one smFISH
  set per alternative terminal exon (tens to 96 x 20-nt probes; isoforms had to differ by > 800 bp). A
  constitutive-exon set in a second colour gives total mRNA.
- One target per isoform: `transcript NAME = "ENST..." of GENE` makes an annotated transcript a
  target of its own, so two isoforms of a gene are two targets of one protocol, each tiled over its
  own spliced sequence, with its own table row (barcode, initiator), its own
  count and its own rows in the output:
  ```upl
  targets {
    transcript RAC1_incl = "ENST00000356142" of RAC1 with junction incl
    transcript RAC1_skip = "ENST00000348035" of RAC1 with junction skip
  }
  site = windows(mrna(), length: 40 nt, parts: [up 20 nt, down 20 nt])
  measure to_junction = junction_distance(site.up, absent_from: sibling_targets())
  require to_junction == 0 nt        // the nick on a junction the other isoform target lacks
  ```
  (`compiler/examples/isoform_padlock.upl`; for padlocks on cDNA, with sense arms and `target cdna`,
  `compiler/examples/isoform_padlock_cdna.upl`.) One probe for each of an isoform's junctions,
  however many it has: name the junction with `measure junction = nearest_junction(site.up,
  absent_from: sibling_targets())` and select within it, `take_best(1, by: m ascending, per:
  junction)` (`compiler/examples/junction_groups.upl`). A transcript target tiles the whole isoform, shared
  exons included: put the probes on the unique part with the junction measurements (below), with
  `subject_*` against the other isoform, or by position (`start`, `end` against a per-target
  number). `transcripts:` chooses for `gene` targets only: leave it out when every target is a
  transcript (`E0537`). An id written with its version (`"ENST00000356142.3"`) is held to it: an
  annotation with another version stops the run (`E0609`); without a version the annotation's is
  taken and recorded in the lock file. A transcript of another gene than `of GENE` is `E0608`.
- Isoform specificity is measured against the other isoform by name, not by the gene-level
  measurements: `mapped_genes` counts genes, so other isoforms of the target gene are always "the
  target", and `offtarget_*` and `specificity` leave them out as the own gene. Write
  ```upl
  measure leak = subject_bound(probe, on: sibling_targets(), at: hyb)   // the other transcript targets of the gene
  require leak <= 5 %
  ```
  (`sibling_transcripts()`: every other annotated transcript of the gene; `transcript("ENST...",
  of: GENE)`: one that is not a target; catalogue, `subject_*`; `compiler/examples/
  isoform_specific.upl`; `at:` may be left out with an `experiment` block). `s` is the oligo, never the
  site (`E0550`). The number is one oligo on its strongest site of the
  other isoform: measure each arm of a padlock; ligation is not modelled. For transcript targets,
  `isoform_coverage()` (last select step) reports per target how many of its final units occur
  exactly in each transcript of the gene (`summary.json -> optimizer.isoform_coverage.<target>
  .isoform_probe_counts`): a count above 0 on the other isoform means those units are not
  specific. It is an exact-match count, not a binding model: a probe that binds the other isoform
  with a mismatch or with one arm is not seen. Say so when you report. It reads `rc(site...)`
  operands only: with a transcript target and other oligos (sense arms on cDNA) it is `E0538`; use
  `subject_*` there. With `gene` targets and `transcripts: all`, find unique sites from the table:
  1. Run with `transcripts: all`, the off-target requirement, and `spacing` (it merges the transcript
     lists of identical sites into the `transcripts` column).
  2. Keep rows whose `transcripts` contain only the wanted isoform(s). Check against the GTF that
     no other transcript of the gene contains the window (sites in overlapping but different exon
     entries are listed separately before `spacing`).
- `transcripts: ["ENST_wanted"]` alone is **not** isoform-specific: it tiles the whole isoform, shared
  exons included.
- Sites shared by all major isoforms (to count every isoform equally): the same `transcripts`
  analysis, keeping rows that list every isoform you care about.

## Repeats inside the target

A target with tandem or internal repeats (tandem-repeat genes, repeated domains) contains the same
window at several positions, and one oligo binds every copy. U-Probe treats it as one oligo:
- Identical windows of a target count once: `spacing` keeps such an oligo only if none of its sites
  is within the gap of a kept one and then occupies all of them, and `take_evenly` ranks it once.
  So spacing holds between oligos over all their sites, and the count is of distinct oligos.
- The kept row is written once, and `summary.json` gets a
  `multi_site_oligos` warning listing each such oligo of the final table. `scripts/check_probes.py` reports
  them, counts distinct oligos (`--min-probes`) and checks `--min-gap` over all their sites (from
  the transcript with `--transcripts`).
- A multi-site oligo adds signal per probe (it binds several copies); report them, and keep the others
  as the evenly spread set. A shortfall in distinct oligos is reported before any change of selection
  (`references/upl/troubleshooting.md`, "Repeats inside the target").

## Exon-exon junction windows

When a target has exactly one transcript (a `transcript` target, or a `gene` target for which
`transcripts:` selects one), `mrna`/`cds` tile its spliced
sequence, so windows also cross junctions (`segment` lists the joined exons, `;`-separated). Such
windows bind only the spliced RNA, not pre-mRNA or genomic DNA. README: ACTB's MANE mRNA gives 1,793
20-nt windows instead of 1,698 within exons (19 more per junction).
- A junction offers only (window length − 1) windows, overlapping each other: enough for one probe or
  one probe unit, not for a many-probe set. Junction-specific detection therefore suits single-probe-signal
  methods (padlock/RCA, a split pair spanning the junction), not smFISH-type pools.
- Selecting by junction: two cheap measurements of `site` or a site part (catalogue, "Exon-exon
  junctions"). `junction_distance(site.up)` is the distance from the end of the part to the nearest
  junction (`== 0 nt`: the part boundary is the junction, a padlock nick; `<= 6 nt`: near it);
  `junction_overhang(site)` is the shorter side of the junction inside the window (`>= 10 nt`: spans
  a junction with 10 nt on each side; `== 0 nt`: keeps off junctions).
  `absent_from: sibling_targets()` counts only the junctions the other isoform targets lack,
  `sibling_transcripts()` those no other annotated transcript of the gene has (strict: often none,
  note `W0606`), `transcript("ENST...", of: GENE)` a named one. The same junction means the same
  donor and acceptor in the genome; a junction that shares one side counts as different. That is a
  statement about the annotation: check binding to the other isoform with `subject_bound`.
- They need one transcript per target (`E0547` with `gene` targets and `transcripts: all`), the
  source `mrna` or `cds` (`E0546`: not `utr`, `genome`, a `sequence` or `region` target) and a
  genome reference: a reference registered from a transcriptome FASTA has no exon structure, and the
  run stops with `E0614` (the TSV filter on `segment` does not work there either).
- A gap between two exons shorter than `min_intron` (20 nt by default; `reference hg38(min_intron:
  30 nt)` sets it) is not a junction, since such annotated gaps are frameshifts or sequence
  corrections, not introns; the windows across it are cut as before, and the run lists the gaps
  (`W0607`).
- Off-target checks: `mapped_genes` searches spliced transcripts and handles junction windows;
  `mapped_sites` and `kmer_count` search the genome and do not (`references/upl/troubleshooting.md`).
- With `transcripts: all` or several transcripts per target, windows stay inside single exons.

## Introns and pre-mRNA in U-Probe

- `genome(...)` gives the reference **+ strand**. The probe must be the reverse complement of the
  RNA: for a gene on the + strand use `rc(site)`; for a gene on the − strand the RNA is
  `rc(site)`, so the probe is `site`. Getting this wrong labels nothing.
  Alternative: supply the intron as a literal `sequence` target in RNA sense and use `rc(site)`.
- `mapped_genes` searches only mature transcripts (`transcript.fa`); off-targets in other introns are
  invisible to it. Use genome-based checks for intronic windows: `mapped_sites` (local alignment, windows >= 22
  nt) and `kmer_count` (genome k-mer counts), plus repeat filtering; introns are repeat-rich (`references/concepts/specificity.md`).
- Nascent signal is a few molecules at one site: use many probes over the 5' part of long introns, or
  amplification.

## Short targets

Capacity bound: with window length w and gap g (the gap of `spacing`), a target of usable length L holds
at most about (L + g) / (w + g) non-overlapping windows, before requirements remove some.

| Design | w + g | Probes wanted | Usable sequence needed |
| --- | --- | --- | --- |
| smFISH 20 nt, gap 2 (Stellaris default) | 22 | 48 | ~1,050 nt |
| MERFISH 30 nt, gap 0 | 30 | 92 | ~2,760 nt |
| HCR v3 pair 52 nt, gap 3 | 55 | 20 pairs | ~1,100 nt |
| seqFISH+ 28 nt, gap 2 | 30 | 24 | ~720 nt |

Requirements (specificity, Tm, GC) typically remove a sizeable share of positions, so a ~1-kb mRNA rarely
yields 48 smFISH probes. For short or crowded targets, in this order:
1. Widen the region: `mrna` (UTRs) instead of `cds`; a single reference transcript tiles across junctions.
2. Smaller `spacing` gap down to the method's smallest published value. Report the shortfall of the
   published-length set first: a `length` range is not a rescue, because it changes the length of most of the
   set (`references/upl/troubleshooting.md`, "Length ranges are not a way to fill the count"); take
   another length only at sites where the standard one fails, and only inside the method's published range.
3. Rescue specificity losses legitimately: expression table, `exempt: copies(...)` (`references/concepts/specificity.md`).
4. Accept fewer probes if the method tolerates it (state the expected dimmer spots), or suggest an
   amplified method (HCR, padlock/RCA; `references/techniques/`) for very short RNAs: switch only if the
   user agrees. Never fill the count by loosening a published rule (SKILL.md rule 10).

## Common goals -> region

| Goal | Region and transcripts |
| --- | --- |
| Count mRNA molecules of a gene | `mrna` + `mane` (human) / `canonical` (other species); `cds` if reproducing a CDS-based protocol |
| Detect all isoforms equally | windows in exons shared by the major isoforms (`all` + `transcripts` analysis) |
| One isoform | its unique exons, or its unique junction with a single-probe-signal method (`junction_distance(..., absent_from: ...) == 0 nt`) |
| Two isoforms of a gene counted separately | one `transcript NAME = "ENST..." of GENE` target per isoform, probes on the unique exon or junction of each |
| Transcription sites / nascent RNA | introns (5' introns of long genes), with an exon set in a second colour |
| Paralog-rich family | `mrna` (UTRs diverge most); check `.off_targets` and `.copies` |
| Non-coding RNA | `mrna` (`cds` falls back to exons) with `canonical`/`mane` |
| Reporter, transgene, virus, fusion junction | literal sequence target (`sequence NAME = "ACGT..."`), RNA sense |
| Genomic locus | `genome(...)`, `region` coordinates |
