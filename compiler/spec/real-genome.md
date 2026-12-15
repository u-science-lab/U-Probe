# Check on a real genome (GRCh38, GENCODE v47)

The differential suites use small synthetic references. This is the record of one run of
the shipped templates on the human genome, Python `uprobe run` against
`uprobe-upl run -p <template>.yaml` (YAML mode, `uprobe` profile), both with 8 threads.
The job script is `tools/real_genome_parity.sbatch` (site-specific paths; a Slurm cluster),
the comparison `tools/real_genome_compare.py`.

- Date 2026-12-15; compiler commit 2bdad85; U-Probe main at 1c0e89c.
- x86-64 Linux (AMD EPYC 9754, glibc 2.17). Python 3.12.2, numpy 1.26.4, pandas 2.3.2,
  primer3-py 2.4.0, ViennaRNA 2.7.0 (Python) and RNAfold 2.5.1; Bowtie 1.2.2, Bowtie 2 2.5.4,
  Jellyfish 2.2.10.
- Reference: GRCh38.p14 genome FASTA (706 sequences), GENCODE v47 annotation
  (77,114 genes, 385,659 transcripts). Indexes were built by Python in an earlier run.
- The three mouse templates were run on the human orthologue (TH, PVALB, ALDOC).

| Protocol | Targets | Final table | Python | Compiler |
|---|---|---|---|---|
| smfish_stellaris | GAPDH | byte-identical, 6 rows | 63 s, 3.0 GB | 5.8 s, 0.57 GB |
| hcr_v3 | GAPDH, ACTB | byte-identical, 22 rows | 65 s, 3.0 GB | 5.2 s, 0.57 GB |
| merfish | GAPDH | byte-identical, 7 rows | 62 s, 3.0 GB | 5.6 s, 0.56 GB |
| seqfish_plus | GAPDH | no probe on either side (exit 3) | 64 s | 5.5 s |
| mipseq | TH | byte-identical, 2 rows | 92 s, 3.0 GB | 16.7 s, 1.2 GB |
| padlock_iss | PVALB | byte-identical, 5 rows | 61 s, 3.0 GB | 6.1 s, 0.56 GB |
| starmap | ALDOC | byte-identical, 4 rows | 70 s, 3.0 GB | 5.6 s, 0.57 GB |
| double_hyb_rca | GAPDH | no probe on either side (exit 3) | 64 s | 6.2 s |
| smfish_stellaris, 20 genes | see script | byte-identical, 697 rows | 133 s, 3.1 GB | 18.9 s, 0.95 GB |
| oligopaint | chr19:10000001-10050000 | byte-identical, 650 rows | 158 s, 3.8 GB | 73.8 s, 3.6 GB |
| seqfish_plus | LMNB1, TOP2A, MKI67, EGFR | byte-identical, 96 rows | 67 s, 3.1 GB | 5.6 s, 0.57 GB |
| double_hyb_rca | LMNB1, TOP2A, MKI67, EGFR | byte-identical, 75 rows | 65 s, 3.0 GB | 7.2 s, 0.82 GB |

Times are wall-clock for the whole process, indexes already built.

What this run found (an earlier run of the same day, compiler commit c0bca1c):

- `kmer_count` with `locus_only` was not implemented; the Oligopaint template failed.
  Fixed in 2bdad85 (`scope: locus`).
- With 20 genes the compiler took 170 s (Python 123 s): the work after the aligner
  returned grew badly with the number of hits. Fixed in 042c5cf; 18.9 s here, of which
  17.4 s is the `target_mapped_genes` step.
- primer3 Tm last digit: with fused multiply-add (as on arm64) 14 Tm cells of hcr_v3
  differed from Python by one ulp on x86-64; with plain arithmetic the table is
  byte-identical. The kernel now selects by architecture (`UPL_TM_FMA` overrides).

The last two rows are a second job (`tools/real_genome_parity2.sbatch`): the two templates
give no probe for GAPDH on either side (their off-target filters remove every candidate of
a gene with pseudogene copies), so they were run on four genes without such copies, with
generated readouts and barcodes in place of the `N` placeholders. The `fold_score` column
of double_hyb_rca is identical although Python used ViennaRNA 2.7.0 and the compiler
RNAfold 2.5.1.

Not covered: the mouse genome; `--raw` tables; genome-wide Jellyfish tables; the UPL
profile; other target sets.
