# Auditing existing probes (`uprobe-upl audit`)

Use when the user has probes already (a paper's supplementary table, a commercial pool, an old
lab set, a design edited by hand) and asks whether they are good, or why an experiment failed.
Full specification: `compiler/spec/audit.md`.

## Commands

```bash
# Against a protocol (the rules of the method): UPL or U-Probe YAML
uprobe-upl audit probes.tsv -p protocol.upl -g genomes.yaml -o audit
# Without one: the default checks on a reference; targets from the file or --target
uprobe-upl audit probes.fa -r GRCh38 --target ACTB GAPDH -o audit
uprobe-upl audit probes.fa -r GRCh38 --show-protocol   # print the default checks (UPL)
```

- Input: FASTA (`>name target=GENE`) or TSV/CSV with a sequence column (`sequence`, `seq`,
  `oligo`, ...; `--seq-column`), optional `name`, `target`, `index` (unit number), `start`
  (which copy of a repeat). A `*_probes.tsv` of `run` is read as it is.
- Probes from a paper: write a protocol from the method's technique file with the paper's
  published values (length, GC, Tm conditions), so the audit uses the method's rules. The
  default checks are generic.
- Not covered: design-level oligos (`oligo NAME per ...`: readout probes, bridges, primers). The
  audit works on the probes; it does not build, measure or check those oligos and says so
  (`W0032`). Their requirements and their reference check (`W0610`) are checked by `run`.
- `--build-missing` builds an index the checks need; `--backend native` (default) needs no
  external program.

## Reading the report

- Exit 0: no error; 1: at least one error (`--strict`: or a warning); 2: could not run.
- `audit.txt`: by probe (placement `TARGET:START-END as COLUMN`, then findings with protocol
  line and suggestion), then by issue (each rule, the probes failing it, the protocol excerpt).
  `audit.json` for scripts; `audit.tsv` one line per finding and probe;
  `<stem>_audit_probes.tsv` every measured value as a design table.
- Codes (`references/upl/diagnostics.md`, `E0820`-`W0828`):
  - `E0820` pairs with no target: wrong gene, wrong species, or a typo; the suggestion names
    where its site occurs, if anywhere.
  - `E0821` wrong orientation: an RNA probe given as the sense sequence. Use its reverse
    complement.
  - `E0824` pairs with another target of the protocol than stated; `E0825` stated target
    unknown.
  - `E0822` a requirement fails: value, bound, margin. For off-target counts the suggestion
    names the genes and mismatches.
  - `E0823` select-step conflict: overlapping windows, cross-hybridising pair, pool limit.
  - `W0820` mismatches to the target (SNP, other assembly, typo); `W0821` the oligo differs
    from the protocol's construction outside the binding region (readout, primer, spacer).
  - `W0824` count note, `W0825` duplicate, `W0828` repeat (the probe binds every copy).

## Rules

- Report every error with its value and bound; do not call a set "fine" with errors left.
- An audit of a design against its own protocol passes with the same table: if it does not,
  the sequences were changed after the run.
- Do not fix probes by hand: replace failing probes by a new run of the protocol, then audit
  the delivered set again.
