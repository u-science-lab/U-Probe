# UPL in one page

UPL describes an oligonucleotide probe design. A file is a list of declarations in any order;
line breaks do not matter; `//` starts a comment. Full specification: `upl.md`.

```ebnf
File   = "protocol" IDENT [STRING] { Decl } .
Decl   = "reference" Name
       | "targets" "{" { ("gene" Name | "region" STRING | "sequence" Name "=" STRING)
                         { "with" IDENT Name } } "}"
       | "table" IDENT "(" IDENT ":" Type { "," IDENT ":" Type } ")" "{" { Name "=" "[" Cells "]" } "}"
       | "conditions" IDENT Args | "sample" IDENT Args
       | "site" "=" "windows" Args
       | "part" IDENT "=" Expr | "oligo" IDENT "=" Expr | "modify" IDENT Args
       | "measure" IDENT "=" Call
       | "require" Cond
       | "select" "{" { Call } "}"
       | "emit" IDENT { "," IDENT }
       | "summary" Args .
Type   = ("seq" | "int" | "float") [ "[" INT "]" ] .      Name = IDENT | STRING .
Call   = IDENT Args .   Args = "(" [ Arg { "," Arg } ] ")" .   Arg = [ IDENT ":" ] Value .
Value  = Expr [ ".." Expr ] | IDENT QUANTITY [ ".." QUANTITY ] | IDENT ("ascending"|"descending")
       | "[" Value { "," Value } "]" | "{" Name ":" Value { "," Name ":" Value } "}" .
Expr   = Term { "+" Term } .   Term = Unary { "mod" Unary } .   Unary = ["-"] Postfix .
Postfix= Primary { "." IDENT | "[" Expr [ ".." Expr ] "]" } .
Primary= IDENT | "site" | Call | STRING | INT | FLOAT | QUANTITY | "(" Expr ")" .
Cond   = And { "or" And } .  And = Not { "and" Not } .  Not = ["not"] Atom .
Atom   = "(" Cond ")" | Expr [ ("<"|"<="|">"|">="|"==") Expr | "in" Expr ".." Expr ] .
```

`from "source"` may follow any declaration, target, table row, argument or select step; it
records where a value comes from and changes nothing.

Rules that are easy to get wrong:

- Quantities carry units: `20 nt`, `37 C`, `390 mM`, `2.6 nM`, `-33 kcal/mol`; `10 %` = `0.10`.
  Every length in nucleotides needs `nt`; counts are plain integers. `tm >= 37` is an error.
- Nothing has a default: give every argument listed below unless marked `?`.
- `site` is the window on the target, sense strand; its parts are `site.NAME`. A probe that
  binds RNA is `rc(site)`.
- Slices are 1-based and inclusive: `site[1 .. 13]`, last 13 nt `site[-13 .. -1]`.
  List elements of a table column are 0-based: `code.readouts[(index + 1) mod 4]`.
- `TABLE.column` reads the row the target binds with `with TABLE ROW`.
- `index` (0, 1, 2, ... along each target after selection) may be used in `part`/`oligo` only;
  nothing that depends on it can be measured for `require` or `select`.
- Measurement functions are called only in `measure`; `require` and `select` use the names.
- All `require`s apply first; `select` steps then run top to bottom.
- Every `oligo` must be listed in `emit`. Use `part` for named pieces.
- Keywords cannot be names: `protocol reference targets gene region sequence with table
  conditions sample site part oligo modify measure require select emit summary from and or not
  in mod ascending descending`.

Functions (`s` = a sequence expression; `?` = optional):

```
windows(SOURCE, length: L | L .. L, step: L, parts?: [name L, name L .. L, ...])
  SOURCE: mrna(transcripts: T) | cds(transcripts: T) | utr(transcripts: T)      T: all | canonical | mane | ["ENST..."]
          genome(masked: keep | drop, mask?: "file.bed") | literal()
conditions N(temperature?: C, sodium?: mM, magnesium?: mM, dntp?: mM, probe?: nM, formamide?: %)
sample N(file: "path", level: genes | transcripts, ids: ["col"], value: "col", min_value: x,
         min_fraction_of_target?: x, absent: count | ignore)
modify OLIGO(five_prime?: M, three_prime?: M, internal?: [disulfide(after: n), phosphorothioate(after: n)])
  M: phosphate | hydroxyl | fluorophore("dye")
rc(s)  reverse(s)                                                      -> seq
gc(s)  base_fraction(s, bases: "A", positions?: a .. b)                -> float 0-1
length(s)  start(site)  end(site)                                      -> nt
max_homopolymer(s, bases: "ACGT", positions?:)  max_window_count(s, bases:, window: L, positions?:)  -> int
tm(s, at: CONDITIONS, method: primer3 | multi_padlock_design | merfish_design | oligominer)         -> C
  primer3 reads sodium, magnesium, dntp, probe, formamide
fold(s, at: CONDITIONS)  rna_dna_dg37(s)                               -> kcal/mol   (fold reads temperature)
self_match(s)                                                          -> float
mapped_genes(s, method: end_to_end | local, mismatches: 0-3 (end_to_end only), strand: sense | antisense | both,
             exempt?: copies(kmer: L, shared: x), binding?: [site.a, site.b + site.c], max_gap?: L,
             expression?: SAMPLE)                                      -> int (genes with a site, target included)
mapped_sites(s)  kmer_count(s, k: L, strand: both | sense | antisense) -> int
spread(m1, m2, ...)                                                    -> max - min, type of m1
matches(s, "regex")                                                    -> bool
select steps:
  spacing(L, prefer?: m)                       min gap between kept sites, first fit from the 5' end
  pool_limit(m, max_per_gene: n)               m: mapped_genes measurements
  cross_hybridization(identity: x, coverage: x, min_length: L, strategy: by_degree | by_larger_region,
                      oligos: [...], allow: [within_unit(a, b), across_pool(a, b)])
  take_evenly(n?, per_target?: {GENE: n})      take_uniform(n?, per_target?:, by: {m: weight},
                                                 normalize: minmax | zscore | none, iterations: n, seed: n)
  avoid_clusters(m, on_target: {"chr:s-e": ["chr:s-e"]}, density: x, upstream: L, downstream: L,
                 overlap_target: true | false)   m: a mapped_sites measurement; genome source only
  order(m ascending, n descending)             isoform_coverage(min_probes: n)   (last; evaluation only)
summary(columns: [m, ...], stats: [count, mean, std, min, max, median, q25, q75, range],
        report: rna | dna | none, embed_raw: true | false)
```

Complete example (HCR v3 split-initiator pairs):

```upl
protocol hcr_v3 "HCR v3.0 split-initiator probe pairs"
reference hg38
targets {
  gene GAPDH with amplifier B1
  gene ACTB with amplifier B2
}
table amplifier(init_odd: seq, spacer_odd: seq, spacer_even: seq, init_even: seq) {
  B1 = ["GAGGAGGGCAGCAAACGG", "AA", "TA", "GAAGAGTCTTCCTTTACG"]
  B2 = ["CCTCGTAAATCCTCATCA", "AA", "AA", "ATCATCCAGTAAACCGCC"]
} from "insitu_probe_generator v0.3.2"
conditions hyb(temperature: 37 C, sodium: 975 mM, magnesium: 0 mM, dntp: 0 mM,
               probe: 4 nM, formamide: 30 %) from "Choi 2018, SI S2.1"
site = windows(mrna(transcripts: mane), length: 52 nt, step: 1 nt,
               parts: [left 25 nt, gap 2 nt, right 25 nt])
part odd_binding = rc(site.left)
part even_binding = rc(site.right)
oligo probe_odd = amplifier.init_odd + amplifier.spacer_odd + odd_binding
oligo probe_even = even_binding + amplifier.spacer_even + amplifier.init_even
measure odd_tm = tm(odd_binding, at: hyb, method: primer3)
measure even_tm = tm(even_binding, at: hyb, method: primer3)
measure genes = mapped_genes(site, method: end_to_end, mismatches: 2, strand: sense,
                             binding: [site.left, site.right])
require genes <= 1
require odd_tm >= 37 C and even_tm >= 37 C
select {
  spacing(2 nt) from "Choi 2018 SI probe tables"
  take_evenly(20)
  order(genes ascending)
}
emit probe_odd, probe_even
summary(columns: [odd_tm, even_tm, genes], stats: [count, mean, std, min, max],
        report: rna, embed_raw: false)
```
