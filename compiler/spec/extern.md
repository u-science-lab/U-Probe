# External measurements and selection steps

Status: proposal, not implemented. It extends `upl.md`; where the two disagree, `upl.md` wins
until this is merged into it.

## 1. Purpose

Built-in measurements and selection steps live in one signature table inside the compiler.
Adding one means changing the compiler. This document defines how a measurement or a selection
step implemented **outside** the compiler (in any language) is declared in a UPL file, checked
like a built-in, and executed through a small protocol.

Typical uses: multi-strand thermodynamics with NUPACK, a laboratory's own scoring model, a
selection heuristic written in Python, a wrapper around an existing tool.

What stays true with externals:

- `check` needs no plugin installed. The UPL file declares the signature; types and units are
  checked from the declaration alone.
- `explain` shows external calls like built-in ones, marked `external`.
- The lock file records the plugin's name, version and content hash for every external result.
- A UPL file can never name a program to run. It names a **plugin**, and only plugins the user
  has registered on this machine can be resolved (section 6).

## 2. Declaring a plugin's interface

```upl
extern nupack {
  measure complex_dg(a: seq, b: seq, at: conditions, material: dna | rna = dna) -> kcal/mol
  measure pair_fraction(a: seq, b: seq, at: conditions) -> float
}

extern labtools {
  measure secondary_hits(s: seq, panel: int) -> int heavy reference
  step    thin_by_family(by: measure, max_per_family: int, seed: int)
}
```

Grammar additions:

```ebnf
Decl      = … | "extern" IDENT "{" { ExternSig } "}" .
ExternSig = "measure" IDENT "(" Params ")" "->" RetType { Flag }
          | "step" IDENT "(" Params ")" { Flag } .
Params    = [ Param { "," Param } ] .
Param     = IDENT ":" PType [ "=" Value ] .
PType     = "seq" | "int" | "float" | "bool" | UNIT | "conditions" | "measure"
          | IDENT { "|" IDENT } .                    (* a closed set of words *)
RetType   = "int" | "float" | "bool" | UNIT .
Flag      = "heavy" | "reference" | "per_target" .
```

- `UNIT` as a type means "a quantity of this dimension, delivered in this unit" (`nt`, `C`,
  `mM`, `kcal/mol`, …). The compiler converts written values to that unit before the call and
  treats the result as a quantity in the declared unit.
- A parameter with `= Value` has a static default, shown by `explain` like any other default.
- `conditions` passes a declared conditions block as a record of numbers in base units.
- `measure` (steps only) passes the values of an already computed measurement.
- Flags:
  - `heavy`: expensive; the planner computes it after all filters that do not depend on it.
    Without the flag a measurement is treated like a folding call (medium cost).
  - `reference`: the plugin also receives the paths of the bound reference (section 4.3). Such
    a measurement cannot be evaluated before binding.
  - `per_target` (steps only): the step is called once per target instead of once for the pool.

Calls use the plugin name as a namespace, so they cannot collide with built-ins:

```upl
measure dimer = nupack.complex_dg(probe_odd, probe_even, at: hyb)
require dimer >= -9 kcal/mol

select {
  spacing(2 nt)
  labtools.thin_by_family(by: genes, max_per_family: 2, seed: 1)
  take_evenly(20)
}
```

Static checks (new diagnostics): unknown plugin namespace; unknown function in a plugin;
argument type or unit mismatch; a `step` used in `measure` or the reverse; an external
measurement with flag `reference` used in a protocol without a reference; duplicate signature;
a declared signature that the installed plugin does not implement (reported at binding).

## 3. Semantic contract

A plugin must behave like a built-in of the same kind. The compiler relies on this.

**Measurements**

1. **Pure.** The result depends only on the arguments (and, with `reference`, on the reference
   content). Same input, same output, on any machine. No dependence on call order or batch
   composition.
2. Therefore the compiler may evaluate each distinct argument tuple once, reorder calls, split
   them into batches, run batches in parallel, skip candidates already removed, and cache
   results on disk keyed by (plugin hash, function, arguments).
3. One scalar result of the declared type per item. A plugin may return extra named **detail**
   values per item; they are written to the output table and cannot be used in `require` or
   `select`.
4. An item may fail with a message. The candidate is then removed and reported under one
   warning code with the plugin's message; a protocol can instead make failures fatal with the
   call argument `on_error: fail`.

**Selection steps**

1. The step receives the current candidates and returns a **subset of their identifiers**, in
   any order. It cannot add or change candidates. The compiler verifies this on every call.
2. Deterministic for fixed arguments; a step that uses randomness must take a `seed` parameter.
3. Later steps see only the returned candidates, in the returned order.

A plugin that cannot meet these rules (for example a web service whose answers change) is not a
valid plugin. The compiler does not try to detect impurity, except through the lock file:
`run --locked` recomputes a sample of cached external results and fails on a mismatch.

## 4. Wire protocol

One long-lived child process per plugin per run. Messages are JSON, one object per line
(UTF-8), requests on the plugin's standard input, responses on its standard output. Standard
error is forwarded to the log. Every request has an `id`; the response repeats it.

### 4.1 Handshake

```json
→ {"id":0,"op":"hello","protocol":1,"compiler":"0.1.0"}
← {"id":0,"ok":true,"plugin":"nupack","version":"0.3.1","protocol":1,
   "signatures":["measure complex_dg(a: seq, b: seq, at: conditions, material: dna | rna = dna) -> kcal/mol",
                 "measure pair_fraction(a: seq, b: seq, at: conditions) -> float"]}
```

Signatures are compared with the `extern` block after normalising whitespace. A function the
file declares but the plugin lacks, or with a different signature, is a binding error that
quotes both forms. Extra functions in the plugin are ignored.

### 4.2 Measurement batch

```json
→ {"id":7,"op":"measure","fn":"complex_dg",
   "args":{"material":"dna","at":{"temperature_c":37,"sodium_mM":975,"magnesium_mM":0,
                                   "dntp_mM":0,"probe_nM":4,"formamide_pct":30}},
   "items":[{"k":0,"a":"GAGG…","b":"CCTC…"},{"k":1,"a":"…","b":"…"}]}
← {"id":7,"ok":true,"results":[{"k":0,"v":-6.42},
                               {"k":1,"error":"sequence too short for model"}],
   "details":{"0":{"structure":"((..))"}}}
```

- `args` holds the arguments that are the same for the whole batch; `items` holds the
  per-candidate ones (all `seq` parameters). Batch size is chosen by the compiler.
- Numbers are in the declared units. Sequences are upper-case DNA letters as built.
- A whole-batch failure is `{"id":7,"ok":false,"error":"…"}` and stops the run.

### 4.3 Reference

With flag `reference`, the request carries
`"reference":{"name":"hg38","fasta":"…","annotation":"…","index_dir":"…","sha256":{…}}`. Paths
are read-only inputs.

### 4.4 Selection step

```json
→ {"id":9,"op":"step","fn":"thin_by_family",
   "args":{"max_per_family":2,"seed":1},
   "candidates":[{"id":"GAPDH:118","target":"GAPDH","start":118,"end":169,
                  "oligos":{"probe_odd":"…","probe_even":"…"},"by":1}, …]}
← {"id":9,"ok":true,"keep":["GAPDH:118","GAPDH:240"]}
```

A `measure` parameter appears in each candidate under the parameter's name.

### 4.5 Shutdown

`{"id":n,"op":"bye"}`; the plugin exits. The compiler kills a plugin that does not answer
within the per-request timeout (default 600 s, set per plugin at registration).

## 5. Writing a plugin

The protocol is small enough to implement directly. A helper package for Python is planned so
that a plugin is a few lines and its `extern` block is generated, not typed:

```python
from upl_plugin import Plugin, Seq, Conditions, KcalPerMol

p = Plugin("nupack", version="0.3.1")

@p.measure
def complex_dg(a: Seq, b: Seq, at: Conditions, material: str = "dna") -> KcalPerMol:
    ...

if __name__ == "__main__":
    p.run()          # speaks the wire protocol
                     # `python plugin.py --describe` prints the extern block
```

Existing Python code in U-Probe 0.7.0 (for example the three probe-set optimisers) can be
exposed this way without being rewritten.

## 6. Registration and trust

A UPL file may come from another person or from an agent. Running it must not run a program the
user did not choose.

- Plugins are registered per user: `uprobe-upl plugin add NAME -- COMMAND [ARGS…]`, stored in
  the user's configuration with the resolved executable path and its content hash.
- `extern NAME { … }` resolves only against that registry. An unregistered name is a binding
  error with the registration command as the hint. There is no lookup on `PATH`.
- `uprobe-upl plugin list` and `plugin describe NAME` (prints the `extern` block reported by the
  plugin) help an agent write the declaration correctly.
- A plugin runs with the user's own rights; the compiler does not sandbox it. Registration is
  the trust decision.

## 7. Effect on the compiler

- Built-ins and externals share one signature representation in the checker, and one execution
  interface in the executor (`fn measure_batch(fn, args, items) -> results`). A built-in is an
  in-process implementation of the interface; an external is a proxy that speaks section 4.
- Plan nodes carry, for every measurement: cost class, whether it needs the reference, and
  whether it is external. The existing passes (dead measurement elimination, filter ordering,
  deduplication, batching) apply to externals unchanged, because of the contract in section 3.
- Optional first-party features with heavy or restrictively licensed dependencies (ViennaRNA
  folding is the first candidate) can ship as plugins, keeping the main binary self-contained.

## 8. Not in this version

- External sources for `windows(…)` and external oligo-building functions.
- Plugins that return new candidates or modify sequences.
- Sandboxing; remote plugins.
- Streaming of very large candidate sets to selection steps (the whole set is sent at once).
