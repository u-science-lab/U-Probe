# Imports and libraries

Status: implemented (`upl-syntax/src/import.rs`, `upl-check/src/import.rs`,
`upl-front/src/import.rs`). This document adds one declaration (`import`) and one kind of file
(a library) to `upl.md`. It answers open question 3 of `DESIGN.md` section 10.

```upl
// lab/readouts.upl
library readouts "Readout sequences and hybridization buffer of the lab"

table readout(arm: seq, channel: int) {
  R1 = ["ATCCTCCTTCAATACATCCC", 1]
  R2 = ["ACACTACCACCATTTCCTAT", 2]
} from "Lab order 2026-03, plate 2"

conditions hyb(temperature: 37 C, sodium: 390 mM, probe: 5 nM, formamide: 30 %)

part spacer = "TT"
```

```upl
// import_demo.upl
protocol import_demo

import readout, hyb, spacer from "lab/readouts.upl"

targets {
  sequence reporter_a = "ATGGCGTTCAGG..." with readout R1
}

site = windows(literal(), length: 25 nt)
oligo probe = rc(site) + spacer + readout.arm
measure probe_tm = tm(site, at: hyb)
require probe_tm >= 37 C
emit probe
```

Both files are in `compiler/examples/`.

## 1. Why, and why only this

A lab orders its readout sequences once and hybridizes in one buffer. Without imports every
protocol carries a copy of the table and of the conditions, and the copies drift apart. An
import shares the **data** of a protocol (tables, conditions, constant sequences and plugin
interfaces) and its **templates** (`upl.md` section 20): expressions with parameters, such as
the layout of a probe. It shares nothing that reads the importing protocol. The design keeps the goals of `DESIGN.md` section 3.1:

- **One form, explicit names.** `import NAME, ... from "file.upl"` is the only form: no
  wildcard, no alias, no qualified name. Every name used in a file is written in that file,
  once, either by its declaration or in an `import`; a reader (a person or an agent) finds
  where `hyb` comes from by searching the file for `hyb`. Adding a declaration to a library
  never changes or breaks a file that imports from it.
- **Still one file, one flat namespace.** An imported name behaves exactly as if its
  declaration stood in the importing file. The protocol with imports and the protocol with
  the declarations written in place give the same resolved protocol, the same plan, the same
  plan hash and the same output.
- **Still declarative and static.** A library holds closed declarations: nothing in it
  depends on the file that imports it, so a library can be checked on its own and an import
  is a copy. A template is closed in the same sense: its body reads its parameters and
nothing of the file that calls it.

## 2. Grammar

Additions to `upl.md` section 2 (same notation):

```ebnf
File       = ( "protocol" | "library" ) IDENT [ STRING ] { Decl } .
Decl       = Import | Extern | Reference | ... .          (* Import is new and comes first *)
Import     = "import" IDENT { "," IDENT } "from" STRING .
```

`import` and `library` are **contextual words**, not keywords. `library` is the header word
only as the first token of a file. `import` starts a declaration only where a declaration can
start. Both remain ordinary identifiers everywhere else (`table import(...)`,
`protocol library`, `with import B1`). During error recovery, `import` followed by an
identifier counts as the start of a declaration; no construct of the grammar starts with two
identifiers in a row.

A file may hold any number of `import` declarations. Declarations stay order-free: an import
may stand anywhere among them.

Canonical form (`uprobe fmt`): `import` declarations come first, before `extern`, in source
order; the names of one import keep their source order; one import per line, single spaces,
`,` followed by one space. An import longer than the line limit is broken like a bracketed
list: `import` ends the line, every name gets its own line one level deeper, and `from "..."`
is the last of these lines. The header of a library is printed as `library NAME "description"`.
`fmt --explicit` keeps the imports as they are (the defaults of an imported declaration are
written out by `fmt --explicit` of its library).

## 3. Libraries

A file that starts with `library NAME` instead of `protocol NAME` is a library. The name and
the description document the file; nothing refers to the name.

1. A library may hold only these declarations (anything else is `E0809`):
   - `table` and `conditions`, as in a protocol;
   - `part NAME = Expr` where `Expr` is a **sequence constant**: string literals, `+`,
     `rc(...)`, `reverse(...)`, parentheses and slices with integer literal positions. No
     `site`, no table cell, no `index`, no other name (`E0810`);
   - `extern NAME { ... }`, the interface of a plugin;
   - `template NAME(...) = Expr` (`upl.md` section 20). Its body is closed, so it does not
     read the tables or parts of its own library either (`E0879`); it calls the templates
     that the library declares or imports;
   - `import`.
2. A library needs no `targets`, `site` or `emit`, and the warnings about declarations that
   nothing reads (`W0001`-`W0004`, `W0010`, `W0020`) do not apply to it. All other rules of the
   language hold (`E0100` for a name declared twice, the cell and unit checks, slice bounds).
3. One name may not be declared both as a plugin and as a table, conditions, part or
   template in one library (`E0811`): `import NAME` has to mean one declaration.
4. `check`, `fmt` and `parse` accept a library. `explain`, `plan` and `run` need a protocol
   and say so.
5. A library may import from other libraries. The names it imports are its own: they are
   **not passed on** to a file that imports from it (no re-export). The use of it: a
   template of a library calls templates the library imports from another one.

A protocol file cannot be imported from (`E0802`). To share declarations of a protocol, move
them into a library and import them in both protocols.

## 4. Static rules of `import`

1. **Path.** The string after `from` is a path relative to the directory of the file that
   holds the import, with `/` between directories on every system. It must end in `.upl`.
   `.` and `..` are allowed. An absolute path (`/...`, `C:/...`, `~/...`), a backslash, an
   empty path or an empty directory name is `E0800`: a protocol must mean the same on every
   machine. The path is resolved by the front end; a text that was not read from a file
   cannot import (`E0801`).
2. **File.** The file must be readable UTF-8 (`E0801`), parse without syntax errors (`E0803`;
   the errors themselves are reported in that file) and be a library (`E0802`). It must obey
   the rules of section 3; a violation is reported in the library.
3. **Names.** Each imported name must be declared in the named file by a `table`,
   `conditions`, `part`, `template` or `extern` (`E0806`; with the nearest name when there is one, and a
   label in the library listing what it declares). A name the library itself imports is not
   declared there.
4. **Namespace.** An imported `table`, `conditions`, `part` or `template` enters the flat protocol
   namespace of the importing file; an imported `extern` enters its plugin namespace
   (`upl.md` section 4). A name that is already there, declared in the file or imported from
   another file, is `E0807` (both places are shown). The same name imported twice from the
   same file is `E0808`.
5. **Cycles and depth.** A file may not import from itself, directly or through other files
   (`E0804`, with the chain). A chain of imports may be at most 16 files long, the importing
   file included (`E0805`).
6. **Unused.** An imported name that nothing reads gets the warning of its kind (`W0002`
   part, `W0003` table, `W0010` plugin, `W0020` template) at the name in the `import` declaration.
7. **Errors.** When an import does not resolve, the import errors are reported alone (the
   checker would only repeat every missing name).
8. **Only what is imported.** The declarations of a library that a file does not import are
   not checked on its behalf, beyond syntax and the rules of section 3. The exception
   follows from the meaning of a template: the templates that an imported template calls
   are checked with it, although the file does not import them and cannot call them.
9. **Templates.** The body of an imported template is resolved in its library (`upl.md`
   20.6). A problem of the body with the arguments of a call is reported in the importing
   file, at the call, with a label in the library.

## 5. Meaning

Each imported declaration is copied into the importing file at the place of its `import`, in
the order of the names; the checker then sees one file. Everything after the checker (the
resolved protocol, the plan, the plan hash, the probe table, `summary.json`) is that of the
protocol with the declarations written in place. `from "..."` provenance of an imported
declaration is kept. YAML protocols have no imports; nothing changes for a file without
`import`.

## 6. Diagnostics over several files

A diagnostic inside an imported declaration points into the library: the text form shows the
path, line, column and source line of that file. In the JSON form (`diagnostics.md`), `file`
is the file of the primary span, and offsets, lines and columns count within the file of each
span; a label or a fix that lies in another file than the diagnostic carries its own `file`.
Paths of imported files are shown next to the protocol path as given on the command line.
Without imports the output is unchanged.

What is said about an imported *name* (unused, clash) is said in the importing file, at the
name in the `import`; what is said about its *content* is said in the library.

| Code | Meaning | Example message |
|---|---|---|
| `E0800` | invalid import path | invalid import path "/home/lab/lib.upl": an absolute path names a place on one machine; write the path relative to the directory of this file |
| `E0801` | imported file cannot be read | cannot read the imported file `lab/missing.upl`: No such file or directory (os error 2) (lab/missing.upl) |
| `E0802` | imported file is not a library | `other.upl` is a protocol, not a library: only a file that starts with `library NAME` can be imported from; move the shared declarations into a library file |
| `E0803` | imported file has syntax errors | the imported file `lib.upl` has 1 syntax error(s); nothing is imported from it |
| `E0804` | import cycle | import cycle: a.upl -> sub/b.upl -> a.upl; a file cannot import from itself, directly or through other files |
| `E0805` | imports nested too deep | imports are nested deeper than 16 files (main.upl -> l1.upl -> ... -> l16.upl) |
| `E0806` | name not declared in the library | `spacr` is not declared in `lib.upl`; did you mean `spacer`? |
| `E0807` | imported name clashes with another declaration | the part `spacer` imported from `lib.upl` has the name of a `oligo` declared in this file; a name can be declared once: rename one of the two declarations |
| `E0808` | name imported twice | `spacer` is imported twice from `lib.upl` |
| `E0809` | declaration not allowed in a library | `measure` cannot be declared in a library; a library holds only `table`, `conditions`, constant `part`, `template`, `extern` and `import` declarations |
| `E0810` | `part` of a library is not a sequence constant | part `x` of a library must be a sequence constant (string literals, `+`, `rc`, `reverse`, slices with literal positions); `site` is not allowed |
| `E0811` | library declares one name as a plugin and as data | `hyb` is declared in this library as a plugin (`extern`) and as a conditions; `import hyb` could mean either: rename one of them |

`E0812`-`E0819` and `W0800`-`W0809` are reserved; no warning is specific to imports.

## 7. `explain` and the lock

`explain` lists the imported names after the header: text, one line per name
(`    table readout    [from "lab/readouts.upl", sha256 ...]`); JSON, a key `imports` that is
present only when the protocol imports:

```json
"imports": [
  { "name": "readout", "kind": "table", "file": "lab/readouts.upl", "sha256": "f638..." }
]
```

`kind` is `table`, `conditions`, `part`, `template` or `extern`; `file` is relative to the directory of
the protocol file; `sha256` is of the bytes of the library file. The front end gives the list
of every imported file, directly or through a library, as `(path, sha256)` sorted by path
(`upl_front::Source::imports`), for the lock file.

## 8. Not supported, and why

| Not supported | Why |
|---|---|
| `import "file.upl"` or `import *` (everything) | the origin of a name would no longer be visible in the file that uses it, and a new declaration in a library could clash in every importer |
| `import a as b`, `lib.a` | a second name for one thing; one flat namespace is a goal |
| importing `measure`, `require`, `select`, `oligo`, `site`, `targets` | they read `site` and other names of the protocol: a protocol states its own logic. What can be shared of it is an expression with parameters: a `template` (`upl.md` section 20), which reads only its arguments |
| importing `sample` | it names an expression file by path; the directory that path is relative to would differ between library and importer |
| re-export (importing a name through a library that imports it) | one hop from use to declaration |
| importing from a protocol | a file is either run or shared; a shared declaration has one home |
| absolute paths, URLs, a search path, an environment variable | a protocol must mean the same on every machine and without a network |
| tables read from CSV/TSV files | not in this version |
| parts of a library that read another name, templates that read a declaration of their library | keeps every importable declaration closed, so that an import is a copy |
