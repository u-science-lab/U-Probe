#!/usr/bin/env python3
"""Writes crates/upl-fold/src/params.rs: the Turner 2004 RNA nearest-neighbour parameters
of the in-process folder, from the public parameter tables of the Nearest Neighbor Database
(NNDB, Turner and Mathews, https://rna.urmc.rochester.edu/NNDB/), plus the values listed in
OVERRIDES below, where the model of `RNAfold` (ViennaRNA 2.8.0, the program the folder must
equal) was found by comparison to differ from what the NNDB tables give. Each override is
explained in compiler/spec/native-fold.md section 4.

No ViennaRNA source or parameter file is read: `RNAfold` and `RNAeval` were used only as
black boxes to compare energies.

    python3 compiler/tools/gen_fold_params.py [--nndb DIR]

DIR holds the NNDB text files (turner_2004_*.txt); missing ones are downloaded from
https://rna.urmc.rochester.edu/NNDB/parameter_tables/turner_2004_rnastructure/. The output
is deterministic.
"""
import argparse
import os
import re
import urllib.request
from pathlib import Path

URL = "https://rna.urmc.rochester.edu/NNDB/parameter_tables/turner_2004_rnastructure/"
FILES = [f"turner_2004_{name}_{kind}.txt" for kind in ("dg", "dh") for name in (
    "watson_crick_stack", "terminal_mismatch", "dangle", "int11", "int21", "int22", "loop")]
FILES += ["turner_2004_tetraloop_dg.txt", "turner_2004_triloop_dg.txt",
          "turner_2004_triloop_dh.txt", "turner_2004_hexaloop_dg.txt"]

B = "ACGU"
# Pair order of the generated tables (crate: `PAIRS`).
PAIRS = ["CG", "GC", "GU", "UG", "AU", "UA"]
AUGU = ("AU", "UA", "GU", "UG")
NUM = re.compile(r'^[-+]?\d*\.?\d+$|^\.$')

# Enthalpies of the special hairpin loops: NNDB "Special Hairpin Loops" page
# (turner_2004_special_hairpin.htm, Delta H loop column; no text file is published).
TETRA_DH = {'CUACGG': -1070, 'CUCCGG': -1290, 'CUUCGG': -1530, 'CUUUGG': -680, 'CCAAGG': -1030,
            'CCCAGG': -890, 'CCGAGG': -660, 'CCUAGG': -350, 'CCACGG': -330, 'CCGCGG': -750,
            'CCUCGG': -1390, 'CUAAGG': -760, 'CUCAGG': -660, 'CUUAGG': -620, 'CUGCGG': -1070,
            'CAACGG': 690}
HEXA_DH = {'ACAGUGCU': -1280, 'ACAGUGAU': -1140, 'ACAGUGUU': -1540, 'ACAGUACU': -1680}

# Scalars, (dG37, dH) in 0.01 kcal/mol. Sources: NNDB pages (Watson-Crick helices: per AU/GU
# end +0.45 / +3.72, written to one decimal as in the NNDB text files; internal loops:
# asymmetry +0.6 / +3.2, AU/GU closure +0.7 / +5.0; hairpin loops: UU or GA first mismatch
# -0.9 / -5.8, GG first mismatch -0.8 / 0). Multibranch loops (no per-base term): see
# native-fold.md 4, rows 1 and 2.
SCALARS = {
    'TERMINAL_AU': (50, 370),
    'NINIO': (60, 320),
    'AU_CLOSURE': (70, 500),
    'HP_UU_GA': (-90, -580),
    'HP_GG': (-80, 0),
    'ML_CLOSING': (930, 3000),
    'ML_INTERN': (-90, -220),
}
# NNDB internal loops, "other size terminal mismatch" and "2x3 terminal mismatch" bonuses.
MM_OTHER = {'AG': (-80, -340), 'GA': (-100, -760), 'GG': (-100, 280), 'UU': (-60, -580)}
MM_23 = {'YR/AG': (-50, -570), 'RY/GA': (-120, -1090), 'YR/GA': (-110, -860),
         'GG': (-70, -900), 'UU': (-30, -640)}

# (table, key) -> (dG37, dH): entries where RNAfold differs from the NNDB derivation
# (native-fold.md 4). None keeps the derived value.
OVERRIDES = {
    ('MM_HAIRPIN', ('UA', 'A', 'G')): (-50, None),
    ('MM_HAIRPIN', ('CG', 'G', 'C')): (None, 560),
    ('MM_23', ('AU', 'G', 'A')): (None, -580),
    ('MM_23', ('GU', 'G', 'A')): (None, -580),
    ('MM_23', ('UA', 'A', 'G')): (None, -60),
    ('MM_23', ('UG', 'A', 'G')): (None, -60),
}
for _pr in ('AU', 'GU', 'UA', 'UG'):
    OVERRIDES[('MM_INTERIOR', (_pr, 'A', 'G'))] = (None, 170)
    OVERRIDES[('MM_INTERIOR', (_pr, 'G', 'G'))] = (None, 790)


def fetch(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for name in FILES:
        path = directory / name
        if not path.exists():
            with urllib.request.urlopen(URL + name) as r:
                path.write_bytes(r.read())


def num(t):
    return None if t == '.' else round(float(t) * 100)


class Nndb:
    def __init__(self, directory):
        self.dir = directory

    def lines(self, name):
        text = (self.dir / name).read_text(errors='replace')
        return [l for l in text.splitlines() if not l.startswith('#')]

    def pair_tables(self, name):
        """4x4 tables headed by '  aX' / '  bY': {(a, b, x, y)} for 5' a x 3' / 3' b y 5'."""
        L = self.lines(name)
        t = {}
        i = 0
        while i < len(L):
            toks = L[i].split()
            if (len(toks) == 1 and re.fullmatch(r'[ACGU]X', toks[0]) and i + 1 < len(L)
                    and re.fullmatch(r'[ACGU]Y', L[i + 1].strip())):
                a, b = toks[0][0], L[i + 1].strip()[0]
                i += 2
                rows = 0
                while rows < 4:
                    tk = L[i].split()
                    i += 1
                    if len(tk) == 5 and tk[0] in B and all(NUM.match(x) for x in tk[1:]):
                        for yi, y in enumerate(B):
                            t[(a, b, tk[0], y)] = num(tk[yi + 1])
                        rows += 1
                continue
            i += 1
        return t

    def dangles(self, name):
        """d3[(a, b, x)]: 5' a x 3' / 3' b 5'; d5[(a, b, x)]: 5' a 3' / 3' b x 5'."""
        L = self.lines(name)
        d3, d5 = {}, {}
        i = 0
        while i < len(L):
            s = L[i].strip()
            nxt = L[i + 1].strip() if i + 1 < len(L) else ''
            if re.fullmatch(r'[ACGU]X', s) and re.fullmatch(r'[ACGU]', nxt):
                a, b, out = s[0], nxt, d3
            elif re.fullmatch(r'[ACGU]', s) and re.fullmatch(r'[ACGU]X', nxt):
                a, b, out = s, nxt[0], d5
            else:
                i += 1
                continue
            i += 2
            while True:
                tk = L[i].split()
                i += 1
                if len(tk) == 4 and all(NUM.match(x) for x in tk) and not all(x in B for x in tk):
                    break
            for xi, x in enumerate(B):
                out[(a, b, x)] = num(tk[xi])
        return d3, d5

    def int11(self, kind):
        L = [l for l in self.lines(f'turner_2004_int11_{kind}.txt') if l.strip()]
        t = {}
        i = 0
        while i < len(L):
            if L[i].strip() == 'X' and re.fullmatch(r'[ACGU] [ACGU]', L[i + 1].strip()):
                a, k = L[i + 1].split()
                b, l = L[i + 2].split()
                i += 5
                for r in range(4):
                    tk = L[i + r].split()
                    for c in range(4):
                        # 5' a X k 3' / 3' b Y l 5'
                        t[(a + b, k + l, B[r], B[c])] = num(tk[c + 1])
                i += 4
                continue
            i += 1
        assert len(t) == 576, len(t)
        return t

    def int21(self, kind):
        L = [l for l in self.lines(f'turner_2004_int21_{kind}.txt') if l.strip()]
        t = {}
        i = 0
        while i < len(L):
            if L[i].strip() == 'X' and re.fullmatch(r'[ACGU]  [ACGU]', L[i + 1].strip()):
                a, k = L[i + 1].split()
                b, l = L[i + 2].split()
                z = L[i + 3].strip()[1]
                i += 5
                for r in range(4):
                    tk = L[i + r].split()
                    for c in range(4):
                        # 5' a X k 3' / 3' b Y Z l 5'
                        t[(a + b, k + l, B[r], B[c], z)] = num(tk[c + 1])
                i += 4
                continue
            i += 1
        assert len(t) == 2304, len(t)
        return t

    def int22(self, kind):
        L = [l for l in self.lines(f'turner_2004_int22_{kind}.txt') if l.strip()]
        t = {}
        i = 0
        while i < len(L):
            tk = L[i].split()
            if len(tk) == 4 and tk[1] == 'X1' and tk[2] == 'Y1':
                a, k = tk[0], tk[3]
                tk2 = L[i + 1].split()
                b, l = tk2[0], tk2[3]
                c1 = L[i + 2].split()
                c2 = L[i + 3].split()
                i += 4
                for r in range(16):
                    row = L[i + r].split()
                    for c in range(16):
                        # 5' a X1 Y1 k 3' / 3' b X2 Y2 l 5'; rows X1X2, columns Y1Y2
                        t[(a + b, k + l, row[0][0], row[0][1], c1[c], c2[c])] = num(row[c + 1])
                i += 16
                continue
            i += 1
        assert len(t) == 9216, len(t)
        return t

    def loops(self, kind):
        h, b, it = {}, {}, {}
        for line in self.lines(f'turner_2004_loop_{kind}.txt'):
            tk = line.split()
            if len(tk) == 4 and tk[0].isdigit():
                n = int(tk[0])
                for col, out in ((1, it), (2, b), (3, h)):
                    if tk[col] != '.':
                        out[n] = num(tk[col])
        return h, b, it

    def special(self, name):
        t = {}
        for line in self.lines(name):
            tk = line.split()
            if len(tk) == 2 and re.fullmatch(r'[ACGU]+', tk[0]):
                t[tk[0]] = num(tk[1])
        return t


def build(nndb, kind):
    """Every table of the crate for kind 'dg' (37 C) or 'dh' (enthalpy)."""
    k = 0 if kind == 'dg' else 1
    T = {}
    st = nndb.pair_tables(f'turner_2004_watson_crick_stack_{kind}.txt')
    T['STACK'] = {(a + b, c + d): v for (a, b, c, d), v in st.items()
                  if a + b in PAIRS and c + d in PAIRS}
    tm = nndb.pair_tables(f'turner_2004_terminal_mismatch_{kind}.txt')
    tm = {(a + b, x, y): v for (a, b, x, y), v in tm.items() if a + b in PAIRS}
    d3, d5 = nndb.dangles(f'turner_2004_dangle_{kind}.txt')
    T['DANGLE3'] = {(a + b, x): v for (a, b, x), v in d3.items() if a + b in PAIRS}
    T['DANGLE5'] = {(a + b, x): v for (a, b, x), v in d5.items() if a + b in PAIRS}
    T['INT11'] = nndb.int11(kind)
    T['INT21'] = nndb.int21(kind)
    T['INT22'] = nndb.int22(kind)
    h, b, it = nndb.loops(kind)
    T['HAIRPIN'], T['BULGE'], T['INTERIOR'] = h, b, it
    sc = {name: v[k] for name, v in SCALARS.items()}
    T['SCALARS'] = sc
    au = lambda pr: sc['AU_CLOSURE'] if pr in AUGU else 0
    T['MM_EXTERIOR'] = dict(tm)
    T['MM_HAIRPIN'], T['MM_INTERIOR'], T['MM_1N'], T['MM_23'] = {}, {}, {}, {}
    for pr in PAIRS:
        for x in B:
            for y in B:
                key = (pr, x, y)
                hp = tm[key] + (sc['TERMINAL_AU'] if pr in AUGU else 0)
                if x + y in ('UU', 'GA'):
                    hp += sc['HP_UU_GA']
                if x + y == 'GG':
                    hp += sc['HP_GG']
                T['MM_HAIRPIN'][key] = hp
                T['MM_INTERIOR'][key] = au(pr) + MM_OTHER.get(x + y, (0, 0))[k]
                T['MM_1N'][key] = au(pr)
                e = au(pr)
                if x + y == 'AG':
                    e += MM_23['YR/AG'][k] if pr[0] in 'CU' else 0
                elif x + y == 'GA':
                    e += MM_23['RY/GA'][k] if pr == 'GC' else MM_23['YR/GA'][k]
                elif x + y in ('GG', 'UU'):
                    e += MM_23[x + y][k]
                T['MM_23'][key] = e
    if kind == 'dg':
        T['TETRALOOP'] = nndb.special('turner_2004_tetraloop_dg.txt')
        T['TRILOOP'] = nndb.special('turner_2004_triloop_dg.txt')
        T['HEXALOOP'] = nndb.special('turner_2004_hexaloop_dg.txt')
    else:
        T['TETRALOOP'] = TETRA_DH
        T['TRILOOP'] = nndb.special('turner_2004_triloop_dh.txt')
        T['HEXALOOP'] = HEXA_DH
    for (table, key), vals in OVERRIDES.items():
        if vals[k] is not None:
            assert key in T[table], (table, key)
            T[table][key] = vals[k]
    return T


def flat(table, dims):
    """Values in row-major order of the index tuples (pairs in PAIRS order, bases ACGU)."""
    import itertools
    out = []
    for key in itertools.product(*dims):
        v = table[key[0] if len(key) == 1 else key]
        assert v is not None, key
        out.append(v)
    return out


def rust_array(name, values, doc):
    lines = [f"/// {d}" for d in doc]
    lines.append(f"pub static {name}: [i16; {len(values)}] = [")
    for i in range(0, len(values), 16):
        lines.append("    " + ", ".join(str(v) for v in values[i:i + 16]) + ",")
    lines.append("];")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    root = Path(__file__).resolve().parent.parent
    ap.add_argument('--nndb', type=Path, default=root / 'target' / 'nndb')
    ap.add_argument('--out', type=Path, default=root / 'crates' / 'upl-fold' / 'src' / 'params.rs')
    args = ap.parse_args()
    fetch(args.nndb)
    nndb = Nndb(args.nndb)
    G, H = build(nndb, 'dg'), build(nndb, 'dh')
    P, X = PAIRS, list(B)
    pair2 = [(a, b) for a in P for b in P]
    out = [
        "//! Turner 2004 RNA nearest-neighbour parameters, in 0.01 kcal/mol: free energies at 37 C",
        "//! (`*_DG`) and enthalpies (`*_DH`). Generated by `compiler/tools/gen_fold_params.py` from",
        "//! the public tables of the Nearest Neighbor Database (NNDB,",
        "//! https://rna.urmc.rochester.edu/NNDB/, Turner 2004 set: Mathews et al. 2004, Lu et al.",
        "//! 2006), with the overrides documented in `compiler/spec/native-fold.md` 4. Do not edit.",
        "//!",
        "//! Indices: pairs in the order of [`crate::PAIRS`] (CG GC GU UG AU UA), bases A C G U;",
        "//! multi-dimensional tables are flat, row-major in the order given for each.",
        "",
        "use crate::INF;",
        "",
    ]
    for name, v in SCALARS.items():
        g, h = G['SCALARS'][name], H['SCALARS'][name]
        out.append(f"pub const {name}: (i32, i32) = ({g}, {h});")
    out.append("")

    def both(name, dims, doc):
        g = flat(G[name], dims)
        h = flat(H[name], dims)
        out.append(rust_array(name + "_DG", g, doc))
        out.append(rust_array(name + "_DH", h, doc))
        out.append("")

    both('STACK', [P, P], ["[pair (i, j)][pair (k, l)]: stacked pairs, k = i + 1, l = j - 1."])
    for name, doc in [
        ('MM_HAIRPIN', "hairpin loops: closing pair (i, j), x = i + 1, y = j - 1; terminal "
                       "mismatch, first-mismatch bonuses and the AU/GU end penalty."),
        ('MM_INTERIOR', "generic interior loops: AU/GU closure and first-mismatch bonuses."),
        ('MM_1N', "1 x n interior loops: AU/GU closure only."),
        ('MM_23', "2 x 3 interior loops: AU/GU closure and 2 x 3 first-mismatch bonuses."),
        ('MM_EXTERIOR', "exterior and multibranch loops: terminal mismatch on pair (a, b) "
                        "with x 3' of a and y 5' of b."),
    ]:
        both(name, [P, X, X], [f"[pair][x][y], {doc}"])
    both('DANGLE5', [P, X], ["[pair (a, b)][x]: x dangling 5' of b (5' a 3' / 3' b x 5')."])
    both('DANGLE3', [P, X], ["[pair (a, b)][x]: x dangling 3' of a (5' a x 3' / 3' b 5')."])

    def int_table(name, dims, doc):
        import itertools
        for kind, T in (("DG", G), ("DH", H)):
            vals = []
            for key in itertools.product(*dims):
                (o, q), *rest = key
                vals.append(T[name][(o, q) + tuple(rest)])
            assert all(v is not None for v in vals)
            out.append(rust_array(f"{name}_{kind}", vals, doc))
        out.append("")

    int_table('INT11', [pair2, X, X],
              ["[pair (i, j)][pair (k, l)][x][y]: 5' i x k 3' / 3' j y l 5'."])
    int_table('INT21', [pair2, X, X, X],
              ["[pair (i, j)][pair (k, l)][x][y][z]: 5' i x k 3' / 3' j y z l 5'."])
    int_table('INT22', [pair2, X, X, X, X],
              ["[pair (i, j)][pair (k, l)][x1][x2][y1][y2]: 5' i x1 y1 k 3' / 3' j x2 y2 l 5'."])

    inf = 'INF'
    for name, doc in [('HAIRPIN', 'hairpin'), ('BULGE', 'bulge'), ('INTERIOR', 'interior')]:
        for kind, T in (("DG", G), ("DH", H)):
            vals = [str(T[name][n]) if n in T[name] else inf for n in range(31)]
            out.append(f"/// Initiation of {doc} loops by number of unpaired bases (0..=30).")
            out.append(f"pub static {name}_{kind}: [i32; 31] = [{', '.join(vals)}];")
        out.append("")
    for name, doc in [('TRILOOP', 'hairpin loops of 3'), ('TETRALOOP', 'hairpin loops of 4'),
                      ('HEXALOOP', 'hairpin loops of 6')]:
        out.append(f"/// Special {doc} (closing pair included): total loop energy (dG37, dH).")
        out.append(f"pub const {name}: &[(&[u8], i32, i32)] = &[")
        for seq, g in G[name].items():
            out.append(f"    (b\"{seq}\", {g}, {H[name][seq]}),")
        out.append("];")
        out.append("")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(out).rstrip() + "\n")


if __name__ == '__main__':
    main()
