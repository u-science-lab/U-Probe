"""Black-box cross-check of upl-thermo against primer3 ntthal and ViennaRNA (thermo.md 8).

Both programs are used only as black boxes through their Python bindings; no code of either is
read, copied or shipped. Run in an environment that has primer3-py and the ViennaRNA Python
module (neither is a dependency of the compiler):

    cargo build --release -p upl-thermo --example thermo-eval
    python tools/crosscheck.py [--n 300] [--seed 1]

Prints agreement statistics (bias, MAE, RMSE, Pearson r of dG) per number of mismatches.
"""

import argparse
import math
import os
import random
import statistics as st
import subprocess

import primer3
import RNA

HERE = os.path.dirname(os.path.abspath(__file__))
EVAL = os.path.join(HERE, "..", "..", "..", "target", "release", "examples", "thermo-eval")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


def rnd(n, rng, gc=(0.4, 0.6)):
    while True:
        s = "".join(rng.choice("ACGT") for _ in range(n))
        g = (s.count("G") + s.count("C")) / n
        if gc[0] <= g <= gc[1]:
            return s


def mutate(s, k, rng):
    s = list(s)
    for i in rng.sample(range(2, len(s) - 2), k):
        s[i] = rng.choice([c for c in "ACGT" if c != s[i]])
    return "".join(s)


def ours(lines, args):
    p = subprocess.run(
        [EVAL] + args, input="\n".join(lines) + "\n", capture_output=True, text=True, check=True
    )
    out = []
    for line in p.stdout.splitlines():
        f = line.split("\t")
        out.append((float(f[0]), float(f[1]), f[4] if len(f) > 4 else "", f[5] if len(f) > 5 else ""))
    return out


def ntthal_dimer(a, b, na_mm, t):
    r = primer3.calc_heterodimer(a, b, mv_conc=na_mm, dv_conc=0, dntp_conc=0, dna_conc=1000,
                                 temp_c=t, max_loop=30, output_structure=False)
    return r.dg / 1000.0, r.dh / 1000.0


def ntthal_hairpin(a, na_mm, t):
    r = primer3.calc_hairpin(a, mv_conc=na_mm, dv_conc=0, dntp_conc=0, dna_conc=1000,
                             temp_c=t, max_loop=30, output_structure=False)
    return r.dg / 1000.0 if r.structure_found else 0.0


def vienna_duplex(a, b):
    return RNA.duplexfold(a, b).energy


def vienna_fold(a):
    return RNA.fold(a)[1]


def stats(xs, ys):
    d = [x - y for x, y in zip(xs, ys)]
    n = len(d)
    mae = sum(abs(e) for e in d) / n
    rmse = math.sqrt(sum(e * e for e in d) / n)
    r = st.correlation(xs, ys) if n > 2 else float("nan")
    return n, st.mean(d), mae, rmse, r


def row(label, xs, ys):
    n, bias, mae, rmse, r = stats(xs, ys)
    print(f"| {label} | {n} | {bias:+.2f} | {mae:.2f} | {rmse:.2f} | {r:.4f} |")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    RNA.params_load_DNA_Mathews2004()
    RNA.cvar.temperature = 37.0
    cases = []
    for k in range(4):
        for _ in range(a.n):
            p = rnd(rng.randint(20, 40), rng)
            t = mutate(rc(p), k, rng)
            flank = rng.random() < 0.5
            if flank:
                t = rnd(8, rng, (0, 1)) + t + rnd(8, rng, (0, 1))
            cases.append((k, flank, p, t))
    hdr = "| comparison | n | bias (ours - ref) | MAE | RMSE | Pearson r |\n|---|---|---|---|---|---|"
    for na in (1.0, 0.39):
        res = ours([f"duplex\t{t}\t{p}" for (_, _, p, t) in cases], ["--na", str(na), "--temp", "37"])
        nt = [ntthal_dimer(p, t, na * 1000, 37.0) for (_, _, p, t) in cases]
        print(f"\nDNA/DNA duplexes, 37 C, {na} M Na+: upl-thermo best_duplex vs ntthal (dG, kcal/mol)\n")
        print(hdr)
        for k in range(4):
            for fl in (False, True):
                idx = [i for i, c in enumerate(cases) if c[0] == k and c[1] == fl]
                row(f"{k} mismatches, {'8-nt flanks' if fl else 'no flanks'}",
                    [res[i][0] for i in idx], [nt[i][0] for i in idx])
        idx = range(len(cases))
        row("all", [res[i][0] for i in idx], [nt[i][0] for i in idx])
        print("\ndH:")
        print(hdr)
        row("all", [res[i][1] for i in idx], [nt[i][1] for i in idx])
        if na == 1.0:
            vi = [vienna_duplex(p, t) for (_, _, p, t) in cases]
            print("\nDNA/DNA duplexes, 37 C, 1 M: upl-thermo vs ViennaRNA duplexfold (RNAduplex), "
                  "dna_mathews2004\n")
            print(hdr)
            for k in range(4):
                idx = [i for i, c in enumerate(cases) if c[0] == k]
                row(f"{k} mismatches", [res[i][0] for i in idx], [vi[i] for i in idx])
            print("\nntthal vs ViennaRNA (same cases):\n")
            print(hdr)
            row("all", [nt[i][0] for i in range(len(cases))], vi)
    # Hairpins.
    hp = []
    for _ in range(a.n):
        hp.append(rnd(30, rng, (0.3, 0.7)))
    for _ in range(a.n):
        stem = rnd(rng.randint(4, 8), rng, (0.2, 0.8))
        hp.append(rnd(4, rng, (0, 1)) + stem + rnd(rng.randint(3, 8), rng, (0, 1)) + rc(stem)
                  + rnd(4, rng, (0, 1)))
    res = ours([f"hairpin\t{s}" for s in hp], ["--na", "1.0", "--temp", "37"])
    nt = [ntthal_hairpin(s, 1000, 37.0) for s in hp]
    vi = [vienna_fold(s) for s in hp]
    print("\nDNA hairpins, 37 C, 1 M (first half random 30-mers, second half designed stems)\n")
    print(hdr)
    half = a.n
    row("random 30-mers vs ntthal", [r[0] for r in res[:half]], nt[:half])
    row("designed hairpins vs ntthal", [r[0] for r in res[half:]], nt[half:])
    row("random 30-mers vs ViennaRNA fold", [r[0] for r in res[:half]], vi[:half])
    row("designed hairpins vs ViennaRNA fold", [r[0] for r in res[half:]], vi[half:])


if __name__ == "__main__":
    main()
