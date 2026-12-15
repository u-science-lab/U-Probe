import sys, glob, json, pandas as pd, numpy as np
py, rs = sys.argv[1], sys.argv[2]
def table(d):
    fs = [f for f in glob.glob(d + "/*.tsv") if "raw" not in f.lower()]
    return fs[0] if fs else None
a, b = table(py), table(rs)
if not a or not b:
    print(f"COMPARE: table missing (python={bool(a)}, rust={bool(b)})"); sys.exit(0)
if open(a, "rb").read() == open(b, "rb").read():
    n = sum(1 for _ in open(a)) - 1
    print(f"COMPARE: BYTE-IDENTICAL ({n} rows)"); sys.exit(0)
A = pd.read_csv(a, sep="\t", dtype=str, keep_default_na=False)
B = pd.read_csv(b, sep="\t", dtype=str, keep_default_na=False)
print(f"COMPARE: DIFFERENT  python {A.shape}  rust {B.shape}")
if list(A.columns) != list(B.columns):
    print("  columns only in python:", [c for c in A.columns if c not in B.columns], "only in rust:", [c for c in B.columns if c not in A.columns])
if len(A) != len(B):
    key = [c for c in ("target", "start", "end") if c in A.columns and c in B.columns]
    sa, sb = set(map(tuple, A[key].values)), set(map(tuple, B[key].values))
    print(f"  rows by {key}: common {len(sa & sb)}, only python {len(sa - sb)}, only rust {len(sb - sa)}")
    sys.exit(0)
for c in A.columns:
    if c not in B.columns: continue
    d = A[c] != B[c]
    if not d.any(): continue
    try:
        x, y = A[c][d].astype(float), B[c][d].astype(float)
        rel = (np.abs(x - y) / np.maximum(np.abs(x), 1e-300)).max()
        print(f"  column {c}: {int(d.sum())} cells differ, numeric, max relative diff {rel:.3g}")
    except ValueError:
        i = d.idxmax()
        print(f"  column {c}: {int(d.sum())} cells differ, e.g. row {i}: python {A[c][i][:80]!r} rust {B[c][i][:80]!r}")
