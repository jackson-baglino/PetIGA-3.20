"""Check 2: modeler metrics vs the authors' EXAMPLE_ModelMetrics_mass.txt.

Usage: python check_metrics_vs_reference.py [OURS_FILE] [REF_FILE]
Tolerance (fixed before looking): |diff| <= max(1 % of |ref|, abs floor);
floors: NIR_slope 1 %/um, BD15/BD2 0.002, IBD15/IBD2 0.002 um.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OURS = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "results/ours_default/ModelMetrics_mass.txt"
REF = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "data/reference_hidden/EXAMPLE_ModelMetrics_mass.txt"
FLOOR = dict(NIR_slope=1.0, BD15=0.002, IBD15=0.002, BD2=0.002, IBD2=0.002)
print(f"# ours={OURS}\n# ref={REF}\n# rel tol 1 %, floors {FLOOR}")


def load(p):
    rows = {}
    with open(p) as f:
        hdr = f.readline().split()
        for line in f:
            t = line.split()
            if not t:
                continue
            rows[(t[0], t[1], int(float(t[2])), int(float(t[3])))] = [float(x) for x in t[4:]]
    return hdr[4:], rows


h1, A = load(OURS)
h2, B = load(REF)
assert h1 == h2, (h1, h2)
assert set(A) == set(B), set(A) ^ set(B)
allok = True
for mode in ("areal", "intimate"):
    for d in (10, 100, 1000):
        keys = sorted(k for k in A if k[0] == mode and k[2] == d)
        for c, name in enumerate(h1):
            a = np.array([A[k][c] for k in keys])
            b = np.array([B[k][c] for k in keys])
            diff = a - b
            ad = np.abs(diff)
            rel = ad / np.maximum(np.abs(b), 1e-300)
            tol = np.maximum(0.01 * np.abs(b), FLOOR[name])
            i = int(np.argmax(ad / tol))
            ok = bool(np.all(ad <= tol))
            allok &= ok
            det = dict(n=len(keys), n_fail=int((ad > tol).sum()),
                       max_abs=float(ad.max()), median_abs=float(np.median(ad)),
                       max_rel=float(rel.max()), median_rel=float(np.median(rel)),
                       median_signed=float(np.median(diff)),
                       worst_wt_pct=keys[i][3], worst_ours=float(a[i]), worst_ref=float(b[i]))
            print(json.dumps({"check": "metrics_vs_ref", "claim": f"{mode} {d}um {name}",
                              "pass": ok, "details": det}))
sys.exit(0 if allok else 1)
