"""Check 3: attribute metric disagreements to specific rule differences.

A Python port of MainRoutine.m calculate_metrics (lines 337-449) is written here
from the MATLAB source; it is NOT the modeler's code. Claims:
 port_A  the port reproduces EXAMPLE metrics from EXAMPLE spectra (validates the port)
 port_B  the port applied to the modeler's spectra reproduces EXAMPLE metrics within the
         check-2 tolerance (so the spectra are not the cause; the metric rules are)
 cause_slope  modeler rule with MATLAB NIR exclusion [1.42,1.77] closed instead of (1.40,1.80)
              open removes the NIR slope disagreement
 cause_ibd    modeler IBD (left Riemann sum, paper Eq 30) vs trapz (MATLAB) explains the
              systematic +0.4 % IBD offset
Usage: python diagnose_metrics.py [OURS_DIR] [REF_DIR]
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OURS = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "results/ours_default"
REF = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "data/reference_hidden"
print(f"# ours={OURS}\n# ref={REF}")
NAMES = ["NIR_slope", "BD15", "IBD15", "BD2", "IBD2"]
FLOOR = np.array([1.0, 0.002, 0.002, 0.002, 0.002])


def upper_hull(x, y):
    h = []
    for j in range(len(x)):
        while len(h) >= 2:
            a, b = h[-2], h[-1]
            if (x[b] - x[a]) * (y[j] - y[a]) - (y[b] - y[a]) * (x[j] - x[a]) >= 0:
                h.pop()
            else:
                break
        h.append(j)
    return np.array(h)


def band(lam, spec, lo, hi, wlo, whi, integ):
    m = (lam >= lo) & (lam <= hi)
    x, y = lam[m], spec[m]
    h = upper_hull(x, y)
    yn = y / np.interp(x, x[h], y[h])
    xmin = x[yn == yn.min()][0]
    on = yn == 1.0
    sh1 = x[(x <= xmin) & on][-1]
    sh2 = x[(x >= xmin) & on][0]
    sel = (x >= sh1) & (x <= sh2)
    bd = np.max(1 - yn[(x >= wlo) & (x <= whi)])
    if integ == "trapz":
        ibd = np.trapezoid(1 - yn[sel], x[sel])
    else:  # left Riemann, paper Eq 30
        xs, ys = x[sel], yn[sel]
        ibd = np.sum((1 - ys[:-1]) * np.diff(xs))
    return bd, ibd


def nir(lam, spec, excl, closed):
    m = (lam >= 1.35) & (lam <= 1.84)
    x, y = lam[m], spec[m]
    a, b = excl
    keep = ~((x >= a) & (x <= b)) if closed else ~((x > a) & (x < b))
    p = np.polyfit(x[keep], y[keep], 1)
    s1, s2 = np.polyval(p, 1.35), np.polyval(p, 1.84)
    return (s2 - s1) / s1 / (1.84 - 1.35) * 1e2


def metrics(lam, spec, excl=(1.42, 1.77), closed=True, integ="trapz"):
    b15, i15 = band(lam, spec, 1.30, 1.87, 1.49, 1.60, integ)
    b2, i2 = band(lam, spec, 1.82, 2.24, 1.99, 2.056, integ)
    return [nir(lam, spec, excl, closed), b15, i15, b2, i2]


def load_ref_metrics(p):
    out = {}
    with open(p) as f:
        f.readline()
        for line in f:
            t = line.split()
            out[(t[0], int(float(t[2])), int(float(t[3])))] = np.array([float(v) for v in t[4:]])
    return out


R = load_ref_metrics(REF / "EXAMPLE_ModelMetrics_mass.txt")
VARIANTS = {
    "port_A": ("ref", dict()),
    "port_B": ("ours", dict()),
    "modeler_rules_recomputed": ("ours", dict(excl=(1.40, 1.80), closed=False, integ="left")),
    "cause_slope_only_fixed": ("ours", dict(excl=(1.42, 1.77), closed=True, integ="left")),
    "cause_ibd_only_fixed": ("ours", dict(excl=(1.40, 1.80), closed=False, integ="trapz")),
}
res = {k: [] for k in VARIANTS}
for mode in ("areal", "intimate"):
    for d in (10, 100, 1000):
        S = {"ours": np.loadtxt(OURS / f"ModelSpectra_{mode}_{d}um_mass.txt", skiprows=1),
             "ref": np.loadtxt(REF / f"EXAMPLE_ModelSpectra_{mode}_{d}um_mass.txt", skiprows=1)}
        for vname, (src, kw) in VARIANTS.items():
            A = S[src]
            for j in range(101):
                res[vname].append((metrics(A[:, 0], A[:, j + 1], **kw), R[(mode, d, j)], (mode, d, j)))

ok_all = True
ours_file = {}
with open(OURS / "ModelMetrics_mass.txt") as f:
    f.readline()
    for line in f:
        t = line.split()
        ours_file[(t[0], int(float(t[2])), int(float(t[3])))] = np.array([float(v) for v in t[4:]])
summary = {}
for vname, rows in res.items():
    got = np.array([r[0] for r in rows])
    ref = np.array([r[1] for r in rows])
    keys = [r[2] for r in rows]
    if vname == "modeler_rules_recomputed":   # compare with the modeler's own file instead
        ref = np.array([ours_file[k] for k in keys])
    ad = np.abs(got - ref)
    tol = np.maximum(0.01 * np.abs(ref), FLOOR)
    summary[vname] = {n: dict(max_abs=float(ad[:, c].max()),
                              median_rel=float(np.median(ad[:, c] / np.abs(ref[:, c]))),
                              n_fail=int((ad[:, c] > tol[:, c]).sum()),
                              worst=str(keys[int(np.argmax(ad[:, c]))]))
                      for c, n in enumerate(NAMES)}

def emit(check, claim, ok, det):
    global ok_all
    ok_all &= bool(ok)
    print(json.dumps({"check": check, "claim": claim, "pass": bool(ok), "details": det}))

s = summary
emit("port_A", "MATLAB-rule port reproduces EXAMPLE metrics from EXAMPLE spectra to 1e-6 rel",
     all(v["max_abs"] <= 1e-6 * 100 and v["n_fail"] == 0 for v in s["port_A"].values()), s["port_A"])
emit("port_B", "MATLAB rules on modeler spectra agree with EXAMPLE metrics within check-2 tolerance",
     all(v["n_fail"] == 0 for v in s["port_B"].values()), s["port_B"])
emit("port_recompute", "independent re-implementation of the modeler's stated rules reproduces its metrics file (max abs < 1e-6)",
     all(v["max_abs"] < 1e-6 for v in s["modeler_rules_recomputed"].values()), s["modeler_rules_recomputed"])
emit("cause_slope", "changing only the NIR exclusion window to MATLAB's removes all NIR failures",
     s["cause_slope_only_fixed"]["NIR_slope"]["n_fail"] == 0, s["cause_slope_only_fixed"]["NIR_slope"])
emit("cause_ibd", "changing only the IBD rule to trapz brings IBD15/IBD2 median rel diff below 1e-4",
     all(s["cause_ibd_only_fixed"][n]["median_rel"] < 1e-4 for n in ("IBD15", "IBD2")),
     {n: s["cause_ibd_only_fixed"][n] for n in ("IBD15", "IBD2")})
sys.exit(0 if ok_all else 1)
