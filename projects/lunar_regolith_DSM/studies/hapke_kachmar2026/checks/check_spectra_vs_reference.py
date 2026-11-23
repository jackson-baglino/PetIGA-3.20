"""Check 1: modeler spectra vs the authors' EXAMPLE spectra (CaltechDATA 10.22002/a9brj-t5d68).

Usage: python check_spectra_vs_reference.py [OURS_DIR] [REF_DIR] [TOL_REL]
Tolerance (fixed before looking at results): 1 % relative, max over 1.2-2.5 um and all wt%.
The reference is interpolated (linear) onto the modeler's wavelength grid.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OURS = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "results/ours_default"
REF = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE.parent / "data/reference_hidden"
TOL = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
print(f"# ours={OURS}\n# ref={REF}\n# tol_rel={TOL}")

allok = True
for mode in ("areal", "intimate"):
    for d in (10, 100, 1000):
        a = np.loadtxt(OURS / f"ModelSpectra_{mode}_{d}um_mass.txt", skiprows=1)
        b = np.loadtxt(REF / f"EXAMPLE_ModelSpectra_{mode}_{d}um_mass.txt", skiprows=1)
        wl = a[:, 0]
        m = (wl >= 1.2) & (wl <= 2.5) & (wl >= b[0, 0]) & (wl <= b[-1, 0])
        wl = wl[m]
        ours = a[m, 1:]
        ref = np.column_stack([np.interp(wl, b[:, 0], b[:, j]) for j in range(1, b.shape[1])])
        assert ours.shape == ref.shape, (ours.shape, ref.shape)
        rel = np.abs(ours - ref) / np.abs(ref)
        i, j = np.unravel_index(np.argmax(rel), rel.shape)
        # also: exact-match wavelengths, to rule out interpolation as a cause
        common = np.isin(np.round(wl, 6), np.round(b[:, 0], 6))
        ok = bool(rel.max() <= TOL)
        allok &= ok
        det = dict(n_wl=int(m.sum()), n_wl_exact_common=int(common.sum()),
                   ref_grid=[float(b[0, 0]), float(b[-1, 0]), int(b.shape[0])],
                   max_rel=float(rel.max()), median_rel=float(np.median(rel)),
                   p95_rel=float(np.percentile(rel, 95)),
                   worst_wl_um=float(wl[i]), worst_wt_pct=int(j),
                   worst_ours=float(ours[i, j]), worst_ref=float(ref[i, j]),
                   max_rel_at_0pct=float(rel[:, 0].max()), max_rel_at_100pct=float(rel[:, -1].max()),
                   median_signed_rel=float(np.median((ours - ref) / ref)))
        print(json.dumps(dict(check="spectra_vs_ref", claim=f"{mode} {d}um within {TOL:.0%} rel",
                              pass_=ok, details=det)).replace('"pass_"', '"pass"'))
sys.exit(0 if allok else 1)
