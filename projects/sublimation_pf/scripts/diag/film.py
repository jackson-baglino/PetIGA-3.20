#!/usr/bin/env python3
"""Measure spurious air at the ice-sediment interface in a 1D dof=4 run.
dof order: 0 phi_i, 1 T, 2 rho_v, 3 phi_s (interlaced). phi_a = 1 - phi_i - phi_s.
Reads PETSc-binary sol_*.dat (big-endian). Reports, per sampled step: min/max phi_i, phi_s, phi_a
and 'film' = max phi_a over the ice-sediment crossing region (where phi_i and phi_s are both > 0.2)."""
import sys, glob, numpy as np

def load(f):
    raw = open(f, "rb").read()
    n = int(np.frombuffer(raw[4:8], ">i4")[0])
    return np.frombuffer(raw[8:8 + 8 * n], ">f8").astype(float)

def metrics(v):
    v = v.reshape(-1, 4); pi, ps = v[:, 0], v[:, 3]; pa = 1 - pi - ps
    band = (pi > 0.2) & (ps > 0.2)
    film = pa[band].max() if band.any() else 0.0
    # also the largest air value anywhere strictly between the sediment-dominant and ice-dominant nodes
    if len(v) > 400:  # 2D: no 1D ordering
        return dict(pi_min=pi.min(), pi_max=pi.max(), ps_min=ps.min(), ps_max=ps.max(), pa_min=pa.min(), pa_max=pa.max(), film_band=film, film_between=float('nan'))
    isd = np.where(ps > 0.5)[0]; iid = np.where(pi > 0.5)[0]
    between = pa[isd.max():iid.min() + 1].max() if len(isd) and len(iid) and isd.max() < iid.min() else float("nan")
    return dict(pi_min=pi.min(), pi_max=pi.max(), ps_min=ps.min(), ps_max=ps.max(), pa_min=pa.min(), pa_max=pa.max(), film_band=film, film_between=between)

def run(d, every=None):
    fs = sorted(glob.glob(f"{d}/sol_*.dat"))
    pick = [0, len(fs) // 4, len(fs) // 2, len(fs) - 1] if every is None else list(range(0, len(fs), every))
    for i in pick:
        m = metrics(load(fs[i]))
        print(f"{d.split('/')[-1]:28s} step {i:3d}/{len(fs)-1}  phi_i[{m['pi_min']:+.3f},{m['pi_max']:.3f}] phi_s[{m['ps_min']:+.3f},{m['ps_max']:.3f}] phi_a[{m['pa_min']:+.3f},{m['pa_max']:.3f}]  film_band={m['film_band']:.3f} film_between={m['film_between']:.3f}")

if __name__ == "__main__":
    for d in sys.argv[1:]:
        run(d)
