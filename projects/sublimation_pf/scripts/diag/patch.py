#!/usr/bin/env python3
"""Air on the FLAT ice-sediment patch of the 2D cap geometry (axis 0 = y). Film = max phi_a on rows
within 3 cells of the slab surface, for x inside the contact patch (|x-cx| < 0.7 R), i.e. away from the contact line."""
import sys, glob, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0]); import film
n, dx, h_s, R, cx = 192, 6.25e-5 / 190, 1.5e-5, 1.875e-5, 3.125e-5
js = int(round(h_s / dx)); xs = np.arange(n) * dx; patch = np.abs(xs - cx) < 0.7 * R
for d in sys.argv[1:]:
    fs = sorted(glob.glob(f"{d}/sol_*.dat")); print(d.split("/")[-1], len(fs), "snapshots")
    for i in sorted(set([0, len(fs)//4, len(fs)//2, 3*len(fs)//4, len(fs)-1])):
        v = film.load(fs[i]).reshape(n, n, 4); pi, ps = v[..., 0], v[..., 3]; pa = 1 - pi - ps
        rows = slice(js - 3, js + 4); P = pa[rows][:, patch]
        # patch interface sharpness: width of the phi_i profile across the slab surface at cx
        col = pi[:, int(round(cx / dx))]; w = ((col > 0.05) & (col < 0.95)).sum() * dx / 4.6648e-7
        print(f"  snap {i:2d}: patch max phi_a={P.max():+.4f}  patch min phi_a={P.min():+.4f}  global min phi_a={pa.min():+.4f}  ice mass={pi.sum():.1f}  ice-edge width@cx={w:.1f} eps")
