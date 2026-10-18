#!/usr/bin/env python3
"""Bubble metrics for the tangent grain pair with sediment cores (2D, axis 0 = y).
interior air = max phi_a at nodes deeper than 6 eps inside either ice grain but OUTSIDE the sediment core (the ice shell)
core film    = max phi_a on the ring between the sediment core and the ice shell (ice-sediment interface), +-3 eps of Rs
global min phi_a. Reports per sampled snapshot."""
import sys, glob, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0]); import film
Nx, Ny, Lx, Ly, R, Rs, eps = 304, 190, 1.0e-4, 6.25e-5, 1.875e-5, 9.375e-6, 4.6648e-7
nx, ny = Nx + 2, Ny + 2
x = np.arange(nx) * Lx / Nx; y = np.arange(ny) * Ly / Ny; X, Y = np.meshgrid(x, y)
cx = (0.5 * Lx - R, 0.5 * Lx + R); cy = 0.5 * Ly
d = [np.hypot(X - c, Y - cy) for c in cx]; dmin = np.minimum(*d)
shell = (dmin < R - 6 * eps) & (dmin > Rs + 3 * eps)
ring = np.abs(dmin - Rs) < 3 * eps
for dd in sys.argv[1:]:
    fs = sorted(glob.glob(f"{dd}/sol_*.dat")); print(dd.split("/")[-1], len(fs), "snapshots")
    for i in sorted(set([0, len(fs)//4, len(fs)//2, 3*len(fs)//4, len(fs)-1])):
        v = film.load(fs[i]).reshape(ny, nx, 4); pi, ps = v[..., 0], v[..., 3]; pa = 1 - pi - ps
        print(f"  snap {i:3d}: interior-shell max phi_a={pa[shell].max():+.4f}  core-ring max phi_a={pa[ring].max():+.4f}  global min phi_a={pa.min():+.4f}  ice mass={pi.sum():.1f}")
