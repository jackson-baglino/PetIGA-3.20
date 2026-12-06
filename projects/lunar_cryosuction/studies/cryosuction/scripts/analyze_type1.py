#!/usr/bin/env python3
"""Type 1 (one ice cap on a regolith wall): one row per run, from ice_bodies.csv and
ice_bodies_contacts.csv (postprocess/ice_bodies.py), nothing fitted beyond straight lines.

Columns
    G, vapor set, R0      from the run folder name (G > 0: warm at x = 0; R0 = initial arc radius)
    t_end                 last tracked time [d]
    A_end/A0              ice area at the end over the start; t_gone: first time area < 1 % of A0
    v_com                 center-of-mass speed along x [um/d], slope of a line through com_x(t)
                          over the window (default 10 % .. 90 % of the time the cap lives),
                          > 0: toward x = L (the cold end when G > 0)
    v_cl_warm, v_cl_cold  same for the contact line nearer x = 0 and the one nearer x = L
    dA/dt                 area change rate over the same window [um^2/d]
    dA/dt_est             (runs with both ends pinned, "ls") estimate of curvature-driven loss to the two
                          ends, attachment and 1D diffusion in series:
                          dA/dt = -d0 chi / (beta0/(2 th R) + K/(H (1/l_lo + 1/l_hi))),
                          K = rho_ice/(D_v rho_vs), d0, beta0, K from type5_model.consts (-20 C, alpha 1e-2),
                          chi = 1/R of a 60 deg cap with the area at the middle of the window
                          (A = R^2 (th - sin th cos th)), 2 th R its arc, H the box height (from the name),
                          l the distance from the cap center to each end. It leaves out the diffusion
                          resistance near the cap (vapor converging from the full height H onto a cap
                          much smaller than H) and the gradient: an order-of-magnitude check that
                          overestimates the rate.
Prints the window used. Writes a CSV with --csv.

    venv_cryosuction/bin/python studies/cryosuction/scripts/analyze_type1.py BATCH [--csv out.csv]
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

DAY = 86400.0


def _get(pat: str, s: str) -> str:
    m = re.search(pat, s)
    if m is None:
        sys.exit(f"analyze_type1: no {pat!r} in {s}")
    return m.group(1)


def parse_name(name: str):
    geom, exp = name.split("__", 1)
    R0 = float(_get(r"capR(\d+)", geom))
    xc = float(_get(r"_x(\d+)um", geom))
    m = re.search(r"_G([\d.]+)warmtop", exp)
    G = float(m.group(1)) if m else 0.0
    vap = _get(r"(?:warmtop|iso)_([A-Za-z0-9.\-]+?)_theta", exp)
    return R0, xc, G, vap


def loss_1d(A_um2: float, H_um: float, l_lo: float, l_hi: float, theta_deg: float = 60.0) -> float:
    """Curvature-driven loss rate of a cap to two pinned ends [um^2/d] (see the docstring)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from type5_model import consts
    k = consts()
    th = np.radians(theta_deg)
    R = np.sqrt(A_um2 / (th - np.sin(th) * np.cos(th))) * 1e-6
    r_att = k.beta0 / (2 * th * R)                                              # s/m^2 per unit area rate
    r_dif = k.K / (H_um * 1e-6 * (1 / (l_lo * 1e-6) + 1 / (l_hi * 1e-6)))
    rate = k.d0 / R / (r_att + r_dif)                                            # m^2/s
    return -rate * 1e12 * DAY


def slope(t, y):
    return float(np.polyfit(t, y, 1)[0]) if len(t) >= 3 else float("nan")


def analyze(run: Path, lo: float, hi: float):
    rows = list(csv.DictReader((run / "ice_bodies.csv").open()))
    t = np.array([float(r["t_s"]) for r in rows]) / DAY
    A = np.array([float(r["area_m2"]) for r in rows]) * 1e12
    cx = np.array([float(r["com_x"]) for r in rows]) * 1e6
    A0 = A[0]
    t_gone = float("nan")                      # the "death" event of ice_bodies.py (cap below its size floor)
    ev = run / "ice_bodies_events.txt"
    if ev.exists():
        deaths = [float(ln.split()[1]) / DAY for ln in ev.open() if not ln.startswith("#") and ln.split()[2] == "death"]
        t_gone = deaths[0] if deaths else t_gone
    t_live = t_gone if t_gone == t_gone else t[-1]
    w = (t >= lo * t_live) & (t <= hi * t_live)
    cl = defaultdict(list)
    for r in csv.DictReader((run / "ice_bodies_contacts.csv").open()):
        cl[float(r["t_s"]) / DAY].append(float(r["x"]) * 1e6)
    tc = np.array(sorted(k for k, v in cl.items() if len(v) == 2))
    xw = np.array([min(cl[k]) for k in tc])
    xc_ = np.array([max(cl[k]) for k in tc])
    wc = (tc >= lo * t_live) & (tc <= hi * t_live)
    Amid = float(np.interp(0.5 * (lo + hi) * t_live, t, A))
    return dict(Amid=Amid, t_end=float(t[-1]), A_ratio=float(A[-1] / A0), t_gone=t_gone, A0=A0,
                v_com=slope(t[w], cx[w]), v_clw=slope(tc[wc], xw[wc]), v_clc=slope(tc[wc], xc_[wc]),
                dAdt=slope(t[w], A[w]), dx_com=float(cx[w][-1] - cx[w][0]) if w.any() else float("nan"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("batch")
    ap.add_argument("--csv", default=None)
    ap.add_argument("--window", type=float, nargs=2, default=(0.1, 0.9),
                    help="fit window as fractions of the cap's life (default 0.1 0.9)")
    a = ap.parse_args(argv)
    runs = sorted(p for p in Path(a.batch).iterdir() if "__" in p.name and (p / "ice_bodies.csv").exists())
    if not runs:
        sys.exit("analyze_type1: no runs with ice_bodies.csv")
    print(f"batch {a.batch}\nfit window {a.window[0]:.2f}-{a.window[1]:.2f} of each cap's life; "
          f"x = 0 warm when G > 0; speeds > 0 toward x = L")
    hdr = ("G", "vapor", "R0", "x0", "t_end", "A_end/A0", "t_gone", "v_com", "v_cl_warm", "v_cl_cold", "dA/dt",
           "dA/dt_est")
    print(f"{hdr[0]:>5} {hdr[1]:>8} {hdr[2]:>4} {hdr[3]:>4} {hdr[4]:>6} {hdr[5]:>9} {hdr[6]:>7} "
          f"{hdr[7]:>8} {hdr[8]:>9} {hdr[9]:>9} {hdr[10]:>9} {hdr[11]:>9}   [um, d, um/d, um^2/d]")
    out = []
    for r in runs:
        R0, xc, G, vap = parse_name(r.name)
        d = analyze(r, *a.window)
        Lx, H = (float(v) for v in _get(r"box(\d+x\d+)um", r.name).split("x"))
        d["dAdt_est"] = loss_1d(d["Amid"], H, xc, Lx - xc) if vap == "ls" else float("nan")
        out.append(dict(run=r.name, G=G, vapor=vap, R0=R0, x0=xc, **d))
        print(f"{G:5.0f} {vap:>8} {R0:4.0f} {xc:4.0f} {d['t_end']:6.1f} {d['A_ratio']:9.4f} {d['t_gone']:7.1f} "
              f"{d['v_com']:+8.4f} {d['v_clw']:+9.4f} {d['v_clc']:+9.4f} {d['dAdt']:+9.1f} {d['dAdt_est']:+9.1f}")
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            wtr = csv.DictWriter(fh, fieldnames=list(out[0]))
            wtr.writeheader()
            wtr.writerows(out)
        print(f"wrote {a.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
