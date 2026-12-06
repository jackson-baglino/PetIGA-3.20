#!/usr/bin/env python3
"""grain_pair_export.py -- export an Enceladus grain-pair run for the slide movie (slides/movies/grain_pair.py).

Runs in the ENCELADUS venv, because the fields, the neck width and the fits come from enceladus_DSM code
(postprocess/pplib.py, studies/molaro_2019/demmenie/analyze_demmenie.py and movie_demmenie_slide.py, the
script that made the grain-pair movie in deck v4):

    enceladus_DSM/venv_enceladus/bin/python slides/movies/grain_pair_export.py <run> <out.npz>
        [--h 0.25] [--zwin 178] [--rwin 98] [--open-t-min 1.0] [--relax-tau 11]

Writes, for every snapshot at t >= --open-t-min (the slide rules' opening frame):
  t [s]; phi and sigma (supersaturation over flat ice, not scaled) on the uniform QUARTER grid (r >= 0,
  z >= 0; float16), resampled as movie_demmenie_slide.resample does; the neck width curve (neck_width.csv:
  t [s], w [um], neck plane z [um]) and each snapshot's sample index; the end fit C (t + t0)^a and the
  one-third law C (t + t0)^(1/3) from analyze_demmenie.analyse, evaluated on a time grid; and the boundary
  conditions read from outp.txt (T on the outer faces, the wall humidity h).
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

ENC = Path("/Users/jacksonbaglino/PetIGA-3.20/projects/enceladus_DSM")
DEM = ENC / "studies" / "molaro_2019" / "demmenie"
sys.path.insert(0, str(DEM))
sys.path.insert(0, str(ENC / "postprocess"))
import pplib  # noqa: E402  (enceladus_DSM/postprocess/pplib.py)
from analyze_demmenie import HOUR, _p3, _pl, analyse  # noqa: E402
from movie_demmenie_slide import resample  # noqa: E402


def boundary(run):
    """(T on the outer Dirichlet faces [C], wall humidity h) from the run's BOUNDARY CONDITIONS table."""
    txt = (run / "outp.txt").read_text(errors="replace")
    Ts = [float(x) for x in re.findall(r"Dirichlet\s+(-?\d+\.\d+)\s+Dirichlet", txt)]
    m = re.search(r"rho_v wall\s*=\s*h\s*.*?=\s*([\d.]+)\s*×", txt)
    if not Ts or not m:
        sys.exit(f"grain_pair_export: could not read the boundary table of {run}/outp.txt")
    return Ts, float(m.group(1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--h", type=float, default=0.25, help="resampling grid spacing [um] (deck v4: 0.25)")
    ap.add_argument("--zwin", type=float, default=178.0, help="half-length of the view along the pair axis [um]")
    ap.add_argument("--rwin", type=float, default=98.0, help="half-width of the view across the pair [um]")
    ap.add_argument("--open-t-min", type=float, default=1.0)
    ap.add_argument("--relax-tau", type=float, default=11.0)
    a = ap.parse_args()

    tmap = pplib.step_times(a.run)
    files = sorted(a.run.glob("vtkOut/solV_*.vts"), key=lambda f: pplib.step_of(str(f)))
    snaps = [(tmap[pplib.step_of(str(f))], f) for f in files if pplib.step_of(str(f)) in tmap]
    snaps = [s for s in snaps if s[0] >= a.open_t_min]
    A = analyse(a.run, a.relax_tau)
    fit, third = A["free"], A["third"]
    nk = np.genfromtxt(a.run / "neck_width.csv", delimiter=",", names=True)
    tc, wc = A["t"], A["w"]                                       # s, um
    zc = nk["x_neck_m"] * 1e6
    ts = np.array([t for t, _ in snaps])
    kf = np.array([int(np.argmin(np.abs(tc - t))) for t in ts])
    if np.max(np.abs(tc[kf] - ts)) > 3.6:
        sys.exit("grain_pair_export: a snapshot time is missing from neck_width.csv; re-run neck_width.py")
    zu = np.arange(0.0, a.zwin + 1e-9, a.h)
    ru = np.arange(0.0, a.rwin + 1e-9, a.h)
    PHI = np.empty((len(snaps), len(ru), len(zu)), np.float16)
    SIG = np.empty_like(PHI)
    for k, (_, f) in enumerate(snaps):
        fd, X, Y = pplib.read_vts(str(f), want=("IcePhase", "VaporDensity", "Temperature"))
        z, r = X[0, :] * 1e6, Y[:, 0] * 1e6
        PHI[k] = resample(fd["IcePhase"], z, r, zu, ru)
        SIG[k] = resample(pplib.supersaturation(fd["VaporDensity"], fd["Temperature"]), z, r, zu, ru)
    tt = np.linspace(A["tk"][0], A["tk"][-1], 400)
    Ts, h = boundary(a.run)
    np.savez(a.out, t=ts, phi=PHI, sigma=SIG, zu=zu, ru=ru, tc=tc, wc=wc, zc=zc, kf=kf,
             tt=tt, w_third=_p3(tt, third["C"], third["t0"]), w_fit=_pl(tt, fit["C"], fit["t0"], fit["a"]),
             fit_a=fit["a"], fit_C=fit["C"], fit_t0=fit["t0"], third_C=third["C"], third_t0=third["t0"],
             third_rms=third["rms"], T_faces=np.array(Ts), h_wall=h, hour=HOUR)
    print(f"grain_pair_export: {len(snaps)} snapshots ({ts[0]:.4g}-{ts[-1]:.4g} s), quarter grid "
          f"{len(ru)} x {len(zu)}, fit a = {fit['a']:.3f}, outer T {sorted(set(Ts))} C, h_wall {h}")


if __name__ == "__main__":
    main()
