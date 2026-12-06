#!/usr/bin/env python3
"""The thinnest ice and gas regions of a 2D test state, against the user's separation rule (2026-12-05).

    venv_lunar/bin/python studies/run3_tests/separation.py --run-folder RUN [--snapshot 0] [--W 1.5e-7]
                                                           [--min-widths 10] [--contact-exclusion 10]

Rule (user, 2026-12-05): two diffuse interfaces must be at least 10 interface widths apart, W being the decay length
of the profile phi = (1 - tanh(x / (sqrt 2 W)))/2. Their overlap falls like exp(-sqrt 2 d / W): 6 % at d = 2 W,
1e-6 at d = 10 W. Here the interfaces are the ice-gas surface and the grain surface, so every ice region and every
gas region in the pore must be at least min_widths W thick wherever it lies between two of them.

From the output contract of one snapshot (default the first): grain = pore share < 1/2, ice = pore and ice share of
the pore >= 1/2, gas = pore and ice share < 1/2. For the ice and for the gas, the Euclidean distance d of each node to
the nearest node outside the region (the box walls are not interfaces: the region is padded by its edge values),
the ridge nodes of d (d at least its 8 neighbors), and the local thickness 2 d there. Ridge nodes within
contact_exclusion W of a contact line (a node whose 3 x 3 neighborhood holds ice, gas and grain) are left out: at a
contact line the ice surface and the grain wall meet by definition. PASS when every remaining local thickness is at
least min_widths W.
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common3 import C  # noqa: E402


def thickness(region, dx, dy):
    pad = 2
    r = np.pad(region, pad, mode="edge")
    d = ndimage.distance_transform_edt(r, sampling=(dx, dy))[pad:-pad, pad:-pad]
    ridge = region & (d >= ndimage.maximum_filter(d, size=3) - 1e-15) & (d > 0)
    return d, ridge


def run_W(run_folder):
    """W of a generated-model run, from its gen_info.txt ('param W <value>')."""
    for line in open(os.path.join(run_folder, "gen_info.txt")):
        parts = line.split()
        if len(parts) >= 3 and parts[0] == "param" and parts[1] == "W":
            return float(parts[2])
    raise ValueError("no 'param W' in gen_info.txt")


def check_start(run_folder, min_widths=10.0, contact_exclusion=10.0):
    """The rule on the first snapshot, for the test checks: (ok, message)."""
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        main(["--run-folder", run_folder, "--W", repr(run_W(run_folder)), "--min-widths", repr(min_widths),
              "--contact-exclusion", repr(contact_exclusion)])
    r = json.loads(buf.getvalue())
    thin = {k: round(v["min_thickness_W"], 1) for k, v in r["regions"].items()}
    return r["pass"], f"thinnest regions at the start, in W: {thin} (rule: at least {min_widths} W)"


def measure(ice, gas, mesh, W, min_widths=10.0, contact_exclusion=10.0):
    """(ok, {region: {min_thickness_m, min_thickness_W, at_um}}) for 2D node arrays of ice and gas fraction."""
    pore = ice + gas
    s = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
    grain = pore < 0.5
    ice_r, gas_r = (~grain) & (s >= 0.5), (~grain) & (s < 0.5)
    X, Y = np.squeeze(mesh.X), np.squeeze(mesh.Y)
    dx = float(np.median(np.diff(mesh.axes[0])))
    dy = float(np.median(np.diff(mesh.axes[1])))
    n3 = lambda m: ndimage.maximum_filter(m.astype(np.uint8), size=3).astype(bool)  # noqa: E731
    contact = n3(ice_r) & n3(gas_r) & n3(grain)
    if contact.any():
        dc = ndimage.distance_transform_edt(~contact, sampling=(dx, dy))
    else:
        dc = np.full(ice.shape, np.inf)
    ok, regions = True, {}
    for name, reg in (("ice", ice_r), ("gas", gas_r)):
        if not reg.any():
            continue
        d, ridge = thickness(reg, dx, dy)
        keep = ridge & (dc > contact_exclusion * W)
        if not keep.any():
            continue
        t = 2 * d[keep]
        k = int(np.argmin(t))
        regions[name] = {"min_thickness_m": float(t[k]), "min_thickness_W": float(t[k] / W),
                         "at_um": [round(float(X[keep][k]) * 1e6, 2), round(float(Y[keep][k]) * 1e6, 2)]}
        ok = ok and t[k] >= min_widths * W
    return bool(ok), regions


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--run-folder", required=True)
    ap.add_argument("--snapshot", type=int, default=0, help="index into the snapshot list")
    ap.add_argument("--W", type=float, default=1.5e-7)
    ap.add_argument("--min-widths", type=float, default=10.0)
    ap.add_argument("--contact-exclusion", type=float, default=10.0, help="in W")
    a = ap.parse_args(argv)
    mesh = C.Mesh(C.run_opts(a.run_folder))
    f = C.snapshots(a.run_folder)[a.snapshot]
    c = C.load_contract(f, mesh)
    ok, regions = measure(np.squeeze(c["ice_fraction"]), np.squeeze(c["gas_fraction"]), mesh, a.W, a.min_widths,
                          a.contact_exclusion)
    out = {"run_folder": a.run_folder, "snapshot": os.path.basename(f), "W": a.W, "min_widths": a.min_widths,
           "contact_exclusion_W": a.contact_exclusion, "regions": regions}
    out["pass"] = bool(ok)
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
