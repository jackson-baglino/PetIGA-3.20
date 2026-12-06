#!/usr/bin/env python3
"""Preflight of a test start: the rules of preflight_rules.json, checked on the start a setup wrote, before any run.

    venv_workflows/bin/python studies/run3_tests/preflight.py --tests TESTS.json --id ID --project CHECKOUT
                                                              [--rules preflight_rules.json]

The user approved this gate on 2026-12-06: a test whose start breaks a rule is the test's fault, not the model's,
and must not reach a simulation. Every rule is in preflight_rules.json with its source. Everything is computed
from what the solver will read: the options (inputs/solver.opts, the geometry and experiment opts of the test,
then its flags), the grain file (-psi_file) and the start (-initial_cond) the setup wrote, and the model file and
generated contract module of -generated_model in the checkout. Checks that need a declaration read the test's
"preflight" entry: {"drive": "flat" | "disk" | "cap" | number, "theta_deg": angle for "cap", "exempt": {rule:
reason}}. A rule the test is exempt from is reported with its reason and not judged. A rule that cannot be
evaluated (a 1D test for a 2D rule, a model without a function the rule needs) is reported as not applicable.

Prints one JSON object (pass, checks, exempt, inputs) and exits 0 when every judged rule passes, 1 otherwise.
Runs in venv_workflows (SymPy, for the model's functions).
"""
import argparse
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import sympy as sp
from scipy import ndimage

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "preprocess"))
sys.path.insert(0, str(ROOT / "scripts" / "model_development"))
from common3 import C, cap_radius  # noqa: E402
import comp_resolution as CR  # noqa: E402
import separation  # noqa: E402
from stored_water import design, resolve  # noqa: E402


def find_opts(project, kind, name):
    hits = sorted((Path(project) / "inputs" / kind).rglob(f"{name}.opts"))
    hits = [h for h in hits if "scratch" not in h.parts]
    if not hits:
        local = HERE / "opts" / kind / f"{name}.opts"
        if local.is_file():
            return local
    if len(hits) != 1:
        raise SystemExit(f"{kind} opts {name!r}: {len(hits)} matches in {project}/inputs/{kind}")
    return hits[0]


def flag_dict(flags):
    out, i = {}, 0
    while i < len(flags):
        if flags[i].startswith("-") and i + 1 < len(flags) and not flags[i + 1].startswith("-"):
            out[flags[i]] = flags[i + 1]
            i += 2
        else:
            out[flags[i]] = "1"
            i += 1
    return out


class Start:
    """Everything the solver will read for one test, loaded once."""

    def __init__(self, test, project):
        self.project = Path(project)
        opts = C.read_opts_files([self.project / "inputs" / "solver.opts",
                                  find_opts(project, "geometry", test["geometry"]),
                                  find_opts(project, "experiment", test["experiment"])])
        self.flags = flag_dict(test.get("flags", []))
        opts.update(self.flags)
        self.opts = opts
        self.mesh = C.Mesh(opts)
        self.dim = self.mesh.dim
        name = self.flags.get("-generated_model")
        if not name:
            raise SystemExit("the test runs no generated model (-generated_model); preflight covers generated models")
        self.model = json.load(open(self.project / "scripts" / "model_development" / "codegen" / "models"
                                    / f"{name}.json"))
        spec = importlib.util.spec_from_file_location(
            "contract", self.project / "src" / "generated" / f"gen_{name}_contract.py")
        self.mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.mod)
        self.fields = list(self.mod.FIELDS)
        self.temp_c = float(opts.get("-temp", "-20"))
        gen = {}
        for k, v in self.flags.items():
            if k.startswith("-gen_"):
                try:
                    gen[k[len("-gen_"):]] = float(v)
                except ValueError:          # a list option (boundary values), not a parameter
                    pass
        self.gen = gen
        self.vals = CR.params_of(self.model, dict(gen, temp0=self.temp_c, T_K=self.temp_c + 273.15))
        shape = self.mesh.shape
        self.u = C.read_nodes(self.project / self.flags["-initial_cond"], shape, len(self.fields))
        aux_names = list(getattr(self.mod, "AUX", ())) or ["pore_mask"]
        self.aux = C.read_nodes(self.project / self.flags["-psi_file"], shape, len(aux_names))
        self.U = {n: self.u[..., k] for k, n in enumerate(self.fields)}
        self.A = {n: self.aux[..., k] for k, n in enumerate(aux_names)}
        self.par = dict(self.mod.PARAM_DEFAULT)
        self.par.update({k: v for k, v in gen.items()}, temp0=self.temp_c)
        self.c = self.mod.to_contract(self.U, self.A, self.par)
        self.h = float(opts["-Lx"]) / int(float(opts["-Nx"]))
        self.W = gen.get("W")

    def function(self, name, T_C=None):
        v = dict(self.vals)
        if T_C is not None:
            v["T_K"] = T_C + v.get("T_off", 273.15)
        return CR.function_value(self.model, name, v)

    def at_qp(self):
        """Fields, aux and contract at the solver's 3 x 3 Gauss points (2D), with the point weights."""
        Lx, Ly = float(self.opts["-Lx"]), float(self.opts["-Ly"])
        Nx, Ny = int(float(self.opts["-Nx"])), int(float(self.opts["-Ny"]))
        Bx, wx, xq = design(Lx, Nx)
        By, wy, yq = design(Ly, Ny)
        q = {n: Bx @ np.squeeze(v) @ By.T for n, v in self.U.items()}
        a = {n: Bx @ np.squeeze(v) @ By.T for n, v in self.A.items()}
        c = self.mod.to_contract(q, a, self.par)
        return q, a, c, (Bx, By, np.outer(wx, wy), xq, yq)


def regions(st):
    ice, gas = np.squeeze(st.c["ice_fraction"]), np.squeeze(st.c["gas_fraction"])
    pore = ice + gas
    share = np.where(pore > 1e-6, ice / np.maximum(pore, 1e-12), 0.0)
    grain = pore < 0.5
    return ice, gas, share, grain, (~grain) & (share >= 0.5), (~grain) & (share < 0.5)


# ------------------------------------------------------------------------------------------------- the rules
def r_fields_valid(st, rule, decl):
    tol = rule["tol"]
    bad = []
    for n, v in st.U.items():
        if not np.all(np.isfinite(v)):
            bad.append(f"{n} not finite")
    ice, gas = st.c["ice_fraction"], st.c["gas_fraction"]
    if ice.min() < -tol or ice.max() > 1 + tol or gas.min() < -tol or (ice + gas).max() > 1 + tol:
        bad.append(f"fractions out of [0, 1]: ice [{ice.min():.3g}, {ice.max():.3g}], gas min {gas.min():.3g}")
    if st.c["rho_v"].min() < 0:
        bad.append(f"rho_v min {st.c['rho_v'].min():.3g}")
    if (st.c["T"] + 273.15).min() <= 0:
        bad.append("T <= 0 K")
    return not bad, {"problems": bad}


def algebraic_equations(st):
    F = st.model["functions"]
    F = F if isinstance(F, dict) else {f["name"]: f for f in F}
    out = []
    for field, eq in st.model["equations"].items():
        if eq.get("F1"):
            continue
        e = resolve(eq["F0"], F)
        names = {str(s) for s in e.free_symbols}
        if any(n.endswith("_t") or n.startswith("grad_") for n in names):
            continue
        out.append((field, e))
    return out


def r_algebraic(st, rule, decl):
    """Weak residual of each algebraic equation, int N_a F0 / int N_a, at the solver's Gauss points: the form the
    solver enforces (a start that meets the relation at the nodes but not in this form still jumps at step one)."""
    eqs = algebraic_equations(st)
    if not eqs:
        return None, {"note": "the model has no algebraic equation"}
    if st.dim != 2:
        return None, {"note": "2D only"}
    q, a, _, (Bx, By, W2, _, _) = st.at_qp()
    env = dict(st.vals, **q, **a)
    worst = {}
    for field, e in eqs:
        args = sorted(e.free_symbols, key=str)
        missing = [str(s) for s in args if str(s) not in env]
        if missing:
            return None, {"note": f"equation of {field}: no value for {missing}"}
        res = sp.lambdify(args, e, "numpy")(*[env[str(s)] for s in args]) * np.ones_like(W2)
        r = Bx.T @ (res * W2) @ By
        norm = Bx.T @ W2 @ By
        rel = np.abs(r) / np.maximum(norm, 1e-300)
        k = np.unravel_index(int(np.argmax(rel)), rel.shape)
        worst[field] = {"max_weak_residual": float(rel.max()),
                        "at_um": [round(float(st.mesh.axes[0][k[0]]) * 1e6, 2),
                                  round(float(st.mesh.axes[1][k[1]]) * 1e6, 2)]}
    ok = all(v["max_weak_residual"] <= rule["tol"] for v in worst.values())
    return ok, worst


def r_band_elements(st, rule, decl):
    names = {p["name"] for p in st.model["params"]}
    got = {}
    for n, f in rule["band_in_widths"].items():
        if n in names and n in st.gen:
            got[n] = f * st.gen[n] / st.h
    if not got:
        return None, {"note": "the model declares no interface width set by the test"}
    ok = all(rule["min"] <= v <= rule["max"] for v in got.values())
    return ok, {"elements": {k: round(v, 2) for k, v in got.items()}, "h_m": st.h}


def kinetic(st):
    alpha = st.gen.get("alpha_c")
    if alpha is None or st.W is None:
        return None
    try:
        info, tau, corr = CR.kinetic_share(st.model, st.vals, st.temp_c, alpha, 0.1)
    except Exception as e:      # a model without the functions the rule needs
        return {"error": f"{type(e).__name__}: {e}"}
    return {"share": corr(st.W), "tau_phi_s": tau(st.W), "alpha_c": alpha}


def r_kinetic_share(st, rule, decl):
    k = kinetic(st)
    if k is None or "error" in k:
        return None, {"note": "no alpha_c or W, or the model lacks a function: " + str(k)}
    return k["share"] <= rule["max"], {"share": round(k["share"], 4), "alpha_c": k["alpha_c"]}


def r_dtmax(st, rule, decl):
    k = kinetic(st)
    if k is None or "error" in k or "-dtmax" not in st.opts:
        return None, {"note": "no tau_phi or no -dtmax"}
    dtmax = float(st.opts["-dtmax"])
    lim = rule["max_over_tau"] * k["tau_phi_s"]
    return dtmax <= lim * (1 + rule["tol"]), {"dtmax_s": dtmax, "two_tau_phi_s": round(lim, 4)}


def interior(st, grain, margin):
    """Pore nodes farther than margin from every grain node."""
    dx = float(np.median(np.diff(st.mesh.axes[0])))
    dy = float(np.median(np.diff(st.mesh.axes[1])))
    if not grain.any():
        return ~grain, (dx, dy)
    d = ndimage.distance_transform_edt(~grain, sampling=(dx, dy))
    return d > margin, (dx, dy)


def r_smoothness(st, rule, decl):
    if st.dim != 2 or st.W is None:
        return None, {"note": "2D with W only"}
    _, _, share, grain, _, _ = regions(st)
    keep, (dx, dy) = interior(st, grain, 2 * st.h)
    sx = np.abs(np.diff(share, axis=0)) / dx
    sy = np.abs(np.diff(share, axis=1)) / dy
    sx = np.where(keep[1:, :] & keep[:-1, :], sx, 0.0)
    sy = np.where(keep[:, 1:] & keep[:, :-1], sy, 0.0)
    worst = max(sx.max(), sy.max())
    ref = 1.0 / (2 * math.sqrt(2) * st.W)
    return worst <= rule["max_ratio"] * ref, {"max_slope_over_profile": round(float(worst / ref), 3)}


def r_separation(st, rule, decl):
    if st.dim != 2 or st.W is None:
        return None, {"note": "2D with W only"}
    ice, gas = np.squeeze(st.c["ice_fraction"]), np.squeeze(st.c["gas_fraction"])
    ok, reg = separation.measure(ice, gas, st.mesh, st.W, rule["min_widths"], rule["contact_exclusion_widths"])
    return ok, {k: round(v["min_thickness_W"], 1) for k, v in reg.items()}


def r_no_gas_at_contact(st, rule, decl):
    if st.dim != 2 or st.W is None:
        return None, {"note": "2D with W only"}
    _, _, _, grain, ice_r, gas_r = regions(st)
    if not grain.any() or not ice_r.any():
        return None, {"note": "no ice on a grain"}
    dx = float(np.median(np.diff(st.mesh.axes[0])))
    dy = float(np.median(np.diff(st.mesh.axes[1])))
    dist = {n: ndimage.distance_transform_edt(~m, sampling=(dx, dy)) for n, m in
            (("grain", grain), ("ice", ice_r), ("gas", gas_r))}
    _, _, c, (_, _, _, xq, yq) = st.at_qp()
    ix = np.clip(np.searchsorted(st.mesh.axes[0], xq), 0, len(st.mesh.axes[0]) - 1)
    iy = np.clip(np.searchsorted(st.mesh.axes[1], yq), 0, len(st.mesh.axes[1]) - 1)
    near = lambda n: dist[n][np.ix_(ix, iy)]  # noqa: E731
    pore = c["ice_fraction"] + c["gas_fraction"]
    at = (near("grain") <= 1.5 * st.h) & (near("ice") <= 1.5 * st.h) & (near("gas") >= 10 * st.W) & (pore > 1e-3)
    if not at.any():
        return None, {"note": "no wall under ice away from contact lines"}
    g = c["gas_fraction"][at] / pore[at]
    return float(g.max()) <= rule["max_gas_share"], {"max_gas_share": round(float(g.max()), 4),
                                                     "gauss_points": int(at.sum())}


def curvature(st, share):
    """Curvature of the ice-share level sets at the nodes, div(grad s / |grad s|)."""
    dx = float(np.median(np.diff(st.mesh.axes[0])))
    dy = float(np.median(np.diff(st.mesh.axes[1])))
    gx, gy = np.gradient(share, dx, dy)
    n = np.hypot(gx, gy) + 1e-30
    kappa = np.gradient(gx / n, dx, axis=0) + np.gradient(gy / n, dy, axis=1)
    return kappa


def r_min_radius(st, rule, decl):
    if st.dim != 2:
        return None, {"note": "2D only"}
    rmin = st.vals.get("R_min")
    if rmin is None:
        return None, {"note": "the model has no R_min"}
    _, _, share, grain, ice_r, gas_r = regions(st)
    lab, n = ndimage.label(ice_r)
    nx, ny = share.shape
    dx = float(np.median(np.diff(st.mesh.axes[0])))
    dy = float(np.median(np.diff(st.mesh.axes[1])))
    kappa = curvature(st, share)
    dg = ndimage.distance_transform_edt(~grain, sampling=(dx, dy)) if grain.any() else np.full(share.shape, np.inf)
    out, ok = [], True
    band = (share > 0.3) & (share < 0.7) & (dg > 10 * st.W)
    for k in range(1, n + 1):
        body = lab == k
        if body[0, :].any() or body[-1, :].any() or body[:, -1].any():
            continue                      # spans the box: a layer, no finite radius
        near = ndimage.binary_dilation(body, iterations=3) & band
        if near.sum() < 5:
            continue
        R = 1.0 / float(np.median(np.abs(kappa[near])))
        Rc = 1.0 / float(np.percentile(np.abs(kappa[near]), 95))
        out.append({"body_radius_um": round(R * 1e6, 3), "tightest_corner_um": round(Rc * 1e6, 3)})
        ok = ok and R >= rmin
    if not out:
        return None, {"note": "no finite ice body"}
    return ok, {"bodies": out, "R_min_um": rmin * 1e6}


def r_start_drive(st, rule, decl):
    want = decl.get("drive")
    if want is None:
        return False, {"note": "the test declares no 'drive' (flat, disk, cap or a number); declare it or exempt"}
    if st.dim != 2:
        return None, {"note": "2D only"}
    ice, gas, share, grain, ice_r, gas_r = regions(st)
    dx = float(np.median(np.diff(st.mesh.axes[0])))
    dy = float(np.median(np.diff(st.mesh.axes[1])))
    far = ndimage.distance_transform_edt(gas_r, sampling=(dx, dy)) >= 10 * st.W
    if not far.any():
        return None, {"note": "no gas 10 W from every interface"}
    rvs = st.function("rho_vs", st.temp_c)
    T = np.squeeze(st.c["T"])
    if np.ptp(T[far]) > 1e-6:
        return None, {"note": "temperature not uniform in the gas"}
    sigma = float(np.median(np.squeeze(st.c["rho_v"])[far] / rvs - 1))
    d0 = st.function("d_0", st.temp_c)
    area = st.mesh.integral(np.squeeze(st.c["ice_fraction"]))
    if want == "flat":
        target, how = 0.0, "flat"
    elif want == "disk":
        R = math.sqrt(area / math.pi)
        target, how = d0 / R, f"disk R {R * 1e6:.3f} um"
    elif want == "cap":
        R = cap_radius(area, math.radians(float(decl["theta_deg"])))
        target, how = d0 / R, f"cap R_eq {R * 1e6:.3f} um at {decl['theta_deg']} deg"
    else:
        target, how = float(want), "declared"
    return abs(sigma - target) <= rule["tol_abs"], {"sigma0": round(sigma, 7), "declared": round(target, 7),
                                                    "how": how}


RULES = {"fields_valid": r_fields_valid, "algebraic": r_algebraic, "band_elements": r_band_elements,
         "kinetic_share": r_kinetic_share, "dtmax": r_dtmax, "smoothness": r_smoothness,
         "separation": r_separation, "no_gas_at_contact": r_no_gas_at_contact, "min_radius": r_min_radius,
         "start_drive": r_start_drive}


def preflight(test, project, rules_path=HERE / "preflight_rules.json"):
    rules = json.load(open(rules_path))["rules"]
    decl = test.get("preflight", {})
    exempt = decl.get("exempt", {})
    st = Start(test, project)
    checks, ok = [], True
    for name, rule in rules.items():
        if name in exempt:
            checks.append({"rule": name, "verdict": "exempt", "reason": exempt[name]})
            continue
        try:
            passed, info = RULES[name](st, rule, decl)
        except Exception as e:  # a rule that crashes is a failed preflight, with the error shown
            passed, info = False, {"error": f"{type(e).__name__}: {e}"}
        verdict = "n/a" if passed is None else ("pass" if passed else "FAIL")
        checks.append({"rule": name, "verdict": verdict, **info})
        ok = ok and passed is not False
    return {"id": test["id"], "pass": bool(ok), "checks": checks, "exempt": exempt,
            "inputs": {"initial_cond": st.flags.get("-initial_cond"), "psi_file": st.flags.get("-psi_file"),
                       "model": st.flags.get("-generated_model"), "h_m": st.h, "W": st.W,
                       "alpha_c": st.gen.get("alpha_c"), "temp_C": st.temp_c}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--tests", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--project", required=True)
    ap.add_argument("--rules", default=str(HERE / "preflight_rules.json"))
    a = ap.parse_args(argv)
    tests = json.load(open(a.tests))["tests"]
    test = next(t for t in tests if t["id"] == a.id)
    out = preflight(test, os.path.abspath(a.project), a.rules)
    print(json.dumps(out))
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
