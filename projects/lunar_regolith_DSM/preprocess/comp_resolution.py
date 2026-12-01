#!/usr/bin/env python3
"""comp_resolution.py: interface widths and mesh for a generated model (run 3 and later), from the model's own bounds.

The counterpart of comp_eps.py (which serves the hand-written model). A generated model declares each numerical
length it needs as a "resolution" parameter with derived bounds and a value rule (model.json). This tool evaluates
those bounds, picks the widths, and sets the mesh by the user's rule (2026-11-29): 5 to 10 elements across the
0.05-0.95 band of every diffuse interface.

    venv_workflows/bin/python preprocess/comp_resolution.py --Lx 2e-5 --Ly 2e-5 [--elements 6]
        [--model MODEL.json] [--theta-range 20 160] [--set R_min=5e-6 ...] [--safety 0.9]
        [--alpha-c 1e-3 [--temp -20] [--kin-share 0.1]] [--json]

Steps and assumptions (each printed):
1. The ice-gas width W: W = safety * (its upper bound); the bounds contain no mesh length.
2. The mesh: the flat ice profile of run 3's model is phi_0 = (1 - tanh(x / (sqrt(2) W))) / 2 (derivation S041),
   whose 0.05-0.95 band is 2 ln 19 W / sqrt 2 = 4.164 W; h = band / elements. The model's own mesh rule W >= h is
   then met for any elements >= 4.2.
3. The grain-wall width xi_g (if the model has one): its flat-wall profile S = 1 - exp(-x/xi_g)/2 (outside) has a
   0.05-0.95 band of 2 ln 10 xi_g = 4.605 xi_g, so the same element rule asks xi_g >= elements * h / 4.605; xi_g is
   the largest of that and its lower bound (over the contact-angle range), and must not exceed its upper bound.
4. The smoothing length ell_s (if any): its value rule, clipped to its bounds.
5. Element counts, unknowns and the ranks the run caps allow (20k to 100k unknowns per rank), and the -gen_ options.
6. With --alpha-c: the kinetic share check (user, 2026-12-01). The model's relaxation time carries the attachment
   kinetics, rho_i beta_sub, plus a thin-interface correction, a_e (rho_i - rho_vs) W / D_v (tau_S041). The correction
   comes from the model's own derivation and has not been checked independently, so W is kept small enough that it
   is at most --kin-share (default 0.1) of the bracket: W <= share/(1 - share) rho_i beta_sub D_v / (a_e (rho_i -
   rho_vs)). This is comp_eps.py's B-VAPOR bound (eps <= D_v beta) with a stated share; it binds at large alpha_c
   (about 2.8e-8 m at alpha_c = 1, -20 C) and not at alpha_c = 1e-3 (about 2.8e-5 m). It joins the upper bounds of
   step 1, so the safety factor applies to it too. The tool also prints tau_phi at the flat interface (Q_s = 1) and
   dtmax = 2 tau_phi, the time-step cap used for the hand-written model since 2026-10-02.
A model without xi_g or ell_s (the S142 and later candidates) gets only W and the mesh. Every bound is reported with
its binding term. Parameters can be overridden with --set (for example the smallest grain radius of a sample).
"""
import argparse
import json
import math
import sys
from pathlib import Path

import sympy as sp

DEFAULT_MODEL = Path("/Users/jacksonbaglino/PetIGA-3.20/.claude/worktrees/fullrun-code/projects/lunar_regolith_DSM/"
                     "scripts/model_development/codegen/models/run3/run3_S107.json")
BAND_PHI = 2 * math.log(19) / math.sqrt(2)          # 0.05-0.95 band of the tanh(x/(sqrt 2 W)) profile, in W
BAND_WALL = 2 * math.log(10)                        # 0.05-0.95 band of the exponential wall profile, in xi_g


def params_of(model, overrides):
    vals = {}
    for p in model["params"]:
        if p.get("value") is not None:
            vals[p["name"]] = float(p["value"])
    vals.update(overrides)
    return vals


def evaluate(expr, vals):
    """Value of a bound expression; Min/Max over a list are kept so the binding term can be named."""
    e = sp.sympify(expr, locals={n: sp.Symbol(n) for n in vals} | {"Min": sp.Min, "Max": sp.Max})
    missing = sorted(str(s) for s in e.free_symbols if str(s) not in vals)
    if missing:
        raise ValueError(f"bound {expr!r} needs values for {missing} (give them with --set)")
    return float(sp.N(e.xreplace({sp.Symbol(k): sp.Float(v) for k, v in vals.items()})))


def terms(expr, vals):
    """[(term text, value)] of a Min/Max bound, or one item."""
    e = sp.sympify(expr, locals={n: sp.Symbol(n) for n in vals} | {"Min": sp.Min, "Max": sp.Max})
    args = e.args if isinstance(e, (sp.Min, sp.Max)) else (e,)
    out = []
    for a in args:
        try:
            out.append((str(a), float(sp.N(sp.sympify(a).xreplace({sp.Symbol(k): sp.Float(v) for k, v in vals.items()})))))
        except (TypeError, ValueError):
            out.append((str(a), float("nan")))
    return out


def function_value(model, name, vals):
    """Value of one of the model's functions, its own functions substituted until only parameters remain."""
    F = model["functions"]
    F = F if isinstance(F, dict) else {f["name"]: f for f in F}
    syms = {n: sp.Symbol(n) for n in list(vals) + list(F)}
    e = sp.sympify(F[name]["expr"], locals=syms)
    for _ in range(20):
        sub = {sp.Symbol(n): sp.sympify(F[n]["expr"], locals=syms) for n in (str(x) for x in e.free_symbols) if n in F}
        if not sub:
            break
        e = e.xreplace(sub)
    return evaluate(str(e), vals)


def kinetic_share(model, vals, temp_c, alpha_c, share):
    """Step 6: the W bound from the kinetic share, and tau_phi at Q_s = 1 for a given W (as a function)."""
    v = dict(vals, T_K=temp_c + vals.get("T_off", 273.15), alpha_c=alpha_c)
    beta, a_e = function_value(model, "beta_sub", v), function_value(model, "a_e", v)
    dv, rvs, d0 = (function_value(model, n, v) for n in ("D_v", "rho_vs", "d_0"))
    ri = v["rho_i"]
    w_kin = share / (1 - share) * ri * beta * dv / (a_e * (ri - rvs))

    def tau(W):
        return W ** 2 * (ri * beta + a_e * (ri - rvs) * W / dv) / (rvs * d0)

    def corr_share(W):
        c = a_e * (ri - rvs) * W / dv
        return c / (ri * beta + c)
    return {"bound": w_kin, "beta_sub": beta, "a_e": a_e, "D_v": dv, "rho_vs": rvs, "d_0": d0}, tau, corr_share


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--model", default=str(DEFAULT_MODEL))
    ap.add_argument("--Lx", type=float, required=True)
    ap.add_argument("--Ly", type=float, default=0.0)
    ap.add_argument("--Lz", type=float, default=0.0)
    ap.add_argument("--elements", type=float, default=6.0, help="elements across the 0.05-0.95 band (5 to 10)")
    ap.add_argument("--theta-range", type=float, nargs=2, default=(20.0, 160.0), metavar=("LO", "HI"))
    ap.add_argument("--safety", type=float, default=0.9, help="W = safety * its upper bound")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    ap.add_argument("--fields", type=int, default=0, help="unknowns per node (default: the model's field count)")
    ap.add_argument("--alpha-c", type=float, default=None, help="condensation coefficient: adds the kinetic share bound")
    ap.add_argument("--temp", type=float, default=-20.0, help="temperature in C for the kinetic share check")
    ap.add_argument("--kin-share", type=float, default=0.1, help="largest share of the correction in tau_phi")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    if not 5.0 <= a.elements <= 10.0:
        sys.exit("--elements must be between 5 and 10 (user's rule, 2026-11-29)")
    model = json.loads(Path(a.model).read_text())
    P = {p["name"]: p for p in model["params"]}
    vals = params_of(model, {k: float(v) for k, v in (s.split("=", 1) for s in a.set)})
    out = {"model": model.get("name"), "model_file": a.model, "elements_across_band": a.elements, "steps": []}

    # 1. W
    wb = P["W"]["resolution"]["bounds"]
    W_up_terms = terms(wb[1], vals)
    if a.alpha_c is not None:
        if not 0 < a.alpha_c <= 1 or not 0 < a.kin_share < 1:
            sys.exit("--alpha-c must be in (0, 1] and --kin-share in (0, 1)")
        kin, tau_of, share_of = kinetic_share(model, vals, a.temp, a.alpha_c, a.kin_share)
        W_up_terms.append((f"kinetic share <= {a.kin_share} at alpha_c = {a.alpha_c:g}, {a.temp:g} C", kin["bound"]))
    W_up = min(v for _, v in W_up_terms)
    W = a.safety * W_up
    out["W"] = {"value": W, "upper_bound": W_up, "binding": min(W_up_terms, key=lambda t: t[1])[0],
                "upper_terms": W_up_terms, "rule": f"W = {a.safety} x upper bound"}
    if a.alpha_c is not None:
        t = tau_of(W)
        out["kinetics"] = dict(kin, alpha_c=a.alpha_c, temp_c=a.temp, correction_share=share_of(W), tau_phi_flat=t,
                               dtmax=2 * t)
    # 2. mesh
    h = BAND_PHI * W / a.elements
    out["h"] = h
    out["steps"].append(f"phi band 0.05-0.95 = {BAND_PHI:.3f} W = {BAND_PHI * W:.4g} m; h = band / {a.elements:g} = "
                        f"{h:.4g} m; mesh rule W >= h: {'ok' if W >= h else 'VIOLATED'}")
    vals["h_m"] = h
    vals["W"] = W
    opts = {"-gen_h_m": h, "-gen_W": W}
    # 3. xi_g
    if "xi_g" in P and "resolution" in P["xi_g"]:
        lo_e, hi_e = P["xi_g"]["resolution"]["bounds"]
        lows = []
        for th in (a.theta_range[0], 90.0, a.theta_range[1]):
            vals["theta"] = math.radians(th)
            lows.append(evaluate(lo_e, vals))
        xi_lo = max(lows)
        xi_res = a.elements * h / BAND_WALL
        xi_hi = evaluate(hi_e, vals)
        xi = max(xi_lo, xi_res)
        out["xi_g"] = {"value": xi, "lower_bound_over_theta": xi_lo, "element_rule": xi_res, "upper_bound": xi_hi,
                       "upper_terms": terms(hi_e, vals), "ok": xi <= xi_hi,
                       "wall_band_elements": BAND_WALL * xi / h}
        vals["xi_g"] = xi
        opts["-gen_xi_g"] = xi
    # 4. ell_s
    if "ell_s" in P and "resolution" in P["ell_s"]:
        lo_e, hi_e = P["ell_s"]["resolution"]["bounds"]
        ch = evaluate(P["ell_s"]["resolution"]["choice"], vals)
        lo, hi = evaluate(lo_e, vals), evaluate(hi_e, vals)
        ell = min(max(ch, lo), hi)
        out["ell_s"] = {"value": ell, "value_rule": ch, "lower_bound": lo, "upper_bound": hi, "ok": lo <= hi,
                        "upper_terms": terms(hi_e, vals)}
        opts["-gen_ell_s"] = ell
    # 5. mesh counts
    nf = a.fields or len(model["fields"])
    counts = {c: max(1, math.ceil(L / h)) for c, L in (("Nx", a.Lx), ("Ny", a.Ly), ("Nz", a.Lz)) if L > 0}
    nodes = math.prod(n + 2 for n in counts.values())          # quadratic B-splines, C1: N + 2 per direction
    dofs = nodes * nf
    out.update(counts=counts, unknowns=dofs, ranks_allowed=[max(1, math.ceil(dofs / 100000)), max(1, dofs // 20000)],
               gen_options={k: f"{v:.6e}" for k, v in opts.items()})
    if a.json:
        print(json.dumps(out, indent=1))
        return 0
    print(f"model {out['model']}  ({a.model})")
    print(f"W  = {W:.4e} m  ({a.safety} x upper bound {W_up:.4e}; binding: {out['W']['binding']})")
    for s in out["steps"]:
        print("   " + s)
    if "xi_g" in out:
        x = out["xi_g"]
        print(f"xi_g = {x['value']:.4e} m  (lower over theta {x['lower_bound_over_theta']:.3e}, element rule "
              f"{x['element_rule']:.3e}, upper {x['upper_bound']:.3e}: {'ok' if x['ok'] else 'NO ROOM'}); "
              f"{x['wall_band_elements']:.1f} elements across the wall band")
    if "ell_s" in out:
        e = out["ell_s"]
        print(f"ell_s = {e['value']:.4e} m  (value rule {e['value_rule']:.3e}; bounds [{e['lower_bound']:.3e}, "
              f"{e['upper_bound']:.3e}]: {'ok' if e['ok'] else 'EMPTY'})")
    if "kinetics" in out:
        k = out["kinetics"]
        print(f"kinetics at alpha_c = {k['alpha_c']:g}, {k['temp_c']:g} C: correction share of tau_phi "
              f"{k['correction_share']:.2%} (bound W <= {k['bound']:.3e} m for share {a.kin_share}); "
              f"tau_phi (flat) = {k['tau_phi_flat']:.4g} s, dtmax = 2 tau_phi = {k['dtmax']:.4g} s")
    print(f"mesh {counts}  unknowns {dofs:,}  ranks within the caps: {out['ranks_allowed'][0]} to {out['ranks_allowed'][1]}")
    print("options: " + " ".join(f"{k} {v}" for k, v in out["gen_options"].items()) + " " +
          " ".join(f"-{k} {v}" for k, v in counts.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
