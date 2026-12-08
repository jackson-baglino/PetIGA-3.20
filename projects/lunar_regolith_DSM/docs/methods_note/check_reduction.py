#!/usr/bin/env python3
"""Check, with SymPy, that the new model reduces to the previous two-phase model where there is no grain.

    venv_workflows/bin/python docs/methods_note/check_reduction.py [--new MODEL.json] [--old MODEL.json]
                                                                   [--plant-sign-flip]

The new model is the run-3 model file (scripts/model_development/codegen/models/candidate.json). The previous model
is the same solver's Residual_A1 written as data (models/A1.json; equal to the C residual to 1e-14,
studies/codegen/README.md). Both are read with the codegen's own whitelisted parser (codegen/exprparse.py), every
function substituted, in 3D.

The limit (methods note, docs/methods_note/note.tex:72-75, 111-114, 127-130):
  - no grain: pore_mask = 1, grad(pore_mask) = 0, so S_g = 1;
  - the numerical devices that act only in grains or where vapor is depleted are then off: w_b = 1 and k_phi = 0
    follow from S_g = 1 (checked, not assumed); G_lim = 0 is assumed (vapor not depleted, rho_v > 1e-3 rho_vs);
  - M_0 and alpha_sub constant (the new model evaluates them at the local temperature);
  - the previous model's temporal scaling xi_T = xi_v = 1 and its floor on the gas fraction removed (note.tex:111-112);
  - 0 < phi < 1, where both models' clamps on phi are inactive;
  - the counted ice is q_c = S_g phi, the new model's own algebraic equation (checked).

Each term of each equation is compared: new - previous - (named expected difference) must be exactly 0. A named
expected difference is written here from the note's equations, not copied from the model file, so the check can
fail. Any other difference is UNEXPECTED and the script exits 1. --plant-sign-flip flips the sign of the new model's
double-well term in memory; the script must then exit 1 (proof that the check can fail).
"""
import argparse
import hashlib
import json
import random
import re
import sys
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/model_development/codegen"))
from exprparse import CONSTANTS, FUNCTIONS, names_in, parse  # noqa: E402

MODELS = ROOT / "scripts/model_development/codegen/models"
S = sp.Symbol
AX = "xyz"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(path):
    m = json.loads(Path(path).read_text())
    F = m["functions"] if isinstance(m["functions"], dict) else {f["name"]: f for f in m["functions"]}
    P = {p["name"]: p.get("value") for p in m["params"]}
    return m, F, P


def sym(text):
    """Parse with the codegen's whitelisted parser; every name becomes a plain symbol."""
    return parse(text, {n: S(n) for n in names_in(text) - set(FUNCTIONS) - set(CONSTANTS)})


def expand(e, F, keep):
    """Substitute every function of the model file into e, except those named in keep."""
    for _ in range(60):
        sub = {S(n): sym(F[n]["expr"]) for n in F if S(n) in e.free_symbols and n not in keep}
        if not sub:
            return e
        e = e.xreplace(sub)
    raise RuntimeError("function substitution did not terminate")


def with_assumptions(e):
    """Gradients and rates are real; every other symbol (fields, parameters) is positive."""
    rep = {}
    for s in e.free_symbols:
        if s.name.startswith("grad_") or s.name.endswith("_t"):
            rep[s] = S(s.name, real=True)
        else:
            rep[s] = S(s.name, positive=True)
    return e.xreplace(rep)


def P_(name):
    return S(name, positive=True)


def R_(name):
    return S(name, real=True)


# Sample values used only to choose the active branch of a Min or Max in the no-grain regime.
REGIME = {"phi": (0.02, 0.98), "delta_a": 1e-5, "air_lim": 0.0}
BRANCHES = []


def resolve_minmax(e, rng, n=16):
    """Replace each Min/Max by the argument that is active at every sample point of the regime; fail if it varies."""
    def pick(node):
        samples = []
        for _ in range(n):
            vals = {}
            for s in node.free_symbols:
                r = REGIME.get(s.name)
                if isinstance(r, tuple):
                    vals[s] = rng.uniform(*r)
                elif r is not None:
                    vals[s] = r
                elif s.is_positive:
                    vals[s] = rng.uniform(0.5, 2.0)
                else:
                    vals[s] = rng.uniform(-1.0, 1.0)
            nums = [float(a.xreplace(vals)) for a in node.args]
            k = (min if isinstance(node, sp.Min) else max)(range(len(nums)), key=nums.__getitem__)
            samples.append(k)
        if len(set(samples)) != 1:
            raise RuntimeError(f"no single active branch of {node} in the no-grain regime")
        chosen = node.args[samples[0]]
        BRANCHES.append((str(node), str(chosen)))
        return chosen
    for _ in range(20):
        nodes = [a for a in sp.preorder_traversal(e) if isinstance(a, (sp.Min, sp.Max))
                 and not any(isinstance(b, (sp.Min, sp.Max)) for b in a.args for b in sp.preorder_traversal(b))]
        if not nodes:
            return e
        e = e.xreplace({nd: pick(nd) for nd in nodes})
    raise RuntimeError("Min/Max resolution did not terminate")


def is_zero(e):
    e = sp.expand(e)
    if e == 0:
        return True
    return sp.simplify(sp.together(e)) == 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--new", default=str(MODELS / "candidate.json"))
    ap.add_argument("--old", default=str(MODELS / "A1.json"))
    ap.add_argument("--plant-sign-flip", action="store_true",
                    help="flip the sign of the new double-well term in memory; the check must then fail")
    a = ap.parse_args(argv)
    note, asm = ROOT / "docs/methods_note/note.tex", ROOT / "src/assembly.c"
    print("Inputs:")
    for p in (a.new, a.old, note, asm):
        rp = Path(p).resolve()
        print(f"  {rp.relative_to(ROOT) if rp.is_relative_to(ROOT) else rp}  sha256 {sha(p)}")
    mn, Fn, Pn = load(a.new)
    mo, Fo, Po = load(a.old)
    rng = random.Random(0)
    rows, ok = [], True

    def row(eq, term, diff, verdict_ok, expected=""):
        nonlocal ok
        if diff is not None and not is_zero(diff):
            verdict_ok = False
        ok &= verdict_ok
        verdict = ("matched" if not expected else "expected difference") if verdict_ok else "UNEXPECTED (FAIL)"
        rows.append((eq, term, verdict, expected))
        if not verdict_ok and diff is not None:
            print(f"  ! {eq} / {term}: leftover = {sp.factor(sp.expand(diff))}")

    # ---------------------------------------------------------------- common variables and the limit
    W, M0, alpha, theta = P_("W"), P_("M_0"), P_("alpha_sub"), P_("theta")
    phi, rho_v, T_K, rho_i, delta_a = P_("phi"), P_("rho_v"), P_("T_K"), P_("rho_i"), P_("delta_a")
    rho_vs, rho_vs_old, D_v, L, c_g = P_("rho_vs"), P_("rho_vs_old"), P_("D_v"), P_("L_sub"), P_("c_g")
    phi_t, rho_v_t, T_K_t = R_("phi_t"), R_("rho_v_t"), R_("T_K_t")
    gphi = [R_("grad_phi_" + x) for x in AX]
    grho = [R_("grad_rho_v_" + x) for x in AX]
    gT = [R_("grad_T_K_" + x) for x in AX]
    eps = W / sp.sqrt(2)                                     # note: eps = W/sqrt 2
    tau = sp.sqrt(2) * W / (3 * M0)                          # tau_phi with M_0 = 2 eps/(3 tau_phi)
    dev = {n: Pn[n] for n in ("delta_w", "epsilon_d", "eps_c")}
    print("Numerical-device parameters of the new model (from its file):", dev)

    new_limit = {S("pore_mask"): 1, **{S("grad_pore_mask_" + x): 0 for x in AX}, S("G_lim"): 0,
                 S("q_c"): S("phi"), S("q_c_t"): S("phi_t"), **{S(k): sp.Float(v) for k, v in dev.items()}}

    def new_expr(text, keep=frozenset({"tau_phi", "lam_c", "rho_vs", "D_v", "G_lim"})):
        e = expand(sym(text), Fn, set(keep) | {"T_0"}).xreplace(new_limit)
        e = resolve_minmax(with_assumptions(e), rng)
        return e.xreplace({P_("lam_c"): alpha * P_("tau_phi") * rho_vs / (c_g * rho_i)})

    old_map = {S("eps"): W / sp.sqrt(2), S("mob_sub"): M0, S("alph_sub"): alpha, S("rho_ice"): S("rho_i"),
               S("cp_ice"): S("c_i"), S("cp_air"): S("c_a"), S("thcond_ice"): S("k_i"), S("thcond_air"): S("k_a"),
               S("lat_sub"): S("L_sub"), S("dif_vap"): S("D_wa0"), S("D_exp"): S("n_wa"), S("T_abs0"): S("T_off"),
               S("T"): S("T_K") - S("T_off"), S("T_t"): S("T_K_t"), S("xi_T"): 1, S("xi_v"): 1,
               S("rho_air"): S("p_a") * S("M_a") / (S("k_B") * S("N_A") * S("T_0")), S("rho_vs"): S("rho_vs_old"),
               **{S("grad_T_" + x): S("grad_T_K_" + x) for x in AX}}
    print("Previous-model parameters mapped to the new model's names: eps = W/sqrt2, mob_sub = M_0, "
          "alph_sub = alpha_sub, rho_air = p_a M_a/(k_B N_A T_0) (ideal gas at T_0), xi_T = xi_v = 1, "
          "air_lim floor removed; the other material constants by meaning (rho_ice = rho_i, cp_ice = c_i, ...)")

    def old_expr(text, ax=None, keep=frozenset({"rho_vs", "D_v"})):
        if ax:
            text = re.sub(r"\bgrad_(\w+?)_i\b", rf"grad_\1_{ax}", text)
        e = expand(sym(text), Fo, keep).xreplace(old_map)
        return resolve_minmax(with_assumptions(e), rng)

    # ---------------------------------------------------------------- counted ice: q_c = S_g phi
    qc = resolve_minmax(with_assumptions(expand(sym(mn["equations"]["q_c"]["F0"]), Fn, set())
                                         .xreplace({S("pore_mask"): 1})), rng)
    row("counted ice", "q_c - S_g clamp(phi) with S_g = 1", qc - (P_("q_c") - phi), True)

    # ---------------------------------------------------------------- phase-field equation, term by term
    f0n_text = mn["equations"]["phi"]["F0"]
    if a.plant_sign_flip:
        assert "+ S_g*f_dw" in f0n_text, "planted flip: the double-well term was not found"
        f0n_text = f0n_text.replace("+ S_g*f_dw", "- S_g*f_dw")
        print("PLANTED: the sign of the new model's double-well term is flipped in memory")
    classes = {"phi_t": "relaxation (rate)", "f_dw": "double well", "g_tl": "sublimation source",
               "F_wet": "grain-surface wetting", "dwell": "double well", "rho_vs": "sublimation source"}

    def split(text):
        out = {}
        for arg in sp.Add.make_args(sym(text)):
            hit = [c for k, c in classes.items() if S(k) in arg.free_symbols]
            if len(set(hit)) != 1:
                raise RuntimeError(f"cannot place term {arg}")
            out[hit[0]] = out.get(hit[0], 0) + arg
        return out
    tn, to = split(f0n_text), split(mo["equations"]["phi"]["F0"])
    g = phi ** 2 * (1 - phi) ** 2
    expected_phi = {
        # note Eq. (2) with S_g = 1: the regularized |grad S_g|_delta = S_g delta_a/(sqrt2 eps) is not zero
        "grain-surface wetting": (-3 * M0 * sp.cos(theta) * phi * (1 - phi) * delta_a / (sp.sqrt(2) * eps),
                                  "regularization delta_a of |grad S_g| leaves 3 M_0 cos(theta) phi(1-phi) delta_a/W "
                                  "(note.tex:62-64; zero at 90 degrees)"),
        "sublimation source": ((alpha / rho_i) * g * (rho_vs - rho_vs_old),
                               "saturation density closure: ideal gas (new) vs mixing ratio (previous); 27 % apart "
                               "at 193 K (docs/run3/comparison_with_current_model.md:29,135)"),
    }
    for term in ("relaxation (rate)", "double well", "sublimation source", "grain-surface wetting"):
        new_t = new_expr(str(tn.get(term, 0))) / P_("tau_phi") if term in tn else sp.Integer(0)
        new_t = new_t.xreplace({P_("tau_phi"): tau})
        old_t = old_expr(str(to[term])) if term in to else sp.Integer(0)
        exp_t, why = expected_phi.get(term, (0, ""))
        row("phase field", term, new_t - old_t - exp_t, True, why)
    for i, x in enumerate(AX):
        new_c = (new_expr(mn["equations"]["phi"]["F1"][i]) / P_("tau_phi")).xreplace({P_("tau_phi"): tau})
        old_c = old_expr(mo["equations"]["phi"]["F1"], ax=x)
        row("phase field", f"gradient flux, {x} (w_b = 1 and k_phi = 0 follow from S_g = 1)", new_c - old_c, True)

    # The previous model's wall faces vs the new volume term (smoothed-boundary identity, note.tex:72-75, Yu, Chen and
    # Thornton 2012): with G = |grad S_g| and n the outward grain normal, div(S_g eps grad phi) = S_g eps lap(phi)
    # - G eps d_n phi. The new bracket eps div(S_g grad phi) + cos(theta) phi(1-phi) G - (S_g/eps) dwell then equals
    # S_g times the previous bulk operator exactly when eps d_n phi = cos(theta) phi(1-phi), the previous wall
    # condition: assembly.c:86-87 sets the flux 3 M eps d_n phi = 3 M cos(theta) dh/6 with dh = 6 phi(1-phi) (:19).
    lap, dn, G, Sg = R_("lap_phi"), R_("dn_phi"), P_("G"), P_("S_g")
    dwell = phi * (1 - phi) * (1 - 2 * phi)
    new_br = eps * (Sg * lap - G * dn) + sp.cos(theta) * phi * (1 - phi) * G - Sg / eps * dwell
    wall_flux = sp.cos(theta) * (6 * phi * (1 - phi)) / 6        # previous model: eps d_n phi on wall faces
    row("phase field", "wetting: volume term vs previous wall condition",
        new_br.xreplace({dn: wall_flux / eps}) - Sg * (eps * lap - dwell / eps), True)

    # ---------------------------------------------------------------- water (vapor) equation
    keep_w = frozenset({"D_v", "rho_vs"})
    stor_n = new_expr(mn["equations"]["rho_v"]["F0"], keep_w)
    stor_o = old_expr(mo["equations"]["rho_v"]["F0"], keep=keep_w)
    t = S("t")
    ph_f, rv_f = sp.Function("phi")(t), sp.Function("rho_v")(t)
    a_s_note = delta_a + (1 - delta_a) * (1 - ph_f)                       # note.tex:97-98, S_g = 1
    d_store = sp.diff(rv_f * (a_s_note - (1 - ph_f)), t)                  # note's A_v minus the previous 1 - phi
    d_store = d_store.subs({sp.Derivative(ph_f, t): phi_t, sp.Derivative(rv_f, t): rho_v_t}).subs(
        {ph_f: phi, rv_f: rho_v})
    row("water", "storage d_t(rho_i q_c + rho_v A_v)", stor_n - stor_o - d_store, True,
        "floor delta_a keeps a trace of vapor storage in ice: delta_a d_t(phi rho_v) (note.tex:97-98)")
    a_s = delta_a + (1 - delta_a) * (1 - phi)
    grT = [T_K * grho[k] + rho_v * gT[k] for k in range(3)]
    nn_den = sum(c ** 2 for c in gphi) + delta_a ** 2 / (2 * eps ** 2)
    gn = sum(gphi[k] * grT[k] for k in range(3)) / nn_den
    for k, x in enumerate(AX):
        fn = new_expr(mn["equations"]["rho_v"]["F1"][k], keep_w)
        fo = old_expr(mo["equations"]["rho_v"]["F1"], ax=x, keep=keep_w)
        thermal = D_v * (1 - phi) * rho_v * gT[k] / T_K                  # drive grad(rho_v T)/T, note Eq. (3)
        floor = D_v * delta_a * phi * grT[k] / T_K                        # delta_a in the gas share a_s
        normal = D_v * (1 - a_s) * gphi[k] * gn / T_K                     # n n part, replaces anti-trapping
        row("water", f"vapor flux, {x}", fn - fo - (thermal + floor + normal), True,
            "partial-pressure drive rho_v grad(T)/T; full D_v across the band along n (in place of anti-trapping, "
            "note.tex:100-106); delta_a share; J_c = 0 with S_g = 1")
    dv_new = with_assumptions(expand(S("D_v"), Fn, set()))
    dv_old = old_expr("D_v", keep=frozenset({"rho_vs"}))
    row("water", "vapor diffusivity law D_v(T)",
        dv_new.xreplace({P_("T_wa0"): P_("T_off")}) - dv_old, Pn["T_wa0"] == Pn["T_off"])
    print(f"  (D_v reference temperatures: T_wa0 = {Pn['T_wa0']}, T_off = {Pn['T_off']}, equal in the file)")

    # ---------------------------------------------------------------- energy: new energy minus L times water
    keep_e = frozenset({"D_v", "rho_vs"})
    e0 = new_expr(mn["equations"]["T_K"]["F0"], keep_e) - L * stor_n
    o0 = old_expr(mo["equations"]["T"]["F0"], keep=keep_e)
    T_f = sp.Function("T_K")(t)
    T0 = P_("T_0")
    Cg = P_("p_a") * P_("M_a") * P_("c_a") / (P_("k_B") * P_("N_A") * T0)
    Cv_note = rho_i * P_("c_i") * ph_f + Cg * (1 - ph_f)                  # note.tex:122-125 with S_g = 1, q_c = phi
    rhocp_note = ((ph_f * rho_i + (1 - ph_f) * Cg / P_("c_a")) * (ph_f * P_("c_i") + (1 - ph_f) * P_("c_a")))
    lhs_note = sp.diff(Cv_note * (T_f - T0), t) - rho_i * L * sp.diff(ph_f, t)   # note.tex:127-128
    lhs_old_note = rhocp_note * sp.diff(T_f, t) - rho_i * L * sp.diff(ph_f, t)  # note.tex:128-130
    sub_t = {sp.Derivative(ph_f, t): phi_t, sp.Derivative(T_f, t): T_K_t}

    def tt(e):
        return e.subs(sub_t).subs({ph_f: phi, T_f: T_K})
    row("energy", "storage (energy minus L times water) as the note states it", e0 - tt(lhs_note), True)
    row("energy", "previous storage as the note states it", o0 - tt(lhs_old_note), True)
    cap = tt(lhs_note) - tt(lhs_old_note)
    row("energy", "storage, new vs previous", e0 - o0 - cap, True,
        "heat capacity mixed by volume fraction in conservation form vs product of ice-air blends "
        "(note.tex:121-130)")
    for k, x in enumerate(AX):
        fe = new_expr(mn["equations"]["T_K"]["F1"][k], keep_e) - L * new_expr(mn["equations"]["rho_v"]["F1"][k],
                                                                                keep_e)
        fo = old_expr(mo["equations"]["T"]["F1"], ax=x, keep=keep_e)
        row("energy", f"heat flux, {x} (k_v = k_th: grain term vanishes with S_g = 1)", fe - fo, True)
    vals = {phi: sp.Rational(1, 2), rho_i: Pn["rho_i"], P_("c_i"): Pn["c_i"], P_("c_a"): Pn["c_a"],
            P_("p_a"): Pn["p_a"], P_("M_a"): Pn["M_a"], P_("k_B"): Pn["k_B"], P_("N_A"): Pn["N_A"],
            T0: 253.15}
    cv, rc = Cv_note.subs(ph_f, phi).xreplace(vals), rhocp_note.subs(ph_f, phi).xreplace(vals)
    print(f"  (heat capacity at phi = 1/2, T_0 = 253.15 K: volume mixture {float(cv):.4g}, product of blends "
          f"{float(rc):.4g} J m^-3 K^-1, relative difference {float((rc - cv) / cv):+.3f})")

    # ---------------------------------------------------------------- report
    print("\nBranch choices of Min/Max in the no-grain regime (0.02 < phi < 0.98; previous gas-fraction floor "
          "removed):")
    for node, chosen in sorted(set(BRANCHES)):
        print(f"  {node}  ->  {chosen}")
    w1 = max(len(r[0]) for r in rows)
    w2 = max(len(r[1]) for r in rows)
    print(f"\n{'equation':<{w1}}  {'term':<{w2}}  verdict")
    for eq, term, verdict, why in rows:
        print(f"{eq:<{w1}}  {term:<{w2}}  {verdict}")
        if why and "UNEXPECTED" not in verdict:
            print(f"{'':<{w1}}  {'':<{w2}}    reason: {why}")
    print("\nREDUCTION HOLDS: every difference is matched or named" if ok
          else "\nREDUCTION CHECK FAILED: an unexpected difference remains")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
