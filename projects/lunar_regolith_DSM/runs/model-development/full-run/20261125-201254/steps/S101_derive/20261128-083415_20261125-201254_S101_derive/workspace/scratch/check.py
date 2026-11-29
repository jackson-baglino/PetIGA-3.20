"""Checks for S101: output contract (forward and back maps) of the fields psi_s, phi, rho_v, T.

Self-contained: SymPy for the algebra, pint for the units, plain floats for the round trips.
"""
import math
import random

import sympy as sp

x, y, z, t = sp.symbols("x y z t")
X = (x, y, z, t)
delta_w, m_sh, T_off, psi_sg, phi_g = sp.symbols("delta_w m_sh T_off psi_sg phi_g", positive=True)
psi_s, phi, rho_v, T = [sp.Function(n) for n in ("psi_s", "phi", "rho_v", "T")]
f_i, f_g, T_c, rho_c = [sp.Function(n) for n in ("f_i", "f_g", "T_c", "rho_c")]

# ---- the result, as returned in result_expr -------------------------------------------------------
S_TXT = ("(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh"
         "*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2)")
P_TXT = "(f_i(x, y, z, t) + f_g(x, y, z, t) - delta_w)/(1 - delta_w)"
RESULT = (
    f"(f_i(x, y, z, t) - (delta_w + (1 - delta_w)*{S_TXT})*phi(x, y, z, t), "
    f"f_g(x, y, z, t) - (delta_w + (1 - delta_w)*{S_TXT})*(1 - phi(x, y, z, t)), "
    "T_c(x, y, z, t) - (T(x, y, z, t) - T_off), "
    "rho_c(x, y, z, t) - rho_v(x, y, z, t), "
    f"psi_s(x, y, z, t) - ((2*Min(Max({P_TXT}, 0), 1/2))**(1/m_sh)/2 + 1/2"
    f" - (2 - 2*Max(Min({P_TXT}, 1), 1/2))**(1/m_sh)/2), "
    "phi(x, y, z, t) - f_i(x, y, z, t)/Max(f_i(x, y, z, t) + f_g(x, y, z, t), delta_w), "
    "T(x, y, z, t) - (T_c(x, y, z, t) + T_off), "
    "rho_v(x, y, z, t) - rho_c(x, y, z, t), "
    "psi_sg, phi_g)"
)

NS = {n: sp.Function(n) for n in ("psi_s", "phi", "rho_v", "T", "f_i", "f_g", "T_c", "rho_c")}
NS.update(dict(x=x, y=y, z=z, t=t, delta_w=delta_w, m_sh=m_sh, T_off=T_off, psi_sg=psi_sg, phi_g=phi_g,
               Min=sp.Min, Max=sp.Max))
R = sp.sympify(RESULT, locals=NS)

# numbers (S087): delta_w = 1e-6, m_sh = ell_s/xi_g = sqrt(2 delta_g/kappa_gmax)/h with h = 0.15 um
DW = 1e-6
MSH = math.sqrt(2 * 0.075e-6 / 4e5) / 0.15e-6
TOFF = 273.15
TEMP0 = -20.0          # degC, passed by the harness (S098.Q2)
DTS = 1.0              # K, temperature-difference scale of the brief (order 1 K)
# saturation vapor density (parameters.json user_selected_laws), only to set the rho_v range
KP = (-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918)
M_W, K_B = 2.9915e-26, 1.380649e-23


def rho_vs(Tk):
    P = math.exp(KP[0] / Tk + KP[1] + KP[2] * Tk + KP[3] * Tk ** 2 + KP[4] * Tk ** 3 + KP[5] * math.log(Tk))
    return M_W * P / (K_B * Tk)


# ---- plain-float versions of the maps, built from the parsed result (no hand copies) -------------
a, b, c, d = sp.symbols("a b c d")      # placeholders for the field / contract values
SUBS_F = {psi_s(*X): a, phi(*X): b, T(*X): c, rho_v(*X): d}
SUBS_B = {f_i(*X): a, f_g(*X): b, T_c(*X): c, rho_c(*X): d}
num = {delta_w: DW, m_sh: MSH, T_off: TOFF}


def solve_for(entry, target):
    # every entry is "name - expression": the expression is name - entry
    return sp.expand(target - entry) if False else (target - entry)


fwd_exprs = [solve_for(R[0], f_i(*X)), solve_for(R[1], f_g(*X)), solve_for(R[2], T_c(*X)), solve_for(R[3], rho_c(*X))]
bck_exprs = [solve_for(R[4], psi_s(*X)), solve_for(R[5], phi(*X)), solve_for(R[6], T(*X)), solve_for(R[7], rho_v(*X))]
FWD = [sp.lambdify((a, b, c, d), e.subs(SUBS_F).subs(num), modules="math") for e in fwd_exprs]
BCK = [sp.lambdify((a, b, c, d), e.subs(SUBS_B).subs(num), modules="math") for e in bck_exprs]


def forward(s):
    return tuple(float(f(*s)) for f in FWD)


def back(cst):
    return tuple(float(f(*cst)) for f in BCK)


def S_float(p):
    cc = min(max(p, 0.0), 0.5); dd = max(min(p, 1.0), 0.5)
    return (2 * cc) ** MSH * (1 - (2 - 2 * dd) ** MSH / 2)


# ---- step checks ------------------------------------------------------------------------------------
def check_s1():
    """S_m on [0,1/2] and [1/2,1]: closed branches, and inverse branches."""
    p = sp.symbols("p", positive=True)
    m = sp.symbols("m", positive=True)
    lo = (2 * p) ** m / 2
    hi = 1 - (2 - 2 * p) ** m / 2
    inv_lo = (2 * p) ** (1 / m) / 2
    inv_hi = 1 - (2 - 2 * p) ** (1 / m) / 2
    r1 = sp.simplify(lo.subs(p, inv_lo) - p)
    # upper branch: write it in q = 2 - 2p > 0 (p < 1), so the powers combine
    q = sp.symbols("q", positive=True)
    hi_q = 1 - q ** m / 2                        # S on the upper branch, as a function of q
    inv_hi_q = lambda s: 1 - (2 - 2 * s) ** (1 / m) / 2
    r2 = sp.simplify(sp.powsimp(sp.expand_power_base(
        (hi_q.subs(q, 2 - 2 * (1 - q ** (1 / m) / 2))) - (1 - q / 2), force=True), force=True))
    r3 = sp.simplify(inv_lo.subs(p, lo) - p)
    r4 = sp.simplify(sp.powsimp(inv_hi_q(hi_q) - (1 - q / 2), force=True))
    # product form of S087 reduces to the branches
    Sprod = (2 * sp.Min(sp.Max(p, 0), sp.Rational(1, 2))) ** m * (1 - (2 - 2 * sp.Max(sp.Min(p, 1), sp.Rational(1, 2))) ** m / 2)
    vals = []
    for pv in (0.1, 0.3, 0.6, 0.9):
        vals.append(float((Sprod - (lo if pv <= 0.5 else hi)).subs({p: pv, m: MSH})))
    print("S1: S(Sinv(p))-p lo/hi:", r1, r2, "; Sinv(S(p))-p lo/hi:", r3, r4,
          "; product form minus branch at p=0.1,0.3,0.6,0.9:", vals, "; S(1/2) both branches:",
          sp.simplify(lo.subs(p, sp.Rational(1, 2))), sp.simplify(hi.subs(p, sp.Rational(1, 2))))


def check_s2():
    """Sum of the forward fractions gives the pore weight; the back map of p_w is S_m(psi_s)."""
    Sx = sp.Symbol("S")
    ph = sp.Symbol("phi")
    w = delta_w + (1 - delta_w) * Sx
    fi = w * ph; fg = w * (1 - ph)
    pw = (fi + fg - delta_w) / (1 - delta_w)
    print("S2: f_i+f_g-w =", sp.simplify(fi + fg - w), "; p_w - S =", sp.simplify(pw - Sx),
          "; f_i/(f_i+f_g) - phi =", sp.simplify(fi / (fi + fg) - ph))


def check_s3():
    """Temperature: deg C contract and K field; rho_v identity."""
    Tk = sp.Symbol("T_k")
    Tc = Tk - T_off
    print("S3: back(forward(T)) - T =", sp.simplify((Tc + T_off) - Tk),
          "; T_c at T = temp0 + T_off (temp0=-20):", float((Tc).subs({Tk: TEMP0 + TOFF, T_off: TOFF})))


def check_units():
    import pint
    u = pint.UnitRegistry()
    one = u.dimensionless
    q = dict(delta_w=1e-6 * one, m_sh=4.08 * one, psi=0.7 * one, phi=0.5 * one,
             T=253.15 * u.kelvin, T_off=273.15 * u.kelvin, rho=1e-3 * u.kg / u.m ** 3)
    S = (2 * 0.5 * one) ** 4.08 * (1 * one - (2 - 2 * q["psi"]) ** 4.08 / 2)
    fi = (q["delta_w"] + (1 - q["delta_w"]) * S) * q["phi"]
    Tc = q["T"] - q["T_off"]
    T_back = Tc + q["T_off"]
    print("UNITS: f_i", fi.dimensionality, "; T_c", Tc.dimensionality, "; T back", T_back.dimensionality,
          "; rho_c", q["rho"].dimensionality, "; psi back exponent 1/m_sh", (1 / q["m_sh"]).dimensionality)


def guard_report(s):
    """Return the guards (not the branch selectors) that are active at field state s."""
    ps, ph, Tk, rv = s
    fi, fg, Tc, rc = forward(s)
    P = (fi + fg - DW) / (1 - DW)
    act = []
    if ps < 0 or ps > 1: act.append("psi clamp")
    if P < 0 or P > 1: act.append("P clamp")
    if fi + fg < DW: act.append("pore floor")
    return act


def check_s4():
    """Round trip, 20 random states each direction, guards inactive over the stated ranges."""
    rng = random.Random(101)
    T0 = TEMP0 + TOFF
    rv0 = rho_vs(T0)
    worst_f = [0.0] * 4
    worst_c = [0.0] * 4
    guards = []
    names = ("psi_s", "phi", "T", "rho_v")
    cnames = ("f_i", "f_g", "T_c", "rho_c")
    for _ in range(20):
        s = (rng.uniform(0.6, 0.9), rng.uniform(0.2, 0.8),
             T0 + rng.uniform(-1, 1) * DTS / 20, rv0 * (1 + rng.uniform(-1, 1) * 1e-3))
        guards += guard_report(s)
        s2 = back(forward(s))
        for k in range(4):
            worst_f[k] = max(worst_f[k], abs(s2[k] - s[k]) / abs(s[k]))
    for _ in range(20):
        # contract state drawn directly: pore weight in the image of psi_s in [3/5, 9/10]
        w = DW + (1 - DW) * S_float(rng.uniform(0.6, 0.9))
        share = rng.uniform(0.2, 0.8)
        c = (w * share, w * (1 - share), TEMP0 + rng.uniform(-1, 1) * DTS / 20,
             rv0 * (1 + rng.uniform(-1, 1) * 1e-3))
        c2 = forward(back(c))
        for k in range(4):
            worst_c[k] = max(worst_c[k], abs(c2[k] - c[k]) / abs(c[k]))
    print("S4: field->contract->field worst rel err:", {n: f"{e:.2e}" for n, e in zip(names, worst_f)})
    print("S4: contract->field->contract worst rel err:", {n: f"{e:.2e}" for n, e in zip(cnames, worst_c)})
    print("S4: all < 1e-10:", max(worst_f + worst_c) < 1e-10, "; guards active in range:", guards or "none",
          "; T0 =", T0, "rho_vs(T0) =", f"{rv0:.4e}", "; m_sh =", f"{MSH:.5f}")


def check_s5():
    """Grain edge: finiteness at pore fraction 0, 1e-12, 1e-6, 1e-3 with ice shares 0, 0.5, 1; grain values."""
    T0 = TEMP0 + TOFF
    rv0 = rho_vs(T0)
    ok = True
    rows = []
    for pm in (0.0, 1e-12, 1e-6, 1e-3):
        for sh in (0.0, 0.5, 1.0):
            c = (pm * sh, pm * (1 - sh), TEMP0, rv0)
            s = back(c)
            c2 = forward(s)
            fin = all(math.isfinite(v) for v in s + c2)
            ok = ok and fin
            rows.append(f"pm={pm:g},sh={sh}: psi_s={s[0]:.3e} phi={s[1]:.3e}")
            # forward finiteness when psi_s is taken as the pore value itself
            for ps in (pm, 0.0):
                c3 = forward((ps, sh, T0, rv0))
                ok = ok and all(math.isfinite(v) for v in c3)
    g = back((0.0, 0.0, TEMP0, rv0))
    print("S5: all finite:", ok, "; back map at zero pore fraction gives psi_s, phi =", g[0], g[1],
          "(grain values 0, 0)")
    for r in rows:
        print("   ", r)


def check_result():
    Rt = sp.Tuple(*R)
    names = sorted(str(s) for s in Rt.free_symbols) + sorted({str(f.func) for f in Rt.atoms(sp.core.function.AppliedUndef)})
    print("RESULT: entries", len(R), "; chars", len(RESULT), "; names", names)


if __name__ == "__main__":
    check_s1(); check_s2(); check_s3(); check_units(); check_s4(); check_s5(); check_result()
