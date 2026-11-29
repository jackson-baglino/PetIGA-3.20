"""Checks for S102: output contract (forward and back maps) of the four fields."""
import math
import random
import sympy as sp
import pint

x, y, z, t = sp.symbols("x y z t")
m_sh, T_off, eps_f, T_hi = sp.symbols("m_sh T_off eps_f T_hi", positive=True)
psi_s_grain, phi_grain = sp.symbols("psi_s_grain phi_grain")
F = {n: sp.Function(n) for n in
     ["psi_s", "phi", "T", "rho_v", "f_ice", "f_gas", "T_C", "rho_out"]}

S_FWD = "(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**m_sh*(1 - (2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**m_sh/2)"
P_C = "Min(Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), 0), 1)"
S_INV = f"((2*Min({P_C}, 1/2))**(1/m_sh)/2 + 1/2 - (2 - 2*Max({P_C}, 1/2))**(1/m_sh)/2)"

ENTRIES = [
    f"f_ice(x, y, z, t) - {S_FWD}*phi(x, y, z, t)",
    f"f_gas(x, y, z, t) - {S_FWD}*(1 - phi(x, y, z, t))",
    "T_C(x, y, z, t) - (T(x, y, z, t) - T_off)",
    "rho_out(x, y, z, t) - rho_v(x, y, z, t)",
    f"psi_s(x, y, z, t) - {S_INV}",
    "phi(x, y, z, t) - f_ice(x, y, z, t)/Max(f_ice(x, y, z, t) + f_gas(x, y, z, t), eps_f)",
    "T(x, y, z, t) - (T_C(x, y, z, t) + T_off)",
    "rho_v(x, y, z, t) - rho_out(x, y, z, t)",
    "T_off - T_hi",
    "eps_f - 1/10**30",
    "psi_s_grain - 0",
    "phi_grain - 0",
]
RESULT = "(" + ", ".join(ENTRIES) + ")"

M_VAL = 4.0825          # S087: m_sh = ell_s/xi_g
VALS = {m_sh: M_VAL, T_off: 273.15, eps_f: 1e-30, T_hi: 273.15}

# parameters.json saturation law (only to make test states)
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
m_w, k_B = 2.9915e-26, 1.380649e-23


def rho_vs(TK):
    P = math.exp(kp[0] / TK + kp[1] + kp[2] * TK + kp[3] * TK**2 + kp[4] * TK**3 + kp[5] * math.log(TK))
    return m_w * P / (k_B * TK)


def parsed():
    loc = dict(F)
    loc.update({"m_sh": m_sh, "T_off": T_off, "eps_f": eps_f, "T_hi": T_hi,
                "psi_s_grain": psi_s_grain, "phi_grain": phi_grain,
                "x": x, "y": y, "z": z, "t": t, "Min": sp.Min, "Max": sp.Max})
    return sp.sympify(RESULT, locals=loc)


def maps():
    """Lambdified forward map (fields -> outputs) and back map (outputs -> fields), read from RESULT."""
    R = parsed()
    a = {n: sp.Symbol(n + "_") for n in F}
    sub = {F[n](x, y, z, t): a[n] for n in F}
    Rs = [r.subs(sub).subs(VALS) for r in R]
    fwd_expr = [a["f_ice"] - Rs[0], a["f_gas"] - Rs[1], a["T_C"] - Rs[2], a["rho_out"] - Rs[3]]
    back_expr = [a["psi_s"] - Rs[4], a["phi"] - Rs[5], a["T"] - Rs[6], a["rho_v"] - Rs[7]]
    fwd = sp.lambdify([a["psi_s"], a["phi"], a["T"], a["rho_v"]], fwd_expr, "math")
    back = sp.lambdify([a["f_ice"], a["f_gas"], a["T_C"], a["rho_out"]], back_expr, "math")
    return fwd, back, fwd_expr, back_expr, a


def check_s1():
    """Forward indicator S_m: branch forms, end values, monotone."""
    p = sp.Symbol("p", positive=True)
    lo = (2 * p) ** m_sh * (1 - sp.Integer(1) ** m_sh / 2)          # psi <= 1/2: d = 1/2
    hi = 1 ** m_sh * (1 - (2 - 2 * p) ** m_sh / 2)                  # psi >= 1/2: c = 1/2
    ok_lo = sp.simplify(lo - (2 * p) ** m_sh / 2) == 0
    ok_hi = sp.simplify(hi - (1 - (2 - 2 * p) ** m_sh / 2)) == 0
    Sf = lambda s: (2 * min(max(s, 0), .5)) ** M_VAL * (1 - (2 - 2 * max(min(s, 1), .5)) ** M_VAL / 2)
    grid = [i / 1000 for i in range(1001)]
    mono = all(Sf(grid[i + 1]) > Sf(grid[i]) for i in range(1000))
    print(f"S1: low branch (2psi)^m/2 {ok_lo}; high branch 1-(2-2psi)^m/2 {ok_hi}; "
          f"S(0)={Sf(0)}, S(1/2)={Sf(.5)}, S(1)={Sf(1)}; strictly increasing on [0,1]: {mono}")


def check_s2():
    """Back map of psi_s inverts S_m on each branch."""
    p = sp.Symbol("p", positive=True)
    s = sp.Symbol("s", positive=True)
    # low branch: q = (2s)^m/2 in (0,1/2]; inverse (2q)^(1/m)/2 + 1/2 - 1/2
    q_lo = (2 * s) ** m_sh / 2
    inv_lo = (2 * q_lo) ** (1 / m_sh) / 2 + sp.Rational(1, 2) - sp.Integer(1) ** (1 / m_sh) / 2
    # high branch: q = 1-(2-2s)^m/2, with u = 1 - s > 0
    u = sp.Symbol("u", positive=True)
    q_hi = 1 - (2 * u) ** m_sh / 2
    inv_hi = sp.Integer(1) ** (1 / m_sh) / 2 + sp.Rational(1, 2) - (2 - 2 * q_hi) ** (1 / m_sh) / 2
    e_lo = sp.simplify(sp.powsimp(inv_lo - s, force=True))
    e_hi = sp.simplify(sp.powsimp(inv_hi - (1 - u), force=True))
    print(f"S2: Sinv(S(psi)) - psi, low branch: {e_lo}; high branch: {e_hi}")


def check_s3():
    """Back map of phi: f_i/(f_i+f_g) with f_i = S phi, f_g = S(1-phi)."""
    S, ph = sp.symbols("S phi", positive=True)
    fi, fg = S * ph, S * (1 - ph)
    print("S3: f_i + f_g - S =", sp.simplify(fi + fg - S), "; f_i/(f_i+f_g) - phi =", sp.simplify(fi / (fi + fg) - ph))


def check_s4():
    """T and rho_v maps are mutual inverses."""
    Tk, Tc, Toff, r = sp.symbols("T T_C T_off rho")
    print("S4: back(fwd(T)) - T =", sp.simplify((Tk - Toff) + Toff - Tk),
          "; fwd(back(T_C)) - T_C =", sp.simplify((Tc + Toff) - Toff - Tc),
          "; rho: identity")


def check_units():
    ureg = pint.UnitRegistry()
    one = ureg.dimensionless
    q = {"psi_s": 0.7 * one, "phi": 0.5 * one, "T": 200 * ureg.K, "rho_v": 6e-7 * ureg("kg/m^3"),
         "f_ice": 0.3 * one, "f_gas": 0.3 * one, "T_C": -73.15 * ureg.delta_degC,
         "rho_out": 6e-7 * ureg("kg/m^3"), "T_off": 273.15 * ureg.K, "T_hi": 273.15 * ureg.K,
         "m_sh": 4.08 * one, "eps_f": 1e-30 * one}
    S = (2 * min(max(q["psi_s"].m, 0), .5)) ** q["m_sh"].m * one
    eqs = {
        "R_fi": [q["f_ice"], S * q["phi"]],
        "R_fg": [q["f_gas"], S * (1 - q["phi"])],
        "R_TC": [q["T_C"], q["T"] - q["T_off"]],
        "R_rho": [q["rho_out"], q["rho_v"]],
        "R_psi": [q["psi_s"], (q["f_ice"] + q["f_gas"]) ** (1 / q["m_sh"].m)],
        "R_phi": [q["phi"], q["f_ice"] / (q["f_ice"] + q["f_gas"] + q["eps_f"])],
        "R_T": [q["T"], q["T_C"] + q["T_off"]],
        "R_rhob": [q["rho_v"], q["rho_out"]],
        "R_Toff": [q["T_off"], q["T_hi"]],
    }
    out = []
    for k, terms in eqs.items():
        dims = {str(ti.to_base_units().units) for ti in terms}
        out.append(f"{k}:{'ok' if len(dims) == 1 else 'MISMATCH ' + str(dims)}")
    print("UNITS:", " ".join(out))


def check_roundtrip():
    fwd, back, *_ = maps()
    random.seed(102)
    worst_f = {"psi_s": 0, "phi": 0, "T": 0, "rho_v": 0}
    worst_b = {"f_ice": 0, "f_gas": 0, "T_C": 0, "rho_out": 0}
    pm_used = []
    for _ in range(20):
        temp0 = random.uniform(-80, 0)
        T0 = temp0 + 273.15
        ps = random.uniform(0.6, 0.9)
        ph = random.uniform(0.2, 0.8)
        TK = T0 + random.uniform(-1, 1) / 20
        rv = rho_vs(T0) * (1 + random.uniform(-1e-3, 1e-3))
        o = fwd(ps, ph, TK, rv)
        r = back(*o)
        for k, a0, a1 in zip(worst_f, (ps, ph, TK, rv), r):
            worst_f[k] = max(worst_f[k], abs(a1 - a0) / abs(a0))
        # outputs -> fields -> outputs, pore_mask varied over (0,1] on a log scale
        pm = 10 ** random.uniform(-12, 0)
        pm_used.append(pm)
        sh = random.uniform(0.01, 0.99)
        TC = temp0 + random.uniform(-1, 1) / 20
        oo = (sh * pm, (1 - sh) * pm, TC, rv)
        o2 = fwd(*back(*oo))
        for k, a0, a1 in zip(worst_b, oo, o2):
            worst_b[k] = max(worst_b[k], abs(a1 - a0) / abs(a0))
    print("ROUNDTRIP fields->outputs->fields worst rel err:", {k: f"{v:.2e}" for k, v in worst_f.items()})
    print("ROUNDTRIP outputs->fields->outputs worst rel err:", {k: f"{v:.2e}" for k, v in worst_b.items()},
          f"pore_mask range [{min(pm_used):.1e}, {max(pm_used):.1e}]")
    allw = max(list(worst_f.values()) + list(worst_b.values()))
    print("ROUNDTRIP all below 1e-10:", allw < 1e-10, f"(max {allw:.2e})")


def check_edges():
    fwd, back, *_ = maps()
    T0 = 233.15
    bad = []
    rows = []
    for pm in (0.0, 1e-12, 1e-6, 1e-3, 1.0):
        for sh in (0.0, 0.5, 1.0):
            f = back(sh * pm, (1 - sh) * pm, T0 - 273.15, rho_vs(T0))
            o = fwd(*f)
            vals = list(f) + list(o)
            if not all(math.isfinite(v) for v in vals):
                bad.append((pm, sh))
            err = max(abs(o[0] - sh * pm), abs(o[1] - (1 - sh) * pm))
            rows.append(f"pm={pm:g},sh={sh}: psi={f[0]:.4g},phi={f[1]:.3g},abs frac err={err:.1e}")
    print("EDGES non-finite cases:", bad)
    print("EDGES", "; ".join(rows))
    # grain value: pore_mask = 0
    f = back(0.0, 0.0, -40.0, rho_vs(T0))
    print("GRAIN VALUES at pore_mask 0: psi_s =", f[0], ", phi =", f[1])


def check_guards():
    Sf = lambda s: (2 * min(max(s, 0), .5)) ** M_VAL * (1 - (2 - 2 * max(min(s, 1), .5)) ** M_VAL / 2)
    lo, hi = Sf(0.6), Sf(0.9)
    print(f"GUARDS: psi_s in [0.6,0.9] -> f_i+f_g in [{lo:.6f}, {hi:.6f}]: clamp [0,1] inactive {0 < lo and hi < 1}; "
          f"eps_f floor inactive {lo > 1e-30}; T and rho_v maps have no guard")
    # phi range [0.2, 0.8] never touches a guard (no guard on phi forward); share recovered exactly
    print("GUARDS: smallest f_i+f_g with floor inactive = 1e-30; S_m^{-1}(1e-30) =",
          f"{0.5 * (2e-30) ** (1 / M_VAL):.3e}")


def check_length():
    R = parsed()
    print("LENGTH of result_expr:", len(RESULT), "chars; entries:", len(R))
    names = set()
    for r in R:
        names |= {str(s) for s in r.free_symbols} | {type(f).__name__ for f in r.atoms(sp.Function)}
    print("NAMES:", sorted(names))


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_units, check_roundtrip, check_edges, check_guards, check_length]:
        f()
    with open("scratch/result.txt", "w") as fh:
        fh.write(RESULT)
