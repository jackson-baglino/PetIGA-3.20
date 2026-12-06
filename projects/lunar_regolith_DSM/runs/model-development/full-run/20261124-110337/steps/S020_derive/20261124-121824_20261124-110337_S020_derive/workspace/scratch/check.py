"""Checks for S020: admissible phi range, fraction bounds, test ranges.
Run: python scratch/check.py
"""
import json, math, keyword, builtins
import numpy as np
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}

x, y, z, t = sp.symbols("x y z t")
psi = sp.Function("psi")(x, y, z)
phi = sp.Function("phi")(x, y, z, t)
rho_v = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)

# names used in the answer
NAMES = ["psi", "phi", "rho_v", "T", "f_ice", "f_gas", "f_grain", "N_phi", "drive_phi",
         "tau_phi", "lambda_phi", "cos_theta", "eps", "rho_i", "rho_vs", "grad_psi_norm",
         "phi_test_lo", "phi_test_hi", "T_test_lo", "T_test_hi", "rho_v_test_lo",
         "rho_v_test_hi", "T0", "T_abs0", "rho_a", "b_vs", "p_atm", "p_vs",
         "K0", "K1", "K2", "K3", "K4", "K5", "C_i", "C_a", "C_g", "k_i", "k_a", "k_g",
         "D_v", "D_v0", "n_D", "phase_lo", "phase_hi", "C_vol", "k_eff", "R_ice", "R_gas", "R_grain"]


def check_names():
    bad = []
    for n in NAMES:
        if hasattr(sp, n) or keyword.iskeyword(n) or hasattr(builtins, n) or n.startswith("_") \
                or n in ("E", "I", "N", "S", "O", "Q", "pi", "beta", "gamma", "zeta", "Lambda", "lambda"):
            bad.append(n)
        try:
            sp.sympify(n + "(x)")
        except Exception as e:
            bad.append(n + "!" + str(e))
    print("NAMES: reserved or clashing names among", len(NAMES), "used:", bad)


def reaction(ph, ps, s, gn, lam, ct, ep):
    # non-flux, non-storage part of S015 R_phi, moved to the right side: tau d_t phi = div(...) + N_phi
    return -ps * ph * (1 - ph) * (1 - 2 * ph) + ps * lam * ph**2 * (1 - ph)**2 * s + ep * ct * gn * ph * (1 - ph)


def check_s1():
    ph, ps, s, gn, lam, ct, ep = sp.symbols("ph ps s gn lam ct ep", real=True)
    N = reaction(ph, ps, s, gn, lam, ct, ep)
    print("S1: N_phi(0) =", sp.simplify(N.subs(ph, 0)), "; N_phi(1) =", sp.simplify(N.subs(ph, 1)))
    # factor phi(1-phi)
    q = sp.factor(N)
    print("S1: N_phi / (phi(1-phi)) =", sp.simplify(N / (ph * (1 - ph))))


def check_s2():
    # constants 0 and 1 solve the full S015 residual for any rho_v, T, psi
    tau, lam, ep, ct, rho_i = sp.symbols("tau_phi lambda_phi eps cos_theta rho_i", positive=True)
    rho_vs = sp.Function("rho_vs")
    gn = sp.sqrt(sum(sp.diff(psi, v)**2 for v in (x, y, z)))

    def R(p):
        return (tau * sp.diff(p, t) + psi * p * (1 - p) * (1 - 2 * p)
                - psi * lam * p**2 * (1 - p)**2 * (rho_v - rho_vs(T)) / rho_i
                - ep * ct * gn * p * (1 - p)
                - sum(sp.diff(psi * ep**2 * sp.diff(p, v), v) for v in (x, y, z)))
    print("S2: R_phi[phi=0] =", sp.simplify(R(sp.Integer(0))), "; R_phi[phi=1] =", sp.simplify(R(sp.Integer(1))))


def check_s3():
    # numerical illustration of invariance: 1D explicit-in-time, fine grid, psi with a grain, strong drive
    eps = P["eps"]; n = 400; L = 60 * eps
    xs = np.linspace(0, L, n); dx = xs[1] - xs[0]
    psi_ = 1 / (1 + np.exp(-(xs - 0.7 * L) / eps * -1))  # pore left, grain right
    psi_ = 1 - 1 / (1 + np.exp(-(xs - 0.7 * L) / eps))
    ph = 1 / (1 + np.exp(-(0.3 * L - xs) / eps))  # ice left
    ph = ph * (psi_ > 0.5)  # rough initial: 0 in grain, includes a sharp step
    ph = np.clip(ph, 0, 1)
    tau = 1.0; lamb = 50.0; ct = 0.5
    gn = np.abs(np.gradient(psi_, dx))
    out_min, out_max = 1.0, 0.0
    for s in (+0.02, -0.02):
        p = ph.copy()
        dt = 0.2 * dx**2 / eps**2 * tau
        for _ in range(4000):
            pm = 0.5 * (psi_[1:] + psi_[:-1])
            flux = pm * eps**2 * (p[1:] - p[:-1]) / dx
            div = np.zeros_like(p); div[1:-1] = (flux[1:] - flux[:-1]) / dx
            p = p + dt / tau * (div + reaction(p, psi_, s, gn, lamb, ct, eps))
        out_min = min(out_min, p.min()); out_max = max(out_max, p.max())
    print(f"S3: explicit 1D runs (drive s = +-0.02, lambda = 50, cos theta = 0.5, 4000 steps): min phi = {out_min:.3e}, max phi = {out_max:.6f}")


def fractions(ph, ps):
    return ps * ph, ps * (1 - ph), 1 - ps


def check_s4():
    ph, ps = sp.symbols("ph ps", real=True)
    fi, fg, fgr = fractions(ph, ps)
    print("S4: f_ice+f_gas+f_grain =", sp.simplify(fi + fg + fgr), "; f_ice+f_gas =", sp.simplify(fi + fg),
          "; d f_ice/d phi =", sp.diff(fi, ph), "; d f_gas/d phi =", sp.diff(fg, ph))


def check_s5():
    # corners, edges and interior samples of [0,1]^2
    g = np.unique(np.concatenate([np.linspace(0, 1, 101), [0.0, 1e-12, 1 - 1e-12, 1.0]]))
    PH, PS = np.meshgrid(g, g)
    fi, fg, fgr = fractions(PH, PS)
    allf = np.stack([fi, fg, fgr])
    print(f"S5: {PH.size} samples incl. corners: min fraction = {allf.min():.3e}, max fraction = {allf.max():.3e}, "
          f"max |f_ice+f_gas-psi| = {np.abs(fi+fg-PS).max():.1e}, max |sum-1| = {np.abs(allf.sum(0)-1).max():.1e}")
    for ph, ps in [(0, 0), (0, 1), (1, 0), (1, 1), (0.5, 0.5)]:
        print("   (phi, psi) =", (ph, ps), "-> (f_ice, f_gas, f_grain) =", fractions(ph, ps))
    # outside the range: fails for any psi>0
    for ph in (-0.01, 1.01):
        print(f"   phi = {ph}: f_ice range over psi in (0,1] = [{min(fractions(ph, s)[0] for s in g[1:]):.3e}, "
              f"{max(fractions(ph, s)[0] for s in g[1:]):.3e}], f_gas range = [{min(fractions(ph, s)[1] for s in g[1:]):.3e}, "
              f"{max(fractions(ph, s)[1] for s in g[1:]):.3e}]")


def check_s6():
    # round trip on a grid with psi>0
    g = np.linspace(0, 1, 51); gp = np.linspace(0.02, 1, 50)
    PH, PS = np.meshgrid(g, gp)
    fi, fg, fgr = fractions(PH, PS)
    ps_back = fi + fg
    ph_back = fi / (fi + fg)
    print(f"S6: round trip max |psi_back - psi| = {np.abs(ps_back-PS).max():.1e}, max |phi_back - phi| = {np.abs(ph_back-PH).max():.1e}")


def check_s7():
    ph, ps = sp.symbols("ph ps", real=True)
    Ci, Ca, Cg, ki, ka, kg = P["C_i"], P["C_a"], P["C_g"], P["k_i"], P["k_a"], P["k_g"]
    C = ps * ph * Ci + ps * (1 - ph) * Ca + (1 - ps) * Cg
    k = ps * ph * ki + ps * (1 - ph) * ka + (1 - ps) * kg
    corners = [(a, b) for a in (0, 1) for b in (0, 1)]
    Cs = [float(C.subs({ph: a, ps: b})) for a, b in corners]
    ks = [float(k.subs({ph: a, ps: b})) for a, b in corners]
    print("S7: C at corners =", Cs, "min", min(Cs), "; k at corners =", ks, "min", min(ks),
          "; gas weight psi(1-phi) min on corners =", min(float((ps*(1-ph)).subs({ph: a, ps: b})) for a, b in corners))


def p_vs(TK):
    return math.exp(P["ashrae_K0"] / TK + P["ashrae_K1"] + P["ashrae_K2"] * TK + P["ashrae_K3"] * TK**2
                    + P["ashrae_K4"] * TK**3 + P["ashrae_K5"] * math.log(TK))


def rho_vs(TC):
    TK = TC + P["T_abs0"]
    pv = p_vs(TK)
    return P["rho_a"] * P["b_vs"] * pv / (P["p_atm"] - pv)


def D_v(TC):
    return P["D_v0"] * ((TC + P["T_abs0"]) / P["T_abs0"]) ** P["D_exp"]


def check_s8():
    T_run = P["T0"] - P["T_abs0"]
    T_lo = 2 * T_run
    T_hi = T_run - T_run  # 0 degC, = T_abs0 - T_abs0
    print(f"S8: T_run = T0 - T_abs0 = {T_run:.6f} degC; T_test = [2(T0-T_abs0), 0] = [{T_lo:.6f}, {T_hi:.6f}] degC")
    Ts = np.linspace(T_lo, T_hi, 401)
    pv = np.array([p_vs(T + P["T_abs0"]) for T in Ts])
    rv = np.array([rho_vs(T) for T in Ts])
    dv = np.array([D_v(T) for T in Ts])
    print(f"   min T+T_abs0 = {Ts.min()+P['T_abs0']:.2f} K > 0; max p_vs/p_atm = {pv.max()/P['p_atm']:.3e} < 1; "
          f"rho_vs in [{rv.min():.4e}, {rv.max():.4e}] kg/m3, monotone increasing: {bool(np.all(np.diff(rv) > 0))}; "
          f"D_v in [{dv.min():.4e}, {dv.max():.4e}] m2/s")
    print(f"   rho_vs(T0) recomputed = {rho_vs(T_run):.10e} vs parameters.json {P['rho_vs']:.10e}; "
          f"D_v(T0) = {D_v(T_run):.10e} vs {P['D_v']:.10e}")


def check_s9():
    T_run = P["T0"] - P["T_abs0"]
    hi = rho_vs(0.0)
    print(f"S9: rho_v_test = [0, rho_vs(0 degC)] = [0, {hi:.6e}] kg/m3; rho_vs(T_test_lo) = {rho_vs(2*T_run):.6e}; "
          f"ratio rho_vs(0)/rho_vs(T0) = {hi/P['rho_vs']:.4f}; supersaturation at T_lo allowed up to rho_v/rho_vs = {hi/rho_vs(2*T_run):.3f}")


def check_units():
    # units of each fraction expression and of the range bounds
    psi_q = 1 * ureg.dimensionless; phi_q = 0.5 * ureg.dimensionless
    print("UNITS: f_ice", (psi_q * phi_q).units, "; f_gas", (psi_q * (1 - phi_q)).units, "; f_grain", (1 - psi_q).units)
    T_lo = (P["T0"] * ureg.kelvin - P["T_abs0"] * ureg.kelvin) * 2
    print("UNITS: 2(T0 - T_abs0) ->", T_lo, "(a temperature difference, numerically the degC value)")
    rv = P["rho_a"] * ureg("kg/m^3") * P["b_vs"] * (1 * ureg.Pa) / (P["p_atm"] * ureg.Pa)
    print("UNITS: rho_a b p_vs/(p_atm - p_vs) ->", rv.to_base_units().units)


if __name__ == "__main__":
    check_names()
    check_s1(); check_s2(); check_s3(); check_s4(); check_s5(); check_s6(); check_s7(); check_s8(); check_s9()
    check_units()
