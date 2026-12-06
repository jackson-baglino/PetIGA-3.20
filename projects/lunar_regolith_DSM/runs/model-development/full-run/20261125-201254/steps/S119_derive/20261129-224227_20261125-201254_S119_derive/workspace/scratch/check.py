"""Checks for S119: grain-interior values, extension, wetting floor, contract water."""
import math
import numpy as np
import sympy as sp

# ---------- parameters (S107 model / parameters.json) ----------
P = dict(rho_i=919.0, m_w=2.9915e-26, k_B=1.380649e-23, gamma_iv=0.109,
         D_wa0=2.178e-05, T_wa0=273.15, n_wa=1.81, a_k=0.5539003,
         delta_a=1e-5, delta_w=1e-6, W=1.5e-7, xi=1.5e-7, ell_s=6.124e-7,
         k_p=(-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918))


def rho_vs(T):
    k = P["k_p"]
    Pv = math.exp(k[0] / T + k[1] + k[2] * T + k[3] * T**2 + k[4] * T**3 + k[5] * math.log(T))
    return P["m_w"] * Pv / (P["k_B"] * T)


def tau_phi(T, alpha):
    W = P["W"]
    beta = math.sqrt(2 * math.pi * P["m_w"] / (P["k_B"] * T)) / alpha
    D = P["D_wa0"] * (T / P["T_wa0"]) ** P["n_wa"]
    d0 = P["gamma_iv"] * P["m_w"] / (P["rho_i"] * P["k_B"] * T)
    a_e = P["a_k"] - math.pi * P["delta_a"] / 4
    rv = rho_vs(T)
    return W**2 * (P["rho_i"] * beta + a_e * (P["rho_i"] - rv) * W / D) / (rv * d0)


d, xi, ell, s, m = sp.symbols("d xi ell s m", positive=True)
th = sp.symbols("theta")


def S_lo(psi, mm):  # S_m on [0, 1/2]
    return (2 * psi) ** mm / 2


def S_hi(psi, mm):  # S_m on [1/2, 1]
    return 1 - (2 - 2 * psi) ** mm / 2


def check_s1():
    """Flat-wall profiles of psi_s* and S_m(psi_s*), d > 0 in the pore."""
    mm = ell / xi
    psi_p = 1 - sp.exp(-d / ell) / 2
    psi_g = sp.exp(-d / ell) / 2          # here d = depth into the grain
    Sp = sp.simplify(sp.powsimp(sp.expand_power_base(S_hi(psi_p, mm), force=True), force=True))
    Sg = sp.simplify(sp.powsimp(sp.expand_power_base(S_lo(psi_g, mm), force=True), force=True))
    # elliptic equation residual on each side (pore_mask 1 and 0)
    rp = sp.simplify(psi_p - ell**2 * sp.diff(psi_p, d, 2) - 1)
    rg = sp.simplify(psi_g - ell**2 * sp.diff(psi_g, d, 2) - 0)
    # grain-side gradient of S: |dS/dd| = S/xi
    gr = sp.simplify(sp.diff(Sg, d) + Sg / xi)
    print("S1: S_m pore side =", Sp, "; grain side =", Sg,
          "; elliptic residuals", rp, rg, "; dS/d(depth) + S/xi =", gr)


def check_s2():
    """Gas and ice per wall area on the grain side: phi = 0 there (old) vs phi = s extended (new)."""
    Sg = sp.exp(-d / xi) / 2
    Sp = 1 - sp.exp(-d / xi) / 2
    gas_old = sp.integrate(Sg * (1 - 0), (d, 0, sp.oo))
    gas_new = sp.integrate(Sg * (1 - s), (d, 0, sp.oo))
    ice_new = sp.integrate(Sg * s, (d, 0, sp.oo)) + sp.integrate((Sp - 1) * s, (d, 0, sp.oo))
    ice_old = sp.integrate((Sp - 1) * s, (d, 0, sp.oo))
    print("S2: grain-side gas old =", gas_old, "; new =", sp.simplify(gas_new),
          "(0 at s=1:", gas_new.subs(s, 1), ") ; net ice change vs gridded: new =",
          sp.simplify(ice_new), ", old =", sp.simplify(ice_old))


def check_s3():
    """Closest-point extension satisfies grad d_g . grad phi_0 = 0 (flat wall and disk grain)."""
    X, Y, R = sp.symbols("X Y R", positive=True)
    g = sp.Function("g")
    # flat wall: d_g = Y, phi_0 = g(X)
    r1 = sp.diff(Y, X) * sp.diff(g(X), X) + sp.diff(Y, Y) * sp.diff(g(X), Y)
    # disk grain of radius R at the origin: d_g = r - R, phi_0 = g(atan2(Y, X))
    r = sp.sqrt(X**2 + Y**2)
    dg = r - R
    ph = g(sp.atan2(Y, X))
    r2 = sp.simplify(sp.diff(dg, X) * sp.diff(ph, X) + sp.diff(dg, Y) * sp.diff(ph, Y))
    print("S3: grad d.grad phi_0, flat wall =", r1, "; disk grain =", r2)


def check_s4():
    """Deep-grain limit of the S107 phi equation for an extended (normal-constant) phi."""
    S, ph, cth, dA, dW, tau, W, lam, U, xi_ = sp.symbols(
        "S phi c delta_a delta_w tau W lambda U xi", positive=True)
    fdw = 2 * ph * (1 - ph) * (1 - 2 * ph)
    gtl = 30 * ph**2 * (1 - ph) ** 2
    w = dW + (1 - dW) * S
    gpsi_old = sp.sqrt((S / xi_) ** 2 + dA**2 / W**2)
    Fwet = sp.sqrt(2) * W * cth * ph * (1 - ph) * gpsi_old
    # extended phi: grad phi = 0 along the normal on a flat wall -> diffusion term = 0
    phit = (-S * fdw + S * lam * gtl * U + Fwet) / (w * tau)
    lim = sp.limit(phit, S, 0)
    target = sp.sqrt(2) * cth * dA * ph * (1 - ph) / (dW * tau)
    print("S4: lim_{S->0} phi_t =", sp.simplify(lim), "; minus target:", sp.simplify(lim - target))
    rate = math.sqrt(2) * P["delta_a"] / P["delta_w"]
    print("    r_g tau_phi / |cos theta| = sqrt(2) delta_a/delta_w =", round(rate, 3),
          "; at 150 deg:", round(rate * abs(math.cos(math.radians(150))), 3),
          "; at 20 deg:", round(rate * math.cos(math.radians(20)), 3))


def check_s5():
    """Local water balance in the grain interior: rho_i phi + a_g rho_v = const; endpoint rho_v."""
    rho_i, dA, rv0 = 919.0, 1e-5, rho_vs(200.0)
    # theta = 150 deg: phi goes 1 -> 0 ; integrate the ODE pair numerically
    from scipy.integrate import solve_ivp
    c = math.cos(math.radians(150))
    r = math.sqrt(2) * dA / 1e-6 * c   # times 1/tau, time in units of tau

    def f(tt, y):
        ph, rv = y
        a_g = dA + (1 - dA) * min(max(1 - ph, 0), 1)
        pt = r * ph * (1 - ph)
        rvt = -(rho_i - (1 - dA) * rv) * pt / a_g
        return [pt, rvt]
    sol = solve_ivp(f, (0, 20), [1 - 1e-12, rv0], method="LSODA", rtol=1e-10, atol=[1e-14, 1e-14])
    ph_e, rv_e = sol.y[0, -1], sol.y[1, -1]
    inv0 = rho_i * (1 - 1e-12) + (dA + (1 - dA) * 1e-12) * rv0
    a_e = dA + (1 - dA) * (1 - ph_e)
    inv1 = rho_i * ph_e + a_e * rv_e
    print("S5: theta=150, start phi=1-1e-12 at 200 K: after 20 tau_phi phi = %.3e, rho_v = %.4g kg/m3"
          " (rho_i = %g, rho_vs = %.3g); invariant drift %.2e" % (ph_e, rv_e, rho_i, rv0, (inv1 - inv0) / inv0))
    # time for the round-off seed to grow: logistic from 1-1e-16 to 1/2
    print("    logistic time from 1-phi=1e-16 to 1/2: %.2f tau_phi" % (math.log(1e16) / abs(r)))


def check_s6():
    """tau_phi over the brief's ranges, and the drift time at 150 deg."""
    out = []
    for T in (193.15, 233.15, 273.15):
        for a in (1.0, 1e-3, 1e-4):
            out.append("T=%.0f a=%g: %.3g s" % (T, a, tau_phi(T, a)))
    print("S6: tau_phi:", "; ".join(out))
    r = math.sqrt(2) * 10 * abs(math.cos(math.radians(150)))
    print("    3-hour run = %.3g to %.3g drift times (1/r_g) at 150 deg; 90 days = %.3g to %.3g" %
          (3 * 3600 * r / tau_phi(193.15, 1e-4), 3 * 3600 * r / tau_phi(273.15, 1.0),
           90 * 86400 * r / tau_phi(193.15, 1e-4), 90 * 86400 * r / tau_phi(273.15, 1.0)))


def check_s7():
    """New floor delta_a S/W: equal to the old floor in the pore (S=1); grain/pore-side changes."""
    S, dA, W, xi_, a = sp.symbols("S delta_a W xi a", positive=True)
    old = sp.sqrt(a**2 + dA**2 / W**2)
    new = sp.sqrt(a**2 + dA**2 * S**2 / W**2)
    print("S7: new - old at S=1:", sp.simplify((new - old).subs(S, 1)))
    # grain side: a = S/xi ; relative change vs exact |grad S|
    rel_g = sp.series(sp.sqrt((S / xi_) ** 2 + dA**2 * S**2 / W**2) / (S / xi_) - 1, dA, 0, 3).removeO()
    print("    grain side: new/|grad S| - 1 =", sp.simplify(rel_g), "->",
          float(rel_g.subs({dA: 1e-5, xi_: 1.5e-7, W: 1.5e-7})))
    # pore side: 0 <= old - new <= delta_a (1 - S)/W
    vals = []
    for Sv in np.linspace(0.5, 1, 11):
        for av in np.logspace(-3, 8, 12):
            o = math.sqrt(av**2 + (1e-5 / 1.5e-7) ** 2)
            n = math.sqrt(av**2 + (1e-5 * Sv / 1.5e-7) ** 2)
            vals.append((o - n) - 1e-5 * (1 - Sv) / 1.5e-7)
    print("    pore side: max[(old-new) - delta_a(1-S)/W] =", max(vals), "(<= 0 expected)")
    # deep grain: F_wet/(w tau) with the new floor, S -> 0
    ph, c, dW, tau = sp.symbols("phi c delta_w tau", positive=True)
    Fn = sp.sqrt(2) * W * c * ph * (1 - ph) * S * sp.sqrt(1 / xi_**2 + dA**2 / W**2)
    print("    deep grain new F_wet/(w tau) as S->0:", sp.limit(Fn / ((dW + (1 - dW) * S) * tau), S, 0))


def check_s8():
    """F_wet is the phi-derivative of a wetting energy density (gpsi_n independent of phi); zero at phi = 0, 1."""
    ph, W, c, G = sp.symbols("phi W c G", positive=True)
    fw = sp.sqrt(2) * W * c * (ph**2 / 2 - ph**3 / 3) * G
    Fwet = sp.sqrt(2) * W * c * ph * (1 - ph) * G
    print("S8: d f_w/d phi - F_wet =", sp.simplify(sp.diff(fw, ph) - Fwet),
          "; F_wet at phi=0,1:", Fwet.subs(ph, 0), Fwet.subs(ph, 1))


def check_s9():
    """After the change: deep-grain rate bound S K/(delta_w tau); depth frozen over 3 months."""
    K = 1 + 30 / 16 * 0.008 * 32 + 2 + math.sqrt(2) * 1.0001   # |f'|<=0.2<1, lam g' U, diffusion/advection terms, wetting
    t = 90 * 86400
    dmin = None
    for T in (193.15, 273.15):
        for a in (1.0,):
            tau = tau_phi(T, a)
            # |dphi| <= S K t/(delta_w tau) <= eps = 1e-3 with S = exp(-depth/xi)/2
            depth = P["xi"] * math.log(K * t / (2 * P["delta_w"] * tau * 1e-3))
            dmin = depth if dmin is None else max(dmin, depth)
            print("S9: T=%.0f alpha=%g: |dphi|<=1e-3 over 90 days below depth %.2f um (%.1f xi_g)" %
                  (T, a, depth * 1e6, depth / P["xi"]))
    # old floor for comparison: drift time 1/r_g
    print("    old floor: drift time 1/r_g = tau/(14.1|cos|), independent of depth")


def check_s10():
    """1D method-of-lines run of the phi equation across a flat wall at U = 0: old vs new floor."""
    from scipy.integrate import solve_ivp
    from scipy.sparse import diags
    th_deg = 150.0
    c = math.cos(math.radians(th_deg))
    dA, dW = 1e-5, 1e-6
    W = xi = 1.0                       # lengths in units of xi_g, time in tau_phi
    ell = 4.0825
    N = 400
    y = np.linspace(-40, 10, N)        # y < 0 grain
    h = y[1] - y[0]
    psi = np.where(y < 0, 0.5 * np.exp(y / ell), 1 - 0.5 * np.exp(-y / ell))
    S = np.where(y < 0, 0.5 * np.exp(y / xi), 1 - 0.5 * np.exp(-y / xi))
    gS = np.where(y < 0, S / xi, (1 - S) / xi)
    w = dW + (1 - dW) * S
    Sh = 0.5 * (S[1:] + S[:-1])

    def rhs(t, ph, new):
        fl = dA * (S if new else 1.0) / W
        gp = np.sqrt(gS**2 + fl**2)
        Fw = math.sqrt(2) * W * c * ph * (1 - ph) * gp
        fl_ = np.zeros(N + 1)
        fl_[1:-1] = Sh * W**2 * (ph[1:] - ph[:-1]) / h
        div = (fl_[1:] - fl_[:-1]) / h
        return (-S * 2 * ph * (1 - ph) * (1 - 2 * ph) + Fw + div) / w

    ph0 = np.ones(N) * (1 - 1e-6)      # ice on the wall, extended into the grain, seed 1e-6
    res = {}
    for new in (False, True):
        sol = solve_ivp(rhs, (0, 50), ph0, args=(new,), method="BDF", rtol=1e-8, atol=1e-14,
                        jac_sparsity=diags([1.0, 1.0, 1.0], [-1, 0, 1], shape=(N, N)))
        print("    solver status", sol.status, sol.message, "t_end", sol.t[-1])
        ph = sol.y[:, -1]
        gas = np.sum(S * (1 - ph)) * h           # gas per wall area / xi
        deep = ph[y < -20]
        res[new] = (deep.min(), deep.max(), gas, ph.min(), ph.max())
    for k, v in res.items():
        print("S10: %s floor, theta=150, t=50 tau: deep-grain phi in [%.3g, %.3g]; gas per area %.3g xi_g;"
              " phi range [%.6f, %.6f]" % ("new" if k else "old", *v))


def check_s11():
    """Contract water equals stored water identically, for phi in and out of [0,1]."""
    rng = np.random.default_rng(1)
    dA, dW, rho_i = 1e-5, 1e-6, 919.0
    worst = 0.0
    for _ in range(20000):
        ph = rng.uniform(-0.2, 1.2)
        S = rng.uniform(0, 1)
        rv = rng.uniform(0, 5e-3)
        w = dW + (1 - dW) * S
        pc = min(max(ph, 0), 1)
        a_g = dA + (1 - dA) * min(max(1 - ph, 0), 1)
        m_t = w * (rho_i * ph + a_g * rv)
        fi = w * (ph + dA * pc * rv / rho_i)
        fg = w * (1 - pc)
        worst = max(worst, abs(rho_i * fi + rv * fg - m_t) / max(abs(m_t), 1e-300))
    phs, Ss, rvs = sp.symbols("phi S rho_v", positive=True)
    w = sp.Symbol("delta_w") + (1 - sp.Symbol("delta_w")) * Ss
    dAs, ris = sp.symbols("delta_a rho_i", positive=True)
    m_t = w * (ris * phs + (dAs + (1 - dAs) * (1 - phs)) * rvs)
    fi = w * (phs + dAs * phs * rvs / ris)
    fg = w * (1 - phs)
    print("S11: symbolic rho_i f_i + rho_v f_g - m_t (phi in [0,1]) =", sp.simplify(ris * fi + rvs * fg - m_t),
          "; max relative error over 20000 random states incl. phi outside [0,1]: %.2e" % worst)


def check_s12():
    """Exact equality forces f_i + f_g = w(1 + delta_a phi rho_v/rho_i); bound of the excess over 1."""
    phs, Ss, rvs, dAs, ris, dWs = sp.symbols("phi S rho_v delta_a rho_i delta_w", positive=True)
    w = dWs + (1 - dWs) * Ss
    fi = w * (phs + dAs * phs * rvs / ris)
    fg = w * (1 - phs)
    tot = sp.simplify(fi + fg - w * (1 + dAs * phs * rvs / ris))
    # in bulk ice w = 1, phi = 1: any fractions with f_g >= 0, f_i + f_g <= 1 hold water <= rho_i < m_t
    exc = 1e-5 * rho_vs(273.15) * 1.008 / 919.0
    print("S12: f_i + f_g - w(1 + delta_a phi rho_v/rho_i) =", tot,
          "; m_t - rho_i at w=phi=1 =", sp.simplify((w * (ris * phs + dAs * rvs)).subs({Ss: 1, phs: 1}) - ris),
          "; max excess delta_a rho_v/rho_i at 273 K, U=0.008: %.2e" % exc)


def check_s4b():
    """At 90 deg the extended contact-line profile phi = Phi(x/W), independent of the wall normal y,
    is stationary for any wall profile S(y): S(W^2 phi_xx - f') + W^2 S_y phi_y = 0, F_wet = 0."""
    X, Y, W = sp.symbols("X Y W", positive=True)
    Sfun = sp.Function("S")(Y)
    Phi = (1 + sp.tanh(X / (sp.sqrt(2) * W))) / 2
    fdw = 2 * Phi * (1 - Phi) * (1 - 2 * Phi)
    div = sp.diff(Sfun * W**2 * sp.diff(Phi, X), X) + sp.diff(Sfun * W**2 * sp.diff(Phi, Y), Y)
    res = sp.simplify((div - Sfun * fdw).rewrite(sp.exp))
    print("S4b: 90-deg extended profile residual =", res, "; F_wet factor cos(90 deg) =", sp.cos(sp.pi / 2))


def check_s13():
    """Inverse of the new contract: phi = f_i/(f_i + (1+eps) f_g), w = (f_i + (1+eps) f_g)/(1+eps)."""
    ph, w, eps = sp.symbols("phi w epsilon", positive=True)
    fi = w * ph * (1 + eps)
    fg = w * (1 - ph)
    phb = sp.simplify(fi / (fi + (1 + eps) * fg) - ph)
    wb = sp.simplify((fi + (1 + eps) * fg) / (1 + eps) - w)
    print("S13: back-map residuals phi:", phb, "; w:", wb)


def check_units():
    """pint: every term of the new and changed relations."""
    import pint
    u = pint.UnitRegistry()
    W = 1.5e-7 * u.m
    gpsi = 1e6 / u.m          # |grad S| on the scale of 1/xi
    dA, S, ph = 1e-5, 0.3, 0.6
    terms = {
        "gpsi_n^2": gpsi**2, "dS^2|grad psi|^2": (4.0 * 1e6 / u.m) ** 2, "delta_a^2 S^2/W^2": (dA * S / W) ** 2}
    ok1 = len({str(v.to_base_units().units) for v in terms.values()}) == 1
    Fw = (math.sqrt(2) * W * ph * (1 - ph) * gpsi).to_base_units()
    rho_i, rho_v = 919 * u.kg / u.m**3, 1e-6 * u.kg / u.m**3
    fi_terms = [1.0 * u.dimensionless, (dA * ph * rho_v / rho_i).to_base_units()]
    water = [(rho_i * 0.5).to_base_units(), (rho_v * 0.5).to_base_units(), (rho_i * 0.5 + dA * rho_v).to_base_units()]
    ext = (1 * u.dimensionless * (1 / u.m)).to_base_units()  # grad d_g (1) . grad phi_0 (1/m)
    print("UNITS: gpsi_n terms same units:", ok1, "(1/m) ; F_wet:", Fw.units, "; f_ice terms:",
          [str(t.units) for t in fi_terms], "; water terms:", {str(t.units) for t in water},
          "; extension term:", ext.units, "; r_g tau_phi:", (math.sqrt(2) * dA / 1e-6 * u.dimensionless).units)


if __name__ == "__main__":
    import sys
    only = sys.argv[1:]
    fs = (check_s1, check_s2, check_s3, check_s4, check_s4b, check_s5, check_s6, check_s7, check_s8,
          check_s9, check_s10, check_s11, check_s12, check_s13, check_units)
    for f in fs:
        if only and f.__name__ not in only:
            continue
        try:
            f()
        except Exception as e:  # report, do not hide
            print(f.__name__, "FAILED:", repr(e))
