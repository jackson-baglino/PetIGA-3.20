"""Checks for the S016 derivation of the psi-weighted phase-field equation for phi."""
import json
import math
import numpy as np
import sympy as sp
import pint

P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}
ureg = pint.UnitRegistry()
Q = ureg.Quantity

x, y, z, t, s = sp.symbols("x y z t s", real=True)
tau, eps, d0, W, lam, Lam = sp.symbols("tau_sub eps d0 W lambda Lambda", positive=True)
ct = sp.symbols("cos_theta", real=True)
Phi = sp.Function("Phi")(x, y, z, t)
phi = sp.Function("phi")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)
du, sig = sp.symbols("Delta_u sigma", real=True)
X = (x, y, z)


def lap(f):
    return sum(sp.diff(f, v, 2) for v in X)


def div(F):
    return sum(sp.diff(Fi, v) for Fi, v in zip(F, X))


def grad(f):
    return [sp.diff(f, v) for v in X]


g1 = lambda p: p * (1 - p) * (1 - 2 * p)      # derivative of the double well p^2(1-p)^2 / 2
h = lambda p: p**2 * (1 - p) ** 2               # coupling function


def check_s1():
    # KP Eq. 33 residual, Phi in [-1, 1]
    R = tau * sp.diff(Phi, t) - W**2 * lap(Phi) - (Phi - Phi**3) - lam * du * (1 - Phi**2) ** 2
    print("S1: KP Eq.33 residual:", R)
    print("S1: fixed points of Phi - Phi^3:", sp.solve(sp.Symbol('P') - sp.Symbol('P')**3))


def check_s2():
    P_ = sp.Symbol("P")
    KP = lambda F: tau * sp.diff(F, t) - W**2 * lap(F) - (F - F**3) - lam * du * (1 - F**2) ** 2
    R01 = (tau / 2) * sp.diff(phi, t) - (W**2 / 2) * lap(phi) + g1(phi) - 4 * lam * du * h(phi)
    diff = sp.simplify(sp.expand(KP(2 * phi - 1) / 4 - R01))
    print("S2: KP(Phi=2phi-1)/4 - [0-1 form] =", diff)


def check_s3():
    e = sp.Symbol("e", positive=True)
    p0 = (1 + sp.tanh(s / (2 * e))) / 2
    print("S3: phi0' - phi0(1-phi0)/eps =", sp.simplify(sp.diff(p0, s) - p0 * (1 - p0) / e))
    print("S3: eps^2 phi0'' - phi0(1-phi0)(1-2phi0) =", sp.simplify(e**2 * sp.diff(p0, s, 2) - g1(p0)))
    # KP profile with W: Phi0 = tanh(s/(sqrt2 W)) -> phi = (1+Phi0)/2 equals p0 iff W = sqrt2 eps
    Pk = (1 + sp.tanh(s / (sp.sqrt(2) * W))) / 2
    print("S3: KP profile with W = sqrt(2) eps minus phi0:", sp.simplify(Pk.subs(W, sp.sqrt(2) * e) - p0))
    band = 2 * 2 * math.atanh(0.9)
    print("S3: 5-95 %% band of phi0 = %.3f eps (parameters.json says about 5.9 eps)" % band)
    # coupling of the current model vs KP Eq. 37 mapping
    a1 = 5 * math.sqrt(2) / 8
    lam_kp = a1 * math.sqrt(2) * P["eps"] / (P["d0"] * P["rho_vs"] / P["rho_i"])
    print("S3: 4*lambda_KP (W=sqrt2 eps, d0'=d0 rho_vs/rho_i) = %.6e ; alpha_src*tau_sub = %.6e ; ratio = %.6f"
          % (4 * lam_kp, P["alpha_src"] * P["tau_sub"], 4 * lam_kp / (P["alpha_src"] * P["tau_sub"])))
    print("S3: M_sub - eps/(3 tau_sub) = %.3e (M_sub is a combination, not an independent coefficient)"
          % (P["M_sub"] - P["eps"] / (3 * P["tau_sub"])))


def check_s4():
    rvs, ri = sp.symbols("rho_vsT rho_i", positive=True)
    lc = sp.Symbol("lambda_c", positive=True)
    rv = sp.Symbol("rho_v", positive=True)
    lhs = lc * (rv - rvs) / ri
    rhs = (lc * rvs / ri) * ((rv - rvs) / rvs)
    print("S4: lambda_c (rho_v - rho_vs)/rho_i - Lambda sigma =", sp.simplify(lhs - rhs))
    a1 = sp.Rational(5, 8) * sp.sqrt(2)
    print("S4: 4 a1 W/d0 with W = sqrt2 eps =", sp.simplify(4 * a1 * sp.sqrt(2) * eps / d0))
    L1 = 5 * P["eps"] / P["d0"]
    L2 = P["alpha_src"] * P["tau_sub"] * P["rho_vs"] / P["rho_i"]
    print("S4: 5 eps/d0 = %.6f ; alpha_src tau_sub rho_vs/rho_i = %.6f ; rel diff = %.2e" % (L1, L2, L1 / L2 - 1))


def rho_sat(TC):
    TK = TC + P["T_abs0"]
    pvs = math.exp(P["ashrae_K0"] / TK + P["ashrae_K1"] + P["ashrae_K2"] * TK + P["ashrae_K3"] * TK**2
                   + P["ashrae_K4"] * TK**3 + P["ashrae_K5"] * math.log(TK))
    return P["rho_a"] * P["b_vs"] * pvs / (P["p_atm"] - pvs), pvs


def check_s5():
    r, pv = rho_sat(-20.0)
    print("S5: rho_sat(-20 C) = %.10e kg m^-3 (p_vs = %.4f Pa); parameters.json rho_vs = %.10e; rel diff %.1e"
          % (r, pv, P["rho_vs"], r / P["rho_vs"] - 1))
    dl = (math.log(rho_sat(-19.999)[0]) - math.log(rho_sat(-20.001)[0])) / 0.002
    print("S5: d ln rho_sat/dT at -20 C = %.4f per K" % dl)


def check_s6():
    # solvability: integrals over the equilibrium profile, written in phi (d phi = phi0' ds)
    e = sp.Symbol("e", positive=True)
    p = sp.Symbol("p")
    I1 = sp.integrate(p * (1 - p) / e, (p, 0, 1))     # int phi0'^2 ds
    I2 = sp.integrate(h(p), (p, 0, 1))                 # int h(phi0) phi0' ds
    print("S6: int phi0'^2 ds =", I1, "; int h phi0' ds =", I2)
    kap, v = sp.symbols("kappa v_n", real=True)
    # curved: 0 = -eps^2 kappa phi0' + Lambda sigma h  (projected on phi0')
    sig_eq = sp.solve(sp.Eq(e**2 * kap * I1, Lam * sig * I2), sig)[0]
    print("S6: sigma_eq =", sig_eq, "; with Lambda = 5 eps/d0:", sp.simplify(sig_eq.subs(Lam, 5 * e / d0)))
    # moving flat front: tau v phi0'^2 = Lambda sigma h phi0'
    sig_v = sp.solve(sp.Eq(tau * v * I1, Lam * sig * I2), sig)[0]
    beta_s = sp.simplify(sig_v.subs(Lam, 5 * e / d0) / v)
    print("S6: beta_sharp (sigma units) =", beta_s)


def check_s7():
    # alpha_c -> beta -> tau
    beta_hk = (1 / P["alpha_c"]) * math.sqrt(2 * math.pi * P["m_w"] / (P["k_B"] * P["T0"]))
    print("S7: (1/alpha_c) sqrt(2 pi m_w/(k_B T0)) = %.6f s/m ; parameters.json beta = %.6f" % (beta_hk, P["beta"]))
    beta_sig = P["rho_i"] / P["rho_vs"] * P["beta"]
    tau_sharp = P["eps"] ** 2 * beta_sig / P["d0"]
    print("S7: beta in sigma units (rho_i/rho_vs) beta = %.4e s/m ; sharp tau = eps^2 beta_sig/d0 = %.2f s ; tau_sub = %.2f s ; tau_sub/tau_sharp = %.4f"
          % (beta_sig, tau_sharp, P["tau_sub"], P["tau_sub"] / tau_sharp))
    print("S7: beta_sharp from tau_sub: tau_sub d0/eps^2 = %.4e s/m" % (P["tau_sub"] * P["d0"] / P["eps"] ** 2))


def check_s8():
    lhs = psi * eps**2 * lap(phi)
    rhs = div([psi * eps**2 * gi for gi in grad(phi)]) - eps**2 * sum(a * b for a, b in zip(grad(psi), grad(phi)))
    print("S8: psi eps^2 lap phi - [div(psi eps^2 grad phi) - eps^2 grad psi.grad phi] =", sp.simplify(sp.expand(lhs - rhs)))


def check_s9():
    th = sp.Symbol("theta", positive=True)
    e = sp.Symbol("e", positive=True)
    X2 = sp.symbols("X Y", real=True)
    m = sp.Matrix([-sp.sin(th), -sp.cos(th)])           # unit normal pointing into ice
    p0 = lambda q: (1 + sp.tanh(q / (2 * e))) / 2
    f = p0(m[0] * X2[0] + m[1] * X2[1])
    gf = sp.Matrix([sp.diff(f, X2[0]), sp.diff(f, X2[1])])
    nG = sp.Matrix([0, -1])                             # pore (Y>0) -> grain (Y<0)
    absg = sp.sqrt(sp.simplify(gf.dot(gf)))
    e1 = sp.simplify((nG.dot(gf) - sp.cos(th) * absg).rewrite(sp.exp))
    e2 = sp.simplify((absg - f * (1 - f) / e).rewrite(sp.exp))
    rng = np.random.default_rng(0)
    mx = 0.0
    for _ in range(20):
        vals = {th: rng.uniform(0.1, 3.0), e: rng.uniform(0.5, 2), X2[0]: rng.uniform(-3, 3), X2[1]: rng.uniform(-3, 3)}
        mx = max(mx, abs(float(e1.subs(vals))), abs(float(e2.subs(vals))))
    print("S9: n_Gamma.grad phi - cos(theta)|grad phi| =", e1, "; |grad phi| - phi(1-phi)/eps =", e2,
          "; max |residual| at 20 random points = %.1e" % mx)
    d = sp.Matrix([-sp.cos(th), sp.sin(th)])            # interface ray from the contact point
    w = sp.Matrix([-1, 0])                              # wall ray on the ice side
    print("S9: m.d =", sp.simplify(m.dot(d)), "; m.wall_ray =", sp.simplify(m.dot(w)), "(>0: ice side) ; angle cos =", sp.simplify(w.dot(d)))
    # substitute into S8 term: -eps^2 grad psi . grad phi = eps^2 |grad psi| n_Gamma.grad phi
    agp = sp.Symbol("absgradpsi", positive=True)
    term = e**2 * agp * sp.cos(th) * f * (1 - f) / e
    print("S9: wetting term = ", sp.simplify(term), "; at theta=90 deg:", sp.simplify(term.subs(th, sp.pi / 2)))


def residual():
    rho_v = sp.Function("rho_v")(x, y, z, t)
    T = sp.Function("T")(x, y, z, t)
    rs = sp.Function("rho_sat")(T)
    sigma = (rho_v - rs) / rs
    agp = sp.sqrt(sum(gi**2 for gi in grad(psi)))
    F0 = (psi * tau * sp.diff(phi, t) + psi * g1(phi) - psi * 5 * eps / d0 * sigma * h(phi)
          - eps * ct * agp * phi * (1 - phi))
    F1 = [psi * eps**2 * gi for gi in grad(phi)]
    return F0, F1, F0 - div(F1)


def check_s10():
    F0, F1, R = residual()
    # psi-weighted pore equation + wetting substitution must equal R
    rho_v = sp.Function("rho_v")(x, y, z, t)
    T = sp.Function("T")(x, y, z, t)
    rs = sp.Function("rho_sat")(T)
    sigma = (rho_v - rs) / rs
    pore = tau * sp.diff(phi, t) - eps**2 * lap(phi) + g1(phi) - 5 * eps / d0 * sigma * h(phi)
    gpgp = sum(a * b for a, b in zip(grad(psi), grad(phi)))
    agp = sp.sqrt(sum(gi**2 for gi in grad(psi)))
    # psi*pore = R + wetting term + eps^2 grad psi.grad phi ; the BC sets eps^2 gradpsi.gradphi = -wetting term
    print("S10: psi*pore - [R + eps*ct*|grad psi|phi(1-phi) + eps^2 grad psi.grad phi] =",
          sp.simplify(sp.expand(psi * pore - (R + eps * ct * agp * phi * (1 - phi) + eps**2 * gpgp))))
    # units with pint
    u = dict(psi=Q(1, ""), phi=Q(0.5, ""), tau=Q(P["tau_sub"], "s"), eps=Q(P["eps"], "m"), d0=Q(P["d0"], "m"),
             rv=Q(8.5e-4, "kg/m^3"), rs=Q(P["rho_vs"], "kg/m^3"), ct=Q(0, ""), L=Q(1e-5, "m"), Tt=Q(1e3, "s"))
    terms = {
        "psi tau dphi/dt": u["psi"] * u["tau"] * u["phi"] / u["Tt"],
        "psi g'(phi)": u["psi"] * u["phi"],
        "psi (5 eps/d0) sigma h": u["psi"] * 5 * u["eps"] / u["d0"] * (u["rv"] - u["rs"]) / u["rs"] * u["phi"],
        "eps cos|grad psi| phi(1-phi)": u["eps"] * u["ct"] / u["L"] * u["phi"],
        "div F1": u["psi"] * u["eps"] ** 2 * u["phi"] / u["L"] ** 2,
    }
    for k, v in terms.items():
        print("S10: units of %-32s %s" % (k, v.to_base_units().units if v.magnitude != 0 else v.units))
    print("S10: units of F1 = psi eps^2 grad phi:", (u["psi"] * u["eps"] ** 2 * u["phi"] / u["L"]).to_base_units().units)
    dims = {str(v.dimensionality) for v in terms.values()}
    print("S10: all terms same dimension:", dims)


def check_s11():
    # the rate psi dphi/dt is the one in S014 (water) and S015 (energy)
    rho_v = sp.Function("rho_v")(x, y, z, t)
    T = sp.Function("T")(x, y, z, t)
    ri, Lsub, Ci, Ca, Cg, Ta, T0 = sp.symbols("rho_i L_sub C_i C_a C_g T_abs0 T0", positive=True)
    w = psi * (ri * phi + (1 - phi) * rho_v)
    E = (psi * phi * Ci + psi * (1 - phi) * Ca + (1 - psi) * Cg) * (T + Ta - T0) - ri * Lsub * psi * phi
    dw = sp.expand(sp.diff(w, t))
    dE = sp.expand(sp.diff(E, t))
    cw = sp.factor(dw.coeff(sp.diff(phi, t)))
    cE = sp.factor(dE.coeff(sp.diff(phi, t)))
    print("S11: coefficient of dphi/dt in S014 F0:", cw, " ; in S015 F0:", cE)
    F0, F1, R = residual()
    rate = sp.solve(sp.Eq(R, 0), sp.diff(phi, t))[0] * psi
    print("S11: psi dphi/dt from the phi equation is (1/tau_sub)*[...]; check tau*rate - (div F1 - (F0 - psi tau dphi/dt)) =",
          sp.simplify(tau * rate - (div(F1) - (F0 - psi * tau * sp.diff(phi, t)))))


def check_s12():
    F0, F1, R = residual()
    rep = {psi: 1}
    R1 = R.subs(psi, 1).doit()
    rho_v = sp.Function("rho_v")(x, y, z, t)
    T = sp.Function("T")(x, y, z, t)
    rs = sp.Function("rho_sat")(T)
    ri, asrc = sp.symbols("rho_i alpha_src", positive=True)
    Rcur = tau * sp.diff(phi, t) - eps**2 * lap(phi) + g1(phi) - tau * asrc * (rho_v - rs) / ri * h(phi)
    d = sp.factor(sp.simplify(R1 - Rcur))
    print("S12: R(psi=1) - R_current =", d)
    target = (tau * asrc / ri - 5 * eps / (d0 * rs)) * (rho_v - rs) * h(phi)
    print("S12: minus stated difference =", sp.simplify(R1 - Rcur - target))
    coef = lambda TC: 5 * P["eps"] / (P["d0"] * rho_sat(TC)[0]) / (P["tau_sub"] * P["alpha_src"] / P["rho_i"])
    print("S12: ratio of couplings (new/current) at -20 C: %.6f ; at -19 C: %.4f ; at -21 C: %.4f" % (coef(-20), coef(-19), coef(-21)))


def check_s13():
    # numerical test: 2D radially symmetric ice disk, eps = 1, tau = 1, Lambda sigma = c * 5/R0
    R0 = 20.0
    r = np.arange(0.05, 60.0, 0.1)
    dr = 0.1
    dt = 0.002

    def radius(f):
        i = np.where(f < 0.5)[0][0]
        return r[i - 1] + (0.5 - f[i - 1]) * dr / (f[i] - f[i - 1])

    out = []
    for c in [0.0, 0.8, 1.0, 1.2]:
        f = 0.5 * (1 + np.tanh((R0 - r) / 2.0))
        for _ in range(50000):  # t = 100
            fp = np.concatenate(([f[0]], f, [f[-1]]))
            lapf = (fp[2:] - 2 * f + fp[:-2]) / dr**2 + (fp[2:] - fp[:-2]) / (2 * dr) / r
            f = f + dt * (lapf - f * (1 - f) * (1 - 2 * f) + c * 5.0 / R0 * f**2 * (1 - f) ** 2)
        out.append((c, radius(f)))
    for c, R in out:
        print("S13: sigma = %.1f d0/R0 -> R(t=100 tau) = %.3f eps (R0 = 20 eps)" % (c, R))


RESULT = ("psi(x, y, z)*tau_sub*Derivative(phi(x, y, z, t), t)"
          " + psi(x, y, z)*phi(x, y, z, t)*(1 - phi(x, y, z, t))*(1 - 2*phi(x, y, z, t))"
          " - psi(x, y, z)*(5*eps/d0)*((rho_v(x, y, z, t) - rho_sat(T(x, y, z, t)))/rho_sat(T(x, y, z, t)))*phi(x, y, z, t)**2*(1 - phi(x, y, z, t))**2"
          " - eps*cos_theta*(Derivative(psi(x, y, z), x)**2 + Derivative(psi(x, y, z), y)**2 + Derivative(psi(x, y, z), z)**2)**(1/2)*phi(x, y, z, t)*(1 - phi(x, y, z, t))"
          " - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), x), x)"
          " - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), y), y)"
          " - Derivative(psi(x, y, z)*eps**2*Derivative(phi(x, y, z, t), z), z)")


def check_result():
    ns = {n: sp.Function(n) for n in ["psi", "phi", "rho_v", "rho_sat", "T"]}
    ns.update({"tau_sub": tau, "eps": eps, "d0": d0, "cos_theta": ct, "x": x, "y": y, "z": z, "t": t,
               "Derivative": sp.Derivative})
    Rs = sp.sympify(RESULT, locals=ns)
    F0, F1, R = residual()
    print("result_expr - residual() =", sp.simplify((Rs - R).doit()))
    print("result_expr at psi=1:", sp.simplify(Rs.subs(psi, 1).doit()))


if __name__ == "__main__":
    for fn in [check_result,check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
               check_s10, check_s11, check_s12, check_s13]:
        fn()
