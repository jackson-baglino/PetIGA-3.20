"""Checks for S017: phi equation of the smoothed-boundary model."""
import json, math
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}

x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
tau, W, lam = sp.symbols("tau W lambda_c", positive=True)
rho_i, rho_v_s, rho_vs0, rho_vsT = sp.symbols("rho_i rho_v rho_vs0 rho_vsT", positive=True)
a1, a2, D, d0, beta, kap, vn = sp.symbols("a1 a2 D_v d0 beta kappa v_n", positive=True)
eps, alpha = sp.symbols("eps alpha_src", positive=True)
th = sp.symbols("theta", real=True)

phi = sp.Function("phi")(x, y, z, t)
psi = sp.Function("psi")(x, y, z)
lap = lambda f: sum(sp.diff(f, xi, 2) for xi in X)
grad = lambda f: [sp.diff(f, xi) for xi in X]
div = lambda v: sum(sp.diff(vi, xi) for vi, xi in zip(v, X))
dot = lambda a, b: sum(ai * bi for ai, bi in zip(a, b))


def check_s1():
    # KP Eq. 33 is a valid evolution: flat tanh profile is stationary when u = u_eq
    s = sp.symbols("s", real=True)
    pk = sp.tanh(s / (sp.sqrt(2) * W))
    res = W**2 * sp.diff(pk, s, 2) + (pk - pk**3)
    print("S1: W^2 phi'' + phi - phi^3 for tanh(s/(sqrt2 W)) =", sp.simplify(res.rewrite(sp.exp)))
    q = ureg
    lhs = (1 * q.s) * (1 / q.s)
    rhs1 = (1 * q.m) ** 2 * (1 / q.m**2)
    print("S1: units tau dphi/dt:", lhs.to_base_units().units, "; W^2 lap phi:", rhs1.to_base_units().units,
          "; lambda(u-u_eq): dimensionless")


def kp_rhs(pk, du):
    return W**2 * lap(pk) + (pk - pk**3) + lam * du * (1 - pk**2) ** 2


def check_s2():
    du = sp.symbols("du")
    pk = 2 * phi - 1
    lhs = tau * sp.diff(pk, t) - kp_rhs(pk, du)          # KP Eq. 33 residual in phi_KP = 2 phi - 1
    new = tau * sp.diff(phi, t) - (W**2 * lap(phi) + 2 * phi * (1 - phi) * (2 * phi - 1)
                                   + 8 * lam * du * phi**2 * (1 - phi) ** 2)
    print("S2: KP33(2phi-1) - 2*[[0,1] form] =", sp.simplify(sp.expand(lhs - 2 * new)))


def check_s3():
    # u (KP Eq. 32) in the gas (phi_KP = -1): rho(phi) = rho_v, rho_eq = rho_vs(T0); u_eq = [rho_vs(T)-rho_vs(T0)]/rho_i
    u = (rho_v_s - rho_vs0) / rho_i
    ueq = (rho_vsT - rho_vs0) / rho_i
    print("S3: (u - u_eq) - (rho_v - rho_vs(T))/rho_i =", sp.simplify(u - ueq - (rho_v_s - rho_vsT) / rho_i))


def check_s4():
    sig = (rho_v_s - rho_vsT) / rho_vsT
    print("S4: (rho_v-rho_vs(T))/rho_i - (rho_vs(T)/rho_i) sigma =", sp.simplify((rho_v_s - rho_vsT) / rho_i - rho_vsT / rho_i * sig))
    # size of the replacement rho_vs(T) -> rho_vs(T0): d ln rho_vs/dT at T0 from the solver law (parameters.json)
    def rvs(TK):
        pvs = math.exp(P["ashrae_K0"] / TK + P["ashrae_K1"] + P["ashrae_K2"] * TK + P["ashrae_K3"] * TK**2
                       + P["ashrae_K4"] * TK**3 + P["ashrae_K5"] * math.log(TK))
        return P["rho_a"] * P["b_vs"] * pvs / (P["p_atm"] - pvs)
    T0 = P["T0"]
    print("S4: rho_vs(T0) from ASHRAE law =", rvs(T0), "; parameters.json rho_vs =", P["rho_vs"])
    print("S4: d ln rho_vs/dT at T0 = %.4f per K" % ((math.log(rvs(T0 + 0.5)) - math.log(rvs(T0 - 0.5)))))


def check_s5():
    # KP Eq. 24 with the drive (rho_vs0/rho_i) sigma in place of u - u_eq; Eq. 37, 39
    sig = sp.symbols("sigma")
    d0p = a1 * W / lam
    bp = a1 * (tau / (W * lam) - a2 * W / D)
    sol = sp.solve(sp.Eq(rho_vs0 / rho_i * sig, d0p * kap + bp * vn), sig)[0]
    target = d0 * kap + beta * vn
    cond = {lam: a1 * W * rho_i / (d0 * rho_vs0)}
    s1 = sp.simplify(sol.subs(cond) - target)
    tau_req = sp.solve(sp.Eq(s1, 0), tau)[0]
    print("S5: sigma with lambda_c = a1 W rho_i/(d0 rho_vs0):", sp.simplify(sol.subs(cond)))
    print("S5: tau required for sigma = d0 kappa + beta v_n:", sp.simplify(tau_req))
    print("S5: at v_n = 0: rho_v = rho_vs(T)(1+sigma) with sigma =", sp.simplify(sol.subs(cond).subs(vn, 0)))


def check_s6():
    a1n = 5 * math.sqrt(2) / 8
    e, ta, al = P["eps"], P["tau_sub"], P["alpha_src"]
    Wn = math.sqrt(2) * e
    # 5-95 % band of phi = (1+tanh(s/(sqrt2 W)))/2
    band = 2 * math.sqrt(2) * Wn * math.atanh(0.9)
    print("S6: band/eps with W = sqrt2 eps: %.4f (parameters.json: about 5.9)" % (band / e))
    lamn = al * ta / 4
    d0p = P["d0"] * P["rho_vs"] / P["rho_i"]
    print("S6: a1 W/lambda_c = %.6e ; d0 rho_vs/rho_i = %.6e ; ratio %.6f" % (a1n * Wn / lamn, d0p, a1n * Wn / lamn / d0p))
    print("S6: 8 lambda_c/tau = %.6e ; 2 alpha_src = %.6e" % (8 * lamn / ta, 2 * al))
    print("S6: eps/(3 tau) = %.6e ; M_sub = %.6e ; 2 eps^2/tau = %.6e = 6 eps M_sub = %.6e"
          % (e / (3 * ta), P["M_sub"], 2 * e**2 / ta, 6 * e * P["M_sub"]))
    hk = math.sqrt(2 * math.pi * P["m_w"] / (P["k_B"] * P["T0"])) / P["alpha_c"]
    b0 = a1n * ta / (Wn * lamn)
    print("S6: Hertz-Knudsen sqrt(2 pi m_w/(k_B T0))/alpha_c = %.6f s/m ; parameters.json beta = %.6f" % (hk, P["beta"]))
    print("S6: a1 tau/(W lambda_c) = %.6f s/m ; beta rho_vs/rho_i = %.4e s/m" % (b0, P["beta"] * P["rho_vs"] / P["rho_i"]))
    # S5 relation: tau = W^2 beta/d0 + a2 * a1 W^3 rho_i/(D_v d0 rho_vs)
    tau_hk = Wn**2 * P["beta"] / P["d0"]
    coef = a1n * Wn**3 * P["rho_i"] / (P["D_v"] * P["d0"] * P["rho_vs"])
    print("S6: S5 relation: W^2 beta/d0 = %.4e s ; a2-coefficient a1 W^3 rho_i/(D_v d0 rho_vs) = %.4e s ; tau_sub = %.4e s"
          % (tau_hk, coef, ta))
    print("S6: a2 that S5 would need to give tau_sub: %.3f" % ((ta - tau_hk) / coef))


def check_s7():
    # divide S2 by tau, substitute W = sqrt2 eps, 8 lambda_c/tau = 2 alpha_src, drive = (rho_vs0/rho_i) sigma
    sig = sp.symbols("sigma")
    s2 = tau * sp.diff(phi, t) - (W**2 * lap(phi) + 2 * phi * (1 - phi) * (2 * phi - 1)
                                  + 8 * lam * (rho_vs0 / rho_i * sig) * phi**2 * (1 - phi) ** 2)
    s7 = sp.diff(phi, t) - (2 * eps**2 / tau * lap(phi) + 2 / tau * phi * (1 - phi) * (2 * phi - 1)
                            + 2 * alpha * rho_vs0 / rho_i * sig * phi**2 * (1 - phi) ** 2)
    d = sp.simplify(s2.subs({W: sp.sqrt(2) * eps, lam: alpha * tau / 4}) / tau - s7)
    print("S7: S2/tau (W=sqrt2 eps, lambda_c=alpha_src tau/4) - S7 =", d)
    u = ureg
    terms = {"dphi/dt": 1 / u.s, "2eps^2/tau lap phi": (u.m**2 / u.s) / u.m**2, "2/tau phi..": 1 / u.s,
             "2 alpha rho_vs/rho_i sigma": (1 / u.s) * (u.kg / u.m**3) / (u.kg / u.m**3)}
    print("S7: units:", {k: str((1 * v).to_base_units().units) for k, v in terms.items()})


def check_s8():
    f = sp.Function("f")(x, y, z, t)
    lhs = psi * div([sp.diff(f, xi) for xi in X])
    rhs = div([psi * sp.diff(f, xi) for xi in X]) - dot(grad(psi), grad(f))
    print("S8: psi lap f - [div(psi grad f) - grad psi . grad f] =", sp.simplify(lhs - rhs))


def check_s9():
    # straight ice-gas interface meeting a flat grain (pore at Y > 0) at the contact line (0,0);
    # ice wedge between the wall direction (-1,0) and the interface direction (-cos th, sin th): angle th through the ice
    Xs, Ys = sp.symbols("X Y", real=True)
    m = sp.Matrix([-sp.sin(th), -sp.cos(th)])           # candidate unit normal into ice
    tdir = sp.Matrix([-sp.cos(th), sp.sin(th)])
    print("S9: m . t =", sp.simplify(m.dot(tdir)), "; |m| =", sp.simplify(m.norm()))
    probe = sp.Matrix([-sp.cos(th / 2), sp.sin(th / 2)])  # bisector of the ice wedge
    print("S9: m . bisector =", sp.simplify(m.dot(probe)), "(= sin(th/2) > 0, so m points into the ice)")
    prof = (1 + sp.tanh((m[0] * Xs + m[1] * Ys) / (sp.sqrt(2) * W))) / 2
    g = sp.Matrix([sp.diff(prof, Xs), sp.diff(prof, Ys)])
    ns = sp.Matrix([0, 1])                               # grad psi/|grad psi|: from grain into pore
    gnorm = sp.sqrt(sp.simplify(g.dot(g)))
    expr = (ns.dot(g) + gnorm * sp.cos(th)).rewrite(sp.exp)
    print("S9: n_s . grad phi + |grad phi| cos th =", sp.simplify(expr))
    # numeric spot check at a few points and angles
    vals = []
    for thv in [0.3, 1.0, 2.0, 2.8]:
        for (Xv, Yv) in [(0.1, 0.2), (-0.5, 0.3), (0.0, 0.0)]:
            vals.append(complex(expr.subs({th: thv, Xs: Xv, Ys: Yv, W: 0.7}).evalf()))
    print("S9: max |residual| at 12 sample points =", max(abs(v) for v in vals))


def check_s10():
    s = sp.symbols("s", real=True)
    prof = (1 + sp.tanh(s / (2 * eps))) / 2
    print("S10: |dphi/ds| - phi(1-phi)/eps =", sp.simplify((sp.diff(prof, s) - prof * (1 - prof) / eps).rewrite(sp.exp)))
    # same profile is the steady state of S7 with sigma = 0 (W = sqrt2 eps)
    res = 2 * eps**2 * sp.diff(prof, s, 2) + 2 * prof * (1 - prof) * (2 * prof - 1)
    print("S10: steady residual of S7 bulk terms for this profile =", sp.simplify(res.rewrite(sp.exp)))


def check_s11():
    gpsi = sp.sqrt(sum(sp.diff(psi, xi) ** 2 for xi in X))
    gphi_mag = phi * (1 - phi) / eps
    ct = sp.symbols("c_theta")
    # boundary term -(2 eps^2/tau) grad psi . grad phi with n_s . grad phi = -|grad phi| cos th
    # boundary term in psi*S7 (left side): +(2 eps^2/tau) grad psi . grad phi, with grad psi . grad phi = |grad psi| n_s . grad phi
    # and n_s . grad phi = -|grad phi| cos th (S9), |grad phi| = phi(1-phi)/eps (S10)
    term = (2 * eps**2 / tau) * gpsi * (-gphi_mag * ct)
    target = -2 * eps / tau * gpsi * ct * phi * (1 - phi)
    print("S11: substituted boundary term - [-(2 eps/tau)|grad psi| cos(th) phi(1-phi)] =", sp.simplify(term - target))
    print("S11: cos(theta) at parameters.json theta = %.1f deg: %.3e" % (P["theta"], math.cos(math.radians(P["theta"]))))


def residual(phi, psi, ct, sig_expr, rvs0):
    gpsi = sp.sqrt(sum(sp.diff(psi, xi) ** 2 for xi in X))
    F0 = (psi * sp.diff(phi, t) - 2 / tau * psi * phi * (1 - phi) * (2 * phi - 1)
          - 2 * alpha * psi * rvs0 / rho_i * sig_expr * phi**2 * (1 - phi) ** 2
          - 2 * eps / tau * gpsi * ct * phi * (1 - phi))
    F1 = [2 * eps**2 / tau * psi * sp.diff(phi, xi) for xi in X]
    return F0, F1, F0 - div(F1)


def check_s12():
    ct, sig = sp.symbols("c_theta sigma")
    F0, F1, R = residual(phi, psi, ct, sig, rho_vs0)
    # equals psi * (S7 residual) - wetting term - boundary replacement, i.e. S8 + S11
    s7 = sp.diff(phi, t) - (2 * eps**2 / tau * lap(phi) + 2 / tau * phi * (1 - phi) * (2 * phi - 1)
                            + 2 * alpha * rho_vs0 / rho_i * sig * phi**2 * (1 - phi) ** 2)
    gpsi = sp.sqrt(sum(sp.diff(psi, xi) ** 2 for xi in X))
    # psi*S7 = R + (2eps^2/tau) grad psi.grad phi + wetting, where wetting = (2eps/tau)|grad psi| cos th phi(1-phi);
    # the BC (S9-S11) replaces (2eps^2/tau) grad psi.grad phi by -wetting, so psi*S7 -> R
    wet = 2 * eps / tau * gpsi * ct * phi * (1 - phi)
    diff = sp.simplify(sp.expand(psi * s7 - (R + 2 * eps**2 / tau * dot(grad(psi), grad(phi)) + wet)))
    print("S12: psi*S7 - [R + (2eps^2/tau) grad psi.grad phi + wetting] =", diff)
    u = ureg
    q = {
        "psi dphi/dt": 1 / u.s,
        "(2/tau) psi phi(1-phi)(2phi-1)": 1 / u.s,
        "2 alpha_src psi rho_vs/rho_i sigma phi^2(1-phi)^2": (P["alpha_src"] / u.s) * (u.kg / u.m**3) / (u.kg / u.m**3),
        "(2 eps/tau)|grad psi| cos(theta) phi(1-phi)": (u.m / u.s) * (1 / u.m) * u.Quantity(math.cos(math.radians(90)), "dimensionless"),
        "div F1": (u.m**2 / u.s) / u.m**2,
    }
    print("S12: units:", {k: str((1 * v).to_base_units().units) for k, v in q.items()})
    print("S12: F1 units:", str(((1 * u.m) ** 2 / u.s / u.m).to_base_units().units))


def check_s13():
    # phase-change rate: S014 ice storage and S015 latent term both carry rho_i psi d_t phi
    Ls, rv = sp.symbols("L_sub rho_v_")
    w = psi * (rho_i * phi + (1 - phi) * rv)
    ice_rate = sp.diff(psi * rho_i * phi, t)
    print("S13: d_t(psi rho_i phi) - rho_i psi d_t phi =", sp.simplify(ice_rate - rho_i * psi * sp.diff(phi, t)))
    E_lat = -rho_i * Ls * psi * phi
    print("S13: d_t(-rho_i L psi phi) + L rho_i psi d_t phi =", sp.simplify(sp.diff(E_lat, t) + Ls * rho_i * psi * sp.diff(phi, t)))
    print("S13: S014 water time term contains rho_i psi d_t phi:",
          sp.simplify(sp.expand(sp.diff(w, t)) - sp.expand(rho_i * psi * sp.diff(phi, t) + sp.diff(psi * (1 - phi) * rv, t))) == 0)


def check_s14():
    ct, sig = sp.symbols("c_theta sigma")
    one = sp.Integer(1)
    F0, F1, R = residual(phi, one, ct, sig, rho_vs0)
    s7 = sp.diff(phi, t) - (2 * eps**2 / tau * lap(phi) + 2 / tau * phi * (1 - phi) * (2 * phi - 1)
                            + 2 * alpha * rho_vs0 / rho_i * sig * phi**2 * (1 - phi) ** 2)
    print("S14: R(psi=1) - S7 =", sp.simplify(R - s7))
    # MF Eq. 1 two-phase-type drive (rho_v - rho_vs(T))/rho_i vs ours (rho_vs0/rho_i) sigma
    sigT = (rho_v_s - rho_vsT) / rho_vsT
    print("S14: our drive / [(rho_v - rho_vs(T))/rho_i] =", sp.simplify((rho_vs0 / rho_i * sigT) / ((rho_v_s - rho_vsT) / rho_i)))
    # KP Eq. 33 transformed (S2) with W, lambda_c from S6 and u - u_eq from S3 vs R(psi=1)
    kp = sp.diff(phi, t) - (2 * eps**2 / tau * lap(phi) + 2 / tau * phi * (1 - phi) * (2 * phi - 1)
                            + 8 * (alpha * tau / 4) / tau * ((rho_v_s - rho_vsT) / rho_i) * phi**2 * (1 - phi) ** 2)
    Rr = R.subs(sig, sigT)
    print("S14: R(psi=1) - KP33[0,1] =", sp.factor(sp.simplify(Rr - kp)))


if __name__ == "__main__":
    for f in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
              check_s10, check_s11, check_s12, check_s13, check_s14]:
        f()
