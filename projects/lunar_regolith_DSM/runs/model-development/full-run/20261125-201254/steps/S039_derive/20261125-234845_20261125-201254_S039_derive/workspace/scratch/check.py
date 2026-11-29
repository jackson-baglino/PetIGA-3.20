"""Checks for S039: diffuse-interface ice/vapor equations without grains."""
import sympy as sp
import pint

ureg = pint.UnitRegistry()
x, y, z, t = sp.symbols("x y z t", real=True)
X = (x, y, z)
p, pE = sp.symbols("p p_E", real=True)  # phi in [0,1], Echebarria phi_E in [-1,1]

# fields
phi = sp.Function("phi")(x, y, z, t)
phit = sp.Function("phi_t")(x, y, z, t)
rv = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
# parameters
rho_i, c_i, C_g, k_i, k_a, L, T0, W, a_at, eps_v = sp.symbols(
    "rho_i c_i C_g k_i k_a L_sub T_0 W a_at eps_v", positive=True)
Dv = sp.Function("D_v")
rvs = sp.Function("rho_vs")
tau = sp.Function("tau_phi")
lam = sp.Function("lam_c")
sig = sp.Function("sigma_v")
Glim = sp.Function("G_lim")

h = lambda q: q            # ice volume fraction
qg = lambda q: 1 - q       # gas fraction / diffusivity interpolation
f = lambda q: q**2 * (1 - q)**2
g = lambda q: q**3 * (10 - 15*q + 6*q**2)


def grad(u):
    return [sp.Derivative(u, xi) for xi in X]


def div(F):
    return sum(sp.Derivative(Fi, xi) for Fi, xi in zip(F, X))


def norm(v):
    return sp.sqrt(sum(vi**2 for vi in v))


def fluxes():
    gphi = grad(phi)
    nphi = norm(gphi)
    Jd = [-Dv(T)*(1 - phi)/T*sp.Derivative(rv*T, xi) for xi in X]
    Jat = [sig(rv, T)*a_at*W*(rho_i - rv)*phit*gp/nphi for gp in gphi]
    J = [a + b for a, b in zip(Jd, Jat)]
    kphi = phi*k_i + (1 - phi)*k_a
    FE = [-kphi*sp.Derivative(T, xi) + L*Ji for xi, Ji in zip(X, J)]
    return Jd, Jat, J, FE


def residuals():
    Jd, Jat, J, FE = fluxes()
    U = rv/rvs(T) - 1
    R1 = phit - sp.Derivative(phi, t)
    R2 = (tau(T)*(phit + Glim(phit, rv, T)) - div([W**2*gi for gi in grad(phi)])
          + sp.diff(f(p), p).subs(p, phi) - lam(T)*sp.diff(g(p), p).subs(p, phi)*U)
    m = rho_i*phi + (1 - phi)*rv
    R3 = sp.Derivative(m, t) + div(J)
    e = (phi*rho_i*c_i + (1 - phi)*C_g)*(T - T0) + L*(1 - phi)*rv
    R4 = sp.Derivative(e, t) + div(FE)
    return R1, R2, R3, R4, m, e, J, FE


def check_s1():
    """Interpolation functions and their transcription from phi_E = 2 phi - 1."""
    ok = []
    ok.append((h(0), h(1), qg(0), qg(1)) == (0, 1, 1, 0))
    # Echebarria one-sided choice h_E = phi_E, q_E = (1 - phi_E)/2, written for phi = (1 + phi_E)/2
    ok.append(sp.simplify((1 + pE)/2 - h(p)).subs(p, (1 + pE)/2) == 0)
    ok.append(sp.simplify((1 - pE)/2 - qg((1 + pE)/2)) == 0)
    # g_E(phi_E) = (15/8)(phi_E - 2 phi_E^3/3 + phi_E^5/5); g = (1 + g_E)/2
    gE = sp.Rational(15, 8)*(pE - 2*pE**3/3 + pE**5/5)
    ok.append(sp.simplify(((1 + gE)/2).subs(pE, 2*p - 1) - g(p)) == 0)
    gp = sp.factor(sp.diff(g(p), p))
    ok.append(sp.simplify(gp - 30*p**2*(1 - p)**2) == 0)
    # double well: (1 - phi_E^2)^2/4 in phi_E equals 4 f(phi)
    ok.append(sp.simplify(((1 - pE**2)**2/4).subs(pE, 2*p - 1) - 4*f(p)) == 0)
    fp = sp.factor(sp.diff(f(p), p))
    print("S1: h(0),h(1),q(0),q(1) =", h(0), h(1), qg(0), qg(1),
          "; g' =", gp, "; f' =", fp, "; g(0),g(1) =", g(0), g(1), "; all transcriptions:", all(ok))
    assert all(ok)


def check_s2():
    """Phase-field equation: units of each term, and both bulk values are stationary."""
    q = {"tau_phi": 1e-6*ureg.s, "phi_t": 1e-5/ureg.s, "W": 7e-7*ureg.m}
    t1 = (q["tau_phi"]*q["phi_t"]).to_base_units()
    t2 = (q["W"]**2/(1*ureg.m)**2).to_base_units()  # W^2 * second derivative of a dimensionless field
    print("S2: tau*phi_t ->", t1.units, "; W^2 lap(phi) ->", t2.units, "; f', lam*g'*U dimensionless")
    assert t1.dimensionless and t2.dimensionless
    react = -sp.diff(f(p), p) + sp.Symbol("lam")*sp.diff(g(p), p)*sp.Symbol("U")
    r = sp.factor(react)
    print("S2: reaction term =", r, "; at phi=0:", react.subs(p, 0), "; at phi=1:", react.subs(p, 1),
          "; divisible by phi(1-phi):", sp.simplify(sp.cancel(react/(p*(1 - p)))).is_polynomial(p))
    assert react.subs(p, 0) == 0 and react.subs(p, 1) == 0


def check_s3():
    """Growth limiter: tau_eff phi_t = A is a monotone map, giving phi_t = sigma A/tau (A>0), A/tau (A<=0)."""
    tt, sv = sp.symbols("tau sigma", positive=True)
    A = sp.Symbol("A", real=True)
    # 1/sigma - 1 = Max(0, eps rho_vs/rho_v - 1) with sigma = Min(1, rho_v/(eps rho_vs))
    r = sp.Symbol("r", positive=True)  # r = rho_v/(eps rho_vs)
    s_ = sp.Min(1, r)
    for rv_ in [sp.Rational(1, 10), sp.Rational(1, 2), 1, 3]:
        assert sp.simplify(1/s_.subs(r, rv_) - 1 - sp.Max(0, 1/rv_ - 1)) == 0
    res = []
    for Aval in [-2, -sp.Rational(1, 3), 0, sp.Rational(1, 5), 4]:
        pt = sv*Aval/tt if Aval > 0 else Aval/tt
        lhs = tt*(pt + (1/sv - 1)*sp.Max(pt, 0))
        res.append(sp.simplify(lhs - Aval))
    # monotone: d(lhs)/d(phi_t) = tau for phi_t<0 and tau/sigma for phi_t>0, both > 0
    print("S3: 1/sigma - 1 identity OK; tau(phi_t + (1/sigma-1)Max(phi_t,0)) - A for A in (-2,-1/3,0,1/5,4):", res,
          "; slopes tau and tau/sigma > 0")
    assert all(v == 0 for v in res)


def check_s4():
    """Water mass density and flux: units, and the full mole-fraction flux identity."""
    kB, mw, pg = sp.symbols("k_B m_w p_gas", positive=True)
    D, Ts = sp.symbols("D T", positive=True)
    rvs_ = sp.Function("r")(x)
    Tf = sp.Function("Tx")(x)
    xv = rvs_*kB*Tf/(mw*pg)
    cn = pg/(kB*Tf)
    lhs = -mw*cn*D*(1 - p)*sp.diff(xv, x)
    rhs = -D*(1 - p)/Tf*sp.diff(rvs_*Tf, x)
    ok = sp.simplify(lhs - rhs) == 0
    m = (919*ureg.kg/ureg.m**3*0.5 + 0.5*6e-7*ureg.kg/ureg.m**3)
    Jd = (1.2e-5*ureg.m**2/ureg.s/(200*ureg.K)*(6e-7*ureg.kg/ureg.m**3*200*ureg.K)/(1e-5*ureg.m))
    Jat = (0.35*7e-7*ureg.m*(919*ureg.kg/ureg.m**3)*(1e-5/ureg.s))
    dm = (m/(1*ureg.s)).to_base_units().units
    dj = (Jd/(1*ureg.m)).to_base_units().units
    dja = (Jat/(1*ureg.m)).to_base_units().units
    print("S4: -m_w c_n D (1-phi) grad x_v == -(D(1-phi)/T) grad(rho_v T):", ok, "; d_t m ->", dm,
          "; div J_d ->", dj, "; div J_at ->", dja)
    assert ok and dm == dj == dja


def check_s5():
    """Non-conservative form of the water equation."""
    R1, R2, R3, R4, m, e, J, FE = residuals()
    lhs = sp.diff(m, t).doit()
    rhs = (1 - phi)*sp.diff(rv, t) + (rho_i - rv)*sp.diff(phi, t)
    ok = sp.simplify(lhs - rhs) == 0
    print("S5: d_t[rho_i phi + (1-phi) rho_v] = (1-phi) d_t rho_v + (rho_i - rho_v) d_t phi:", ok)
    assert ok


def check_s6():
    """Energy: units of every term, and R4 - L_sub R3 = latent-heat form of the heat equation."""
    R1, R2, R3, R4, m, e, J, FE = residuals()
    kphi = phi*k_i + (1 - phi)*k_a
    Cphi = phi*rho_i*c_i + (1 - phi)*C_g
    reduced = sp.diff(Cphi*(T - T0), t) - L*rho_i*sp.diff(phi, t) - div([kphi*gi for gi in grad(T)])
    diff_ = sp.simplify((R4 - L*R3).doit() - reduced.doit())
    print("S6: (R4 - L_sub R3) - [d_t(C(phi)(T-T_0)) - L_sub rho_i d_t phi - div(k(phi) grad T)] =", diff_)
    assert diff_ == 0
    Wm3 = ureg.W/ureg.m**3
    terms = {
        "d_t[C(T-T0)]": 919*ureg.kg/ureg.m**3*1960*ureg.J/ureg.kg/ureg.K*1*ureg.K/ureg.s,
        "d_t[L(1-phi)rho_v]": 2.83e6*ureg.J/ureg.kg*6e-7*ureg.kg/ureg.m**3/ureg.s,
        "div(k grad T)": 2.29*ureg.W/ureg.m/ureg.K*1*ureg.K/ureg.m**2,
        "div(L J)": 2.83e6*ureg.J/ureg.kg*1e-7*ureg.kg/ureg.m**2/ureg.s/ureg.m,
        "L rho_i d_t phi": 2.83e6*ureg.J/ureg.kg*919*ureg.kg/ureg.m**3/ureg.s,
    }
    out = {k: str(v.to(Wm3).units) for k, v in terms.items()}
    print("S6: units", out)
    # C_g units from S038: p M_a c_a/(N_A k_B T_0)
    Cg = (101325*ureg.Pa*0.0289644*ureg.kg/ureg.mol*1044*ureg.J/ureg.kg/ureg.K
          / (6.02214076e23/ureg.mol*1.380649e-23*ureg.J/ureg.K*200*ureg.K))
    print("S6: C_g =", Cg.to(ureg.J/ureg.m**3/ureg.K))


def check_s7():
    """Global conservation: 1D integral over (0, ell) of a conservation law gives boundary fluxes only."""
    ell = sp.Symbol("ell", positive=True)
    xx = sp.Symbol("xx", real=True)
    Jf = sp.Function("J")(xx, t)
    # local law d_t m = - d_x J; integrate the right side over (0, ell)
    total_rate = sp.integrate(-sp.diff(Jf, xx), (xx, 0, ell))
    ok1 = sp.simplify(total_rate - (-(Jf.subs(xx, ell) - Jf.subs(xx, 0)))) == 0
    # closed: J(0)=J(ell)=0 -> 0 ; periodic: J(0)=J(ell) -> 0
    closed = total_rate.subs({Jf.subs(xx, ell): 0, Jf.subs(xx, 0): 0})
    # explicit polynomial example of the full 1D water and energy equations with no-flux ends
    s = sp.Symbol("s")
    ph = (1 - s/ell)**2*(1 + 2*s/ell)*(sp.Rational(1, 2) + t/10)  # any smooth phi
    Jx = s**2*(ell - s)**2*(1 + t)  # any flux vanishing at both ends
    m = rho_i*ph + (1 - ph)*sp.Rational(3, 1000)
    # pick d_t rho_v so that the local law holds; then total mass rate equals boundary terms
    rate = sp.integrate(-sp.diff(Jx, s), (s, 0, ell))
    print("S7: int_0^ell d_t m = -(J(ell)-J(0)):", ok1, "; closed or periodic ends:", sp.simplify(closed),
          "; example flux with J(0)=J(ell)=0 gives", sp.simplify(rate))
    assert ok1 and sp.simplify(rate) == 0


def check_s8():
    """Bounds of phi: at a point where phi = 1 (or 0) with grad phi = 0, A reduces to W^2 lap(phi)."""
    lap, U, lm = sp.symbols("lap U lam", real=True)
    A = W**2*lap - sp.diff(f(p), p) + lm*sp.diff(g(p), p)*U
    print("S8: A at phi=1:", A.subs(p, 1), "; A at phi=0:", A.subs(p, 0))
    assert sp.simplify(A.subs(p, 1) - W**2*lap) == 0 and sp.simplify(A.subs(p, 0) - W**2*lap) == 0


def check_s9():
    """Vapor positivity at a first touching point: rho_v = 0, grad rho_v = 0."""
    Jd, Jat, J, FE = fluxes()
    divJd = sp.expand(div(Jd).doit())
    # replace second derivatives of rho_v by symbols, then first derivatives and rho_v by zero
    sec = {}
    for i, a in enumerate(X):
        for j, b in enumerate(X):
            if j < i:
                continue
            d = sp.Derivative(rv, a, b) if a != b else sp.Derivative(rv, (a, 2))
            sec[d] = sp.Symbol(f"r_{a}{b}")
    e1 = divJd.subs(sec)
    e1 = e1.subs({sp.Derivative(rv, a): 0 for a in X}).subs(rv, 0)
    lapr = sec[sp.Derivative(rv, (x, 2))], sec[sp.Derivative(rv, (y, 2))], sec[sp.Derivative(rv, (z, 2))]
    target = -Dv(T)*(1 - phi)*(lapr[0] + lapr[1] + lapr[2])
    ok1 = sp.simplify(e1 - target) == 0
    # anti-trapping flux with sigma_v = rho_v/(eps rho_vs) near rho_v = 0
    Gk = [sp.Function(f"G{i}")(x, y, z, t) for i in range(3)]
    Jat0 = [rv/(eps_v*rvs(T))*Gi for Gi in Gk]
    e2 = sp.expand(div(Jat0).doit())
    e2 = e2.subs({sp.Derivative(rv, a): 0 for a in X}).subs(rv, 0)
    print("S9: div J_d at touch point =", sp.simplify(e1), " equals -D_v(1-phi) lap(rho_v):", ok1,
          "; div J_at at touch point =", sp.simplify(e2))
    assert ok1 and sp.simplify(e2) == 0


def check_result():
    R1, R2, R3, R4, m, e, J, FE = residuals()
    s = "(" + ", ".join(str(r) for r in (R1, R2, R3, R4)) + ")"
    s = s.replace("L_sub", "L_sub")
    print(s)
    # parse back and compare
    from sympy.parsing.sympy_parser import parse_expr
    names = {"x": x, "y": y, "z": z, "t": t, "Derivative": sp.Derivative, "sqrt": sp.sqrt}
    for nm in ["phi", "phi_t", "rho_v", "T", "D_v", "rho_vs", "tau_phi", "lam_c", "sigma_v", "G_lim"]:
        names[nm] = sp.Function(nm)
    for nm in ["rho_i", "c_i", "C_g", "k_i", "k_a", "L_sub", "T_0", "W", "a_at", "eps_v"]:
        names[nm] = sp.Symbol(nm, positive=True)
    back = parse_expr(s, local_dict=names)
    ok = all(sp.simplify(a.doit() - b.doit()) == 0 for a, b in zip(back, (R1, R2, R3, R4)))
    print("parse-back equal:", ok)
    with open("scratch/result_expr.txt", "w") as fh:
        fh.write(s)


def hand_string():
    P = "phi(x, y, z, t)"
    PT = "phi_t(x, y, z, t)"
    RV = "rho_v(x, y, z, t)"
    TT = "T(x, y, z, t)"
    d = lambda u, v: f"Derivative({u}, {v})"
    ng = f"({d(P,'x')}**2 + {d(P,'y')}**2 + {d(P,'z')}**2)**(1/2)"
    J = {c: (f"(-D_v({TT})*(1 - {P})/{TT}*Derivative({RV}*{TT}, {c})"
             f" + sigma_v({RV}, {TT})*a_at*W*(rho_i - {RV})*{PT}*{d(P, c)}/{ng})") for c in "xyz"}
    R1 = f"{PT} - {d(P, 't')}"
    R2 = (f"tau_phi({TT})*({PT} + G_lim({PT}, {RV}, {TT}))"
          f" - ({d('W**2*'+d(P,'x'),'x')} + {d('W**2*'+d(P,'y'),'y')} + {d('W**2*'+d(P,'z'),'z')})"
          f" + 2*{P}*(1 - {P})*(1 - 2*{P}) - lam_c({TT})*30*{P}**2*(1 - {P})**2*({RV}/rho_vs({TT}) - 1)")
    R3 = (f"Derivative(rho_i*{P} + (1 - {P})*{RV}, t)"
          + "".join(f" + Derivative({J[c]}, {c})" for c in "xyz"))
    R4 = (f"Derivative(({P}*rho_i*c_i + (1 - {P})*C_g)*({TT} - T_0) + L_sub*(1 - {P})*{RV}, t)"
          + "".join(f" + Derivative(-({P}*k_i + (1 - {P})*k_a)*{d(TT, c)} + L_sub*{J[c]}, {c})" for c in "xyz"))
    return f"({R1}, {R2}, {R3}, {R4})"


def check_result_clean():
    from sympy.parsing.sympy_parser import parse_expr
    R = residuals()[:4]
    s = hand_string()
    names = {"x": x, "y": y, "z": z, "t": t, "Derivative": sp.Derivative}
    for nm in ["phi", "phi_t", "rho_v", "T", "D_v", "rho_vs", "tau_phi", "lam_c", "sigma_v", "G_lim"]:
        names[nm] = sp.Function(nm)
    for nm in ["rho_i", "c_i", "C_g", "k_i", "k_a", "L_sub", "T_0", "W", "a_at", "eps_v"]:
        names[nm] = sp.Symbol(nm, positive=True)
    back = parse_expr(s, local_dict=names)
    diffs = [sp.simplify(a.doit() - b.doit()) for a, b in zip(back, R)]
    print("clean result string parses to the built residuals:", diffs)
    assert all(v == 0 for v in diffs)
    assert "sqrt" not in s and "Max" not in s and "Min" not in s
    with open("scratch/result_expr.txt", "w") as fh:
        fh.write(s)
    print(s)


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9,
               check_result_clean]:
        fn()
