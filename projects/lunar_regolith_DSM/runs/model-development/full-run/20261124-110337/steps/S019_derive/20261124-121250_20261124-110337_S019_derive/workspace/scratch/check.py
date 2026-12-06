import json, math
import numpy as np
import sympy as sp
import pint

P = json.load(open("inputs/parameters.json"))["parameters"]
v = lambda k: P[k]["value"]
ureg = pint.UnitRegistry()

ph, ps, s, Lam, epsS, ct, gpsi = sp.symbols("phi psi s Lambda eps cos_theta gradpsi", real=True)
fp = ph*(1-ph)*(1-2*ph)          # f'(phi)
g = ph**2*(1-ph)**2               # coupling
# reaction (non-storage, non-flux) part of S015, moved to the right side:
# tau phi_t = div(psi eps^2 grad phi) + Nreac
Nreac = -ps*fp + ps*Lam*g + epsS*ct*gpsi*ph*(1-ph)   # Lam = lambda_phi*(rho_v - rho_vs)/rho_i


def check_s1():
    a = sp.simplify(Nreac.subs(ph, 0)); b = sp.simplify(Nreac.subs(ph, 1))
    m0 = sp.cancel(Nreac/ph); m1 = sp.cancel(Nreac/(1-ph))
    print("S1: N(0) =", a, "; N(1) =", b, "; N/phi polynomial:", m0.is_polynomial(ph),
          "; N/(1-phi) polynomial:", m1.is_polynomial(ph))


def check_s2():
    # energy identity for the negative part: with phi = phi_- (<0 region),
    # N*phi_- = m0(phi)*phi_-^2 with m0 bounded on bounded phi -> Gronwall
    m0 = sp.cancel(Nreac/ph)
    print("S2: N*phi - m0*phi^2 =", sp.simplify(Nreac*ph - m0*ph**2),
          "; m0 =", sp.factor(m0))
    # numerical 1D illustration: explicit FD of tau phi_t = d_x(psi eps^2 phi_x) + N
    rng = np.random.default_rng(0)
    eps = v("eps"); n = 400; Lx = 120*eps; dx = Lx/n; x = (np.arange(n)+0.5)*dx
    psi = 1/(1+np.exp((x-0.75*Lx)/eps))           # grain on the right
    phi = 1/(1+np.exp(-(x-0.35*Lx)/eps))           # ice on the right of 0.35 L
    phi[x < 0.2*Lx] = 0.0; phi[(x > 0.5*Lx)] = 1.0  # exact 0 and 1 present
    a1, d0 = v("a1"), v("d0")
    Lam_scale = a1*eps/d0                          # lambda_phi*rho_vs/rho_i
    sig = 5e-4*np.sin(2*np.pi*x/Lx*3) + 2e-4*rng.standard_normal(n)  # supersaturation field
    LamF = Lam_scale*sig
    tau = 1.0; dt = 0.2*dx**2/eps**2*tau
    lo, hi = phi.min(), phi.max()
    for it in range(20000):
        pf = np.concatenate([[phi[0]], phi, [phi[-1]]])
        psf = np.concatenate([[psi[0]], psi, [psi[-1]]])
        pm = 0.5*(psf[1:]+psf[:-1])
        flux = pm*eps**2*(pf[1:]-pf[:-1])/dx
        div = (flux[1:]-flux[:-1])/dx
        N = -psi*phi*(1-phi)*(1-2*phi) + psi*LamF*phi**2*(1-phi)**2
        phi = phi + dt/tau*(div+N)
        lo, hi = min(lo, phi.min()), max(hi, phi.max())
    print(f"S2: 1D explicit run, |Lambda| up to {np.abs(LamF).max():.2f}: min phi over run = {lo:.3e}, max = {hi:.6f}")


def check_s3():
    r = sp.solve(sp.Eq(-(1-2*ph) + Lam*ph*(1-ph), 0), ph)
    a1 = v("a1")
    roots = [complex(ri.subs(Lam, -a1)) for ri in r]
    print("S3: interior roots of -f'+Lambda g (besides 0,1):", r)
    print("S3: with Lambda = -a1 (sigma = -d0/eps):", [f"{z.real:.4f}" for z in roots],
          "; Lambda*rho_i/(lambda rho_vs) check a1 eps/d0 * (-d0/eps) =", -a1)
    # sign of N just below 0 for small Lambda: N ~ -phi*psi > 0 (restoring)
    Nsmall = sp.series((-fp + Lam*g).subs(Lam, -a1), ph, 0, 2).removeO()
    print("S3: N(psi=1, Lambda=-a1) near 0:", Nsmall)


def check_s4():
    psis = np.linspace(0, 1, 11)
    res = []
    for phv in [-0.1, -1e-3, 0, 0.25, 0.5, 0.75, 1, 1 + 1e-3, 1.1]:
        fi = psis*phv; fg = psis*(1-phv)
        ok = np.all((fi >= 0) & (fi <= 1) & (fg >= 0) & (fg <= 1))
        res.append((phv, bool(ok), float(fi.min()), float(fg.min())))
    for r in res:
        print(f"S4: phi = {r[0]:+.3g}: all fractions in [0,1] for psi in [0,1]: {r[1]}  (min f_ice {r[2]:+.3g}, min f_gas {r[3]:+.3g})")
    fi = ps*ph; fg = ps*(1-ph)
    print("S4: f_ice+f_gas-psi =", sp.simplify(fi+fg-ps), "; round trip f_ice/(f_ice+f_gas) =", sp.simplify(fi/(fi+fg)))


def check_s6():
    d = sp.symbols("delta", positive=True)
    pfun = sp.Function("p")
    # C^1 extension with p(0)=0, p'(0)=1: Taylor at -delta
    taylor = sp.Symbol("p0") + sp.Symbol("dp0")*(-d)
    print("S6: p(-delta) = p(0) - p'(0) delta + o(delta) with p(0)=0, p'(0)=1 ->",
          taylor.subs({"p0": 0, "dp0": 1}), "< 0 ; at 1: p(1+delta) = 1 + delta + o(delta) > 1")


def check_s7():
    pc = (sp.sqrt(ph**2) - sp.sqrt((ph-1)**2) + 1)/2
    vals = [(z, float(pc.subs(ph, z))) for z in [-0.3, -1e-3, 0, 0.4, 1, 1.002, 1.5]]
    print("S7: clamp p_c(phi) samples:", vals)
    dpc = sp.diff(pc, ph)
    f = sp.lambdify(ph, dpc, "numpy")
    with np.errstate(all="ignore"):
        print("S7: dp_c/dphi as generated code at phi = 0, 0.5, 1:", [float(f(np.float64(z))) for z in (0.0, 0.5, 1.0)])


def check_s8():
    t = sp.symbols("t"); xx = sp.symbols("x")
    phi = sp.Function("phi")(xx, t); rv = sp.Function("rho_v")(xx, t); T = sp.Function("T")(xx, t)
    psi = sp.Function("psi")(xx); p = sp.Function("p"); Dv = sp.Function("D_v")
    rho_i = sp.Symbol("rho_i")
    W = psi*(rho_i*p(phi) + (1 - p(phi))*rv) + (1 - psi*(1 - p(phi)))*rv
    F1 = psi*(1 - p(phi))*Dv(T)*sp.diff(rv, xx)
    R = sp.diff(W, t) - sp.diff(F1, xx)
    Rexp = psi*rho_i*sp.diff(p(phi), t) + sp.diff(rv, t) - sp.diff(F1, xx)
    print("S8: d_t W_r - expanded =", sp.simplify(R - Rexp))
    pid = sp.Lambda(ph, ph)
    R014 = psi*rho_i*sp.diff(phi, t) + sp.diff(rv, t) - sp.diff(psi*(1-phi)*Dv(T)*sp.diff(rv, xx), xx)
    print("S8: R(p = identity) - R_S014 =", sp.simplify(Rexp.subs(p, pid).doit() - R014))
    # periodic conservation: int d_x F1 = 0 for periodic smooth fields
    X = sp.symbols("X")
    F1n = (1 + sp.sin(X)/2)*(1 - (sp.cos(X)+1)/3)*(2 + sp.cos(2*X))*sp.cos(X)
    print("S8: int_0^{2pi} d_X F1 dX =", sp.simplify(sp.integrate(sp.diff(F1n, X), (X, 0, 2*sp.pi))))
    q = ureg.Quantity
    a = q(919, "kg/m^3")/q(1, "s"); b = q(1e-3, "kg/m^3")/q(1, "s")
    c = (q(1, "") * q(1e-5, "m^2/s") * q(1e-3, "kg/m^3")/q(1e-6, "m"))/q(1e-6, "m")
    print("S8: units", a.to_base_units().units, b.to_base_units().units, c.to_base_units().units)


def check_s9():
    t = sp.symbols("t"); xx = sp.symbols("x")
    phi = sp.Function("phi")(xx, t); T = sp.Function("T")(xx, t)
    psi = sp.Function("psi")(xx); p = sp.Function("p")
    Ci, Ca, Cg, ki, ka, kg, L, rho_i, Tabs, T0 = sp.symbols("C_i C_a C_g k_i k_a k_g L_sub rho_i T_abs0 T0")
    C = psi*p(phi)*Ci + psi*(1-p(phi))*Ca + (1-psi)*Cg
    k = psi*p(phi)*ki + psi*(1-p(phi))*ka + (1-psi)*kg
    H = C*(T + Tabs - T0) - L*rho_i*psi*p(phi)
    Rexp = C*sp.diff(T, t) + psi*(Ci-Ca)*(T+Tabs-T0)*sp.diff(p(phi), t) - L*rho_i*psi*sp.diff(p(phi), t) - sp.diff(k*sp.diff(T, xx), xx)
    print("S9: d_t H - div(k grad T) - expanded =", sp.simplify(sp.diff(H, t) - sp.diff(k*sp.diff(T, xx), xx) - Rexp))
    Cid = C.subs(p, sp.Lambda(ph, ph)).doit()
    R016 = (psi*phi*Ci + psi*(1-phi)*Ca + (1-psi)*Cg)*sp.diff(T, t) + psi*(Ci-Ca)*(T+Tabs-T0)*sp.diff(phi, t) \
        - L*rho_i*psi*sp.diff(phi, t) - sp.diff((psi*phi*ki + psi*(1-phi)*ka + (1-psi)*kg)*sp.diff(T, xx), xx)
    print("S9: R(p = identity) - R_S016 =", sp.simplify(Rexp.subs(p, sp.Lambda(ph, ph)).doit() - R016))
    # latent coupling: R_E + L R_r has no d_t p term
    rv = sp.Function("rho_v")(xx, t); Dv = sp.Function("D_v")
    Rr = psi*rho_i*sp.diff(p(phi), t) + sp.diff(rv, t) - sp.diff(psi*(1-p(phi))*Dv(T)*sp.diff(rv, xx), xx)
    comb = sp.expand(Rexp + L*Rr)
    print("S9: coefficient of L*rho_i*psi*d_t p in R_E + L R_r:",
          sp.simplify(comb.coeff(L*rho_i*psi)) == 0 or "see expression")


def rho_vs_C(TC):
    TK = TC + v("T_abs0")
    K = [v(f"ashrae_K{i}") for i in range(6)]
    pvs = math.exp(K[0]/TK + K[1] + K[2]*TK + K[3]*TK**2 + K[4]*TK**3 + K[5]*math.log(TK))
    return v("rho_a")*v("b_vs")*pvs/(v("p_atm") - pvs), pvs


def check_s11():
    T_lo = v("T0") - v("T_abs0"); T_hi = v("T_abs0") - v("T_abs0")
    r_lo, p_lo = rho_vs_C(T_lo); r_hi, p_hi = rho_vs_C(T_hi)
    print(f"S11: T range [{T_lo:.2f}, {T_hi:.2f}] C; rho_vs(T_lo) = {r_lo:.6e} (parameters.json {v('rho_vs'):.6e}), rho_vs(0 C) = {r_hi:.6e} kg/m^3, p_vs(0 C) = {p_hi:.2f} Pa < p_atm")
    Dv = lambda TC: v("D_v0")*((TC + v("T_abs0"))/v("T_abs0"))**v("D_exp")
    print(f"S11: D_v at range ends = {Dv(T_lo):.6e}, {Dv(T_hi):.6e} m^2/s")
    for phv in (0, 1):
        for psv in (0, 1):
            C = psv*phv*v("C_i") + psv*(1-phv)*v("C_a") + (1-psv)*v("C_g")
            k = psv*phv*v("k_i") + psv*(1-phv)*v("k_a") + (1-psv)*v("k_g")
            print(f"S11: phi={phv}, psi={psv}: C = {C:.4g} J/m^3/K, k = {k:.4g} W/m/K, f_ice = {psv*phv}, f_gas = {psv*(1-phv)}")


if __name__ == "__main__":
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s6, check_s7, check_s8, check_s9, check_s11]:
        fn()
