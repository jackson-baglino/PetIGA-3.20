"""Checks for S223: stationary gas wedge / wall film and the smoothed-boundary band repair.
Run: python scratch/check.py  (each check_* prints its result)."""
import sys
import numpy as np
import sympy as sp
sys.path.insert(0, "scratch")

# ---------------------------------------------------------------- S1
def check_s1():
    """phi equation of S202 in 1D (normal n) is -dE/dphi of the band energy."""
    n = sp.symbols("n", real=True)
    W, c = sp.symbols("W c_w", positive=True)
    ph = sp.Function("phi")(n)
    S = sp.Function("S_g")(n)
    a = sp.Function("a")(n)          # normal stiffness / W^2
    lam, U = sp.symbols("lambda_c U_s")
    rho = sp.diff(S, n)
    f = ph**2*(1-ph)**2
    g = 30*(ph**3/3 - ph**4/2 + ph**5/5)
    H = ph**2/2 - ph**3/3
    e = sp.Rational(1, 2)*W**2*a*sp.diff(ph, n)**2 + S*f - S*lam*U*g - sp.sqrt(2)*W*c*rho*H
    EL = sp.diff(e, ph) - sp.diff(sp.diff(e, sp.diff(ph, n)), n)
    fdw = 2*ph*(1-ph)*(1-2*ph); gtl = 30*ph**2*(1-ph)**2
    Fwet = sp.sqrt(2)*W*c*ph*(1-ph)*rho
    R = S*fdw - S*lam*gtl*U - Fwet - sp.diff(W**2*a*sp.diff(ph, n), n)
    print("EL(E) - R_phi(steady) =", sp.simplify(sp.expand(EL - R)))
    # K normal component in 1D: W^2 (1-S_g)[(1-eps_d) P'^2/N_g + eps_d]
    Pp, da, ed = sp.symbols("Pp delta_a epsilon_d", positive=True)
    Ng = Pp**2 + da**2/W**2
    knn = (1-ed)*Pp**2/Ng + ed
    print("normal K factor - 1 =", sp.simplify(knn - 1), "; at Pp*W = 1, da = 1e-5:",
          float((knn - 1).subs({Pp: 1/W}).subs({da: 1e-5, ed: 2.5e-4})))

# ---------------------------------------------------------------- S2
def check_s2():
    """steady closed isothermal: int grad(rho).M grad(rho) = 0 => grad rho = 0 (1D, M>0)."""
    x = sp.symbols("x")
    r = sp.Function("rho")(x); M = sp.Function("M")(x)
    J = -M*sp.diff(r, x)
    # pointwise product rule behind the integration by parts: rho J' = (rho J)' - rho' J
    print("rho*J' - [(rho J)' - rho' J] =", sp.simplify(r*sp.diff(J, x) - (sp.diff(r*J, x) - sp.diff(r, x)*J)),
          "; -rho' J =", sp.simplify(-sp.diff(r, x)*J))
    # numeric: steady closed solution of (M rho')' = 0 with M > 0 is constant
    xs = np.linspace(0, 1, 401); Mx = 1e-5 + np.exp(-((xs-0.5)/0.1)**2)
    n = len(xs); h = xs[1]-xs[0]; Mh = 0.5*(Mx[1:]+Mx[:-1])
    A = np.zeros((n, n))
    for i in range(n-1):
        A[i, i] += Mh[i]/h; A[i+1, i+1] += Mh[i]/h; A[i, i+1] -= Mh[i]/h; A[i+1, i] -= Mh[i]/h
    w, v = np.linalg.eigh(A)
    print("closed 1D conductance operator: null space dim =", int(np.sum(np.abs(w) < 1e-10*w.max())),
          ", null vector spread (max-min)/mean =", float(np.ptp(v[:, 0])/abs(v[:, 0].mean())))
    print("closed boundary (J=0 at 0, L): 0 = int M rho'^2 dx; M >= delta_a S_g + eps_c (1 - S_g) > 0 (S221 S11) => rho' = 0")

# ---------------------------------------------------------------- S4
def check_s4():
    """sharp wall: Cahn condition W phi'(0) = -cos(th) sqrt(2 f) vs bulk W phi' = +-sqrt(2 f)."""
    ph, th = sp.symbols("phi theta")
    sq = sp.sqrt(2)*ph*(1-ph)
    bc = -sp.cos(th)*sq
    sols = [sp.solve(sp.Eq(bc, s*sq), th) for s in (1, -1)]
    print("H'(phi)*sqrt(2) - sqrt(2 f):", sp.simplify(sp.sqrt(2)*sp.diff(ph**2/2 - ph**3/3, ph) - sq))
    print("interior surface states need theta in", sols, "(i.e. cos theta = -1 or +1)")

# ---------------------------------------------------------------- S5
def check_s5():
    from explore2 import Vcurve
    es = np.arange(0.2, 6.01, 0.2)
    rows = []
    for th in [90, 120, 140, 150, 160]:
        v = Vcurve(np.radians(th), "S202", es)
        vinf = np.sqrt(2)/6*(1+np.cos(np.radians(th)))
        rows.append("%d: barrier %.2e at e=%.1fW, min dV/de %+.1e" % (th, v.max()-vinf, es[np.argmax(v)], (np.diff(v)/0.2).min()))
    print("S202 continuous V(e)-V(inf) [units W gamma_iv/sigma]:", "; ".join(rows))
    rows = []
    for b in [1.0, 1/1.24, 0.5, 0.25, 0.1]:
        v = Vcurve(np.radians(160), "S202", es, b=b)
        vinf = np.sqrt(2)/6*(1+np.cos(np.radians(160)))
        rows.append("h/W=%.3f: %.2e" % (b, max(v.max()-vinf, 0)))
    print("S202 barrier at 160 deg vs band scale:", "; ".join(rows))

# ---------------------------------------------------------------- S6
def check_s6():
    from peierls import setup, E_of_x0
    S = setup(40)
    x0s = 20 + np.linspace(0, 1, 21)
    Es = np.array([E_of_x0(x, 1.0, S) for x in x0s])
    sig = np.sqrt(2)/6
    Fp = np.abs(np.gradient(Es, x0s)).max()/sig
    print("p=2, W=h: Peierls amplitude/sigma = %.2e ; max pinning force W/sigma = %.2e ; pinned only if W*kappa < %.1e, i.e. radius > %.0f W = %.0f um"
          % ((Es.max()-Es.min())/sig, Fp, Fp, 1/Fp, 1/Fp*0.15))
    th = sp.symbols("theta")
    print("F_wet factor cos(theta) at 90 deg:", sp.cos(sp.pi/2))

# ---------------------------------------------------------------- S7
def check_s7():
    """tanh-path energy V(e) = int [a + w_f + 2 cos(th) S_g] f0(n-e) dn; numeric check vs direct."""
    from explore2 import Sg, dSg
    n = np.linspace(-20, 30, 200001); dn = n[1]-n[0]
    S = Sg(n); rho = dSg(n)
    out = []
    for name, a, wf in [("S202", np.ones_like(S), S), ("SBM", S, S), ("w_f=1", np.ones_like(S), (S > 0)*1.0)]:
        for th in [60, 130, 160]:
            c = np.sqrt(2)*np.cos(np.radians(th))
            Vd = []; Vf = []
            for e in [0.5, 1.5, 3.0]:
                ph = 0.5*(1+np.tanh((n-e)/np.sqrt(2)))
                f = ph**2*(1-ph)**2; H = ph**2/2-ph**3/3
                dph = np.gradient(ph, dn)
                E = np.sum(0.5*a*dph**2 + wf*f - c*rho*H)*dn
                Vd.append(E + c/6)
                Vf.append(np.sum((a + wf + 2*np.cos(np.radians(th))*S)*f)*dn)
            out.append("%s %d: direct %s formula %s" % (name, th, np.round(Vd, 5), np.round(Vf, 5)))
    print("\n".join(out))
    ct = sp.symbols("c_t"); Sp = sp.symbols("Sp", positive=True)
    for name, wprime in [("S202", Sp*(1+2*ct)), ("SBM", 2*Sp*(1+ct)), ("w_f=1", 2*ct*Sp)]:
        print(name, "w' =", wprime, "; sign at cos=-0.94:", sp.sign(wprime.subs({ct: -0.94, Sp: 1})),
              "; at cos=+0.94:", sp.sign(wprime.subs({ct: 0.94, Sp: 1})))

# ---------------------------------------------------------------- S9
def check_s9():
    """pure SBM band ODE in r = phi'/sqrt(2f)."""
    n = sp.symbols("n"); th = sp.symbols("theta")
    ph = sp.Function("phi")(n); r = sp.Function("r")(n); S = sp.Function("S_g")(n)
    f = ph**2*(1-ph)**2; sq = sp.sqrt(2)*ph*(1-ph)
    dph = r*sq
    d2ph = sp.diff(dph, n).subs(sp.Derivative(ph, n), dph)
    # EL of pure SBM band: (S phi')' - S f' + sqrt2 cos(th) S' phi(1-phi) = 0
    EL = sp.diff(S, n)*dph + S*d2ph - S*sp.diff(f, ph) + sp.sqrt(2)*sp.cos(th)*sp.diff(S, n)*ph*(1-ph)
    rp = sp.solve(sp.Eq(EL, 0), sp.Derivative(r, n))[0]
    target = (1-r**2)*sp.sqrt(2)*(1-2*ph) - sp.diff(S, n)/S*(r + sp.cos(th))
    print("r' - [(1-r^2) sqrt2 (1-2 phi) - (S'/S)(r + cos th)] =", sp.simplify(rp - target))
    print("r' at r = 1:", sp.simplify(target.subs(r, 1)), "; at r = -1:", sp.simplify(target.subs(r, -1)))

# ---------------------------------------------------------------- S10
def check_s10():
    from shoot import shoot
    for th in [20, 90, 140, 160]:
        t = np.radians(th)
        res = np.array([shoot(t, p0) for p0 in np.linspace(0.01, 0.99, 41)])
        print("theta %d: r(2h) in [%.4f, %.4f] (stationary film needs +1, ice film -1); r at sliver end in [%.4f, %.4f], -cos = %.4f"
              % (th, np.nanmin(res[:, 0]), np.nanmax(res[:, 0]), res[:, 1].min(), res[:, 1].max(), -np.cos(t)))

# ---------------------------------------------------------------- S11
def check_s11():
    ph = sp.symbols("phi")
    f = ph**2*(1-ph)**2; H = ph**2/2-ph**3/3
    print("H(1) =", H.subs(ph, 1), "; sqrt2 H(1) = sigma/W:", sp.sqrt(2)*H.subs(ph, 1))
    print("(1/2 p^2 + f) - sqrt(2f)|p| = (|p| - sqrt(2f))^2/2 >= 0:",
          sp.simplify(sp.Rational(1, 2)*sp.Symbol("p")**2 + f - sp.sqrt(2)*ph*(1-ph)*sp.Symbol("p")
                      - (sp.Symbol("p") - sp.sqrt(2)*ph*(1-ph))**2/2))
    # numeric: random profiles with phi(inf)=1 never go below E_wet (SBM band energy)
    from explore2 import weights, Efun, x, N
    rng = np.random.default_rng(1)
    worst = np.inf
    for th in [20, 90, 160]:
        a, wf, rho = weights("SBM")
        E = Efun(np.radians(th), a, wf, rho)
        Ew = -np.sqrt(2)*np.cos(np.radians(th))/6
        for k in range(300):
            e0 = rng.uniform(-1, 6); w0 = rng.uniform(0.3, 3)
            amp = rng.uniform(-0.3, 0.3, 3); kk = rng.uniform(0.3, 2.0, 3)
            p = 0.5*(1+np.tanh((x-e0)/w0)) + np.exp(-x/3)*sum(amp[i]*np.sin(kk[i]*x) for i in range(3))
            p = np.clip(p, 0, 1); p[-1] = 1.0
            worst = min(worst, E(p)[0] - Ew)
    print("min over 900 random states of E - E_wet (SBM band): %.3e (>= 0)" % worst)

# ---------------------------------------------------------------- S12, S13
def check_s12():
    from discrete2 import decay, DES
    out = []
    for th in [20, 60, 90, 120, 140, 150, 160]:
        t = np.radians(th)
        out.append("%d: ice %.4f gas %.4f" % (th, decay(t, DES["SBM"], "ice"), decay(t, DES["SBM"], "gas")))
    print("SBM band, p=2, h=W: mu_min*tau_phi ->", "; ".join(out))

def check_s13():
    from explore2 import Vcurve
    es = np.arange(0.2, 6.01, 0.2)
    out = []
    for th in [20, 60, 90, 120, 140, 150, 160]:
        v = Vcurve(np.radians(th), "SBM", es)
        out.append("%d: min dV/de %+.1e" % (th, (np.diff(v)/0.2).min()))
    print("SBM continuous:", "; ".join(out))
    from discrete2 import Vdisc, DES
    es = np.arange(0.0, 6.01, 0.25)
    out = []
    for name in ["S202", "SBM"]:
        for th in [140, 150, 160]:
            v = np.array([Vdisc(np.radians(th), DES[name], e) for e in es])
            out.append("%s %d: max V - V(6W) = %.2e" % (name, th, v.max()-v[-1]))
    print("discrete p=2 h=W:", "; ".join(out), "; Peierls amplitude 1.93e-4*sigma = %.2e" % (1.93e-4*np.sqrt(2)/6))
    v = Vcurve(np.radians(120), "wf1", np.arange(0.2, 6.01, 0.2))
    print("rejected third-phase design w_f = 1 (continuous, 120 deg): barrier %.2e" % (v.max() - np.sqrt(2)/6*(1+np.cos(np.radians(120)))))

# ---------------------------------------------------------------- S14
def check_s14():
    ph, S, W, c, Pp, lam, U, chi = sp.symbols("phi S_g W c_t Pp lambda_c U_s chi_b")
    loc = S*2*ph*(1-ph)*(1-2*ph) - S*lam*30*ph**2*(1-ph)**2*U - sp.sqrt(2)*W*c*ph*(1-ph)*Pp
    print("local terms at phi=0:", loc.subs(ph, 0), " at phi=1:", loc.subs(ph, 1),
          "; K and S_g W^2 grad phi vanish for grad phi = 0 (linear in grad phi)")

# ---------------------------------------------------------------- S15
def check_s15():
    dw, ed = 1e-6, 2.5e-4
    Sgs = np.concatenate([np.linspace(0, 2e-6, 20001), np.linspace(0, 1, 100001)])
    chi = np.minimum(1, Sgs/dw)
    lam_new = Sgs + ed*(1-chi)           # smallest eigenvalue / W^2 of S_g I + K-hat
    lam_old = Sgs + ed*(1-Sgs)
    print("min eigen/W^2: new %.3e (at S_g = %.1e), S202 %.3e" % (lam_new.min(), Sgs[np.argmin(lam_new)], lam_old.min()))
    ph = sp.symbols("phi")
    fdw = 2*ph*(1-ph)*(1-2*ph)
    print("f'(phi) sign below 0:", sp.sign(fdw.subs(ph, -0.1)), " above 1:", sp.sign(fdw.subs(ph, 1.1)),
          "(restoring); F_wet ~ phi(1-phi) and g' >= 0 as in S200 S12")

# ---------------------------------------------------------------- S16
def check_s16():
    names = ["rho_i*q_c_t", "A_v*rho_v_t", "Jw_x", "Jc_x", "k_v", "C_v"]
    import json
    m = json.load(open("inputs/S202_model.json"))
    fn = {f["name"]: f["expr"] for f in m["functions"]}
    deps = {k: ("chi_b" in fn.get(k, "") or "Kphi" in fn.get(k, "")) for k in ["dm_dt", "de_dt", "Jw_x", "Jc_x", "J_x", "A_v", "k_v", "C_v"]}
    print("water/energy functions depending on K or chi_b:", deps)
    x, L = sp.symbols("x L"); Jf = sp.Function("J_w")
    print("int_0^L dJ_w/dx dx =", sp.integrate(sp.diff(Jf(x), x), (x, 0, L)), "(boundary terms only)")

# ---------------------------------------------------------------- S17
def check_s17():
    eps, rmax, Lc = 1e-5, 1e-3, 1e-4
    W_hi = min(np.sqrt(0.04)*2.5e-6, 0.05*2.5e-5/(2*3.352*(1-0.02/2.29)), 0.05*2.5e-5/(2*3.36120802),
               6*0.5*0.109*2.9915e-26/(np.sqrt(2)*919*1.380649e-23*273.15*0.008))
    b = (1-eps)/2
    Ig = np.arctan(np.sqrt(b/eps))/np.sqrt(eps*b); Ip = np.arctanh(np.sqrt(b))/np.sqrt(b)
    for h in [1.5e-7, W_hi, 1e-6]:
        n = int(np.floor(5e-6/h + 1e-9)); lg = n*h
        bound = rmax*(lg-2*h)/Lc
        rb = Lc/(Lc - lg - 2*h + (lg-2*h)/eps + 2*h*(Ig+Ip))
        print("h = %.3e m: n = %d, l_g = %.3e m, eps_c bound %.3e (eps_c - bound = %.2e), r_b = %.3e" % (h, n, lg, bound, eps-bound, rb))
    print("W upper bound (S202 resolution) = %.4e m" % W_hi)

# ---------------------------------------------------------------- S18
def check_s18():
    n = sp.symbols("n"); W, th = sp.symbols("W theta", positive=True)
    S = sp.Piecewise((0, n < 0), (n**2/2, n < 1), (1-(2-n)**2/2, n < 2), (1, True))
    rho = sp.diff(S, n)
    Hw = sp.Rational(1, 6)
    gam_wet = -sp.sqrt(2)*W*sp.cos(th)*Hw*sp.integrate(rho, (n, 0, 2))
    sigma = sp.sqrt(2)*W/6
    print("gamma_ri - gamma_rv =", sp.simplify(gam_wet), "; + sigma cos(theta) =", sp.simplify(gam_wet + sigma*sp.cos(th)))

# ---------------------------------------------------------------- S19
def check_s19():
    S, dw = sp.symbols("S_g delta_w", positive=True)
    chi1 = 1  # S_g = 1 >= delta_w
    print("K prefactor at S_g = 1: new", 1-chi1, " S202", 1-1, "; in core S_g = 0: new", 1-0, " S202", 1-0)
    print("difference of prefactors (1-chi_b)-(1-S_g) = S_g - chi_b: nonzero only for 0 < S_g < 1")

# ---------------------------------------------------------------- units
def check_units():
    import pint
    u = pint.UnitRegistry()
    W = 1.5e-7*u.m; gP = 1/(1.5e-7*u.m); gphi = 1/(1.5e-7*u.m)
    tau = 100*u.s; phit = 1/u.s
    terms = {"w_b tau phi_t": (1*tau*phit), "S_g f'": 1*u.dimensionless, "F_wet": (W*gP), "chi_b": 1*u.dimensionless,
             "div(S_g W^2 grad phi)": (W**2*gphi/u.m), "div K": (W**2*gphi/u.m),
             "K_x": W**2*gphi, "g_w": gP*1}
    for k, v in terms.items():
        print("%-24s %s" % (k, v.to_base_units().units))

class _Tee:
    def __init__(self, *s): self.s = s
    def write(self, t):
        for x in self.s: x.write(t); x.flush()
    def flush(self):
        for x in self.s: x.flush()

if __name__ == "__main__":
    sys.stdout = _Tee(sys.__stdout__, open("scratch/check_out.txt", "w"))
    which = [a for a in sys.argv[1:]] or [k for k in dir() if k.startswith("check_")]
    for k in sorted(which):
        print("==", k); globals()[k]()
