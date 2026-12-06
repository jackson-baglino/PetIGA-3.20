"""Checks for S047: gas-gap closure, gas foot, ice in grains, conservation and bounds with wetting.
Every function is self-contained and fast (sample points, small identities, fixed-grid quadrature)."""
import json
import numpy as np
import sympy as sp

THETAS = [20.0, 90.0, 160.0]
SQ2 = np.sqrt(2.0)


def Phi(s):
    # S039/S046 1D profile, 1 in ice (s -> -inf), 0 in gas
    return 0.5 * (1.0 - np.tanh(s / SQ2))


def psi_flat(y, xi):
    # S043 S1 Helmholtz profile of a flat wall (y > 0 pore)
    return np.where(y < 0, 0.5 * np.exp(np.minimum(y, 0) / xi), 1.0 - 0.5 * np.exp(-np.maximum(y, 0) / xi))


def dpsi_flat(y, xi):
    return 0.5 * np.exp(-np.abs(y) / xi) / xi


def trap(f, x):
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))


# ---------------------------------------------------------------- S1
def check_s1():
    """Wetted residual at U=0, G_lim=0 is the weighted gradient flow of the S046 functional (1D, psi' > 0)."""
    y = sp.Symbol('y', real=True)
    W, c = sp.symbols('W c', positive=True)
    ph = sp.Function('phi')(y)
    ps = sp.Function('psi')(y)
    p = sp.Symbol('p')
    f = p**2 * (1 - p)**2
    fw = -sp.sqrt(2) * W * c * (p**2 / 2 - p**3 / 3)
    Lag = ps * (W**2 / 2 * sp.diff(ph, y)**2 + f.subs(p, ph)) + sp.diff(ps, y) * fw.subs(p, ph)
    # Euler-Lagrange derivative dL/dphi - d/dy dL/dphi'
    dF = sp.diff(Lag, ph) - sp.diff(sp.diff(Lag, sp.diff(ph, y)), y)
    R_nontime = (-sp.diff(ps * W**2 * sp.diff(ph, y), y) + ps * sp.diff(f, p).subs(p, ph)
                 - sp.sqrt(2) * W * c * ph * (1 - ph) * sp.diff(ps, y))
    diff = sp.expand(dF - R_nontime)
    print("S1: dF/dphi - (R_2^w - w tau phi_t) at U=0 =", diff)
    # wetting term vanishes at phi = 0 and 1
    print("S1: wetting term at phi=0, phi=1:", [sp.simplify((ph * (1 - ph)).subs(ph, v)) for v in (0, 1)])


# ---------------------------------------------------------------- S2
def check_s2():
    """First integral of the stationary 1D wetted equation."""
    y = sp.Symbol('y', real=True)
    W, c = sp.symbols('W c', positive=True)
    ph, q, r, ps, dps = sp.symbols('phi q r psi dpsi')  # q = phi', r = phi'', dps = psi'
    f = ph**2 * (1 - ph)**2
    fp = sp.diff(f, ph)
    # stationary equation: -(psi W^2 phi')' + psi f' - sqrt2 W c phi(1-phi) psi' = 0, solved for r = phi''
    r_sol = (ps * fp - sp.sqrt(2) * W * c * ph * (1 - ph) * dps - dps * W**2 * q) / (ps * W**2)
    # d/dy [psi (W^2 q^2/2 - f)] by the chain rule
    dE1 = dps * (W**2 * q**2 / 2 - f) + ps * (W**2 * q * r - fp * q)
    dE1 = dE1.subs(r, r_sol)
    s2 = 1 - c**2
    rhs = -dps * (sp.Rational(1, 2) * (W * q + c * sp.sqrt(2) * ph * (1 - ph))**2 + s2 * f)
    print("S2: dE1/dy - (-psi'[(Wq + c sqrt(2f))^2/2 + sin^2 f]) =", sp.expand(dE1 - rhs))


# ---------------------------------------------------------------- S3
def check_s3():
    """No stationary gap: for gap profiles the dissipation integral int psi' B dy is > 0, while E1(+-inf)=0."""
    xi = 1.0
    y = np.linspace(-40, 40, 16001)
    out = []
    for th in THETAS:
        c, s = np.cos(np.radians(th)), np.sin(np.radians(th))
        for Wr in (0.2, 1.4):
            for h in (-2.0, 0.0, 2.0):
                ph = Phi((h - y) / Wr)
                dph = np.gradient(ph, y)
                f = ph**2 * (1 - ph)**2
                B = 0.5 * (Wr * dph + c * SQ2 * ph * (1 - ph))**2 + s**2 * f
                I = trap(dpsi_flat(y, xi) * B, y)
                E1ends = [psi_flat(y[i], xi) * (Wr**2 * dph[i]**2 / 2 - f[i]) for i in (0, -1)]
                out.append(I)
        print(f"S3: theta={th:.0f}: min over W/xi in (0.2,1.4), h/xi in (-2,0,2) of int psi' B dy = {min(out[-6:]):.3e} ; "
              f"E1 at the ends ~ {max(abs(e) for e in E1ends):.1e}")


# ---------------------------------------------------------------- S4
def energy_gap(h, Wr, th, xi=1.0):
    y = np.linspace(-40, 40, 16001)
    c = np.cos(np.radians(th))
    ph = Phi((h - y) / Wr)
    dph = np.gradient(ph, y)
    f = ph**2 * (1 - ph)**2
    fw = -SQ2 * Wr * c * (ph**2 / 2 - ph**3 / 3)
    return trap(psi_flat(y, xi) * (Wr**2 / 2 * dph**2 + f) + dpsi_flat(y, xi) * fw, y)


def check_s4():
    """Gap energy: sharp limit sigma[psi(h)(1+cos) - cos]; dE/dh > 0 at all sampled h."""
    xi = 1.0
    for th in THETAS:
        c = np.cos(np.radians(th))
        Wr = 0.05
        sig = SQ2 * Wr / 6
        hs = [-3.0, -1.0, 0.0, 1.0, 3.0]
        rel = [energy_gap(h, Wr, th) / sig - (float(psi_flat(np.array(h), xi)) * (1 + c) - c) for h in hs]
        line = f"S4: theta={th:.0f}: E/sigma - [psi(h)(1+cos)-cos] at W/xi=0.05, h=-3..3: max|.| = {max(abs(r) for r in rel):.1e}"
        hg = np.linspace(-4, 6, 41)
        for Wr2 in (0.2, 1.4):
            E = np.array([energy_gap(h, Wr2, th) for h in hg])
            line += f" ; W/xi={Wr2}: min dE/dh / (sigma(1+cos)) = {np.min(np.diff(E)/np.diff(hg)) / (SQ2*Wr2/6*(1+c)):.3e}"
        print(line)
    print("S4: E(+inf)-E(-inf) per sigma = 1 + cos theta:", [round(1 + np.cos(np.radians(t)), 4) for t in THETAS])


# ---------------------------------------------------------------- S5
def check_s5():
    """Gap-surface velocity from S046 S6 with c=-1 and S043 S10 kinetics; sample numbers at 193 K."""
    kB, mw, rhoi, gam = 1.380649e-23, 2.9915e-26, 919.0, 0.109
    T = 193.15
    d0 = gam * mw / (rhoi * kB * T)
    rhovs = 6e-7          # typical value of S043/S046 symbols (Murphy-Koop law not re-evaluated here)
    Dv, ak, W, xi = 1.2e-5, 0.5539003, 0.7e-6, 0.5e-6
    for th in THETAS:
        c = np.cos(np.radians(th))
        cn = -1.0
        chi_ph_w = (1 / xi) * (cn - c)            # p_bar (c_n - cos theta), p_bar = 1/xi at the wall
        drive = -d0 * chi_ph_w                     # = d0 p_bar (1+cos theta)
        line = f"S5: theta={th:.0f}: chi_ph^w = {chi_ph_w:.4e} 1/m (<0) ; d0 p(1+cos) = {drive:.3e}"
        for ac in (1e-3, 1.0):
            beta = np.sqrt(2 * np.pi * mw / (kB * T)) / ac
            beff = rhoi * beta + ak * (rhoi - rhovs) * W / Dv
            v = rhovs * drive / beff
            tc = xi / v
            line += f" ; alpha_c={ac:g}: v_wall = {v:.2e} m/s, xi/v = {tc:.2e} s"
        print(line)


# ---------------------------------------------------------------- S6
def check_s6():
    """1D gradient-flow relaxation of R_2^w (U=0): grain | gas gap 2 xi | ice, at theta = 20, 90, 160."""
    from scipy.integrate import solve_ivp
    from scipy.sparse import diags
    xi, dl = 1.0, 1e-6
    y = np.linspace(-8, 10, 361)
    dy = y[1] - y[0]
    ps = psi_flat(y, xi)
    dps = dpsi_flat(y, xi)
    w = dl + (1 - dl) * ps
    psh = psi_flat(0.5 * (y[1:] + y[:-1]), xi)
    for Wr in (0.5, 1.4):
        line = f"S6: W/xi={Wr}:"
        for th in THETAS:
            c = np.cos(np.radians(th))

            def rhs(t, ph):
                flux = psh * Wr**2 * np.diff(ph) / dy
                div = np.zeros_like(ph)
                div[1:-1] = (flux[1:] - flux[:-1]) / dy
                div[0] = flux[0] / dy
                div[-1] = -flux[-1] / dy
                fp = 2 * ph * (1 - ph) * (1 - 2 * ph)
                return (div - ps * fp + SQ2 * Wr * c * ph * (1 - ph) * dps) / w

            ph0 = Phi((2.0 - y) / Wr)
            sp_ = diags([1, 1, 1], [-1, 0, 1], shape=(len(y), len(y)))
            sol = solve_ivp(rhs, (0, 4000), ph0, method='BDF', jac_sparsity=sp_, t_eval=[0, 4000], rtol=1e-6, atol=1e-9)
            phe = sol.y[:, -1]
            pore = y >= 0
            g0 = trap((w * (1 - ph0))[pore], y[pore])
            g1 = trap((w * (1 - phe))[pore], y[pore])
            yi = y[np.argmin(np.abs(phe - 0.5))]
            line += f" theta={th:.0f}: pore gas {g0:.3f} -> {g1:.2e} xi, front y/xi {2.0:.1f} -> {yi:.2f} ;"
        print(line)


# ---------------------------------------------------------------- S7
def ell_foot_quad(th, Wr, xi=1.0):
    """2/xi times the gas volume in the grain tail under the ice-covered wall, tilted profile of S046 S5."""
    c, s = np.cos(np.radians(th)), np.sin(np.radians(th))
    x = np.linspace(-80, 0, 4001)
    y = np.linspace(-40, 0, 2001)
    X, Y = np.meshgrid(x, y, indexing='ij')
    gas = 0.5 * np.exp(Y / xi) * (1 - Phi((X * s + Y * c) / Wr))
    V = trap(np.array([trap(gas[i], y) for i in range(len(x))]), x)
    return 2 * V / xi


def ell_foot_formula(th, Wr, xi=1.0):
    c, s = np.cos(np.radians(th)), np.sin(np.radians(th))
    b = SQ2 * abs(c) / Wr
    Y = np.linspace(0, 60, 60001)
    I = trap(np.exp(-Y / xi) * np.log1p(np.exp(-b * Y)), Y)
    return xi * max(0.0, -c / s) + Wr / (SQ2 * xi * s) * I, I


def check_s7():
    for th in THETAS:
        line = f"S7: theta={th:.0f}:"
        for Wr in (0.2, 1.4):
            q = ell_foot_quad(th, Wr)
            fml, I = ell_foot_formula(th, Wr)
            line += f" W/xi={Wr}: ell_foot/xi quad {q:.5f} formula {fml:.5f} ;"
        print(line)
    # gas per unit wall area at distance X under the ice (sharp-ice part), theta = 160
    th = 160.0
    t = abs(np.tan(np.radians(th)))
    print("S7: theta=160, sharp-ice gas per area g(X)/(xi/2) = exp(-X tan/xi) at X/xi = 1, 2.75, 5:",
          [round(float(np.exp(-X * t)), 4) for X in (1, 2.747, 5)])


# ---------------------------------------------------------------- S8
def check_s8():
    for th in THETAS:
        c, s = np.cos(np.radians(th)), np.sin(np.radians(th))
        line = f"S8: theta={th:.0f}: bound = {abs(c)/s:.4f} xi + {np.log(2)/(SQ2*s):.4f} W ;"
        for Wr in (0.05, 0.2, 1.4, 3.0):
            ell, I = ell_foot_formula(th, Wr)
            bnd = abs(c) / s + Wr * np.log(2) / (SQ2 * s)
            asym = (max(0.0, -c / s) + np.pi**2 * Wr**2 / (24 * s * abs(c))) if abs(c) > 1e-9 else float('nan')
            line += f" W/xi={Wr}: ell {ell:.4f}, bound {bnd:.4f}, ell-bound {ell - bnd:.1e}, asym {asym:.4f} ;"
        print(line)


# ---------------------------------------------------------------- S9
def check_s9():
    """Ice per unit wall area inside a grain is <= int_grain w dy <= xi/2 + delta_w b."""
    xi = 1.0
    for dl in (1e-6, 1e-5):
        for b in (10.0, 40.0):
            y = np.linspace(-b, 0, 200001)
            w = dl + (1 - dl) * 0.5 * np.exp(y / xi)
            Iw = trap(w, y)
            print(f"S9: delta_w={dl:g}, b/xi={b:.0f}: int_grain w dy / xi = {Iw:.8f} <= 1/2 + delta_w b/xi = {0.5 + dl*b:.8f}: {Iw <= 0.5 + dl*b + 1e-12}")
    y = np.linspace(-40, 0, 40001)
    yp = -y[::-1]
    print("S9: pore-side deficit int_0^inf (1-psi) dy / xi =", round(trap(1 - psi_flat(yp, xi), yp), 6),
          "= grain-side int psi dy / xi =", round(trap(psi_flat(y, xi), y), 6))
    yf = np.log(2 * np.array([1e-6, 1e-5]))
    print("S9: freezing depth y_f/xi = ln(2 delta_w):", np.round(yf, 2))


# ---------------------------------------------------------------- S10
def check_s10():
    """Wetting enters only R_2; R_3 (water) and R_4 (energy) of S043 contain no cos_theta; divergence form kept."""
    a43 = json.load(open('inputs/S043_answer.json'))
    a46 = json.load(open('inputs/S046_answer.json'))
    loc = {n: sp.Symbol(n) for n in ['x', 'y', 'z', 't']}
    R43 = sp.sympify(a43['result_expr'], locals={**loc, 'W': sp.Symbol('W')})
    R46 = sp.sympify(a46['result_expr'], locals={**loc, 'W': sp.Symbol('W')})
    ct = sp.Symbol('cos_theta')
    print("S10: cos_theta appears in S043 residuals:", [ct in r.free_symbols for r in R43])
    d = sp.expand(R46[0] - R43[2])
    print("S10: S046 R_2^w - S043 R_2 =", d)
    phi = sp.Function('phi')(*[loc[k] for k in 'xyzt'])
    print("S10: difference at phi=0 and phi=1:", [sp.simplify(d.subs(phi, v)) for v in (0, 1)])
    # discrete closed-box mass budget: any phi_t (here from the wetted equation) leaves total mass changing only by boundary flux
    n = 200
    rng = np.random.default_rng(1)
    Fm = rng.normal(size=n + 1)
    Fm[0] = Fm[-1] = 0.0           # closed ends
    dmdt = -(Fm[1:] - Fm[:-1])      # d/dt (w m) per cell times dx
    print("S10: closed-box sum of d/dt(w m) dx =", f"{dmdt.sum():.1e}")


# ---------------------------------------------------------------- S11
def check_s11():
    import pint
    u = pint.UnitRegistry()
    rho_i = 919 * u.kg / u.m**3
    beta = 0.84 * u.s / u.m
    v = 1e-12 * u.m / u.s
    rho_vs = 6e-7 * u.kg / u.m**3
    d0 = 1.3e-9 * u.m
    chi = 1e5 / u.m
    pbar = 2e6 / u.m
    U = 1e-3
    terms = {'rho_i beta w v/psi': rho_i * beta * v, 'rho_vs U': rho_vs * U, 'rho_vs d0 chi': rho_vs * d0 * chi,
             'rho_vs d0 pbar (1+cos)': rho_vs * d0 * pbar}
    print("S11: velocity relation:", {k: str(t.to_base_units().units) for k, t in terms.items()})
    W = 0.7e-6 * u.m
    xi = 0.5e-6 * u.m
    gam = 0.109 * u.J / u.m**2
    print("S11: E_gap terms:", str((gam * 1).units), "; ell_foot terms:", str((xi * 1).units), str((W * 1).units),
          "; ice in grain:", str((xi / 2).units), str((1e-6 * 5e-6 * u.m).units))
    E1 = (W**2 * (1 / xi)**2 / 2)
    print("S11: E1 = psi (W^2 phi'^2/2 - f) dimension:", str(E1.to_base_units().units) or 'dimensionless')


# ---------------------------------------------------------------- RESULT
def check_result():
    names = ['W', 'xi_g', 'delta_w', 'cos_theta', 'sin_theta', 'rho_i', 'U_s', 'chi', 'p_bar', 'v_gap', 'psi_s',
             'E_gap', 'gamma_iv', 'psi_h', 'ell_foot', 'm_ig', 'b_g']
    loc = {n: sp.Symbol(n) for n in names + ['x', 'y', 'z', 't']}
    for fn in ['beta_sub', 'rho_vs', 'd_0', 'psi', 'phi', 'T']:
        loc[fn] = sp.Function(fn)
    expr = open('scratch/result_expr.txt').read().strip()
    R = sp.sympify(expr, locals=loc)
    reserved = {'Lambda', 'lambda', 'beta', 'gamma', 'zeta', 'pi', 'E', 'I', 'N', 'S', 'O', 'Q'}
    syms = {str(s) for r in R for s in r.free_symbols}
    funcs = {type(f).__name__ for r in R for f in r.atoms(sp.Function)}
    print("RESULT: len", len(R), "; symbols", sorted(syms), "; functions", sorted(funcs),
          "; reserved used", sorted((syms | funcs) & reserved))
    # numeric spot check of R_c bound and R_a sign at 160 deg
    c, s = np.cos(np.radians(160)), np.sin(np.radians(160))
    print("RESULT: foot bound at 160 deg, W=0.7, xi=0.5 um:", round(0.5 * abs(c) / s + 0.7 * np.log(2) / (SQ2 * s), 4), "um")


if __name__ == '__main__':
    import sys
    fns = [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10,
           check_s11, check_result]
    sel = sys.argv[1:]
    for fn in fns:
        if not sel or fn.__name__ in sel:
            fn()
