"""Checks for S120: grain extension of phi, contract with water equality, bounds of c_v."""
import numpy as np
import sympy as sp
import pint
if not hasattr(np, 'trapz'):
    np.trapz = np.trapezoid

ureg = pint.UnitRegistry()
Q_ = ureg.Quantity

# ---------- numbers (parameters.json, S107 model) ----------
rho_i = 919.0; m_w = 2.9915e-26; k_B = 1.380649e-23; gamma_iv = 0.109
D_wa0 = 2.178e-5; T_wa0 = 273.15; n_wa = 1.81
kp = [-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918]
W = 1.5e-7; xi_g = 1.5e-7; ell_s = 6.124e-7; delta_a = 1e-5; delta_w = 1e-6
a_k = 0.5539003; a_e = a_k - np.pi * delta_a / 4
q = [1.9582, -7.5986, 24.7965, -34.8477]; s_cap = 0.5
T_lo, T_hi = 193.15, 273.15


def P_vs(T):
    return np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))


def rho_vs(T):
    return m_w * P_vs(T) / (k_B * T)


def D_v(T):
    return D_wa0 * (T / T_wa0) ** n_wa


def d_0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def beta(T, al):
    return np.sqrt(2 * np.pi * m_w / (k_B * T)) / al


def tau_S041(T, al):
    return W**2 * (rho_i * beta(T, al) + a_e * (rho_i - rho_vs(T)) * W / D_v(T)) / (rho_vs(T) * d_0(T))


def Qfit(s):
    return 1 + q[0] * s**2 + q[1] * s**4 + q[2] * s**6 + q[3] * s**8


# ---------- S1: units ----------
def check_s1():
    m, s, kg = ureg.m, ureg.s, ureg.kg
    Dv = Q_(1e-5, m**2 / s); rvs = Q_(1e-6, kg / m**3); ri = Q_(919, kg / m**3)
    c_v = Q_(2, ''); tau_phi = Q_(1e3, s); Wq = Q_(1.5e-7, m); xg = Q_(1.5e-7, m); ls = Q_(6e-7, m)
    D_e = Dv * rvs / (c_v * ri)
    tau_e = c_v * ri * xg**2 / (Dv * rvs)
    gpsi = Q_(1e6, 1 / m); gphi = Q_(1e6, 1 / m)
    N_psi = gpsi**2 + (delta_a / ls) ** 2
    G_e = gpsi * gphi / N_psi
    F_ex = tau_phi * D_e * 1.0 * G_e * gpsi
    F_pf = 1.0 * Wq**2 * gphi
    print('S1: D_e', D_e.to_base_units().units, '; tau_e', tau_e.to_base_units().units,
          '; N_psi', N_psi.to_base_units().units, '; G_e', G_e.to_base_units().units,
          '; F_ex', F_ex.to_base_units().units, '; S W^2 grad phi', F_pf.to_base_units().units,
          '; same:', F_ex.dimensionality == F_pf.dimensionality,
          '; xi_g^2/tau_e == D_e:', np.isclose((xg**2 / tau_e).to_base_units().magnitude, D_e.to_base_units().magnitude))


# ---------- S2: tensor PSD, vanishing weights ----------
def check_s2():
    rng = np.random.default_rng(1)
    mins = []
    for _ in range(2000):
        g = rng.normal(size=3) * 10 ** rng.uniform(-8, 7)
        Np = g @ g + (delta_a / ell_s) ** 2
        coef = rng.uniform(0, 1)
        M = coef * np.outer(g, g) / Np
        ev = np.linalg.eigvalsh(M)
        mins.append(ev.min() / max(ev.max(), 1e-300))
    Pm, Ssym, wsym = sp.symbols('P S w', real=True)
    chi = wsym * Ssym * sp.Min(sp.Max(1 - Pm, 0), 1)
    print('S2: min eig/max eig of tau D_e chi n n^T =', f'{min(mins):.1e}', '(>= -1e-15 means PSD)',
          '; chi_e at pore_mask=1:', chi.subs(Pm, 1), '; at S=0:', chi.subs(Ssym, 0),
          '; at pore_mask=0, S=1/2, w=1/2:', chi.subs({Pm: 0, Ssym: sp.Rational(1, 2), wsym: sp.Rational(1, 2)}))


# ---------- S3: 1D normal form of the extension operator ----------
def check_s3():
    s, xi = sp.symbols('s xi', positive=True)
    ph = sp.Function('phi')(s)
    S = sp.exp(s / xi) / 2  # grain side, s < 0 measured toward the pore
    expr = sp.diff(S * S * sp.diff(ph, s), s) / S
    target = S * sp.diff(ph, s, 2) + 2 * S / xi * sp.diff(ph, s)
    print('S3: (1/S) d/ds(S^2 dphi/ds) - [S phi\'\' + (2S/xi) phi\'] =', sp.simplify(expr - target),
          '; constant phi is steady:', sp.simplify(expr.subs(ph, sp.Symbol('c')).doit()) == 0)


# ---------- S4: 1D fill, vapor drop constant k_n ----------
def fill_run(L=25.0, N=1250, Tend=60.0, dt0=1e-4):
    sig = np.linspace(-L, 0.0, N + 1)
    ds = sig[1] - sig[0]
    S = np.exp(sig) / 2
    w = delta_w + (1 - delta_w) * S
    K = w * S  # chi_e with pore_mask = 0 on the grain side
    Kf = 0.5 * (K[1:] + K[:-1])
    phi = np.clip(1 + sig, 0, 1)  # nodal map: 0 at grain nodes, linear over one element of size xi to the wall
    phi[-1] = 1.0
    T = 0.0; dt = dt0; maxdrop = 0.0; phimin, phimax = phi.min(), phi.max()
    hist = []
    n = N + 1
    lo = np.zeros(n); up = np.zeros(n)
    lo[1:] = -Kf / ds**2; up[:-1] = -Kf / ds**2
    while T < Tend:
        di = w / dt - lo - up
        b = w * phi / dt
        a_, d_, c_ = lo.copy(), di.copy(), up.copy()
        a_[-1] = 0; d_[-1] = 1; c_[-1] = 0; b[-1] = 1.0
        # Thomas algorithm
        for i in range(1, n):
            mfac = a_[i] / d_[i - 1]
            d_[i] -= mfac * c_[i - 1]; b[i] -= mfac * b[i - 1]
        new = np.zeros(n); new[-1] = b[-1] / d_[-1]
        for i in range(n - 2, -1, -1):
            new[i] = (b[i] - c_[i] * new[i + 1]) / d_[i]
        rate = w * (new - phi) / dt
        F = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * ds)])
        drop = np.sum(0.5 * (F[1:] / S[1:] + F[:-1] / S[:-1]) * ds)  # c_v * (r(0) - r(-L)) with q = 1
        maxdrop = max(maxdrop, drop)
        phi = new; T += dt; dt = min(dt * 1.2, 0.05)
        phimin, phimax = min(phimin, phi.min()), max(phimax, phi.max())
        hist.append((T, np.trapz(S * (1 - phi), sig)))
    return maxdrop, phimin, phimax, hist


def check_s4():
    kn, pmin, pmax, hist = fill_run()
    kn2, *_ = fill_run(N=2500)
    gas = {t: g for t, g in hist}
    ts = sorted(gas)
    def gas_at(t):
        return gas[min(ts, key=lambda u: abs(u - t))]
    print(f'S4: k_n = max c_v*(r(0)-r_min) = {kn:.4f} (N=1250), {kn2:.4f} (N=2500) ;',
          f'residual gas thickness /xi at T=0: {np.trapz(np.exp(np.linspace(-25,0,1251))/2*(1-np.clip(1+np.linspace(-25,0,1251),0,1)), np.linspace(-25,0,1251)):.3f},',
          f'T=1: {gas_at(1):.3f}, T=10: {gas_at(10):.3f}, T=60: {gas_at(60):.4f} ;',
          f'phi range during fill [{pmin:.3e}, {pmax:.6f}]')


# ---------- S5: bounds on c_v ----------
def check_s5():
    ss = np.linspace(0, s_cap, 2001)
    Qmax = Qfit(ss).max(); Qmin = Qfit(ss).min()
    eps_n, eps_e = 0.25, 0.1
    kn, *_ = fill_run()
    LB = kn / eps_n
    UB = eps_e * a_e * (1 - rho_vs(T_hi) / rho_i) * W**3 / (Qmax * xi_g**2 * d_0(T_lo))
    c_v = 2.0
    rows = []
    for T in (T_lo, 233.15, T_hi):
        for al in (1e-4, 1e-3, 1.0):
            tau_e = c_v * rho_i * xi_g**2 / (D_v(T) * rho_vs(T))
            tphi_min = tau_S041(T, al) / Qmax
            rows.append((T, al, tau_e, tau_e / tphi_min))
    worst = max(r[3] for r in rows)
    print(f'S5: Q on [0,s_cap]: min {Qmin:.4f}, max {Qmax:.5f} ; d_0(T_lo) = {d_0(T_lo):.4e} m ;',
          f'LB = k_n/eps_n = {LB:.3f} ; UB = {UB:.3f} ; c_v = {c_v} inside: {LB <= c_v <= UB} ;',
          'tau_e [s] at (T, alpha_c): ' + ', '.join(f'({r[0]:.0f},{r[1]:g}) {r[2]:.2e}' for r in rows[::3]),
          f'; worst tau_e/tau_phi over grid = {worst:.4f} (<= eps_e = {eps_e})')


# ---------- S6: contract water identity and excess ----------
def check_s6():
    ph, w, rv, ri, da = sp.symbols('phi w rho_v rho_i delta_a', real=True)
    a_g = da + (1 - da) * (1 - ph)  # clamp inactive for phi in [0,1]
    f_ice = w * ph; f_gas = w * a_g
    m_t = w * (ri * ph + a_g * rv)
    print('S6: m_t - (rho_i f_ice + rho_v f_gas) =', sp.simplify(m_t - (ri * f_ice + rv * f_gas)),
          '; f_ice + f_gas - w - delta_a w phi =', sp.simplify(f_ice + f_gas - w - da * w * ph),
          '; max excess over phi,w in [0,1]:', sp.Max(da * w * ph).subs({w: 1, ph: 1}))


# ---------- S7: back maps ----------
def S_m(p, m):
    c = np.minimum(np.maximum(p, 0), 0.5); d = np.maximum(np.minimum(p, 1), 0.5)
    return (2 * c) ** m * (1 - (2 - 2 * d) ** m / 2)


def S_inv(p, m):
    return (2 * np.minimum(p, 0.5)) ** (1 / m) / 2 + 0.5 - (2 - 2 * np.maximum(p, 0.5)) ** (1 / m) / 2


def back(fi, fg, m):
    wb = np.minimum(np.maximum(fi + fg - delta_a * fi, delta_w), 1.0)
    psi = S_inv((wb - delta_w) / (1 - delta_w), m)
    ph = np.minimum(np.maximum(fi / wb, 0), 1)
    return psi, ph


def check_s7():
    m = ell_s / xi_g
    rng = np.random.default_rng(2)
    psi = rng.uniform(0.0, 1.0, 20000); ph = rng.uniform(0, 1, 20000)
    S = S_m(psi, m); w = delta_w + (1 - delta_w) * S
    a_g = delta_a + (1 - delta_a) * (1 - ph)
    fi, fg = w * ph, w * a_g
    pb, phb = back(fi, fg, m)
    ok = S > 1e-9
    e_psi = np.max(np.abs(S_m(pb, m) - S)); e_phi = np.max(np.abs(phb - ph)[ok])
    # harness inputs: ice = share * pore_mask, gas = (1 - share) * pore_mask
    out = []
    for P in (0.0, 1.0):
        for sh in (0.0, 0.5, 1.0):
            out.append((P, sh) + tuple(np.round(back(np.array(sh * P), np.array((1 - sh) * P), m), 6)))
    print(f'S7: model states: max |S_m(psi_b)-S_m(psi)| = {e_psi:.1e}, max |phi_b-phi| (S>1e-9) = {e_phi:.1e} ;',
          'harness (P, share) -> (psi_b, phi_b):', out)


# ---------- S8: integrated wetting balance unchanged ----------
def check_s8():
    s = sp.symbols('s', real=True)
    xi = sp.symbols('xi', positive=True)
    K0 = sp.symbols('K0', positive=True)
    # extension flux coefficient along the normal: K0 * w * S * (1 - P); pore end P = 1, deep end S -> 0
    S_grain = sp.exp(s / xi) / 2
    flux_deep = sp.limit(K0 * S_grain * S_grain * 1, s, -sp.oo)  # times bounded dphi/ds
    flux_pore = (K0 * 1 * 1 * (1 - 1))
    print('S8: extension flux at deep end ->', flux_deep, '; at pore end (pore_mask = 1) =', flux_pore,
          '; so the integral of div F_ex across the layer is 0')


# ---------- result names ----------
def check_result():
    import json, re
    ans = json.load(open('scratch/result.json'))
    expr = ans['result_expr']
    declared = set(ans['names'])
    toks = set(re.findall(r'[A-Za-z_][A-Za-z_0-9]*', expr))
    allowed = declared | {'x', 'y', 'z', 't', 'Derivative', 'Min', 'Max'}
    loc = {n: sp.Function(n) for n in ans['functions']}
    loc.update({n: sp.Symbol(n) for n in declared - set(ans['functions'])})
    loc.update({'x': sp.Symbol('x'), 'y': sp.Symbol('y'), 'z': sp.Symbol('z'), 't': sp.Symbol('t'),
                'Derivative': sp.Derivative, 'Min': sp.Min, 'Max': sp.Max})
    parsed = sp.sympify(expr, locals=loc)
    print('RESULT: entries', len(parsed), '; undeclared', sorted(toks - allowed))


def check_units_all():
    m, s, kg, K = ureg.m, ureg.s, ureg.kg, ureg.K
    tau = Q_(1e3, s); w = 0.5; S = 0.5; Wq = Q_(1.5e-7, m)
    phi_t = Q_(1e-3, 1 / s); G_lim = Q_(0, 1 / s)
    terms_F0 = [w * tau * (phi_t + G_lim), Q_(S * 0.1, ''), Q_(S * 30 * 0.01 * 0.001, ''), Q_(0.01, '')]
    D_e = Q_(1e-5, m**2 / s) * Q_(1e-6, kg / m**3) / (2 * Q_(919, kg / m**3))
    F1 = [S * Wq**2 * Q_(1e6, 1 / m), tau * D_e * 0.25 * 1.0 * Q_(1e6, 1 / m)]
    divF1 = [(f / Q_(1e-7, m)).to_base_units() for f in F1]
    ok = all(t.to_base_units().dimensionless for t in terms_F0) and all(d.dimensionless for d in divF1)
    W3 = Q_(1.5e-7, m) ** 3 / (Q_(1.5e-7, m) ** 2 * Q_(1.3e-9, m))
    fr = [Q_(0.4, ''), Q_(0.3, '')]
    m_t = 0.5 * (Q_(919, kg / m**3) * 0.5 + 0.5 * Q_(1e-6, kg / m**3))
    contract = Q_(919, kg / m**3) * fr[0] + Q_(1e-6, kg / m**3) * fr[1]
    print('UNITS: R_phi F0 and div F1 all dimensionless:', ok,
          '; UB factor W^3/(xi^2 d_0):', W3.to_base_units().units == ureg.dimensionless,
          '; m_t and contract water:', m_t.dimensionality == contract.dimensionality, m_t.units)


if __name__ == '__main__':
    import sys
    fns = sys.argv[1:] or ['check_s1', 'check_s2', 'check_s3', 'check_s4', 'check_s5', 'check_s6', 'check_s7', 'check_s8',
                           'check_units_all', 'check_result']
    for f in fns:
        globals()[f]()
