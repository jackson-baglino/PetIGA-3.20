"""Checks for S074: can the three grader findings of S073 be fixed from the inputs?"""
import json
import unicodedata
import sympy as sp

READS = ['S052', 'S053', 'S055', 'S060', 'S061']


def norm(s):
    s = unicodedata.normalize('NFKC', s)
    return s.replace('−', '-').replace('–', '-')


def all_claims():
    out = []
    for r in READS:
        d = json.load(open(f'inputs/{r}_claims.json'))
        for c in d['claims']:
            out.append((r, c['id'], bool(c.get('quote_check', {}).get('ok')), norm(c.get('quote', ''))))
    return out


def find(number_strings):
    """For each number (as written in the paper), list claims whose quote contains it, with quote-check status."""
    cl = all_claims()
    res = {}
    for n in number_strings:
        hits = [(r, i, ok) for (r, i, ok, q) in cl if n in q]
        res[n] = hits
    return res


def check_s1():
    """b_0..b_3 (Murphy-Koop Eq. 7) and D_M (Massman 0.2178 cm^2/s): is each in a quote that passed the check?"""
    nums = ['9.550426', '5723.265', '3.53068', '0.00728332', '0.2178', '1.81']
    res = find(nums)
    for n, hits in res.items():
        passing = [h for h in hits if h[2]]
        print(f'{n}: in quotes of {hits}; passing: {passing}')
    return res


def check_s2():
    """The Celsius-kelvin offset: is 273.15 in any passing quote? Is it needed by the relations?"""
    res = find(['273.15', '273.16'])
    for n, hits in res.items():
        print(f'{n}: in quotes of {hits}; passing: {[h for h in hits if h[2]]}')
    # parameters.json: any kelvin anchor?
    p = open('inputs/parameters.json').read()
    print('273.15 in parameters.json:', '273.15' in p, '| T_m =', json.load(open('inputs/parameters.json'))['ice']['T_m'])
    # The laws need absolute T: rho_vs = m_w p_ice(T_K)/(k_B T_K); with T_K = T_C + c the value of c changes rho_vs.
    TC, c = sp.symbols('T_C c', real=True)
    b0, b1, b2, b3, mw, kB = sp.symbols('b0 b1 b2 b3 m_w k_B', real=True)
    TK = TC + c
    rho = mw * sp.exp(b0 + b1 / TK + b2 * sp.log(TK) + b3 * TK) / (kB * TK)
    d = sp.simplify(sp.diff(rho, c))
    print('d rho_vs / d c is zero?', sp.simplify(d) == 0)
    return res


def check_s3():
    """Can phi_t be removed? Solve the S050 phase-field residual for phi_t (1-D) and see what it needs."""
    x = sp.symbols('x')
    phi = sp.Function('phi')(x)
    psi = sp.Function('psi')(x)
    phit, W, w, tau, G, lam, U, cth = sp.symbols('phi_t W w tau_phi G_lim lambda_c U cos_theta')
    fp = 2 * phi * (1 - phi) * (1 - 2 * phi)
    gp = 30 * phi**2 * (1 - phi)**2
    R = (w * tau * (phit + G) - sp.diff(psi * W**2 * sp.diff(phi, x), x) + psi * fp
         - psi * lam * gp * U - sp.sqrt(2) * W * cth * phi * (1 - phi) * sp.Abs(sp.diff(psi, x)))
    sol = sp.solve(sp.Eq(R, 0), phit)[0]
    has2 = sol.has(sp.Derivative(phi, (x, 2)))
    print('phi_t from R_phi = 0 (G_lim held fixed):', sol)
    print('contains d2phi/dx2 (not allowed in F1):', has2)
    print('G_lim itself depends on phi_t in S050 (G_lim(phi_t, rho_v, T)): implicit')
    return has2


def check_s4():
    """Round trip with phi_t a field: two states differing only in phi_t give the same contract."""
    import random
    random.seed(1)
    dw = 1e-3
    worst = 0.0
    for _ in range(1000):
        Sm = random.random()            # S_m(psi_s), partial pore values included
        mask = random.choice([0.0, 1.0, random.random()])
        phi = random.random()
        rv, T = random.random() * 1e-3, -random.random() * 80
        phit_a, phit_b = random.uniform(-1, 1), random.uniform(-1, 1)
        wv = dw + (1 - dw) * Sm
        con_a = (wv * phi, wv * (1 - phi), T, rv)   # to_contract does not contain phi_t
        con_b = (wv * phi, wv * (1 - phi), T, rv)
        assert con_a == con_b
        # any from_contract map g(contract) returns one value; the error is at least |a-b|/2
        worst = max(worst, abs(phit_a - phit_b) / 2)
    print('contract identical for states differing only in phi_t; least worst round-trip error of any map:', round(worst, 3))
    return worst


if __name__ == '__main__':
    for f in (check_s1, check_s2, check_s3, check_s4):
        print('==', f.__name__)
        f()
