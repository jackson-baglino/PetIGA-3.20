"""Checks for S249. Run: python scratch/check.py (writes scratch/check_out.txt)."""
import sys, json, numpy as np
sys.path.insert(0, 'scratch')
out = open('scratch/check_out.txt', 'w')
def P(*a):
    print(*a, file=out); out.flush()

def check_s1():
    """Equation-level diff S202 -> S230, and which S230 functions feed an equation."""
    a = json.load(open('inputs/S202_model.json')); b = json.load(open('inputs/S230_model.json'))
    A = {f['name']: f['expr'] for f in a['functions']}; B = {f['name']: f['expr'] for f in b['functions']}
    changed = [k for k in B if k in A and A[k] != B[k]]
    new = [k for k in B if k not in A]
    pa = {p['name']: p.get('value') for p in a['params']}; pb = {p['name']: p.get('value') for p in b['params']}
    pchg = [(k, pa[k], pb[k]) for k in pb if k in pa and pa[k] != pb[k]]
    eqchg = [k for k in a['equations'] if a['equations'][k] != b['equations'][k]]
    # names reachable from equations
    import re
    text = json.dumps(b['equations'])
    reach = set(re.findall(r'[A-Za-z_][A-Za-z0-9_]*', text)); grow = True
    while grow:
        grow = False
        for k, e in B.items():
            if k in reach:
                for t in re.findall(r'[A-Za-z_][A-Za-z0-9_]*', e):
                    if t not in reach: reach.add(t); grow = True
    P('S1 changed functions:', changed, '; new functions:', new, '; params changed:', pchg, '; equation strings changed:', eqchg)
    P('S1 new functions used by an equation:', [k for k in new if k in reach and k != 'chi_b'], '; chi_b used:', 'chi_b' in reach,
      '; N_g used:', 'N_g' in reach, '; G_n used:', 'G_n' in reach, '; N_g, G_n unchanged since S202:', A['N_g'] == B['N_g'] and A['G_n'] == B['G_n'] and A['J_x'] == B['J_x'])

def check_s2():
    """Time scales of the phi rows at -20 C."""
    from undercut import consts, delta_w, epsilon_d, W
    for al in [1.0, 1e-3]:
        C = consts(253.15, al)
        P('S2 alpha %.0e: tau_phi %.3e s ; band delta_w tau_phi %.3e s ; core extension time delta_w tau h^2/(eps_d W^2) %.3e s' % (
            al, C['tauS'], delta_w*C['tauS'], delta_w*C['tauS']/epsilon_d))
        P('    rho_vs %.3e kg/m3, rho_i/rho_vs %.3e' % (C['rvs'], 919.0/C['rvs']))

def check_s3():
    """Index-1 relation residual of the converted start, with and without the undercut."""
    from undercut import build
    for lab, kw in [('cap', dict(wedge=False)), ('undercut 2 rows', dict(wedge=True)),
                    ('undercut, grain under wedge not overridden', dict(wedge=True, grain_under_wedge=None)),
                    ('undercut 4 rows', dict(wedge=True, wrows=4))]:
        m, U0 = build('S230', q_mode='nodal', **kw)
        d = m.residual(U0, U0, 1.0, parts=True)
        k = np.argmax(np.abs(d['F0q']))
        P('S3 %s: max|q_c - S_g clamp(phi)| at quad points %.3e at (x/h, y/h) = (%.2f, %.2f), S_g there %.3f, phi %.3f' % (
            lab, np.abs(d['F0q']).max(), m.xq[k]/1.5e-7, m.yq[k]/1.5e-7, d['Sg'][k], d['p'][k]))

def check_s4():
    """First backward-Euler step, S202 vs S230 phi flux, reduced isothermal model."""
    from undercut import build
    for variant in ['S202', 'S230']:
        for wedge in [False, True]:
            m, U0 = build(variant, wedge=wedge, q_mode='nodal', alpha_c=1.0)
            for f in [1e-4, 1e-8]:
                dt = f*m.C['tauS']
                r = m.step(U0, dt, reject_out=False, maxit=12)
                b = m.bounds_ok(r['U']); n = m.nc
                P('S4 %s %s dt/tau %.0e: final res %s ; phi min %.2e ; rho_v/rho_vs in [%.2e, %.2e]' % (
                    variant, 'undercut' if wedge else 'cap', f, ['%.0e' % x for x in r['hist'][-1]], b['phi'][0],
                    b['rv'][0]/m.C['rvs'], b['rv'][1]/m.C['rvs']))

for fn in [check_s1, check_s2, check_s3, check_s4]:
    fn()
out.close()
