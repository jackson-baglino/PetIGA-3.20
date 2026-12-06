"""Checks for S060 model.json."""
import json, re
import sympy as sp
from scipy.integrate import quad
import pint

M = json.load(open('model.json'))
S44 = json.load(open('inputs/S044_model.json'))
P = {p['name']: p for p in M['params']}
F = {f['name']: f for f in M['functions']}
r, s, p = sp.symbols('r s p', positive=True)


def check_s1():
    # factorization of the S058 cubic and rewriting in s = r - 1
    cub = 3*r**3 - 21*r**2 + 21*r - 3
    print('S1: cubic - 3(r-1)(r^2-6r+1) =', sp.expand(cub - 3*(r-1)*(r**2-6*r+1)))
    print('S1: r^2-6r+1 - (s^2-4s-4) at r=s+1 =', sp.expand((r**2-6*r+1).subs(r, s+1) - (s**2-4*s-4)))
    print('S1: r^2-5r+10 - (s^2-3s+6) at r=s+1 =', sp.expand((r**2-5*r+10).subs(r, s+1) - (s**2-3*s+6)))


def check_s2():
    # the model.json I_k equals S058's closed form and the defining integral
    k_r = sp.Symbol('k_r', positive=True)
    Ik_new = sp.sympify(F['I_k']['expr'], locals={'k_r': k_r}).subs(k_r, r)
    Ik_058 = (3*r**3 - 21*r**2 + 21*r - 3 + 2*r**2*(r**2 - 5*r + 10)*sp.log(r))/(2*(r - 1)**5)
    print('S2: simplify(I_k(model) - I_k(S058)) =', sp.simplify(Ik_new - Ik_058))
    rv = P['k_i']['value']/P['k_a']['value']
    num = float(Ik_new.subs(r, rv))
    qd = quad(lambda q: (1-q)**2*(6*q**2+3*q+1)/(1+(rv-1)*q), 0, 1, epsabs=1e-14, epsrel=1e-13)[0]
    print(f'S2: r = {rv}; I_k(model) = {num:.10f}; quadrature = {qd:.10f}; rel diff = {(num-qd)/qd:.1e}')
    for rt in [2.0, 0.5, 10.0]:
        a = float(Ik_new.subs(r, rt))
        b = quad(lambda q: (1-q)**2*(6*q**2+3*q+1)/(1+(rt-1)*q), 0, 1)[0]
        print(f'S2: r = {rt}: closed {a:.10f}, quad {b:.10f}')
    nums = re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', F['I_k']['expr'])
    print('S2: bare numbers in I_k:', sorted(set(nums), key=float))


def check_s3():
    # tau_phi equals the S058 result; lambda_phi unchanged; drho_vs0 equals S058 S9
    names = {n: sp.Symbol(n) for n in list(P) + list(F) + ['beta']}
    tau = sp.sympify(F['tau_phi']['expr'], locals=names)
    tau058 = names['eps']*names['lambda_phi']*(names['beta_hk'] + names['drho_vs0']*names['L_sub']*names['eps']*names['I_k']/names['k_a'])/names['a1']
    print('S3: tau_phi(model) - tau_phi(S058) =', sp.simplify(tau - tau058))
    l44 = [f for f in S44['functions'] if f['name'] == 'lambda_phi'][0]['expr']
    print('S3: lambda_phi unchanged from S044:', F['lambda_phi']['expr'] == l44)
    d = sp.sympify(F['drho_vs0']['expr'], locals=names)
    d058 = names['rho_vs0']*(names['rho_a']*names['b_vs'] + names['rho_vs0'])/(names['rho_a']*names['b_vs'])*(
        -names['K0']/names['T0']**2 + names['K2'] + 2*names['K3']*names['T0'] + 3*names['K4']*names['T0']**2 + names['K5']/names['T0'])
    print('S3: drho_vs0(model) - S058 S9 =', sp.simplify(d - d058))


def evaluate_functions(Tc=-20.0, phi=0.5, psi=1.0, rho_v=8e-4):
    env = {k: (v['value'] if 'value' in v else None) for k, v in P.items()}
    env['eps'] = 8.584e-07
    env.update(dict(T=Tc, phi=phi, psi=psi, rho_v=rho_v, grad_psi_x=0, grad_psi_y=0, grad_psi_z=0))
    loc = {k: sp.Float(v) if v is not None else sp.Symbol(k) for k, v in env.items()}
    out = {}
    for f in M['functions']:
        val = sp.sympify(f['expr'], locals=loc)
        loc[f['name']] = val
        out[f['name']] = val
    return out


def check_s4():
    # numbers and units of the new functions
    v = evaluate_functions()
    print(f"S4: drho_vs0 = {float(v['drho_vs0']):.6e}, I_k = {float(v['I_k']):.8e}, lambda_phi = {float(v['lambda_phi']):.6e}, tau_phi = {float(v['tau_phi']):.6e} s")
    lead = 8.584e-07*float(v['lambda_phi'])*P['beta_hk']['value']/P['a1']['value']
    print(f"S4: heat part / leading = {float(v['tau_phi'])/lead - 1:.4e}")
    u = pint.UnitRegistry()
    Q = lambda n: u.Quantity(1.0, P[n]['units'])
    eps = u.Quantity(1.0, 'm')
    dr = Q('rho_vs0')*(Q('rho_a')*Q('b_vs') + Q('rho_vs0'))/(Q('rho_a')*Q('b_vs'))
    terms = [-Q('K0')/Q('T0')**2, Q('K2'), Q('K3')*Q('T0'), Q('K4')*Q('T0')**2, Q('K5')/Q('T0')]
    print('S4: units of bracket terms in drho_vs0:', [str(t.to_reduced_units().units) for t in terms])
    drq = dr*terms[1]
    print('S4: drho_vs0 units ->', drq.to('kg/(m^3*K)').units, ' declared', F['drho_vs0']['units'])
    print('S4: k_i/k_a units ->', (Q('k_i')/Q('k_a')).to('dimensionless').units)
    t1 = Q('beta_hk')/Q('a1')
    t2 = drq*Q('L_sub')*eps/(Q('a1')*Q('k_a'))
    print('S4: tau bracket terms:', t1.to('s/m').units, t2.to('s/m').units)
    tau = eps*u.Quantity(1.0, '')*t2
    print('S4: tau_phi units ->', tau.to('s').units, ' declared', F['tau_phi']['units'])


def check_s5():
    # energy, water equations and contract maps unchanged from S044
    print('S5: equations identical to S044:', {k: M['equations'][k] == S44['equations'][k] for k in ['phi', 'T', 'rho_v']})
    print('S5: to_contract identical:', M['to_contract'] == S44['to_contract'], '; from_contract identical:', M['from_contract'] == S44['from_contract'])
    print('S5: fields identical:', M['fields'] == S44['fields'], '; aux identical:', M['aux'] == S44['aux'])
    f44 = {f['name']: f['expr'] for f in S44['functions']}
    print('S5: functions kept with same expr:', [n for n in F if n in f44 and F[n]['expr'] == f44[n]])
    print('S5: functions changed/added:', [n for n in F if n not in f44 or F[n]['expr'] != f44[n]], '; removed:', [n for n in f44 if n not in F])
    print('S5: params removed:', [p['name'] for p in S44['params'] if p['name'] not in P])


def check_s6():
    # every name used is declared before use; no unused params; parameter values equal parameters.json
    pj = json.load(open('inputs/parameters.json'))['parameters']
    mapping = {'K0': 'ashrae_K0', 'K2': 'ashrae_K2', 'K3': 'ashrae_K3', 'K4': 'ashrae_K4', 'K5': 'ashrae_K5',
               'n_D': 'D_exp', 'rho_vs0': 'rho_vs', 'beta_hk': 'beta'}
    bad = []
    for n, pp in P.items():
        if 'value' in pp:
            key = mapping.get(n, n)
            if pj[key]['value'] != pp['value']:
                bad.append(n)
    print('S6: params whose value differs from parameters.json:', bad)
    allowed = set(P) | {'psi', 'grad_psi_x', 'grad_psi_y', 'grad_psi_z', 'x', 'y', 'z', 't',
                        'exp', 'log', 'sqrt', 'tanh', 'sinh', 'cosh', 'sin', 'cos', 'Abs', 'Max', 'Min'}
    for fld in M['fields']:
        n = fld['name']
        allowed |= {n, n + '_t', 'grad_%s_x' % n, 'grad_%s_y' % n, 'grad_%s_z' % n, 'grad_%s_i' % n}
    undecl = []
    used = set()
    for f in M['functions']:
        ids = set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', f['expr']))
        used |= ids
        undecl += [(f['name'], i) for i in ids if i not in allowed]
        allowed.add(f['name'])
    for k, e in M['equations'].items():
        for part in ['F0', 'F1']:
            ids = set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', e[part]))
            used |= ids
            undecl += [(k, i) for i in ids if i not in allowed]
    for fld in M['fields']:
        for b in fld.get('bounds', []):
            used |= set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', str(b)))
    print('S6: undeclared names:', undecl)
    print('S6: unused params:', [n for n in P if n not in used])
    allnums = set()
    for f in M['functions']:
        allnums |= set(re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', f['expr']))
    for e in M['equations'].values():
        for part in ['F0', 'F1']:
            allnums |= set(re.findall(r'(?<![A-Za-z_0-9.])\d+\.?\d*(?:e-?\d+)?', e[part]))
    print('S6: bare numbers in all functions and equations:', sorted(allnums, key=float))
    try:
        import jsonschema
        jsonschema.validate(M, json.load(open('inputs/model_format.schema.json')))
        print('S6: jsonschema validation: OK')
    except ImportError:
        print('S6: jsonschema not installed')


def check_s7():
    # eps scaling of tau_phi and finite values in a grain
    v1 = evaluate_functions()
    import copy
    global P
    P0 = P
    v_half = None
    env_eps = 8.584e-07/2
    loc = {k: sp.Float(pp['value']) for k, pp in P.items() if 'value' in pp}
    loc['eps'] = sp.Float(env_eps)
    loc.update(dict(T=sp.Float(-20.0), phi=sp.Float(0.5), psi=sp.Float(1.0), grad_psi_x=0, grad_psi_y=0, grad_psi_z=0))
    for f in M['functions']:
        loc[f['name']] = sp.sympify(f['expr'], locals=loc)
    print(f"S7: tau_phi(eps/2)/tau_phi(eps) = {float(loc['tau_phi']/v1['tau_phi']):.6f} (leading 0.25)")
    vg = evaluate_functions(psi=0.0, phi=0.0)
    print('S7: functions at psi=0 finite:', all(sp.sympify(vg[n]).is_finite for n in vg if n != 'norm_grad_psi'))


if __name__ == '__main__':
    for fn in [check_s1, check_s2, check_s3, check_s4, check_s5, check_s6, check_s7]:
        fn()
