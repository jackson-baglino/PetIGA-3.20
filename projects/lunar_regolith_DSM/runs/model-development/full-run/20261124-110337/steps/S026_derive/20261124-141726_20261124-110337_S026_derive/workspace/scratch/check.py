"""Checks for S026: the cos_theta quantity of the S015 phi equation."""
import json, os, math
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = json.load(open('inputs/parameters.json'))['parameters']


def check_s1():
    e = P['theta']
    print('S1: entry theta: value =', e['value'], '; units =', e['units'],
          '; defined_by =', e['defined_by'], '; source =', e['source'])
    q = e['value'] * ureg(e['units'])
    print('S1: pint reads units as', q.units, '; dimensionality', q.dimensionality,
          '(an angle, dimensionless)')


def check_s2():
    # route (a): an entry giving the angle in radians, or its cosine
    hits = []
    for k, e in P.items():
        txt = (k + ' ' + e.get('symbol', '') + ' ' + e.get('meaning', '') + ' ' +
               e.get('units', '')).lower()
        if any(w in txt for w in ('rad', 'cos', 'angle', 'theta', 'degree')):
            hits.append((k, e['units']))
    print('S2a: parameters.json entries mentioning angle/rad/cos/theta/degree:', hits)
    print('S2a: entries with units rad or radian:',
          [k for k, e in P.items() if e['units'].strip().lower() in ('rad', 'radian', 'radians')])
    # route (b): a model_format.schema.json in my working folder
    found = []
    for root, dirs, files in os.walk('.'):
        for f in files:
            if 'schema' in f.lower():
                found.append(os.path.join(root, f))
    print('S2b: files named *schema* in the working folder:', found)
    # Young's-law route: the two grain surface energies
    print('S2c: grain-vapor / grain-ice surface energies in parameters.json:',
          [k for k in P if 'gamma' in k.lower()])


def check_s3():
    th = P['theta']['value'] * ureg(P['theta']['units'])
    v_pint = math.cos(th.to('radian').magnitude)
    v_float = math.cos(3.141592653589793 * P['theta']['value'] / 180)
    v_exact = sp.cos(sp.pi * sp.Integer(int(P['theta']['value'])) / 180)
    print('S3: cos(theta) via pint degree->rad =', repr(v_pint),
          '; via the S025 form cos(3.141592653589793*theta/180) =', repr(v_float),
          '; exact =', v_exact, '; |pint - S025 form| =', abs(v_pint - v_float))


def check_s4():
    x, y, z, t = sp.symbols('x y z t')
    names = ['phi', 'psi', 'rho_v', 'T', 'rho_vs']
    loc = {n: sp.Function(n) for n in names}
    for n in ['tau_phi', 'lambda_phi', 'rho_i', 'eps', 'cos_theta']:
        loc[n] = sp.Symbol(n)
    loc.update(dict(x=x, y=y, z=z, t=t, Derivative=sp.Derivative))
    R = sp.sympify(json.load(open('inputs/S015_answer.json'))['result_expr'], locals=loc)
    c = loc['cos_theta']
    dR = sp.simplify(sp.diff(R, c))
    print('S4: dR_phi/dcos_theta =', dR)
    print('S4: R_phi is linear in cos_theta:', sp.diff(R, c, 2) == 0)
    print('S4: R_phi(cos_theta=0) - R_phi + cos_theta*dR =',
          sp.simplify(R.subs(c, 0) - R + c * dR))
    for f in ['S012_answer.json', 'S020_answer.json', 'S022_answer.json', 'S015_answer.json']:
        d = json.load(open('inputs/' + f))
        print('S4:', f, 'result_expr contains cos_theta:', 'cos_theta' in d.get('result_expr', ''))


if __name__ == '__main__':
    for fn in [check_s1, check_s2, check_s3, check_s4]:
        fn()
