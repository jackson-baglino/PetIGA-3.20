import json, re
import sympy as sp
import pint

ureg = pint.UnitRegistry()
M = json.load(open('model.json'))
P = json.load(open('inputs/parameters.json'))['parameters']
OLD = json.load(open('inputs/S020_model.json'))

# ---------- symbols ----------
fields = [f['name'] for f in M['fields']]
units = {}
for f in M['fields']:
    units[f['name']] = f['units']
for a in M['aux']:
    units[a['name']] = a['units']
for p in M['params']:
    units[p['name']] = p['units']
for fn in M['functions']:
    units[fn['name']] = fn['units']

def U(s):
    return ureg.Quantity(1.0, ureg.parse_units(s) if s != '1' else ureg.dimensionless)

qty = {k: U(v) for k, v in units.items()}
for u in fields + ['psi']:
    qty[u + '_t'] = qty[u] / ureg.second
    for c in 'xyz':
        qty['grad_%s_%s' % (u, c)] = qty[u] / ureg.meter
    qty['grad_%s_i' % u] = qty[u] / ureg.meter

ns = {k: sp.Symbol(k) for k in qty}
ns.update({'exp': sp.exp, 'log': sp.log, 'sqrt': sp.sqrt})

def P_(s):
    return sp.sympify(s, locals=ns)

def dim(e):
    """Recursive pint unit evaluation; raises on mismatched sums or dimensioned exp/log args."""
    if e.is_Number:
        return ureg.Quantity(1.0, ureg.dimensionless)
    if e.is_Symbol:
        return qty[str(e)]
    if e.is_Add:
        ds = [dim(a) for a in e.args]
        for d in ds[1:]:
            assert d.dimensionality == ds[0].dimensionality, (e, [x.units for x in ds])
        return ds[0]
    if e.is_Mul:
        r = ureg.Quantity(1.0, ureg.dimensionless)
        for a in e.args:
            r = r * dim(a)
        return r
    if e.is_Pow:
        b = dim(e.args[0])
        ex = e.args[1]
        assert ex.is_Number
        return b ** float(ex)
    if e.func in (sp.exp, sp.log):
        assert dim(e.args[0]).dimensionless, e
        return ureg.Quantity(1.0, ureg.dimensionless)
    raise ValueError(e)

# functions substituted (in order) to get full expressions
FUN = {}
for fn in M['functions']:
    FUN[sp.Symbol(fn['name'])] = P_(fn['expr']).subs(FUN)

def full(s):
    return P_(s).subs(FUN)

x, y, z = sp.symbols('x y z')

def div_of(F1s, extra_fields=None):
    """divergence of a vector string with grad_<u>_i, using fields as functions of x,y,z."""
    fx = {}
    for u in fields + ['psi']:
        fx[u] = sp.Function(u + 'F')(x, y, z)
    out = 0
    for c, X in zip('xyz', (x, y, z)):
        s = F1s.replace('_i', '_' + c) if False else re.sub(r'grad_(\w+?)_i\b', r'grad_\1_' + c, F1s)
        e = full(s)
        rep = {}
        for u in fields + ['psi']:
            rep[sp.Symbol(u)] = fx[u]
            for cc, XX in zip('xyz', (x, y, z)):
                rep[sp.Symbol('grad_%s_%s' % (u, cc))] = sp.diff(fx[u], XX)
        out += sp.diff(e.subs(rep), X)
    back = {fx[u]: sp.Symbol(u) for u in fx}
    return out, fx, back

def term_units(eqname):
    eq = M['equations'][eqname]
    F0 = P_(eq['F0'])
    d0 = [dim(t) for t in sp.Add.make_args(sp.expand(F0, mul=False, multinomial=False, power_exp=False, log=False))]
    for d in d0[1:]:
        assert d.dimensionality == d0[0].dimensionality
    F1 = P_(eq['F1'])
    d1 = dim(F1)
    assert (d1 / ureg.meter).dimensionality == d0[0].dimensionality
    return d0[0].to_base_units().units, d1.to_base_units().units, len(d0)

# ---------- checks ----------
def check_units():
    for fn in M['functions']:
        d = dim(P_(fn['expr']))
        assert d.dimensionality == qty[fn['name']].dimensionality, fn['name']
    out = []
    for k in M['equations']:
        u0, u1, n = term_units(k)
        out.append('%s: F0 %d terms all %s; F1 %s; div F1 = F0 units' % (k, n, u0, u1))
    print('check_units: functions match declared units;', ' | '.join(out))

def check_energy_flux():
    F1 = P_(M['equations']['T']['F1'].replace('grad_T_i', 'grad_T_x')).subs(FUN)
    k = P_('psi*(phi*k_i + (1 - phi)*k_a) + (1 - psi)*k_g')
    target = -k * ns['grad_T_x']
    print('check_energy_flux: F1 - (-k grad T) =', sp.simplify(F1 - target))
    kk = FUN[sp.Symbol('kmix')]
    s = sp.Symbol
    print('  k(psi=0) =', kk.subs(s('psi'), 0), '; k(psi=1,phi=1) =', kk.subs({s('psi'): 1, s('phi'): 1}),
          '; k(psi=1,phi=0) =', kk.subs({s('psi'): 1, s('phi'): 0}))
    # linear in the three volume fractions: second derivatives wrt psi
    print('  d2k/dpsi2 =', sp.diff(kk, s('psi'), 2), '; d2k/dphi2 =', sp.diff(kk, s('phi'), 2),
          '; k - [ice*k_i + gas*k_a + grain*k_g] =',
          sp.simplify(kk - (s('psi')*s('phi')*s('k_i') + s('psi')*(1-s('phi'))*s('k_a') + (1-s('psi'))*s('k_g'))))
    print('  rho_i, C_* in k:', any(str(a) in ('rho_i', 'rho_a', 'C_i', 'C_a', 'C_g', 'Cvol') for a in kk.free_symbols))

def check_water_flux():
    F1 = P_(M['equations']['rho_v']['F1'].replace('grad_rho_v_i', 'grad_rho_v_x')).subs(FUN)
    s = sp.Symbol
    target = -s('D_v') * s('psi') * (1 - s('phi')) * s('grad_rho_v_x')
    print('check_water_flux: F1 - (-D_v psi (1-phi) grad rho_v) =', sp.expand(F1 - target),
          '; F1 at psi=0:', F1.subs(s('psi'), 0), '; d2F1/dpsi2 =', sp.diff(F1, s('psi'), 2))

def check_heat_capacity():
    s = sp.Symbol
    C = FUN[s('Cvol')]
    print('check_heat_capacity: C - [psi phi C_i + psi(1-phi) C_a + (1-psi) C_g] =',
          sp.simplify(C - (s('psi')*s('phi')*s('C_i') + s('psi')*(1-s('phi'))*s('C_a') + (1-s('psi'))*s('C_g'))),
          '; contains rho_a or rho_i:', bool({s('rho_a'), s('rho_i')} & C.free_symbols))

def residual(eqsrc, name):
    eq = eqsrc['equations'][name]
    divF1, fx, back = div_of(eq['F1'])
    F0 = full(eq['F0'])
    return sp.expand(F0 - divF1.subs(back))

def check_same_pde():
    for name in ('T', 'rho_v'):
        Rn = residual(M, name)
        # old model built with same helpers (S020 functions equal ours by name)
        Ro = residual(OLD, name)
        print('check_same_pde: %s: R_new + R_S020 =' % name, sp.simplify(Rn + Ro))
    Rn = residual(M, 'phi'); Ro = residual(OLD, 'phi')
    print('  phi: R_new - R_S020 =', sp.simplify(Rn - Ro),
          '; rho_vsI expr identical:', [f['expr'] for f in M['functions'] if f['name'] == 'rho_vsI'] ==
          [f['expr'] for f in OLD['functions'] if f['name'] == 'rho_vsI'])

def check_s015_s014():
    s = sp.Symbol
    t = sp.Symbol('t')
    phi, T, rv = [sp.Function(n)(x, y, z, t) for n in ('phi', 'T', 'rho_v')]
    psi = sp.Function('psi')(x, y, z)
    C = psi*phi*s('C_i') + psi*(1-phi)*s('C_a') + (1-psi)*s('C_g')
    k = psi*phi*s('k_i') + psi*(1-phi)*s('k_a') + (1-psi)*s('k_g')
    E = C*(T + s('T_abs0') - s('T0')) - s('rho_i')*s('L_sub')*psi*phi
    R015 = sp.diff(E, t) - sum(sp.diff(k*sp.diff(T, X), X) for X in (x, y, z))
    w = psi*(s('rho_i')*phi + (1-phi)*rv)
    R014 = sp.diff(w, t) - sum(sp.diff(psi*(1-phi)*s('D_v')*sp.diff(rv, X), X) for X in (x, y, z))
    def model_R(name):
        R = residual(M, name)
        rep = {s('phi'): phi, s('T'): T, s('rho_v'): rv, s('psi'): psi,
               s('phi_t'): sp.diff(phi, t), s('T_t'): sp.diff(T, t), s('rho_v_t'): sp.diff(rv, t)}
        R = R.subs(sp.Symbol('phiF')(x, y, z) if False else {}, simultaneous=True)
        R = R.subs({sp.Function(n + 'F')(x, y, z): v for n, v in (('phi', phi), ('T', T), ('rho_v', rv), ('psi', psi))})
        return sp.expand(R.subs(rep))
    print('check_s015_s014: R_T + R_S015 =', sp.simplify(model_R('T') + sp.expand(R015)),
          '; R_rho_v + R_S014 =', sp.simplify(model_R('rho_v') + sp.expand(R014)))

def check_flat_front():
    s = sp.Symbol
    F0T = P_(M['equations']['T']['F0'])
    F0w = P_(M['equations']['rho_v']['F0'])
    F0p = P_(M['equations']['phi']['F0'])
    r = s('psi') * s('phi_t')
    def coef(F):
        return sp.simplify(sp.diff(F.subs(s('phi_t'), r / s('psi')), s('phi_t')) if False else sp.diff(F, s('phi_t')) / s('psi'))
    cp, cT, cw = coef(F0p), coef(F0T), coef(F0w)
    print('check_flat_front: coefficient of psi*phi_t: phi', cp, '; T', cT, '; rho_v', cw)
    # latent heat released per kg of ice formed: (coef T at T_K=T0) / (coef water at rho_v -> 0)
    lat = sp.simplify(cT.subs(s('T_K'), s('T0')))
    print('  T coef at T=T0:', lat, '; equals L_sub * rho_i:', sp.simplify(lat - s('L_sub')*s('rho_i')) == 0,
          '; water coef = -(rho_i - rho_v):', sp.simplify(cw + s('rho_i') - s('rho_v')) == 0)
    u_lat = dim(s('rho_i')*s('L_sub')*s('psi')*s('phi_t')).to_base_units().units
    u_w = dim(s('rho_i')*s('psi')*s('phi_t')).to_base_units().units
    print('  units latent source', u_lat, '; water source', u_w, '; L_sub*water source', (dim(s('L_sub')) * dim(s('rho_i')*s('phi_t'))).to_base_units().units)
    # kinetics: phi drive uses supersat with rho_vsI(T) and rho_vs, S017 coefficient 2*alpha_src*rho_vs/rho_i
    drive = sp.diff(F0p, s('supersat'))
    print('  phi drive d F0/d sigma =', drive, '; S017 form -2 alpha_src psi rho_vs/rho_i phi^2(1-phi)^2:',
          sp.simplify(drive + 2*s('alpha_src')*s('psi')*s('rho_vs')/s('rho_i')*s('phi')**2*(1-s('phi'))**2) == 0)
    # energy + L * water combination (S015 S8) with the new signs: latent terms cancel up to L*rho_v
    comb = sp.expand(F0T + s('L_sub') * F0w)
    print('  F0_T + L F0_w, phi_t part (ice latent term cancels):', sp.factor(sp.diff(comb, s('phi_t'))))
    # 1D flat front at T = T0, psi = 1: front speed v gives phi_t = -v phi'; latent heat release per area
    # = rho_i L v, water taken from vapor per area = (rho_i - rho_v) v; ratio
    print('  latent/water per unit front advance at T0:', sp.simplify(lat / (-cw)),
          '-> L_sub * rho_i/(rho_i - rho_v); relative difference from L_sub =',
          float(P['rho_vs']['value'] / (P['rho_i']['value'] - P['rho_vs']['value'])))

def check_params():
    bad = []
    for p in M['params']:
        if 'value' in p:
            if p['name'] == 'cos_theta':
                continue
            if p['name'] not in P or float(P[p['name']]['value']) != float(p['value']):
                bad.append(p['name'])
    print('check_params: params not equal to parameters.json:', bad, '; cos_theta = 0 =',
          'cos(%s deg)' % P['theta']['value'], '(not itself in parameters.json)')
    # bare numbers in expressions
    nums = set()
    for k, eq in M['equations'].items():
        for key in ('F0', 'F1'):
            nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', eq[key]))
    for fn in M['functions']:
        nums |= set(re.findall(r'(?<![A-Za-z_0-9])\d+\.?\d*(?:e-?\d+)?', fn['expr']))
    print('  bare numbers in expressions:', sorted(nums))
    declared = set(qty) | {'exp', 'log', 'sqrt'}
    toks = set()
    for k, eq in M['equations'].items():
        for key in ('F0', 'F1'):
            toks |= set(re.findall(r'[A-Za-z][A-Za-z0-9_]*', eq[key]))
    print('  undeclared tokens:', sorted(toks - declared - {'grad_T_i', 'grad_rho_v_i', 'grad_phi_i'}))

def check_contract():
    s = sp.Symbol
    ice = s('psi') * s('phi'); gas = s('psi') * (1 - s('phi'))
    phi_back = P_(M['from_contract']['phi'].replace('ice_fraction', '(psi*phi)'))
    print('check_contract: ice + gas - psi =', sp.simplify(ice + gas - s('psi')), '; phi round trip error =',
          sp.simplify(phi_back - s('phi')))

if __name__ == '__main__':
    check_units()
    check_energy_flux()
    check_water_flux()
    check_heat_capacity()
    check_same_pde()
    check_s015_s014()
    check_flat_front()
    check_params()
    check_contract()
