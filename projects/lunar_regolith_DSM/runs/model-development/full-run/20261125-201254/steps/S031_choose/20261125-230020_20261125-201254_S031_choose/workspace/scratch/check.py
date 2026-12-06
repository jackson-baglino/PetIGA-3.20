import os, json, math


def _claims():
    out = {}
    for f in os.listdir('inputs'):
        if f.endswith('claims.json'):
            for c in json.load(open('inputs/' + f))['claims']:
                out[c['id']] = c
    return out


def check_choice():
    ch = json.load(open('choice.json'))
    C = _claims()
    assert set(ch) == {'candidates', 'chosen', 'reason', 'fields', 'equations', 'lengths', 'literature_gaps'}
    assert len(ch['candidates']) >= 4
    names = [c['name'] for c in ch['candidates']]
    assert len(set(names)) == len(names)
    totals = {}
    ncl = 0
    for c in ch['candidates']:
        assert set(c['scores']) == {str(k) for k in range(1, 13)}, c['name']
        for k, v in c['scores'].items():
            assert v['score'] in (0, 1, 2, 3), (c['name'], k)
            assert v['why'].strip()
            for cid in v['claims']:
                assert C[cid]['quote_check']['ok'] is True, cid
                assert C[cid]['quote'] in v['why'], cid   # verbatim quote in the reason
                ncl += 1
        totals[c['name']] = sum(v['score'] for v in c['scores'].values())
    chosen = [c for c in ch['candidates'] if c['name'] == ch['chosen']]
    assert len(chosen) == 1
    assert chosen[0]['scores']['12']['score'] > 0          # hard constraint
    assert totals[ch['chosen']] == max(totals.values())
    for g in ch['literature_gaps']:
        assert set(g) == {'topic', 'why', 'what to add'}
    for f in ch['fields']:
        assert set(f) == {'name', 'units', 'meaning'}
    print('candidates', len(names), 'all 12 criteria scored; totals', totals,
          '; cited claims', ncl, 'all quote_check.ok and verbatim; chosen', ch['chosen'])


def check_cost():
    import pint
    u = pint.UnitRegistry()
    P = json.load(open('inputs/parameters.json'))
    m = P['water_vapor_and_phase_change']['m_w']['value'] * u.kg
    g = P['water_vapor_and_phase_change']['gamma_iv']['value'] * u.J / u.m**2
    rho_i = P['ice']['rho_i']['value'] * u.kg / u.m**3
    kB = P['constants']['k_B']['value'] * u.J / u.K
    D = 2e-5 * u.m**2 / u.s   # order of magnitude only (constant used by Fourteau 2021, Bouvet 2024)
    for TK in (193.15, 273.15):
        T = TK * u.K
        d0 = (g * (m / rho_i) / (kB * T)).to(u.m)
        b0 = ((2 * math.pi * m / (kB * T)) ** 0.5).to(u.s / u.m)
        for a in (1.0, 1e-4):
            lk = (b0 / a * D).to(u.m)
            print(f'T={TK} K d0={d0:.3e~P} beta_sub(alpha={a})={b0/a:.3e~P} kinetic length beta*D={lk:.3e~P}')
    nfields, nmax = 5, 8 * 100000
    area = 90e-6 * 48e-6
    nodes = nmax / nfields
    h = math.sqrt(area / nodes)
    print(f'{nfields} fields: nodes <= {nodes:.0f}, spacing h >= {h*1e6:.3f} um, W = 4-5 h = {4*h*1e6:.2f}-{5*h*1e6:.2f} um')
    assert 0.1e-6 < h < 0.3e-6


if __name__ == '__main__':
    check_choice()
    check_cost()
