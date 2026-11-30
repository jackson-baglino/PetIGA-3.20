import os, json, math


def _claims():
    CL = {}
    for f in sorted(os.listdir('inputs')):
        if f.endswith('claims.json'):
            d = json.load(open(os.path.join('inputs', f)))
            for c in d['claims']:
                CL[c['id']] = c
    return CL


def check_choice():
    """Every candidate scores all twelve criteria with an integer 0-3; every cited claim
    exists and is quote-checked, and its verbatim quote appears in the reason; the chosen
    candidate exists and scores > 0 on criterion 12; the file has the required shape."""
    ch = json.load(open('choice.json'))
    CL = _claims()
    assert set(ch) == {"candidates", "chosen", "reason", "fields", "equations", "lengths", "literature_gaps"}, set(ch)
    assert len(ch['candidates']) >= 4
    names = [c['name'] for c in ch['candidates']]
    assert len(set(names)) == len(names)
    for c in ch['candidates']:
        assert set(c['scores']) == {str(k) for k in range(1, 13)}, (c['name'], set(c['scores']))
        for k, v in c['scores'].items():
            assert isinstance(v['score'], int) and 0 <= v['score'] <= 3, (c['name'], k)
            assert v['why'].strip()
            for cid in v['claims']:
                assert CL[cid]['quote_check']['ok'] is True, cid
                assert CL[cid]['quote'] in v['why'], (cid, 'quote not verbatim in why')
    assert ch['chosen'] in names
    chosen = [c for c in ch['candidates'] if c['name'] == ch['chosen']][0]
    assert chosen['scores']['12']['score'] > 0
    for f in ch['fields']:
        assert set(f) == {"name", "units", "meaning"}
    for g in ch['literature_gaps']:
        assert set(g) == {"topic", "why", "what to add"}
    print('check_choice: OK,', len(names), 'candidates, all 12 criteria scored; chosen =', ch['chosen'][:2])
    for c in ch['candidates']:
        s = [c['scores'][str(k)]['score'] for k in range(1, 13)]
        print('  ', c['name'][:2], s, 'sum(1-11) =', sum(s[:11]), 'crit12 =', s[11])


def check_affordability():
    """Order-of-magnitude check behind the requirement-10 score of A: kinetic length
    D_v*beta_sub over the alpha_c range, and unknowns for the 90 um x 48 um sample."""
    m_w, kB = 2.9915e-26, 1.380649e-23   # parameters.json
    D_v = 2e-5                            # m^2/s, fourteau_2021_fe26-c041 (literature, ~258-263 K)
    for T in (193.15, 263.15, 273.15):
        for a in (1e-4, 1e-3, 1.0):
            beta = math.sqrt(2 * math.pi * m_w / (kB * T)) / a   # s/m
            print('T=%.0f K alpha=%g beta_sub=%.3g s/m  D_v*beta_sub=%.3g m' % (T, a, beta, D_v * beta))
    Lx, Ly, nf = 90e-6, 48e-6, 3
    for W in (2e-6, 1e-6, 0.5e-6):
        h = W / 4
        nodes = (Lx / h + 1) * (Ly / h + 1)
        print('W=%.2g m h=%.3g m nodes=%.3g unknowns(3 fields)=%.3g  limit=8e5 -> %s'
              % (W, h, nodes, nf * nodes, 'fits' if nf * nodes <= 8e5 else 'exceeds'))


if __name__ == '__main__':
    check_choice()
    check_affordability()
