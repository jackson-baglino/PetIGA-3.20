"""Checks for the model-choice step (S012)."""
import json, glob, os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def _claims():
    out = {}
    for f in glob.glob(os.path.join(ROOT, 'inputs', '*_claims.json')):
        for c in json.load(open(f))['claims']:
            out[c['id']] = c
    return out


def check_choice():
    ch = json.load(open(os.path.join(ROOT, 'choice.json')))
    assert set(ch) == {"candidates", "chosen", "reason", "fields", "equations"}, set(ch)
    claims = _claims()
    names = [c['name'] for c in ch['candidates']]
    assert len(names) >= 4 and len(set(names)) == len(names)
    ncited = 0
    for c in ch['candidates']:
        assert set(c) == {"name", "description", "scores"}
        assert set(c['scores']) == {str(i) for i in range(1, 8)}, (c['name'], set(c['scores']))
        for k, s in c['scores'].items():
            assert set(s) == {"score", "claims", "why"}
            assert isinstance(s['score'], int) and 0 <= s['score'] <= 3, (c['name'], k)
            assert s['why'].strip()
            for cid in s['claims']:
                assert cid in claims, cid
                assert claims[cid]['quote_check']['ok'] is True, cid
                assert claims[cid]['quote'] in s['why'], (cid, 'quote not verbatim in why')
                ncited += 1
    chosen = [c for c in ch['candidates'] if c['name'] == ch['chosen']]
    assert len(chosen) == 1
    assert chosen[0]['scores']['6']['score'] > 0, 'chosen type fails the solver form'
    for c in ch['candidates']:
        if c['scores']['6']['score'] == 0:
            assert c['name'] != ch['chosen']
    fnames = {f['name'] for f in ch['fields']}
    assert {'T', 'rho_v'} <= fnames
    assert all(f['units'] and f['meaning'] for f in ch['fields'])
    assert all(isinstance(e, str) and e for e in ch['equations'])
    table = {c['name'][:2]: [c['scores'][str(i)]['score'] for i in range(1, 8)] for c in ch['candidates']}
    print('OK:', len(names), 'candidates x 7 criteria scored;', ncited, 'claim citations, all quote_check.ok and verbatim in why;',
          'chosen =', ch['chosen'][:2], 'scores', table)


if __name__ == '__main__':
    check_choice()
