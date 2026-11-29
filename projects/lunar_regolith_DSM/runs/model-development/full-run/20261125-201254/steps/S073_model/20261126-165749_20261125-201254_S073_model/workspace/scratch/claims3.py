import json, re
nums = ['9.550426', '5723.265', '3.53068', '0.00728332', '0.2178', '273.15', '101.325', '1.81', '1 atm', 'atmosphere']
for sid in ['S052', 'S053', 'S055', 'S060', 'S061']:
    d = json.load(open(f'inputs/{sid}_claims.json'))
    for c in d['claims']:
        q = c.get('quote', '')
        ok = (c.get('quote_check') or {}).get('ok')
        hits = [n for n in nums if n in q]
        if ok:
            print('OK  ', sid, c['id'], hits, '|', q)
    # also equations / symbols fields
    for key in ('equations', 'symbols'):
        v = d.get(key)
        s = json.dumps(v)
        for n in nums[:5]:
            if n in s:
                print('   in', key, sid, n)
