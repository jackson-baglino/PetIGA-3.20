import json
nums = ['9.550426', '5723.265', '3.53068', '0.00728332', '0.2178', '273.15', '101.325', '1.81', 'atm', '0 C', '0°C', 'STP', 'T0']
for sid in ['S052', 'S053', 'S055', 'S060', 'S061']:
    d = json.load(open(f'inputs/{sid}_claims.json'))
    for c in d['claims']:
        ok = (c.get('quote_check') or {}).get('ok')
        if not ok:
            continue
        blob = json.dumps({k: v for k, v in c.items() if k != 'quote_check'})
        hits = [n for n in nums if n in blob]
        if hits:
            print(sid, c['id'], hits)
            print('    TEXT:', c.get('text'))
            for k in ('parameter', 'equation', 'conditions'):
                if k in c:
                    print('    ', k, json.dumps(c[k])[:500])
