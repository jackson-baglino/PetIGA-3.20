import os, json
for f in sorted(os.listdir('inputs')):
    p = os.path.join('inputs', f)
    print(f, os.path.getsize(p))
    if f.endswith('claims.json'):
        d = json.load(open(p))
        if isinstance(d, dict):
            print('  keys:', list(d.keys()))
            cl = d.get('claims', [])
            print('  nclaims', len(cl), 'ok', sum(1 for c in cl if c.get('quote_check', {}).get('ok')))
