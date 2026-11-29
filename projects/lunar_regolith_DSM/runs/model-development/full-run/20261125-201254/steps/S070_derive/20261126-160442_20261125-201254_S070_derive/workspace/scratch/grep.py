import os, re, json
for f in sorted(os.listdir('inputs')):
    if 'claims' not in f or 'S055' in f:
        continue
    d = json.load(open(os.path.join('inputs', f)))
    print('=====', f, list(d.keys()) if isinstance(d, dict) else type(d))
    if isinstance(d, dict):
        for k, v in d.items():
            if k != 'claims':
                print(k, ':', str(v)[:400])
        for c in d.get('claims', []):
            print('--', c.get('id'), '|', c.get('text'), '| Q:', c.get('quote'), '| eq:', c.get('equation'), '| cond:', c.get('conditions'))
