import os, json
for f in sorted(os.listdir('inputs')):
    p = os.path.join('inputs', f)
    print(f, os.path.getsize(p))
    if f.endswith('claims.json'):
        d = json.load(open(p))
        print('  keys:', list(d.keys()) if isinstance(d, dict) else type(d))
