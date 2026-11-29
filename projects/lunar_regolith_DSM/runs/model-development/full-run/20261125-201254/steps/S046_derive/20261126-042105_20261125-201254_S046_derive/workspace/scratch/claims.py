import os, json, re
cnt = {}
for f in sorted(os.listdir('inputs')):
    txt = open(os.path.join('inputs', f)).read()
    for pat in ['S045', 'S044', 'wall energ', 'contact angle', 'cos']:
        n = len(re.findall(re.escape(pat), txt, flags=re.I))
        if n:
            print(f, pat, n)
print('=====')
out = open('scratch/claims_out.txt', 'w')
keys = ['contact', 'wetting', 'young', 'cos', 'wall', 'three-phase', 'substrate']
for f in sorted(os.listdir('inputs')):
    if not f.endswith('_claims.json'):
        continue
    d = json.load(open(os.path.join('inputs', f)))
    claims = d.get('claims', d) if isinstance(d, dict) else d
    if isinstance(d, dict):
        print(f, 'top keys', list(d.keys())[:10])
    for c in claims:
        t = (c.get('text', '') + ' ' + c.get('quote', '')).lower()
        if any(k in t for k in keys):
            chk = c.get('check', c.get('quote_check', {}))
            ok = chk.get('ok') if isinstance(chk, dict) else None
            out.write('## %s ok=%s | %s | QUOTE: %s | LOC: %s\n' % (c.get('id'), ok, c.get('text'), c.get('quote'), c.get('location')))
out.close()
print('written')
