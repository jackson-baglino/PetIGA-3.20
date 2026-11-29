import json, glob, re, sys
sys.stdout = open('scratch/peek2_out.txt', 'w')
ids = set("""yu_chen_thornton_2012-c063 yu_chen_thornton_2012-c139 yu_chen_thornton_2012-c071 yu_chen_thornton_2012-c118
yu_chen_thornton_2012-c119 yu_chen_thornton_2012-c031 yu_chen_thornton_2012-c103 yu_chen_thornton_2012-c034
yu_chen_thornton_2012-c062 yu_chen_thornton_2012-c137 yu_chen_thornton_2012-c057 yu_chen_thornton_2012-c134""".split())
words = [r'grid point', r'mesh size', r'grid spacing', r'\bdx\b', r'Delta x', r'interface width.*resol']
d = json.load(open('inputs/S017_claims.json'))
print(list(d.keys()))
for k, v in d.items():
    if isinstance(v, list) and v:
        print(k, type(v[0]), (list(v[0].keys()) if isinstance(v[0], dict) else v[0]))
for f in sorted(glob.glob('inputs/*_claims.json')):
    d = json.load(open(f))
    cl = d.get('claims') or []
    for c in cl:
        cid = c.get('id', '')
        txt = json.dumps(c)
        if cid in ids or any(re.search(w, txt, re.I) for w in words):
            meta = {k: c[k] for k in c if k not in ('quote', 'claim', 'statement', 'text')}
            print('==', cid, json.dumps(meta)[:300])
            print('  C:', str(c.get('claim', c.get('statement', c.get('text', ''))))[:500])
            print('  Q:', str(c.get('quote', ''))[:400])
