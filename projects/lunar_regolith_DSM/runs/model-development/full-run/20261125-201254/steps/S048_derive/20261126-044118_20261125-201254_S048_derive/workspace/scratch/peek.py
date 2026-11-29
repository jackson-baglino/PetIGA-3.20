import json, glob, sys
keys = sys.argv[1:] if len(sys.argv) > 1 else ['murphy', 'massman']
for f in sorted(glob.glob('inputs/*_claims.json')):
    d = json.load(open(f))
    claims = d.get('claims', d) if isinstance(d, dict) else d
    if isinstance(d, dict):
        print(f, 'top keys', list(d.keys())[:8])
    for c in claims if isinstance(claims, list) else []:
        cid = c.get('id', '')
        if any(k in cid for k in keys):
            qc = c.get('quote_check', {})
            print(cid, '| ok=', qc.get('ok') if isinstance(qc, dict) else qc)
            print('  claim:', c.get('claim', c.get('text', ''))[:400])
            print('  quote:', str(c.get('quote', ''))[:300])
for f in sorted(glob.glob('inputs/*_read_summary.json')):
    print(f, open(f).read()[:300])
