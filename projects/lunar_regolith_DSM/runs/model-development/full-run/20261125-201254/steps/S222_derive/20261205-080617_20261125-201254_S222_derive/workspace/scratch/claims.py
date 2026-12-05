import json, sys
sys.stdout = open('scratch/claims_out.txt', 'w')
for fn in ['inputs/S196_claims.json', 'inputs/S197_claims.json']:
    d = json.load(open(fn))
    print('=====', fn, type(d).__name__, list(d.keys())[:20] if isinstance(d, dict) else len(d))
    cl = d.get('claims', d) if isinstance(d, dict) else d
    for c in cl:
        if isinstance(c, dict):
            cid = c.get('id') or c.get('claim_id')
            txt = c.get('claim') or c.get('text') or ''
            print(cid, '|', c.get('question', ''), '|', txt[:400])
