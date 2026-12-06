import json
out = []
for sid in ['S052', 'S053', 'S055', 'S060', 'S061']:
    d = json.load(open(f'inputs/{sid}_claims.json'))
    rs = json.load(open(f'inputs/{sid}_read_summary.json'))
    out.append(f'##### {sid} summary: {json.dumps(rs)[:600]}')
    if isinstance(d, dict):
        keys = list(d.keys())
        out.append(f'keys: {keys}')
        claims = d.get('claims', d)
    else:
        claims = d
    for c in claims:
        if isinstance(c, dict):
            cid = c.get('id') or c.get('claim_id')
            q = c.get('quote', '')
            st = c.get('statement', c.get('claim', ''))
            ok = {k: v for k, v in c.items() if k not in ('quote', 'statement', 'claim', 'id')}
            out.append(f'{sid}:{cid} | {st[:300]} | QUOTE: {q[:400]} | {json.dumps(ok)[:300]}')
open('scratch/claims_out.txt', 'w').write('\n'.join(out))
print(len(out))
