import json, sys
fn = 'inputs/S021_claims.json'
d = json.load(open(fn))
print('PAPER', d['paper_id'])
for c in d['claims']:
    ok = c.get('quote_check', {}).get('ok')
    eq = c.get('equation') or {}
    par = c.get('parameter') or {}
    print(f"[{c['id']}] ok={ok} p{c.get('page_pdf')} {c.get('location')}")
    print('   T:', c['text'])
    if eq: print('   EQ:', eq.get('latex'))
    if par: print('   PAR:', par)
    if c.get('conditions'):
        for k in c['conditions']:
            print('   cond:', k.get('text'))
print('FLAGS', json.dumps(d.get('flags'), indent=0)[:4000])
print('UNTRUSTED', json.dumps(d.get('untrusted'))[:2000])
