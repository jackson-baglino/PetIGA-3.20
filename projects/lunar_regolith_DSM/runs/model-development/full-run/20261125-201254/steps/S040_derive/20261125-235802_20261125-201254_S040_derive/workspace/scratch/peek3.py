import json
d = json.load(open('inputs/S008_claims.json'))
out = open('scratch/s008_claims.txt', 'w')
for c in d['claims']:
    ok = c.get('quote_check', {}).get('ok')
    conds = '; '.join(x['text'] for x in c.get('conditions', []))
    out.write(f"[{c['id'].replace('echebarria_2004_5e35-','')}] ok={ok} p{c.get('page_pdf')} {c.get('questions')}\n  T: {c['text']}\n  C: {conds[:300]}\n")
out2 = open('scratch/s008_eqs.txt', 'w')
for e in d.get('equations', []):
    out2.write(f"({e.get('number')}) p{e.get('page_pdf')} {e['latex'][:500]}\n")
print([q['id'] + ': ' + q['text'] for q in d['questions']])
