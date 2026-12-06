import json, sys
out = open('scratch/claims_dump.txt', 'w')
for fn in ['S011', 'S028', 'S035', 'S008']:
    d = json.load(open(f'inputs/{fn}_claims.json'))
    out.write(f'######## {fn} {d["paper_id"]}\n')
    for c in d['claims']:
        ok = c.get('quote_check', {}).get('ok')
        conds = '; '.join(x['text'] for x in c.get('conditions', []))
        out.write(f"[{c['id']}] ok={ok} p{c.get('page_pdf')} {c.get('questions')}\n  T: {c['text']}\n  Q: {c['quote']}\n  C: {conds}\n")
    out.write('-- equations --\n')
    for e in d.get('equations', []):
        out.write(json.dumps(e)[:400] + '\n')
print('ok')
