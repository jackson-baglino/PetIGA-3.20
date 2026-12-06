import json
for f in ['S003', 'S004', 'S005', 'S006', 'S008', 'S009', 'S010', 'S011']:
    d = json.load(open(f'inputs/{f}_claims.json'))
    out = [f"paper_id: {d['paper_id']}"]
    out.append('questions: ' + ' | '.join(q['text'] for q in d['questions']))
    out.append('flags: ' + ' | '.join(d.get('flags', []))[:2000])
    for c in d['claims']:
        ok = c.get('quote_check', {}).get('ok')
        out.append(f"{c['id']} ok={ok} p{c.get('page_pdf')} [{c.get('kind')},{c.get('basis')}] Q: {c['quote']}")
        out.append(f"    T: {c['text'][:300]}")
    out.append(f"=== equations {len(d['equations'])}")
    for e in d['equations']:
        out.append(f"({e.get('number')}) p{e.get('page_pdf')}: {e['latex'][:220]}")
    open(f'scratch/dump_{f}.txt', 'w').write('\n'.join(out))
