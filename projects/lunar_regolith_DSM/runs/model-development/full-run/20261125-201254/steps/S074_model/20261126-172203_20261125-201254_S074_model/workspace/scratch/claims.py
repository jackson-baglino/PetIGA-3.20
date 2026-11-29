import json, sys
sys.stdout = open('scratch/claims_out.txt', 'w')
for s in ['S052', 'S053', 'S055', 'S060', 'S061']:
    d = json.load(open(f'inputs/{s}_claims.json'))
    print('#####', s, list(d.keys()) if isinstance(d, dict) else type(d))
    print(json.dumps(json.load(open(f'inputs/{s}_read_summary.json'))))
    cl = d['claims'] if isinstance(d, dict) else d
    for c in cl:
        qc = c.get('quote_check', {})
        print('--', c.get('id'), 'ok=', qc.get('ok'))
        print('   QUOTE:', c.get('quote'))
        for k in c:
            if k not in ('quote', 'id', 'quote_check', 'conditions', 'questions', 'page_pdf', 'location', 'basis'):
                print('   ', k, ':', json.dumps(c[k])[:400])
