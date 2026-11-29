import json, sys
for f in ['inputs/S060_claims.json', 'inputs/S055_claims.json']:
    d = json.load(open(f))
    print('#####', f, d.get('paper_id'))
    for q in d.get('questions', []):
        print('Q', q['id'], q['text'])
    for c in d['claims']:
        print('--', c['id'], 'ok=', c['quote_check']['ok'], '|', c['text'])
        print('   quote:', c['quote'])
        if 'parameter' in c:
            print('   param:', c['parameter'])
        if 'equation' in c:
            print('   eq:', c['equation'])
        for cond in c.get('conditions', []):
            print('   cond:', cond['text'])
    print('flags:', d.get('flags'))
