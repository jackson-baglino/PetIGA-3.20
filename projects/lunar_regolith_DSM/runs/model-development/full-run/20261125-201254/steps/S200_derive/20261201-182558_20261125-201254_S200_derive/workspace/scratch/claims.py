import json, sys
sys.stdout = open('scratch/claims.txt', 'w')
for f in ['inputs/S195_claims.json', 'inputs/S196_claims.json', 'inputs/S197_claims.json']:
    d = json.load(open(f))
    print('=====', d['paper_id'])
    print('QUESTIONS:', json.dumps(d['questions'])[:1500])
    for c in d['claims']:
        ok = c.get('quote_check', {}).get('ok')
        print(c['id'], '|', c['kind'], '|', ','.join(c.get('questions', [])), '|ok' if ok else '|BAD', '|', c['text'])
