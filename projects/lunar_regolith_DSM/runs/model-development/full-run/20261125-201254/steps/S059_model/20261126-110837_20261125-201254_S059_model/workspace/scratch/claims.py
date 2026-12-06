import json, sys
sys.stdout = open('scratch/out_claims.txt', 'w')
for f in ['S052', 'S053', 'S055']:
    c = json.load(open(f'inputs/{f}_claims.json'))
    print('=====', f, c['paper_id'], 'made', c['made'], 'tool', c['tool'])
    print('untrusted:', c['untrusted'])
    print('flags:', c['flags'])
    for cl in c['claims']:
        print('---', json.dumps(cl)[:1800])
