import json, sys
sys.stdout = open('scratch/qc_out.txt', 'w')
want = {'S052': ['murphy_2005_322a-c001'], 'S053': ['massman_1998_f7c2-c001', 'massman_1998_f7c2-c002', 'massman_1998_f7c2-c004', 'massman_1998_f7c2-c014'],
        'S060': ['massman_1998_f7c2-c007', 'massman_1998_f7c2-c009', 'massman_1998_f7c2-c005'], 'S061': ['murphy_2005_322a-c001']}
for s, ids in want.items():
    d = json.load(open(f'inputs/{s}_claims.json'))
    print('#####', s, 'flags:', json.dumps(d.get('flags'))[:1500])
    print('untrusted:', json.dumps(d.get('untrusted'))[:500])
    for c in d['claims']:
        if c['id'] in ids:
            print('--', c['id'])
            print(json.dumps(c, indent=1, ensure_ascii=False))
