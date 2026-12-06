import json
want = {'S052': ['murphy_2005_322a-c001'], 'S061': ['murphy_2005_322a-c001'],
        'S053': ['massman_1998_f7c2-c001', 'massman_1998_f7c2-c003', 'massman_1998_f7c2-c004', 'massman_1998_f7c2-c002', 'massman_1998_f7c2-c014'],
        'S060': ['massman_1998_f7c2-c005', 'massman_1998_f7c2-c007', 'massman_1998_f7c2-c009']}
for sid, ids in want.items():
    d = json.load(open(f'inputs/{sid}_claims.json'))
    for c in d['claims']:
        if c.get('id') in ids:
            print(sid, c['id'], '| QUOTE:', c.get('quote'), '| CHECK:', json.dumps(c.get('quote_check')))
    print(sid, 'untrusted:', str(d.get('untrusted'))[:300])
