import json, sys, re
files = ['S008', 'S011', 'S028', 'S035', 'S016', 'S017']
kw = ['nonlinear', 'convergen', 'tilt', 'grand.potential', 'driving force', 'supersat', 'higher.order', 'second.order', 'travel', 'kobayashi', 'large', 'lambda u', 'λ', 'linear']
for f in files:
    d = json.load(open(f'inputs/{f}_claims.json'))
    print('=====', f, d['paper_id'], [q['text'][:90] for q in d['questions']])
    for c in d['claims']:
        if not c['quote_check']['ok']:
            continue
        t = c['text']
        if any(re.search(k, t, re.I) for k in kw):
            print(c['id'].split('-')[-1], '|', t[:230])
