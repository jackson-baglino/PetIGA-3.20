import json
a = json.load(open('inputs/S224_answer.json'))
print(a['status'], a['result_expr'][:600])
print(a['result_latex'])
for s in a['steps']:
    print(s['id'], s['title'], '|', s['latex'][:200])
for q in a['questions']:
    print('Q', q if isinstance(q, str) else q['text'][:400])
for f in ['S087_answer.json', 'S221_answer.json', 'S223_answer.json', 'S225_answer.json', 'S226_answer.json']:
    t = open('inputs/' + f).read()
    print(f, '1e-05' in t, '1e-5' in t, '1e-06' in t, '0.0001' in t)
p = json.load(open('inputs/parameters.json'))
print(json.dumps(p)[:1500])
