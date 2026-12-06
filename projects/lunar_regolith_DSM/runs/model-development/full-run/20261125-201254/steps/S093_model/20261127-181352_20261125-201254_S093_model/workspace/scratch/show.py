import json, sys
for f in ['inputs/S078_answer.json', 'inputs/S085_answer.json']:
    d = json.load(open(f))
    print('=====', f)
    for s in d['steps']:
        print('--', s['id'], s['title'])
        print('  why:', s['why'])
        print('  latex:', s['latex'])
    print('ASSUMPTIONS:')
    for a in d['assumptions_used']:
        print(' ', a)
    print('QUESTIONS:')
    for q in d['questions']:
        print(' ', q if isinstance(q, str) else q['text'])
    if f.endswith('S085_answer.json'):
        print('RESULT:', d['result_expr'])
