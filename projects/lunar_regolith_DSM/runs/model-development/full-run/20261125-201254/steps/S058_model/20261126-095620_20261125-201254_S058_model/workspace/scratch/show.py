import json, sys
NAMES = ['S049']
for name in NAMES:
    d = json.load(open(f'inputs/{name}_answer.json'))
    print('=====', name, d['status'])
    print('RESULT_LATEX:', d['result_latex'][:3000])
    for s in d['steps']:
        print('--', s['id'], s['title'])
        print('   why:', s['why'])
        print('   latex:', s['latex'])
        print('   printed:', s['check']['printed'][:600])
    print('ASSUMPTIONS:', d['assumptions_used'])
    for q in d['questions']:
        print('Q:', q if isinstance(q, str) else q['text'])
