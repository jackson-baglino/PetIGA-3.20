import json, sys
for n in ['S071']:
    d = json.load(open(f'inputs/{n}_answer.json'))
    print('=' * 30, n)
    print('RESULT_EXPR:', d['result_expr'])
    print('LATEX:', d['result_latex'])
    for s in d['steps']:
        print('--', s['id'], s['title'])
        print('   why:', s['why'])
        print('   latex:', s['latex'])
        print('   printed:', s['check']['printed'][:600])
    print('ASSUMPTIONS:')
    for a in d['assumptions_used']:
        print('  ', a)
    print('QUESTIONS:')
    for q in d['questions']:
        print('  ', q if isinstance(q, str) else q['text'])
