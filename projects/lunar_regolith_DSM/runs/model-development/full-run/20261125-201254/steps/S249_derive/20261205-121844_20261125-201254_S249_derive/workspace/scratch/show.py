import json, sys
sys.stdout = open('scratch/show_out.txt', 'w')
for f in ['inputs/S223_answer.json', 'inputs/S202_answer.json']:
    d = json.load(open(f))
    print('#########', f)
    print('RESULT', d['result_latex'][:1500])
    for s in d['steps']:
        print('==', s['id'], s['title'])
        print('  why:', s['why'])
        print('  latex:', s['latex'])
        print('  check:', s['check']['printed'][:400])
    print('ASSUMPTIONS')
    for a in d['assumptions_used']:
        print(' ', a)
    print('NEGLECTED')
    for a in d['neglected']:
        print(' ', a['effect'], '|', a['why'])
    print('QUESTIONS')
    for q in d['questions']:
        print(' ', q if isinstance(q, str) else q['text'])
