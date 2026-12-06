import json, sys
for f in ['S139_answer.json', 'S135_answer.json']:
    d = json.load(open('inputs/' + f))
    print('=====', f, d['status'])
    print('RESULT', d['result_expr'][:1500])
    for s in d['steps']:
        print('--', s['id'], s['title'])
        print('   why:', s['why'][:600])
        print('   eq:', s['latex'][:500])
    print('ASSUMP', d['assumptions_used'])
    for n in d['neglected']:
        print('NEG', n['effect'][:200], '|', n['why'][:300])
    for q in d['questions']:
        print('Q', str(q)[:500])
