import json, sys
FILES = ['inputs/S041_answer.json', 'inputs/S042_answer.json']
SYMS = False
for f in FILES:
    d = json.load(open(f))
    print('#####', f, 'STATUS', d.get('status'))
    for s in d.get('steps', []):
        print('==', s['id'], s['title'])
        print('  why:', s['why'])
        print('  latex:', s['latex'])
        print('  printed:', s['check']['printed'][:300])
    print('ASSUMPTIONS')
    for a in d.get('assumptions_used', []):
        print(' ', a)
    print('NEGLECTED')
    for n in d.get('neglected', []):
        print(' ', n)
    print('QUESTIONS')
    for q in d.get('questions', []):
        print(' ', q)
    if SYMS:
        for s in d.get('symbols', []):
            print('SYM', s['name'], '|', s['meaning'], '|', s['units'], '|', s['typical'])
