import json, sys
sys.stdout = open('scratch/out2.txt', 'w')
d = json.load(open('inputs/S038_answer.json'))
for s in d['steps']:
    if s['id'] in ('S1', 'S10', 'S4', 'S7'):
        print('-----S038', s['id'], s['title'])
        print('why:', s['why'])
        print('latex:', s['latex'])
        print('check:', s['check'])
for s in d['symbols']:
    print('SYM038', s)
for n in d['neglected']:
    print('NEG038', n)
d = json.load(open('inputs/S039_answer.json'))
for s in d['symbols']:
    print('SYM039', s)
for s in d['steps']:
    if s['id'] in ('S3', 'S4', 'S9'):
        print('-----S039', s['id'], s['why'])
for f in ['S052', 'S053', 'S055']:
    print('=====', f)
    print(open(f'inputs/{f}_read_summary.json').read())
    c = json.load(open(f'inputs/{f}_claims.json'))
    print(type(c), list(c.keys()) if isinstance(c, dict) else len(c))
