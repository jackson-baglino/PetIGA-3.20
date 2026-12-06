import json
cfg = open('scratch/steps_cfg.txt').read().split()
f, which = cfg[0], cfg[1]
d = json.load(open('inputs/' + f + '_answer.json'))
if which == 'steps':
    for s in d['steps']:
        print('==', s['id'], s['title'])
        print('WHY', s['why'])
        print('LATEX', s['latex'])
        print('PRINTED', s['check']['printed'])
elif which == 'misc':
    print('RESULT', d['result_expr'])
    print('ASSUME', '\n'.join(d['assumptions_used']))
    for n in d['neglected']:
        print('NEG', n['effect'], '::', n['why'])
    for q in d['questions']:
        print('Q', q if isinstance(q, str) else q['text'])
elif which == 'sym':
    for s in d['symbols']:
        print(s['name'], '|', s['meaning'], '|', s['units'], '|', s['typical'])
