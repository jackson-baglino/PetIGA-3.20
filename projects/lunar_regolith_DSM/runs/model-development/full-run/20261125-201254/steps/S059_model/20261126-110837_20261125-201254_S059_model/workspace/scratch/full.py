import json, sys
sys.stdout = open('scratch/out_S050.txt', 'w')
i = 'S050'
d = json.load(open(f'inputs/{i}_answer.json'))
for s in d['symbols']:
    print('SYM', s)
for s in d['steps']:
    print('-----', s['id'], s['title'])
    print('why:', s['why'])
    print('from:', s['from'], 'op:', s['operation'])
    print('latex:', s['latex'])
    print('check:', s['check'])
for n in d['neglected']:
    print('NEG', n)
