import json, sys
ids = ['S049','S050']
for i in ids:
    d = json.load(open(f'inputs/{i}_answer.json'))
    print('=====', i, list(d.keys()))
    for k in ['task_statement','statement','status','result_expr','result_latex']:
        if k in d:
            print(f'--{k}:', d[k])
    for k in ['assumptions_used']:
        for a in d.get(k, []):
            print('  A:', a)
    for q in d.get('questions', []):
        print('  Q:', q)
    for s in d.get('steps', []):
        print('  ', s['id'], s['title'], '|', s['latex'][:400])
