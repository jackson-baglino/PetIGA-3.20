import json, sys
sys.stdout = open('scratch/peek_out.txt', 'w')
for s in ['S050', 'S071', 'S031']:
    d = json.load(open(f'inputs/{s}_answer.json'))
    print('#####', s, list(d.keys()))
    for k in ['status', 'result_expr', 'result_latex', 'questions', 'assumptions_used']:
        print(k, ':', json.dumps(d.get(k), ensure_ascii=False)[:3000])
    for st in d.get('steps', []):
        print('  ', st['id'], st['title'], '|', st['latex'][:400])
