import json
for f in ['S039', 'S043']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    print('=====', f)
    print('RESULT:', d['result_expr'])
    print('LATEX:', d['result_latex'][:3000])
    for a in d['assumptions_used']:
        print('  ', a[:400])
    for s in d['steps']:
        print('--', s['id'], s['title'], '|', s['latex'][:500])
