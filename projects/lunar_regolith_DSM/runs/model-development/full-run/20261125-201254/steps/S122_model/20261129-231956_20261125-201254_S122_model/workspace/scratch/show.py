import json
for s in ['S087']:
    d = json.load(open(f'inputs/{s}_answer.json'))
    print('RESULT:', d['result_expr'])
    print('LATEX:', d['result_latex'])
    for st in d['steps']:
        print('---', st['id'], st['title'])
        print('   L:', st['latex'][:700])
    for q in d['questions']:
        print('Q:', q if isinstance(q, str) else q['text'])
    for a in d['assumptions_used']:
        print('A:', a)
