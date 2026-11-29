import json
for f in ['S048', 'S049', 'S043']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    print('=====', f)
    print('RESULT_LATEX', d['result_latex'][:3000])
    for s in d['steps']:
        print(s['id'], s['title'], '::', s['latex'][:600])
    for q in d['questions']:
        print('Q', q if isinstance(q, str) else q['text'][:800])
