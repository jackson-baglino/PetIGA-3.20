import json, sys, re
for fn in ['S078', 'S085', 'S091']:
    d = json.load(open(f'inputs/{fn}_answer.json'))
    print('=====', fn, d.get('status'))
    print('RESULT:', d['result_expr'][:2500])
    for s in d['steps']:
        txt = json.dumps(s)
        if re.search(r'psi_s|contract|back map|R_psi|grain value|grain_value', txt):
            print('--', s['id'], s['title'])
            print('   why:', s['why'][:700])
            print('   latex:', s['latex'][:700])
    for q in d.get('questions', []):
        print('Q:', json.dumps(q)[:600])
