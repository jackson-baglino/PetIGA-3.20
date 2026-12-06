import json, glob, os
for path in sorted(glob.glob('inputs/S0*_answer.json')) + ['inputs/S031_choice.json']:
    d = json.load(open(path))
    out = []
    out.append('===== %s %s' % (path, d.get('status')))
    out.append('RESULT_EXPR: ' + str(d.get('result_expr', '')))
    out.append('RESULT_LATEX: ' + str(d.get('result_latex', '')))
    for s in d.get('steps', []):
        out.append('-- %s %s' % (s['id'], s['title']))
        out.append('   why: ' + s['why'])
        out.append('   latex: ' + s['latex'])
        out.append('   check: ' + s['check']['printed'])
    out.append('ASSUMPTIONS: ' + json.dumps(d.get('assumptions_used')))
    for q in d.get('questions', []):
        out.append('Q: ' + (q if isinstance(q, str) else q.get('text')))
    if 'steps' not in d:
        out.append(json.dumps(d, indent=1))
    name = os.path.basename(path).replace('.json', '.txt')
    open('scratch/' + name, 'w').write('\n'.join(out))
    print(name)
# claims
for path in sorted(glob.glob('inputs/S0*_claims.json')) + sorted(glob.glob('inputs/S0*_read_summary.json')):
    d = json.load(open(path))
    print('=====', path)
    print(json.dumps(d)[:600])
