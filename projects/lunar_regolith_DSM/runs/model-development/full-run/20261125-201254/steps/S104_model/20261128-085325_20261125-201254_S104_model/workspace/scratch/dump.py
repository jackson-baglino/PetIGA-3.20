import json, sys
d = json.load(open('inputs/S085_answer.json'))
for s in d['symbols']:
    print('SYM', s['name'], '|', s['meaning'], '|', s['units'], s['typical'])
for s in d['steps']:
    print('STEP', s['id'], s['title'])
    print('  why:', s['why'])
    print('  latex:', s['latex'])
print('ASSUME', d['assumptions_used'])
print('Q', d['questions'])
for f in ['S060', 'S076', 'S080', 'S083', 'S084']:
    c = json.load(open('inputs/%s_claims.json' % f))
    r = json.load(open('inputs/%s_read_summary.json' % f))
    print('READ', f, json.dumps(r)[:400])
    cl = c.get('claims', c) if isinstance(c, dict) else c
    if isinstance(c, dict):
        print('  keys', list(c.keys()))
    for x in (cl if isinstance(cl, list) else []):
        print('  CLAIM', x.get('id'), x.get('quote_check', x.get('checked', '')), '|', str(x.get('claim', ''))[:160], '| Q:', str(x.get('quote', ''))[:160])
