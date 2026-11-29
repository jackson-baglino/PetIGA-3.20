import json
for f, ids in [('S042', None), ('S043', ['S1', 'S2', 'S3', 'S12', 'S13'])]:
    d = json.load(open('inputs/%s_answer.json' % f))
    print('=====', f)
    print('RESULT:', d['result_expr'][:3000])
    for st in d['steps']:
        if ids is None or st['id'] in ids:
            print('[STEP]', st['id'], st['title'])
            print('  why:', st['why'])
            print('  op:', st['operation'])
            print('  latex:', st['latex'])
            print('  check:', st['check']['printed'])
    for a in d['assumptions_used']:
        print('[A]', a)
    for q in d['questions']:
        print('[Q]', q)
    for s in d['symbols']:
        if s['name'] in ('kappa_p', 's_k', 'tau_g', 'tau_i', 'M_ra', 'psi', 'k_lin', 's'):
            print('[SYM]', s)
    print([s['name'] for s in d['symbols']])
