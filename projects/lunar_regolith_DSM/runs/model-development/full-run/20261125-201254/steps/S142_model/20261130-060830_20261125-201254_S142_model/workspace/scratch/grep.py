import os, re, json, sys
files = sorted(f for f in os.listdir('inputs') if f.endswith('.json') or f.endswith('.md'))
texts = {f: open(os.path.join('inputs', f)).read() for f in files}
m = json.load(open('inputs/S123_model.json'))
terms = sys.argv[1:] if len(sys.argv) > 1 else None
if terms is None:
    for p in m['params']:
        if 'value' in p:
            v = p['value']
            cands = {repr(v), str(v), ('%g' % v), ('%.10g' % v)}
            hits = [f for f, t in texts.items() if f.endswith('answer.json') and any(c in t for c in cands)]
            nhits = [f for f, t in texts.items() if f.endswith('answer.json') and re.search(r'\b' + re.escape(p['name']) + r'\b', t)]
            print(p['name'], v, p.get('source'), '| value in:', hits, '| name in:', nhits)
for f, t in texts.items():
    for k in ['S091', 'S085', 'S138', 'S140', 'S141', 'S134']:
        pass
print('--- key phrases')
for f, t in texts.items():
    for k in ['W**2*chi', 'eps_chi', 'J_k*(1 - k_a/k_i)', 'G_g', 'tau_S041', 'N_pr', 'grT_x', 'eps_rho', 'rho_fl', 's_bar', 'Q_s', 'a_e', 'cos_theta', 'C_g', 'T_0']:
        if k in t and f.endswith('answer.json'):
            print(k, '->', f)
