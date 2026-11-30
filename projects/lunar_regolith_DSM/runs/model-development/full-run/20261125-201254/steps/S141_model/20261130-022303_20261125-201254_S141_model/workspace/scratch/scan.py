import json, glob, re
files = sorted(glob.glob('inputs/S*_answer.json'))
keys = ['gP_n', 'gpsi_n', 'N_pr', 'G_n', 'lam_c', 'tau_S041', 'tau_phi', 'F_wet', 'eps_rho', 'rho_fl',
        's_bar', 'Q_s', 'G_lim', 'delta_a**2/W**2', 'grad_pore_mask', '|\\nabla P_m|']
for f in files:
    d = json.load(open(f))
    txt = open(f).read()
    syms = [s['name'] for s in d.get('symbols', [])]
    print('==', f, 'status', d.get('status'))
    print('   symbols:', syms)
    hits = {k: txt.count(k) for k in keys if k in txt}
    print('   hits:', hits)
