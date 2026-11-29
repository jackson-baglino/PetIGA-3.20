import json, glob, sys, re
pats = ['da_g', 'Heaviside', 'chain rule', 'expand.{0,40}time derivative', 'psi_s_t', 'phi_t\\*', 'bounds']
for pat in pats:
    for f in sorted(glob.glob('inputs/S*.json')):
        txt = open(f).read()
        for m in list(re.finditer(pat, txt))[:4]:
            s = max(0, m.start()-300); e = min(len(txt), m.end()+300)
            print('==', pat, f, m.start())
            print(txt[s:e].replace('\\n', ' '))
