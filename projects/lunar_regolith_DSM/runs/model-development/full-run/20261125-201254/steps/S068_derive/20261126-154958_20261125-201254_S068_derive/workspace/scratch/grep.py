import os, re, sys
pats = ['delta_a', 'eps_rho', 'f_th', 'route', 'leak', 'round-off', 'roundoff', 'S067', 'S066', 'threshold', 'Q3', 'item']
for root, dirs, files in os.walk('inputs'):
    for f in files:
        p = os.path.join(root, f)
        txt = open(p, encoding='utf-8', errors='replace').read()
        for pat in pats:
            for m in re.finditer(re.escape(pat), txt):
                s = max(0, m.start()-150); e = min(len(txt), m.end()+150)
                print(f'--- {p} [{pat}] @{m.start()}: ' + txt[s:e].replace('\n', ' '))
