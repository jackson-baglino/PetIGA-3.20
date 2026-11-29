import os, re
pats = ['delta_a', 'S064', 'eps_rho', 'rho_vout', 'choice', 'S05[1-9]', 'S06[0-4]', 'Q5', 'passing']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            ms = [m.start() for m in re.finditer(pat, txt)]
            if ms:
                print(p, pat, len(ms), '|', txt[max(0, ms[0]-80):ms[0]+120].replace('\n', ' '))
