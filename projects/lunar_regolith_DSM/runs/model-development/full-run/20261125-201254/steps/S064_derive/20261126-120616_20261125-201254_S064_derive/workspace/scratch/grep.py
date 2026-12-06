import os, re, sys
pats = ['delta_a', 'S063', 'S062', 'cancellation', 'psi-based', 'S061', 'S060', 'Fourteau', 'tightening', 'choice']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            for m in re.finditer(re.escape(pat), txt):
                s = max(0, m.start()-150); e = min(len(txt), m.end()+150)
                print(f, '|', pat, '|', txt[s:e].replace('\n', ' '))
                print('---')
