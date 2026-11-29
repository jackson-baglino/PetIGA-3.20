import os, re, sys
pats = sys.argv[1:] if len(sys.argv) > 1 else ['eps_rho', 'delta_a', 'epsilon_\\\\rho', '24 um', '24 \\\\mu', 'S066', 'R = 24', 'R=24']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            for m in re.finditer(pat, txt):
                s = max(0, m.start() - 300); e = min(len(txt), m.end() + 300)
                print('==', p, pat, ':', txt[s:e].replace('\n', ' '))
                print()
