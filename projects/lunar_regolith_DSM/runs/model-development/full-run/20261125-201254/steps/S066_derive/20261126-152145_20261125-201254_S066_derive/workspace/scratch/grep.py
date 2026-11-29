import os, re, sys
pats = ['degenera', 'gas fraction', 'gas-fraction', 'singular', 'initial-ice', 'initial ice mass', 'tolerance']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            for m in re.finditer(re.escape(pat), txt):
                s = max(0, m.start() - 300); e = min(len(txt), m.end() + 300)
                print('==', p, pat, m.start())
                print(txt[s:e].replace('\\n', ' '))
