import os, sys, re
pats = ['S136', 'S134']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p, encoding='utf-8', errors='replace').read()
        for pat in pats:
            for m in re.finditer(pat, txt):
                s = max(0, m.start()-150); e = min(len(txt), m.end()+150)
                print(f'{f} [{pat}] ...{txt[s:e]!r}...')
