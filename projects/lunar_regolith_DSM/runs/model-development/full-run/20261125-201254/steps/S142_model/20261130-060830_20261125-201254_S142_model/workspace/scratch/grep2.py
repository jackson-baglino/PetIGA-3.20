import os, re
files = sorted(os.listdir('inputs'))
pats = [r'3\.36\d*', r'G_g[^,]{0,120}', r'S091[^"]{0,80}', r'S085[^"]{0,80}']
for f in files:
    t = open(os.path.join('inputs', f)).read()
    for p in pats:
        for mm in list(re.finditer(p, t))[:6]:
            print(f, '|', mm.group(0)[:160])
