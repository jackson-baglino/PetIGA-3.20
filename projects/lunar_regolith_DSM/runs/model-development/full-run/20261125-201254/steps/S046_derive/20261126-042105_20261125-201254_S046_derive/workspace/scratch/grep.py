import os, sys, json, re
pats = ['S045', 'S044', 'wall energ', 'contact angle']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            for m in re.finditer(re.escape(pat), txt, flags=re.I):
                s = max(0, m.start()-150); e = min(len(txt), m.end()+150)
                print(f'--- {p} [{pat}] @{m.start()}:', txt[s:e].replace('\n', ' '))
