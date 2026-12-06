import os, re
pats = ['temp0', 'S096', 'S095', 'S094', 'S093', 'S092', 'g_tl', 'round-trip', 'round trip', 'back map', 'output contract', 'grain value', 'contract']
for f in sorted(os.listdir('inputs')):
    p = os.path.join('inputs', f)
    txt = open(p, encoding='utf-8').read()
    for pat in pats:
        for m in re.finditer(re.escape(pat), txt):
            s = max(0, m.start() - 150); e = min(len(txt), m.end() + 150)
            print(f, '|', pat, '|', txt[s:e].replace('\n', ' '))
            print('---')
