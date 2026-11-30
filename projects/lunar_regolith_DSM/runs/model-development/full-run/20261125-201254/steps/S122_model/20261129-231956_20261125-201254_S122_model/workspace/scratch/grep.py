import os, re
PATS = [r'S121', r'Q1 answer', r'H3']
ctx = 300
for pat in PATS:
    print('######', pat)
    for root, dirs, files in os.walk('inputs'):
        for f in sorted(files):
            p = os.path.join(root, f)
            s = open(p, encoding='utf-8').read()
            for m in re.finditer(pat, s):
                a = max(0, m.start() - ctx); b = min(len(s), m.end() + ctx)
                print('==', p, m.start(), ':', s[a:b].replace('\n', ' '))
