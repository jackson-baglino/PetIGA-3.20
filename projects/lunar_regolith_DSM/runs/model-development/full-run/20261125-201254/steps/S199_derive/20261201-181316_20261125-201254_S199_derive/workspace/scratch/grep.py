import os, re, sys
pat = re.compile(sys.argv[1] if len(sys.argv) > 1 else r'S198')
for root, dirs, files in os.walk('.'):
    if '.git' in root or 'scratch' in root:
        continue
    for f in files:
        p = os.path.join(root, f)
        try:
            txt = open(p, encoding='utf-8').read()
        except Exception:
            continue
        for m in pat.finditer(txt):
            s = max(0, m.start() - 200); e = min(len(txt), m.end() + 300)
            print('==', p, m.start(), ':', txt[s:e].replace('\n', ' '))
