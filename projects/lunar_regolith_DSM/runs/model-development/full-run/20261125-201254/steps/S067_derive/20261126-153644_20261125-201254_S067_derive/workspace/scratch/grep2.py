import os, re
pats = ['ancellation', 'round-off', 'roundoff', 'floor', 'eps_', 'nitial ice', 'nitial-ice', 'radius', 'gas factor', 'leak']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        if 'claims' in f:
            continue
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            ms = list(re.finditer(pat, txt))
            for m in ms[:4]:
                s = max(0, m.start() - 200); e = min(len(txt), m.end() + 200)
                print('==', f, pat, ':', txt[s:e].replace('\n', ' '))
            if len(ms) > 4:
                print('== ...', f, pat, len(ms), 'hits')
