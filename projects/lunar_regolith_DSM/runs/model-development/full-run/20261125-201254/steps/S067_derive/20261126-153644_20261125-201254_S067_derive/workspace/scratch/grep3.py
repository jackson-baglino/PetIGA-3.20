import os, re
pats = [r'\b24\b', r'2\.4e-05', r'ell_p', r'10 um', r'10 \\\\mu']
for root, dirs, files in os.walk('inputs'):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p).read()
        for pat in pats:
            ms = list(re.finditer(pat, txt))
            for m in ms[:3]:
                s = max(0, m.start() - 250); e = min(len(txt), m.end() + 250)
                print('==', f, pat, ':', txt[s:e].replace('\n', ' '))
            if len(ms) > 3:
                print('== ...', f, pat, len(ms), 'hits')
