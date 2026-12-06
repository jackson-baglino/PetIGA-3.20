import re, glob
pats = ["phi_w", "g_w_t", "partial_t\\\\int g_w", "Theta_w", "rgm", "S228", "omitted"]
for f in sorted(glob.glob('inputs/*')):
    txt = open(f).read()
    for p in pats:
        for m in re.finditer(p, txt):
            s = max(0, m.start() - 200); e = min(len(txt), m.end() + 200)
            print(f, p, '::', txt[s:e].replace('\n', ' '))
            print('---')
