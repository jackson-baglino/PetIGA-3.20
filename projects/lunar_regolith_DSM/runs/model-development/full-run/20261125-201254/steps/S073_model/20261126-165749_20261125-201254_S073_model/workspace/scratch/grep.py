import os, re
PATS = [l.strip() for l in open('scratch/grep_pats.txt') if l.strip()]
out = []
for f in sorted(os.listdir('inputs')):
    p = os.path.join('inputs', f)
    txt = open(p, encoding='utf-8', errors='replace').read()
    for pat in PATS:
        for m in re.finditer(pat, txt):
            s = max(0, m.start() - 250); e = min(len(txt), m.end() + 250)
            out.append(f'--- {f} [{pat}] @{m.start()}: ' + txt[s:e].replace('\n', ' '))
open('scratch/grep_out.txt', 'w').write('\n'.join(out))
print(len(out))
