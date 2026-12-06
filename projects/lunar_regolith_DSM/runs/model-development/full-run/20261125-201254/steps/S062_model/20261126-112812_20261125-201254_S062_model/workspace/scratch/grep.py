import os, re
pats = ["S05[4-9]", "r_phi", "eps_grad", "q_phi", "A_psi", "S06[01]"]
for root, dirs, files in os.walk("inputs"):
    for f in sorted(files):
        p = os.path.join(root, f)
        txt = open(p, encoding="utf-8").read()
        for pat in pats:
            for m in re.finditer(pat, txt):
                s = max(0, m.start() - 150); e = min(len(txt), m.end() + 150)
                print(f"== {p} [{pat}] @{m.start()}: ...{txt[s:e]!r}...")
