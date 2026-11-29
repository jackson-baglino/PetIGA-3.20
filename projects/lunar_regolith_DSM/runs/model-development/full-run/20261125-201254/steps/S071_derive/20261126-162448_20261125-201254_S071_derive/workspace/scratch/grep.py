import os, re, sys
pats = ["eps_chi", "delta_a", "tau_acc", "tau_ro", "dt_ro", "f_th", "eps_rho", "tau_m", "P_def", "f_s", "epsilon_\\\\chi", "S070", "gas factor", "clamp"]
for f in sorted(os.listdir("inputs")):
    txt = open(os.path.join("inputs", f)).read()
    for p in pats:
        for m in re.finditer(re.escape(p), txt):
            s = max(0, m.start() - 150); e = min(len(txt), m.end() + 150)
            print(f, "|", p, "|", txt[s:e].replace("\n", " "))
            break
