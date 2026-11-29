import os, re
keys = ["G_lim", "S073", "S077", "enhanced", "eps_v", "sigma_v", "limiter", "tensor", "normal diffusivity", "rate field"]
for f in sorted(os.listdir("inputs")):
    txt = open(os.path.join("inputs", f)).read()
    for k in keys:
        for m in re.finditer(re.escape(k), txt):
            s = max(0, m.start() - 150); e2 = min(len(txt), m.end() + 150)
            print(f, "|", k, "|", txt[s:e2].replace("\n", " "))
            print("--")
