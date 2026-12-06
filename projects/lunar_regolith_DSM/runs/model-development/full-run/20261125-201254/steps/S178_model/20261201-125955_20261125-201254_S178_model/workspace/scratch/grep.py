import json, re, sys
pats = ["3.361208", "S048", "0.5539003", "24.7965", "3.352", "2.4e-05", "1.5e-07", "0.008", "2.5e-4", "2.5\\times10^{-4}", "10^{-4}", "1e-4"]
import os
for f in sorted(os.listdir("inputs")):
    if not f.endswith("answer.json"):
        continue
    txt = open(os.path.join("inputs", f)).read()
    for p in pats:
        for m in re.finditer(re.escape(p), txt):
            s = max(0, m.start() - 80); e = min(len(txt), m.end() + 80)
            print(f, "|", p, "|", txt[s:e].replace("\n", " "))
            break
