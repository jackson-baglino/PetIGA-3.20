import os, glob
nums = ["100", "2.4e-05", "30", "0.5539003", "1e-06", "1e-05", "0.02", "1.9582", "-7.5986", "-7.598",
        "24.7965", "-34.8477", "0.5", "15.614", "3.352", "2.5e-06", "1.598e-06", "2.508e-06", "1.5e-07",
        "0.04", "0.05", "2.5e-05", "0.008", "200000", "5e-06", "0.2235172", "eps_v", "c_ang", "ell_thin", "ell_leak"]
files = sorted(glob.glob('inputs/S*_answer.json'))
txt = {os.path.basename(f).split('_')[0]: open(f).read() for f in files}
for n in nums:
    print(n, [k for k, v in txt.items() if n in v])
# eps_v context
import re
for k, v in txt.items():
    for m in re.finditer(r'eps_v[^"]{0,80}', v):
        s = m.group(0)
        if '0.02' in s or '= 0.0' in s:
            print(k, s)
