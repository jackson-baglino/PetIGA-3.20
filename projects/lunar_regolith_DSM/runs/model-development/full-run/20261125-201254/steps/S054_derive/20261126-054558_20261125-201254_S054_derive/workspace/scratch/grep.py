import os, re, sys
keys = sys.argv[1:] if len(sys.argv) > 1 else ["eps_grad", "eps_fl", "C_vol", "J_at_c", "dpsi_w", "gphi_mag", "gpsi_mag", "gpsis_mag", "gp_tilt", "elements_per_length", "derive_v3", "G_lim", "eps_v", "initial", "f_ice0"]
for root, dirs, files in os.walk("inputs"):
    for f in sorted(files):
        p = os.path.join(root, f)
        s = open(p).read()
        for k in keys:
            for m in re.finditer(re.escape(k), s):
                a = max(0, m.start() - 200); b = min(len(s), m.end() + 300)
                print("==", f, k, ":", s[a:b].replace("\n", " "))
                break
