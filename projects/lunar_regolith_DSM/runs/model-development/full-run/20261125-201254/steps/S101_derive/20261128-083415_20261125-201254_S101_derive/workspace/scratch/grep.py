import json, re, sys
keys = sys.argv[1:] or ["T_off", "273.15", "contract", "grain_value", "temp0", "dT_s", "u_len"]
for fn in ["S078", "S085", "S087", "S091"]:
    txt = open(f"inputs/{fn}_answer.json").read()
    for k in keys:
        for m in re.finditer(re.escape(k), txt):
            s = max(0, m.start() - 200); e = min(len(txt), m.end() + 200)
            print(f"--- {fn} [{k}] @{m.start()}: ...{txt[s:e]}...")
