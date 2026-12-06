import json, glob
for f in sorted(glob.glob("inputs/S0*_answer.json")) + sorted(glob.glob("inputs/*choice.json")):
    d = json.load(open(f))
    print("=====", f, d.get("status"))
    print("RESULT:", d.get("result_expr"))
    for s in d.get("symbols", []):
        if "rho_vs" in s.get("name", "") or "rho_vs" in s.get("meaning", "") or s.get("name") == "T":
            print("  SYM:", s)
    for q in d.get("questions", []):
        t = q if isinstance(q, str) else q.get("text")
        if "rho_vs" in t or "ASHRAE" in t or "degC" in t or "unit" in t.lower():
            print("  Q:", t)
    txt = json.dumps(d)
    print("  count rho_vs:", txt.count("rho_vs"), " count ASHRAE:", txt.count("ASHRAE"))
