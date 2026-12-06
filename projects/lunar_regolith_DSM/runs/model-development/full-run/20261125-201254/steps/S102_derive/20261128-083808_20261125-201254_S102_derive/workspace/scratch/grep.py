import json, re, sys
keys = ["T_off", "273.15", "temp0", "share", "grain_value", "output contract", "back map", "f_i", "p_w", "deg C", "degC", "contract"]
for fn in ["S078", "S085", "S087", "S091"]:
    d = json.load(open(f"inputs/{fn}_answer.json"))
    print("=====", fn, d.get("status"))
    s = json.dumps(d)
    for q in d.get("questions", []):
        print("Q:", json.dumps(q)[:600])
    for st in d.get("steps", []):
        txt = json.dumps(st)
        if any(k in txt for k in keys):
            print("STEP", st["id"], st["title"])
            print("  why:", st["why"][:900])
            print("  latex:", st["latex"][:900])
    for sy in d.get("symbols", []):
        txt = json.dumps(sy)
        if any(k in txt for k in ["T_off", "temp0", "share", "grain", "273.15"]):
            print("SYM", txt[:300])
    for a in d.get("assumptions_used", []):
        print("A:", a[:400])
