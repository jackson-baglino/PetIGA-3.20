import json, sys
for f in ["S008", "S011", "S028", "S035"]:
    d = json.load(open(f"inputs/{f}_claims.json"))
    s = json.load(open(f"inputs/{f}_read_summary.json"))
    print("=====", f, json.dumps(s)[:600])
    if isinstance(d, dict):
        print("keys:", list(d.keys()))
        cl = d.get("claims", d)
    else:
        cl = d
    print("n claims", len(cl))
    if len(cl):
        c0 = cl[0]
        print("claim keys:", list(c0.keys()) if isinstance(c0, dict) else type(c0))
