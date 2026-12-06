import json, sys, glob
sys.stdout = open("scratch/claims_out.txt", "w")
for f in sorted(glob.glob("inputs/*read_summary.json")):
    print(f, open(f).read())
for f in sorted(glob.glob("inputs/S0*_claims.json")):
    d = json.load(open(f))
    print("=====", f, type(d))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        print(list(items.keys())[:20])
        continue
    if items:
        print("keys:", list(items[0].keys()))
    for c in items:
        print(c.get("id"), "| p", c.get("page"), "|", (c.get("claim") or c.get("text") or "")[:300])
        q = c.get("quote")
        if q: print("    Q:", q[:300])
        for k in ("equation", "equations", "eq", "note"):
            if c.get(k): print("    ", k, ":", str(c.get(k))[:400])
