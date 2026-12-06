import json, glob
keys = ["heat", "latent", "energy", "conductiv", "temperature", "thermal", "capacity"]
for f in sorted(glob.glob("inputs/S0*_claims.json")):
    d = json.load(open(f))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        s = json.dumps(c)
        if any(k in s.lower() for k in keys):
            print(f, "|", c.get("id"), "|", c.get("page"), "|", c.get("claim", "")[:300], "| Q:", c.get("quote", "")[:200])
            print()
for f in sorted(glob.glob("inputs/*read_summary.json")):
    print(open(f).read())
