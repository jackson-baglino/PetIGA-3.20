import json, glob
want = ["yu_chen_thornton_2012-c021", "yu_chen_thornton_2012-c022", "yu_chen_thornton_2012-c083",
        "junseokkim_2012_2527-c001", "junseokkim_2012_2527-c003", "junseokkim_2012_2527-c004",
        "zhang_2016_4685-c004", "yu_chen_thornton_2012-c013", "yu_chen_thornton_2012-c065"]
for f in sorted(glob.glob("inputs/*claims.json")):
    d = json.load(open(f))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        print(f, "keys", list(items.keys())[:10])
        continue
    if items and isinstance(items[0], dict):
        print(f, "fields", list(items[0].keys()))
    for c in items:
        cid = c.get("id") or c.get("claim_id")
        if cid in want:
            print(cid, "|", {k: c[k] for k in c if k not in ("quote", "claim", "context")})
            print("   claim:", str(c.get("claim"))[:300])
