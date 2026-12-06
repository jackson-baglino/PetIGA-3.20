import json, sys
keys = sys.argv[1:] if len(sys.argv) > 1 else ["chadwick", "moure_fu", "kaempfer"]
for f in ["inputs/S003_claims.json", "inputs/S005_claims.json", "inputs/S008_claims.json"]:
    d = json.load(open(f))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        if not isinstance(c, dict):
            continue
        cid = str(c.get("id", c.get("claim_id", "")))
        if any(k in cid for k in keys):
            ok = c.get("quote_check", {})
            print("==", f, cid, "| ok:", ok.get("ok") if isinstance(ok, dict) else ok, "| page:", c.get("page"))
            for k in ("claim", "quote", "equation", "equation_number", "notes"):
                if k in c:
                    print("  ", k, ":", c[k])
