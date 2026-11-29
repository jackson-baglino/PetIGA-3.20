import json
for fn in ["inputs/S060_claims.json", "inputs/S061_claims.json"]:
    d = json.load(open(fn))
    print("=====", fn, list(d.keys()))
    for c in d.get("claims", []):
        cid = c.get("id", "")
        if cid.endswith(("c001", "c007", "c003", "c004", "c006", "c020")):
            print(json.dumps(c, indent=1)[:1500])
            print("--")
