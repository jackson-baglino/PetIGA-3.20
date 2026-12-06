import json, glob, re, sys
pat = re.compile(r"latent|heat equation|thermal conductiv|heat capacity|specific heat|energy equation|heat transport|thermal diffusiv", re.I)
for f in sorted(glob.glob("inputs/S00*_claims.json")):
    d = json.load(open(f))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        if not isinstance(c, dict):
            continue
        s = json.dumps(c)
        if pat.search(s):
            print("----", f, c.get("id") or c.get("claim_id"))
            print(json.dumps(c, indent=0)[:1500])
