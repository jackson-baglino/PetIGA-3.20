import json, glob, re
pats = re.compile(r"almgren|ohno|two-sided|unequal|different diffusiv|diffusivities|c076|kaempfer_plapp_2009-c07|kaempfer_plapp_2009-c02[3-9]|harmonic|interpolation of|thermal diffus", re.I)
for fn in sorted(glob.glob("inputs/*_claims.json")):
    d = json.load(open(fn))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        if not isinstance(c, dict):
            continue
        s = json.dumps(c)
        if pats.search(s):
            print(fn, c.get("id"), "|", c.get("claim", c.get("text", ""))[:500])
            print("   Q:", c.get("quote", "")[:300])
            ck = c.get("quote_check", c.get("checked"))
            print("   ok:", ck.get("ok") if isinstance(ck, dict) else ck)
# keys of one claim
fn = sorted(glob.glob("inputs/*_claims.json"))[0]
d = json.load(open(fn))
print(type(d), list(d.keys())[:10] if isinstance(d, dict) else None)
