import json, glob, re, sys
pats = [r"conductiv", r"heat", r"thermal", r"temperature jump", r"anti-?trapping", r"interpolat", r"latent", r"two-sided", r"symmetric model", r"unequal diffus", r"jump"]
for fn in sorted(glob.glob("inputs/*_claims.json")):
    d = json.load(open(fn))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        if not isinstance(c, dict):
            continue
        s = json.dumps(c)
        hits = [p for p in pats if re.search(p, s, re.I)]
        if any(h in hits for h in ["conductiv", "temperature jump", "two-sided", "unequal diffus", "symmetric model"]) or ("heat" in hits and ("interpolat" in hits or "anti-?trapping" in hits or "jump" in hits)):
            print(fn, c.get("id"), "|", c.get("claim", c.get("text", ""))[:400])
            q = c.get("quote", "")
            print("   Q:", q[:500])
            print("   checked:", c.get("quote_check", c.get("checked", c.get("status"))))
