import json, glob
pats = ["chadwick", "yang_2023_b568"]
for f in sorted(glob.glob("inputs/S0*_claims.json")):
    d = json.load(open(f))
    for c in d["claims"]:
        if not any(p in c["id"] for p in pats):
            continue
        if not c.get("quote_check", {}).get("ok"):
            print(c["id"], "NOT OK")
            continue
        eq = c.get("equation") or {}
        print(c["id"], "| p", c.get("page_pdf"), "|", c.get("location"))
        print("  T:", c["text"][:300])
        print("  Q:", c["quote"])
        if eq:
            print("  EQ", eq.get("number"), ":", eq.get("latex"))
