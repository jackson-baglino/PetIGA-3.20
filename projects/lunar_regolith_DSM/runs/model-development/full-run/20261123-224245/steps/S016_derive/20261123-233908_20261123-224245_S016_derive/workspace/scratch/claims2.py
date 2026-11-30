import json, glob
for f in ["inputs/S004_claims.json"]:
    d = json.load(open(f))
    for c in d["claims"]:
        if not c.get("quote_check", {}).get("ok"):
            continue
        txt = (c["text"] + json.dumps(c.get("equation"))).lower()
        if not any(k in txt for k in ["angle", "wett", "cos", "solid"]):
            continue
        eq = c.get("equation") or {}
        print(c["id"], "| p", c.get("page_pdf"), "|", c.get("location"))
        print("  T:", c["text"][:300])
        print("  Q:", c["quote"])
        if eq:
            print("  EQ", eq.get("number"), ":", eq.get("latex"))
