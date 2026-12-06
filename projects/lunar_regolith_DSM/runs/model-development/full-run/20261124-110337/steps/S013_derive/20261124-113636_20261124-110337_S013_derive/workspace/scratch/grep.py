import json, glob
for f in sorted(glob.glob("inputs/S0*_claims.json")):
    d = json.load(open(f))
    for c in d["claims"]:
        cid = c.get("id", "")
        if not any(k in cid for k in ["kaempfer", "moure", "chadwick"]):
            continue
        eq = c.get("equation") or {}
        if not eq:
            continue
        print(cid, "| p", c.get("page_pdf"), "|", c.get("location"), "| ok", c.get("quote_check", {}).get("ok"))
        print("   ", c["text"][:250])
        print("   ", eq.get("latex", "")[:300], "| no.", eq.get("number"))
