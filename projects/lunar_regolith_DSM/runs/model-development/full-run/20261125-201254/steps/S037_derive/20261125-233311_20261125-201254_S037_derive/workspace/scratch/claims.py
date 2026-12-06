import json, sys
for s in ["S021"]:
    d = json.load(open(f"inputs/{s}_claims.json"))
    print(d.get("paper_id"))
    for c in d["claims"]:
        ok = c.get("quote_check", {}).get("ok")
        print("--", c["id"].split("-")[-1], "ok=", ok, "|", c["text"][:300])
        if "equation" in c:
            print("   EQ:", c["equation"]["latex"][:200])
    print("FLAGS:", [f[:250] for f in d.get("flags", [])])
