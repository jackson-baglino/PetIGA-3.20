import json, sys, re
f = sys.argv[1]
d = json.load(open(f"inputs/{f}_claims.json"))
print("Questions:", d.get("questions"))
for c in d["claims"]:
    qc = c["quote_check"]
    print("--", c["id"], "ok=", qc.get("ok"), "p", c.get("page_pdf"), c.get("location"))
    print("   T:", c["text"][:500])
