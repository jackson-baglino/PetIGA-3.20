import json
out = open("scratch/claims.txt", "w")
for fn in ["inputs/S196_claims.json", "inputs/S197_claims.json", "inputs/S195_claims.json"]:
    d = json.load(open(fn))
    items = d["claims"]
    for c in items:
        cid = c.get("id") or c.get("claim_id")
        txt = c.get("claim") or c.get("text") or ""
        out.write("%s | %s\n" % (cid, txt[:230]))
out.close()
print("written")
