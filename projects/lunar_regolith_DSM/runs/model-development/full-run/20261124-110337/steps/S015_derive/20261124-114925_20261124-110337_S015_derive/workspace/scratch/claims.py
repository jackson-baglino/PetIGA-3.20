import json, glob
files = sorted(glob.glob("inputs/S0*_claims.json"))
out = open("scratch/claims_out.txt", "w")
for f in files:
    d = json.load(open(f))
    out.write("===== %s %s\n" % (f, d.get("paper_id")))
    out.write("claim keys: %s\n" % list(d["claims"][0].keys()))
    for c in d["claims"]:
        qc = c.get("quote_check")
        ok = qc.get("ok") if isinstance(qc, dict) else qc
        out.write("%s ok=%s loc=%s | %s\n   Q: %s\n" % (c.get("id"), ok, c.get("location") or c.get("page") or c.get("pages"),
                  (c.get("claim") or "").replace("\n", " "), (c.get("quote") or "")[:300].replace("\n", " ")))
    out.write("--- equations\n")
    for e in d.get("equations", []) or []:
        out.write(json.dumps(e)[:600] + "\n")
    out.write("--- flags %s\n" % json.dumps(d.get("flags"))[:800])
    out.write("--- untrusted %s\n" % json.dumps(d.get("untrusted"))[:400])
out.close()
print("ok")
