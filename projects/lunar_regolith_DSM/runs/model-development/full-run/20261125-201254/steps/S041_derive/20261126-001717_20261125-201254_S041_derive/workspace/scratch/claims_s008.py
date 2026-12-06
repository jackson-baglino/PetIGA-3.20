import json
out = []
for f in ["S008", "S035"]:
    d = json.load(open(f"inputs/{f}_claims.json"))
    out.append(f"===== {f} Questions: {d.get('questions')}")
    for c in d["claims"]:
        qc = c["quote_check"]
        out.append(f"-- {c['id']} ok={qc.get('ok')} p{c.get('page_pdf')} {str(c.get('location'))[:40]}")
        out.append("   T: " + c["text"][:450])
    out.append("SYMBOLS: " + json.dumps(d.get("symbols"))[:6000])
open(f"scratch/claims_out.txt", "w").write("\n".join(out))
print("written")
