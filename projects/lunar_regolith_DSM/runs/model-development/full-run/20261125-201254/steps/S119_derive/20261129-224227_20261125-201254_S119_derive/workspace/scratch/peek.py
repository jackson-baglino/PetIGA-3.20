import json
for f in ["S047", "S087", "S091"]:
    out = []
    d = json.load(open(f"inputs/{f}_answer.json"))
    out.append("===== %s %s" % (f, d.get("status")))
    out.append("RESULT: " + d.get("result_latex", "")[:1200])
    for s in d["steps"]:
        out.append("-- %s %s | %s" % (s["id"], s["title"], s["why"][:450].replace("\n", " ")))
        out.append("   LATEX: " + s["latex"][:300])
    out.append("ASSUMPTIONS: " + str(d.get("assumptions_used"))[:1500])
    for q in d.get("questions", []):
        out.append("Q: " + str(q)[:400])
    open(f"scratch/peek_{f}.txt", "w").write("\n".join(out))
