import json, glob
out = open("scratch/claims_dump.txt", "w")
for f in sorted(glob.glob("inputs/*_claims.json")):
    d = json.load(open(f))
    print("=" * 30, f, d["paper_id"], file=out)
    for q in d["questions"]:
        print("Q", q["id"], q["text"], file=out)
    for c in d["claims"]:
        ok = c.get("quote_check", {}).get("ok")
        print(f"--- {c['id']} ok={ok} p{c.get('page_pdf')} {c.get('location')} kind={c.get('kind')}", file=out)
        print("  T:", c.get("text"), file=out)
        print("  Q:", c.get("quote"), file=out)
        if c.get("equation"):
            print("  E:", c["equation"].get("latex"), file=out)
    print("FLAGS:", json.dumps(d.get("flags")), file=out)
out.close()
print("ok")
