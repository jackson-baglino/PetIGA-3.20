import json, re, sys
sys.stdout = open("scratch/claims_out.txt", "w")
keys = re.compile(r"contact angle|wetting|cos\s*\\?theta|cos\(theta|Young|wall energy|wall free|surface energ|three.phase|contact line|gas layer|spurious|boundary condition|\\nabla\s*\\psi|grad psi|\|\\nabla", re.I)
which = ["S018", "S030", "S036"]
for f in which:
    d = json.load(open(f"inputs/{f}_claims.json"))
    print("=" * 20, f, d["paper_id"])
    for c in d["claims"]:
        blob = c["text"] + " " + json.dumps(c.get("equation", "")) + " " + c.get("quote", "")
        if keys.search(blob):
            qc = c.get("quote_check", {})
            print(f"[{c['id']}] ok={qc.get('ok')} p{c.get('page_pdf')} {c.get('location','')}")
            print("  TEXT:", c["text"])
            print("  QUOTE:", c.get("quote"))
            if c.get("equation"):
                print("  EQ:", c["equation"].get("latex"), "(", c["equation"].get("number"), ")")
            if c.get("conditions"):
                for cc in c["conditions"]:
                    print("  COND:", cc["text"])
