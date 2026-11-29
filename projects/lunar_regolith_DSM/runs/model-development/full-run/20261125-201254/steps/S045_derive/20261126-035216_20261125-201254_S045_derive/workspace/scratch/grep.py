import json, re, sys
sys.stdout = open("scratch/grep_out.txt", "w")
kw = re.compile(r"contact|wetting|cos|young|three-phase|triple|wall free|wall energ|angle|Eq\. ?\(?(19|20|21)|h\(|penalty", re.I)
for f in ["S017", "S018", "S030", "S036"]:
    d = json.load(open(f"inputs/{f}_claims.json"))
    print("=====", f, d.get("paper_id"))
    for c in d["claims"]:
        txt = (str(c.get("text", "")) + " " + str(c.get("quote", "")))
        if kw.search(txt):
            ok = c.get("quote_check", {}).get("ok")
            print("--", c.get("id"), "ok=", ok, "p", c.get("page_pdf"), c.get("kind"))
            print("   T:", c.get("text"))
            print("   Q:", str(c.get("quote"))[:300])
