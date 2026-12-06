import json, sys, glob
sys.stdout = open("scratch/claims_out.txt", "w")
pref = ("moure_fu_2024", "kaempfer_plapp_2009-c00", "chadwick_2018_c8fb-c01")
for f in sorted(glob.glob("inputs/S00*_claims.json")):
    d = json.load(open(f))
    claims = d if isinstance(d, list) else d.get("claims", [])
    for c in claims:
        cid = c.get("id", "")
        if cid.startswith(pref):
            eq = c.get("equation") or {}
            print(cid, "| p", c.get("page_pdf"), "|", c.get("location"), "| ok", (c.get("quote_check") or {}).get("ok"))
            print("  T:", c.get("text"))
            print("  Q:", c.get("quote"))
            if eq:
                print("  EQ", eq.get("number"), ":", eq.get("latex"))
            for cd in c.get("conditions", []) or []:
                print("  C:", cd.get("text") if isinstance(cd, dict) else cd)
