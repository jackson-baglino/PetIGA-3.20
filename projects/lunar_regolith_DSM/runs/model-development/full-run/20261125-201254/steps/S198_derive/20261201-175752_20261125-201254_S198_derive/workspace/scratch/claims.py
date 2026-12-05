import json, sys
fn = "S197"
lo, hi = 0, 120
d = json.load(open("inputs/" + fn + "_claims.json"))
for q in d["questions"]:
    print(q["id"], q["text"][:300])
for c in d["claims"][lo:hi]:
    ok = c.get("quote_check", {}).get("ok")
    eq = c.get("equation", {}).get("latex", "") if isinstance(c.get("equation"), dict) else ""
    print(c["id"][-4:], "ok" if ok else "NOTOK", ",".join(c["questions"]), "|", c["text"][:330], ("| EQ " + eq[:220]) if eq else "")
print("FLAGS")
for f in d["flags"]:
    print("-", f[:300])
