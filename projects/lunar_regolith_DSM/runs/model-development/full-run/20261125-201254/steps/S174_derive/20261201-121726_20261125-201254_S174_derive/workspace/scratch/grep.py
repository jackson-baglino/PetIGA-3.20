import json, sys
kw = ["extension", "extend", "Young", "F_{wet}", "wall band", "gas layer"]
for f in ["S087_answer.json", "S139_answer.json", "S152_answer.json", "S135_answer.json"]:
    d = json.load(open("inputs/" + f))
    print("=====", f, d.get("status"))
    print("RESULT:", d.get("result_expr", "")[:600])
    for s in d.get("steps", []):
        txt = json.dumps(s)
        if any(k in txt for k in kw):
            print("--", s["id"], s["title"])
            print("   why:", s["why"][:700])
            print("   latex:", s["latex"][:500])
    for q in d.get("questions", []):
        pass
