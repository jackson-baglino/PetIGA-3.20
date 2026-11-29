import json, re
for f in ["inputs/S078_answer.json", "inputs/S085_answer.json"]:
    d = json.load(open(f))
    print("=====", f, d.get("status"))
    print("RESULT:", d["result_expr"][:3000])
    for s in d["steps"]:
        txt = json.dumps(s)
        if re.search(r"back|output|fraction|grain value|inside grain|psi_s|ell_s|30", txt, re.I):
            print("--", s["id"], s["title"])
            print("   why:", s["why"])
            print("   latex:", s["latex"])
    print("QUESTIONS:", json.dumps(d.get("questions"))[:3000])
    print("ASSUMPTIONS:", json.dumps(d.get("assumptions_used"))[:2000])
