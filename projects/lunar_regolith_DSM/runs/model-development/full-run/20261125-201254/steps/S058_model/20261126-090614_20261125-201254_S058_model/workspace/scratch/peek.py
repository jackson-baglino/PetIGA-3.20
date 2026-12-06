import json
for sid in ["S039", "S041", "S042", "S046", "S047", "S038"]:
    d = json.load(open(f"inputs/{sid}_answer.json"))
    print("=====", sid, d.get("status"))
    print("RESULT:", d.get("result_latex", "")[:2500])
    for q in d.get("questions", []):
        t = q if isinstance(q, str) else q.get("text")
        print("Q:", t[:500])
    if sid == "S038":
        for s in d.get("steps", []):
            print("--", s["id"], s["title"])
            print("   ", s["latex"][:600])
