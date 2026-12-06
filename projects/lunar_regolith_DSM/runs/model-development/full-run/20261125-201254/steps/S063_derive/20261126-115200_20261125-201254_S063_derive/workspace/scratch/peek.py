import json, sys
sys.stdout = open("scratch/peek.txt", "w")
for fn in ["S048", "S049", "S043"]:
    d = json.load(open(f"inputs/{fn}_answer.json"))
    print("=====", fn, "RESULT:", d["result_expr"][:1500])
    print("LATEX:", d["result_latex"][:1500])
    for s in d["steps"]:
        print("--", s["id"], s["title"], "|", s["why"][:600], "|", s["latex"][:500])
    for q in d.get("questions", []):
        print("Q:", (q if isinstance(q, str) else q["text"])[:500])
