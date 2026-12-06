import json, sys
FILES = ["inputs/S047_answer.json", "inputs/S048_answer.json"]
for f in FILES:
    d = json.load(open(f))
    print("=====", f)
    print("RESULT_LATEX:", d.get("result_latex", "")[:1500])
    for s in d.get("steps", []):
        print("STEP", s["id"], s["title"], "::", s["why"][:250])
        print("   LATEX:", s["latex"][:400])
    for q in d.get("questions", []):
        print("Q", (q["text"] if isinstance(q, dict) else q)[:400])
