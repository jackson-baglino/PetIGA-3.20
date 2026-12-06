import json
d = json.load(open("inputs/S049_answer.json"))
print(d["result_expr"])
for s in d["steps"]:
    if s["id"] in ("S5", "S7", "S8", "S9", "S10", "S12"):
        print("==", s["id"], s["title"])
        print("WHY:", s["why"])
        print("LATEX:", s["latex"])
        print("PRINTED:", s["check"]["printed"])
for s in d["symbols"]:
    print("SYM", s["name"], "|", s["meaning"][:200], "|", s["units"], s["typical"])
print(d["assumptions_used"])
