import json
d = json.load(open("inputs/S014_answer.json"))
print(d["result_expr"])
for s in d["symbols"]:
    if "vs" in s["name"]:
        print(s)
for q in d["questions"]:
    print("Q:", q[:400])
