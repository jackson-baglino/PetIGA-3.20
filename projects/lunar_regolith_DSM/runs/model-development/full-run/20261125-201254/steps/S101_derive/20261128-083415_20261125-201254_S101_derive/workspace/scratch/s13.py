import json
d = json.load(open("inputs/S078_answer.json"))
for s in d["steps"]:
    if s["id"] == "S13":
        print(json.dumps(s, indent=1))
r = d["result_expr"]
i = r.find("f_i(")
print(r[i-50:i+1200])
