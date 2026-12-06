import json
for n in ["S042", "S048", "S049", "S046", "S047", "S043", "S039", "S038"]:
    d = json.load(open("inputs/%s_answer.json" % n))
    print("=====", n)
    print("LATEX:", d.get("result_latex"))
    print("Q:", json.dumps(d.get("questions"))[:1500])
    print()
