import json, os
d = json.load(open("tests/tests.json"))
for t in d["tests"]:
    miss = [p for p in (t["setup"], t["check"], f"opts/geometry/{t['geometry']}.opts",
                        f"opts/experiment/{t['experiment']}.opts") if not os.path.isfile(os.path.join("tests", p))]
    ids_ok = all(t["id"] in f for f in t["flags"] if f.startswith("studies/"))
    print(t["id"], "missing:", miss, "paths match id:", ids_ok)
print(1.01 * 0.0008486852771236627, 1.1 * 0.0008486852771236627, 0.9 * 0.0008486852771236627)
