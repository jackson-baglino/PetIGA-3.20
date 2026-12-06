import json
d = json.load(open("inputs/S008_claims.json"))
print(type(d), list(d.keys())[:10] if isinstance(d, dict) else len(d))
items = d if isinstance(d, list) else d.get("claims")
want = {"moure_fu_2024-c%03d" % i for i in (8, 9, 10, 11, 24, 6)}
for c in items:
    if c.get("id") in want:
        print(json.dumps(c, indent=1)[:2500])
        print("-----")
d = json.load(open("inputs/S003_claims.json"))
items = d if isinstance(d, list) else d.get("claims")
for c in items:
    if c.get("id") in {"kaempfer_plapp_2009-c019", "kaempfer_plapp_2009-c011", "kaempfer_plapp_2009-c021"}:
        print(json.dumps(c, indent=1)[:2500])
        print("-----")
