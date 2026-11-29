import json
want = {"S061": ["c001", "c002", "c003"], "S055": ["c002", "c003", "c006", "c001", "c004"], "S060": ["c001", "c005", "c006"]}
for sid, ids in want.items():
    d = json.load(open(f"inputs/{sid}_claims.json"))
    for c in d["claims"]:
        if c["id"].split("-")[-1] in ids:
            c = dict(c)
            c.pop("questions", None)
            print(sid, json.dumps(c, ensure_ascii=False)[:1500])
            print()
