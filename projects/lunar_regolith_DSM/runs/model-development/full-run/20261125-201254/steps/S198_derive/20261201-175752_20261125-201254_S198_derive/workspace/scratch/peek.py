import json, sys
for fn in ["S195_claims.json", "S196_claims.json", "S197_claims.json"]:
    d = json.load(open("inputs/" + fn))
    print("=====", fn, type(d))
    if isinstance(d, dict):
        print(list(d.keys()))
        for k, v in d.items():
            if isinstance(v, list):
                print(k, len(v))
                if v:
                    print(json.dumps(v[0], indent=1)[:1500])
            else:
                print(k, str(v)[:300])
