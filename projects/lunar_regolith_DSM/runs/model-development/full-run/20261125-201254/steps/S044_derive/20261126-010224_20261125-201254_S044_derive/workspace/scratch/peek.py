import json, sys
for f in ["S017", "S018", "S030", "S036"]:
    s = open(f"inputs/{f}_read_summary.json").read()
    print(f, "SUMMARY:", s)
    d = json.load(open(f"inputs/{f}_claims.json"))
    if isinstance(d, dict):
        print(f, "keys:", list(d.keys()))
        for k, v in d.items():
            if isinstance(v, list):
                print(k, len(v))
                if v:
                    print(json.dumps(v[0], indent=1)[:1500])
            else:
                print(k, str(v)[:300])
    else:
        print(f, "list", len(d))
        print(json.dumps(d[0], indent=1)[:1500])
