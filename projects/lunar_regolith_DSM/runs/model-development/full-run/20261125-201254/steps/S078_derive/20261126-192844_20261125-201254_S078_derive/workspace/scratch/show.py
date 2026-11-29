import json, sys
name = sys.argv[1]
fields = sys.argv[2].split(",") if len(sys.argv) > 2 else None
d = json.load(open("inputs/" + name))
def short(v):
    return json.dumps(v, indent=1, ensure_ascii=False)
if isinstance(d, dict):
    for k, v in d.items():
        if fields is None or k in fields:
            print("=====", k)
            print(short(v))
else:
    print(short(d))
