import json, glob
for f in sorted(glob.glob("inputs/*read_summary.json")):
    print(f, open(f).read())
d = json.load(open("inputs/S003_claims.json"))
def show(o, depth=0):
    if isinstance(o, dict):
        for k, v in o.items():
            if isinstance(v, (dict, list)):
                print("  " * depth + k + ":")
                show(v, depth + 1)
            else:
                print("  " * depth + k + ": " + str(v)[:150])
    elif isinstance(o, list):
        print("  " * depth + f"[list len {len(o)}]")
        if o:
            show(o[0], depth + 1)
show(d)
