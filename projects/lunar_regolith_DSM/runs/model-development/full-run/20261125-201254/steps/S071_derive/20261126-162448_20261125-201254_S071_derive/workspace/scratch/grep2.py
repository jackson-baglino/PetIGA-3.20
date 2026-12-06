import json, sys
for fn in ["inputs/S048_answer.json", "inputs/S049_answer.json"]:
    d = json.load(open(fn))
    print("=====", fn)
    for s in d["symbols"]:
        if s["name"] in sys.argv[1:] or not sys.argv[1:]:
            print(s["name"], "|", s["meaning"], "|", s["units"], "|", s["typical"])
