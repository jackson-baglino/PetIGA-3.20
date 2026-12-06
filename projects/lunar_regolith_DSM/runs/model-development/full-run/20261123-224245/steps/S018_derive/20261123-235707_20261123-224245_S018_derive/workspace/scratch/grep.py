import json, re, sys
keys = ["rho_vsI", "rho_vs(", "exp(", "K0", "ashrae", "b_vs", "p_atm", "page", "rho_vs"] if True else ["saturat", "clausius", "rho_vs", "ashrae", "latent", "vapor pressure", "rho_{vs}", "rhovs", "cosd", "cos_theta"]
for fn in ["S014_answer.json"]:
    txt = open("inputs/" + fn).read()
    try:
        data = json.loads(txt)
    except Exception as e:
        print(fn, "not json", e); continue
    def walk(o, path):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, path + "/" + str(k))
        elif isinstance(o, list):
            for i, v in enumerate(o):
                walk(v, path + f"[{i}]")
        elif isinstance(o, str):
            low = o.lower()
            if any(k.lower() in low for k in keys):
                print(fn, path, ":", o[:700])
                print()
    walk(data, "")
