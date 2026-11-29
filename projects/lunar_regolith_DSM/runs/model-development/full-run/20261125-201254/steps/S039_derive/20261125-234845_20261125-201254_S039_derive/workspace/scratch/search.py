import json, glob, sys
SETS = {
    "interp": ["interpolat", "double-well", "double well", "1-phi^2", "(1-phi", "h(phi", "g(phi", "p(phi", "(1 - phi", "1-φ"],
    "at": ["anti-trapping", "antitrapping", "trapping"],
    "pf": ["phase-field equation", "evolution equation", "allen", "relaxation", "tau", "coupling constant", "lambda"],
    "cons": ["conserv", "enthalpy", "latent", "stefan"],
    "bound": ["bounded", "positiv", "negative", "between 0 and 1", "obstacle", "monoton"],
    "sb": ["domain parameter", "smoothed boundary", "diffuse domain", "no-flux"],
}
key = sys.argv[1]
pats = SETS[key]
for f in sorted(glob.glob("inputs/*_claims.json")):
    d = json.load(open(f))
    items = d if isinstance(d, list) else d.get("claims", d)
    if isinstance(items, dict):
        items = list(items.values())
    for c in items:
        if not isinstance(c, dict):
            continue
        txt = ((c.get("text") or "") + " " + (c.get("quote") or "")).lower()
        if any(p.lower() in txt for p in pats):
            ok = c.get("quote_check", {})
            okv = ok.get("ok") if isinstance(ok, dict) else ok
            if not okv:
                continue
            print("==", c.get("id"), "p", c.get("page_pdf"), c.get("location"))
            print("  C:", (c.get("text") or "")[:420])
            print("  Q:", (c.get("quote") or "")[:200])
