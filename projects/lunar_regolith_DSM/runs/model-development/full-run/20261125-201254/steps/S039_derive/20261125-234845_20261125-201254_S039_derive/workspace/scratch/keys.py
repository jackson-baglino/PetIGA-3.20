import json, glob
for f in sorted(glob.glob("inputs/*_claims.json")):
    d = json.load(open(f))
    print(f, type(d).__name__, list(d.keys())[:10] if isinstance(d, dict) else len(d))
    items = d if isinstance(d, list) else d.get("claims")
    if isinstance(items, list) and items:
        print("  claim keys:", list(items[0].keys()))
        print("  example:", json.dumps(items[0], ensure_ascii=False)[:700])
for f in sorted(glob.glob("inputs/*_read_summary.json")):
    print(f, open(f).read()[:400])
