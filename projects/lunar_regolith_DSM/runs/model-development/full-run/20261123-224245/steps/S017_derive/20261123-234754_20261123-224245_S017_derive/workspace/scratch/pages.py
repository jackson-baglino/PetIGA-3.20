import json, glob
want = {"kaempfer_plapp_2009-c001", "kaempfer_plapp_2009-c006", "kaempfer_plapp_2009-c007", "kaempfer_plapp_2009-c008",
        "kaempfer_plapp_2009-c009", "kaempfer_plapp_2009-c011", "kaempfer_plapp_2009-c012", "kaempfer_plapp_2009-c013",
        "kaempfer_plapp_2009-c015", "kaempfer_plapp_2009-c016", "kaempfer_plapp_2009-c017",
        "moure_fu_2024-c001", "moure_fu_2024-c003", "moure_fu_2024-c015", "moure_fu_2024-c035", "moure_fu_2024-c038",
        "chadwick_2018_c8fb-c003", "chadwick_2018_c8fb-c010", "chadwick_2018_c8fb-c013", "chadwick_2018_c8fb-c014",
        "chadwick_2018_c8fb-c012", "oktasendra_2025_acc8-c014", "oktasendra_2025_acc8-c034", "oktasendra_2025_acc8-c018"}
for f in sorted(glob.glob("inputs/S0*_claims.json")):
    d = json.load(open(f))
    items = d.get("claims") if isinstance(d, dict) else d
    if items is None:
        print(f, list(d.keys())); continue
    for c in items:
        if c["id"] in want:
            print(c["id"], "page_pdf", c.get("page_pdf"), "| loc", c.get("location"), "| qc", c.get("quote_check"), "| cond", c.get("conditions"))
