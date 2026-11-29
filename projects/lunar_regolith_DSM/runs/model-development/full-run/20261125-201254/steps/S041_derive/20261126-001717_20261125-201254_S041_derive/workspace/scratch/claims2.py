import json, sys
files = sys.argv[1:] if len(sys.argv) > 1 else ["S011", "S028"]
for f in files:
    d = json.load(open(f"inputs/{f}_claims.json"))
    print("=====", f, d.get("questions"))
    for c in d["claims"]:
        qc = c["quote_check"]
        ok = qc.get("ok", qc) if isinstance(qc, dict) else qc
        print("--", c["id"], "| qc:", json.dumps(qc)[:120])
        print("   T:", c["text"][:400])
        print("   Q:", c["quote"][:300])
