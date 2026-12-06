import json, sys, os
s = os.environ.get("CL", None)
def dump(s, n=400, m=300):
    d = json.load(open(f"inputs/{s}_claims.json"))
    for c in d["claims"]:
        qc = c.get("quote_check", {})
        ok = qc.get("ok") if isinstance(qc, dict) else qc
        print(f"[{c['id']}] ok={ok} | {c['text'][:n]}")
        print(f"    Q: {c['quote'][:m]}")
        if c.get("equation"):
            print(f"    EQ: {str(c['equation'])[:300]}")

if __name__ == "__main__":
    import contextlib
    for s in ["S016", "S017", "S018", "S030", "S036"]:
        with open(f"scratch/claims_{s}.txt", "w") as fh, contextlib.redirect_stdout(fh):
            dump(s, 400, 250)
    print("written")
