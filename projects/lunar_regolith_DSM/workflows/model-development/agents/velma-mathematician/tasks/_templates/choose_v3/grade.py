#!/usr/bin/env python3
"""Grader for a run-time `choose` step of the clean-slate run (goal brief v3, 2026-11-25): the scoring of modeling
approaches in choice.json. Never shown to the agent.

Checks, all needing no answer key:
- choice.json exists and has at least four candidates, each scoring all twelve criteria (the eleven requirements
  of the brief's section 4 and the computational constraint of section 5) with an integer 0-3;
- the chosen approach is one of them and scores more than 0 on criterion 12 (finite elements with PETSc/PetIGA in
  the form of section 7);
- the numerical lengths the approach introduces, and the gaps in the user's Zotero library it found, are
  listed (empty lists if none);
- every cited claim id exists in the step's input claims files and passed its quote check;
- the chosen type cites at least one checked claim for each of criteria 1-4;
- the agent's scratch/check.py functions rerun without error (sandboxed, offline).
What it cannot check: whether the scores are right. That is judgment, listed in the run report.
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CRITERIA = [str(i) for i in range(1, 13)]
HARD = "12"


def main(argv):
    answer, _task, _run_dir, ws = common.load(argv)
    checks = []
    f = ws / "choice.json"
    try:
        choice = json.loads(f.read_text())
    except (OSError, ValueError) as e:
        return common.emit("choose", False, f"choice.json unreadable: {e}")
    cands = choice.get("candidates") or []
    checks.append({"check": "four candidates", "pass": len(cands) >= 4, "details": f"{len(cands)} candidates"})
    bad = []
    for c in cands:
        sc = c.get("scores") or {}
        for k in CRITERIA:
            v = (sc.get(k) or {}).get("score")
            if not isinstance(v, int) or not 0 <= v <= 3:
                bad.append(f"{c.get('name')} criterion {k}: {v!r}")
    checks.append({"check": "all criteria scored 0-3", "pass": not bad, "details": bad[:8] or "ok"})
    names = [c.get("name") for c in cands]
    chosen = next((c for c in cands if c.get("name") == choice.get("chosen")), None)
    checks.append({"check": "chosen is a candidate", "pass": chosen is not None, "details": choice.get("chosen")})
    if chosen:
        form = ((chosen.get("scores") or {}).get(HARD) or {}).get("score", 0)
        checks.append({"check": "chosen fits the computational constraint", "pass": isinstance(form, int) and form > 0,
                       "details": f"criterion {HARD} score {form}"})
    claims = common.input_claims(ws)
    unknown, unchecked = [], []
    for c in cands:
        for k in CRITERIA:
            for cid in (c.get("scores") or {}).get(k, {}).get("claims", []) or []:
                if cid not in claims:
                    unknown.append(cid)
                elif not claims[cid].get("quote_check", {}).get("ok"):
                    unchecked.append(cid)
    checks.append({"check": "cited claims exist", "pass": not unknown, "details": sorted(set(unknown))[:10] or "ok"})
    checks.append({"check": "cited claims passed the quote check", "pass": not unchecked,
                   "details": sorted(set(unchecked))[:10] or "ok"})
    if chosen:
        missing = [k for k in ("1", "2", "3", "4") if not [cid for cid in
                   (chosen.get("scores") or {}).get(k, {}).get("claims", []) or []
                   if claims.get(cid, {}).get("quote_check", {}).get("ok")]]
        checks.append({"check": "the choice rests on checked claims for criteria 1-4", "pass": not missing,
                       "details": f"no checked claim for criteria {missing}" if missing else "ok"})
    for key in ("fields", "equations"):
        checks.append({"check": f"{key} listed", "pass": bool(choice.get(key)), "details": len(choice.get(key) or [])})
    checks.append({"check": "numerical lengths listed (empty if none)", "pass": isinstance(choice.get("lengths"), list),
                   "details": len(choice.get("lengths") or [])})
    gaps = choice.get("literature_gaps")
    checks.append({"check": "literature gaps listed (empty if none)", "pass": isinstance(gaps, list) and all(
        isinstance(x, dict) and x.get("topic") for x in gaps), "details": len(gaps or [])})
    n_ok, n, rows = common.step_checks(answer, ws)
    checks.append({"check": "check functions rerun", "pass": n_ok >= 1 and all(r.get("rerun_ok", True) for r in rows),
                   "details": rows})
    ok = all(c["pass"] for c in checks)
    return common.emit("choose", ok, {"candidates": names, "chosen": choice.get("chosen")}, checks)


if __name__ == "__main__":
    sys.exit(main(sys.argv))
