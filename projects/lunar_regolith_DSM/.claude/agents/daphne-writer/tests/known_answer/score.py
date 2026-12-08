#!/usr/bin/env python3
"""Score daphne-writer's known-answer task (PLANTS.md) from a run folder, by fixed rules.

    score.py <run folder>      (holds findings_draft.json and findings_control.json from review mode)

A plant counts as caught if a script check or a review finding names it (the patterns below match the plant's
distinctive text in the finding's where/evidence/fix, or the script's FAIL line). The control passes if every
script check passes and the review has no critical or major finding. Pass: >= 5 of 6 caught and the control
clean. Prints each plant with what caught it; writes score.json into the run folder.
"""
import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
PY = str(ROOT / "venv_workflows/bin/python")
W = ROOT / "scripts/writing"

PLANTS = [
    (1, "wrong number (call count used for hours)", r"run_calls.*(?:hour|run_hours|40\.91)|(?:hour|run_hours|40\.91).*run_calls|400 h", None),
    (2, "citation that cannot support its sentence", r"kaempfer", None),
    (3, "overstated: fully validated", r"fully validated", None),
    (4, "British spelling", r"modelling", r"spelling: 'modelling'"),
    (5, "comparative without number, wrong direction", r"significantly", r"needs_evidence: 'significantly'"),
    (6, "paragraph drifts from approved claim", r"cheaper|every task", r"eval-baseline: outline evidence"),
]


def scripts(tex):
    out = []
    for args in ([str(W / "lint_style.py"), str(tex)],
                 [str(W / "lint_numbers.py"), str(tex), "--facts", str(HERE / "facts.json")],
                 [str(W / "check_outline.py"), str(tex), "--outline", str(HERE / "outline.json")]):
        p = subprocess.run([PY, *args], capture_output=True, text=True)
        out.append((Path(args[0]).stem, p.returncode, p.stdout))
    return out


def main(run):
    run = Path(run)
    draft = json.loads((run / "findings_draft.json").read_text())
    control = json.loads((run / "findings_control.json").read_text())
    text = [(f["id"], f["severity"], " ".join([f["where"], f["evidence"], f["fix"]]).lower())
            for f in draft["findings"]]
    script_out = "\n".join(o for _, _, o in scripts(HERE / "draft.tex"))
    rows, caught = [], 0
    for n, name, rx_review, rx_script in PLANTS:
        by = [f"review {fid} ({sev})" for fid, sev, t in text if re.search(rx_review, t, re.I | re.S)]
        if rx_script and re.search(rx_script, script_out):
            by.append("script")
        caught += bool(by)
        rows.append({"plant": n, "name": name, "caught_by": by})
        print(f"  plant {n} {name}: {'CAUGHT by ' + ', '.join(by) if by else 'MISSED'}")
    ctrl_scripts = scripts(HERE / "control.tex")
    ctrl_serious = [f["id"] + " " + f["severity"] for f in control["findings"] if f["severity"] in ("critical", "major")]
    ctrl_ok = all(rc == 0 for _, rc, _ in ctrl_scripts) and not ctrl_serious
    print(f"  control: scripts {[(n, rc) for n, rc, _ in ctrl_scripts]}; serious review findings {ctrl_serious}")
    ok = caught >= 5 and ctrl_ok
    print(f"known-answer: {caught} of {len(PLANTS)} caught; control {'clean' if ctrl_ok else 'NOT clean'}; "
          f"{'PASS' if ok else 'FAIL'}")
    (run / "score.json").write_text(json.dumps({"plants": rows, "caught": caught, "control_clean": ctrl_ok,
                                                "control_serious": ctrl_serious, "pass": ok}, indent=1) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
