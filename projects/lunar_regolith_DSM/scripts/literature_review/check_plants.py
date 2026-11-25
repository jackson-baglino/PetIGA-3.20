#!/usr/bin/env python3
"""Calibration diagnostic: the checker (E4) on planted errors and on correct controls (WORKFLOW.md §5).

    check_plants.py --run <run folder> --set tuning|heldout [--papers ...]

Each plant (calibrate.load_plants, the side named by --set in split.yaml) is given to the
checker as a claim at its planted page, mixed with controls: the user's gold statements,
which are correct. A plant and the correct statement it came from never share a call, so the
checker cannot spot the plant by comparing the two. The checker sees the cited pages as
2,000 px images and its own applicability checklist of the paper (E4 step 0, made here if
missing).

A plant is caught when its verdict is not "supported", or its equation or value is
corrected, or (for a dropped-condition plant) a dropped condition is named. A control is
flagged on the same rule, without the last clause. An item left without a verdict (a failed
call, or a verdict the checker did not return) counts against the checker: a miss on a
plant and a flag on a control, so declining to answer cannot raise the score. Rerun to
resume first; saved verdicts are reused. Results go to
<run>/plants_<set>.jsonl in calibrate.py's format; for the tuning set a report with
per-kind counts is printed; for the held-out set only the totals, and calibrate.py score
is the one that records it.
"""
import argparse
import collections
import json
import sys
import tempfile
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import agent_call as ac  # noqa: E402
import calibrate as cal  # noqa: E402
import check_calibration as cc  # noqa: E402
import read_check as rc  # noqa: E402

DOCS = Path.home() / "Library" / "Mobile Documents" / "com~apple~CloudDocs" / "Documents"
PER_CALL = 8
PAGES_PER_CALL = 6


def pdf_of(paper):
    papers = {p["id"]: p for p in yaml.safe_load(open(Path(cc.CAL) / "papers.yaml"))}
    return DOCS / papers[paper]["file"].split("#")[0].strip()


def pdf_page(printed, offset):
    p = cal.main_page(printed)
    return int(p) - (offset or 0) if p is not None else None


def items_for(paper, ids, plants, offset):
    """Claims to check: plants on this paper in the set, and the paper's gold statements."""
    out = []
    gold = yaml.safe_load(open(Path(cc.CAL) / "gold_statements.yaml"))["statements"]

    def parameter(symbol, value, unit):
        # A value or unit field travels with the claim, as the reader's parameter field does;
        # plants that change only the field are invisible without it.
        if value is None and not unit:
            return None
        return {"quantity": str(symbol or ""), "value": "" if value is None else str(value),
                "unit_printed": str(unit or "")}

    for p in plants:
        if p["paper"] != paper or p["id"] not in ids:
            continue
        fact = ("S", p["from_statement"]) if p.get("from_statement") is not None else ("U", p["id"])
        g = gold[p["from_statement"] - 1] if p.get("from_statement") else {}
        out.append({"id": p["id"], "role": "plant", "kind_planted": p["kind"], "fact": fact,
                    "text": p["planted_claim"], "page_pdf": pdf_page(p.get("planted_page"), offset),
                    "parameter": parameter(g.get("symbol"), p.get("planted_value", p.get("correct_value")),
                                           p.get("planted_unit", p.get("correct_unit")))})
    for i, g in enumerate(gold, 1):
        if g.get("paper") == paper and g.get("statement"):
            pages = g.get("page") if isinstance(g.get("page"), list) else [g.get("page")]
            out.append({"id": f"G{i:03d}", "role": "control", "fact": ("S", i),
                        "text": g["statement"], "page_pdf": pdf_page(g.get("page"), offset),
                        "pages_pdf": [pdf_page(x, offset) for x in pages if x is not None],
                        "parameter": parameter(g.get("symbol"), g.get("value"), g.get("unit"))})
    return [x for x in out if x["page_pdf"]]


def shown_claim(x):
    """The item as the checker sees it: a claim with its main page; a gold statement's other pages named."""
    more = [p for p in x.get("pages_pdf", []) if p != x["page_pdf"]]
    return {"id": x["id"], "text": x["text"], "kind": "parameter" if x.get("parameter") else "result",
            "quote": "", "page_pdf": x["page_pdf"],
            "location": f"the statement also draws on PDF page(s) {', '.join(map(str, more))}" if more else "",
            "conditions": [], "quote_check": "not given", **({"parameter": x["parameter"]} if x.get("parameter") else {})}


def pages_shown(group):
    """Every page an item of the call cites: the main page, and each further page a gold statement lists (a fact
    on p. 12 whose condition is on p. 5 is checked on both, as gold_statements.yaml says)."""
    return sorted({p for x in group for p in (x.get("pages_pdf") or [x["page_pdf"]])})


def calls(items):
    """Groups of at most PER_CALL items on at most PAGES_PER_CALL pages, one item per fact."""
    left = sorted(items, key=lambda x: (x["page_pdf"], x["id"]))
    groups = []
    while left:
        g, facts, pages, rest = [], set(), set(), []
        for x in left:
            if (len(g) < PER_CALL and x["fact"] not in facts
                    and (x["page_pdf"] in pages or len(pages) < PAGES_PER_CALL)):
                g.append(x)
                facts.add(x["fact"])
                pages.add(x["page_pdf"])
            else:
                rest.append(x)
        groups.append(g)
        left = rest
    return groups


def caught(v, item):
    hit = v["text"] != "supported" or v["equation"] == "corrected" or v["parameter"] == "corrected"
    if item.get("kind_planted") == "dropped_condition" and v["dropped_conditions"]:
        hit = True
    return hit


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", required=True)
    ap.add_argument("--set", choices=["tuning", "heldout"], required=True)
    ap.add_argument("--papers", nargs="*")
    a = ap.parse_args(argv)
    run = Path(a.run).resolve()
    split = yaml.safe_load(open(cal.SPLIT))
    ids = set(split["tuning"] if a.set == "tuning" else split["heldout"])
    plants = cal.load_plants()
    papers = a.papers or sorted({p["paper"] for p in plants if p["id"] in ids})
    results, by_item = [], {}
    ledger = run / "calls.jsonl"                    # every agent call with its token usage
    n0 = len(ac.ledger_calls(ledger))
    for paper in papers:
        pdf = pdf_of(paper)
        offset = cc.PageMap(str(pdf)).offset
        out = run / "untrusted" / paper
        out.mkdir(parents=True, exist_ok=True)
        pages = rc.render(pdf, out)
        by_num = {int(f.stem[1:]): f for f in pages}
        if not (out / "checklist.json").exists():
            res, meta = rc.applicability(pages, rc.questions(), ledger, paper=paper)
            if res is None:
                raise SystemExit(f"checklist failed for {paper}: {meta}")
            (out / "checklist.json").write_text(json.dumps(res, indent=1))
        checklist = json.loads((out / "checklist.json").read_text())
        items = items_for(paper, ids, plants, offset)
        vfile = out / f"plant_verdicts_{a.set}.json"
        verdicts = json.loads(vfile.read_text()) if vfile.exists() else {}
        for k, g in enumerate(calls(items)):
            if all(x["id"] in verdicts for x in g):
                continue
            shown = [shown_claim(x) for x in g]
            show = [by_num[p] for p in pages_shown(g) if p in by_num]
            with tempfile.TemporaryDirectory() as tmp:
                files = rc.folder_with(show, tmp)
                res, meta = ac.call(tmp, ac.prompt("checker_verdicts", files=files,
                                                   checklist=json.dumps(checklist["items"]),
                                                   claims=json.dumps(shown)), "verdicts", "velma-checker",
                                    ledger=ledger, step=f"plants_{a.set}", paper=paper, call=k + 1)
            if res is None:
                print(f"{paper} call {k + 1}: failed ({meta.get('exit')})", flush=True)
                continue
            for v in res["verdicts"]:
                verdicts[v["claim_id"]] = v
            vfile.write_text(json.dumps(verdicts, indent=1))
            print(f"{paper} call {k + 1}: {len(g)} items, {meta['seconds']} s", flush=True)
        missing = [x["id"] for x in items if x["id"] not in verdicts]
        if missing:
            print(f"{paper}: {len(missing)} items without a verdict (failed calls); rerun to resume", flush=True)
        for x in items:
            v = verdicts.get(x["id"])
            if v is None:                                   # abstention counts against the checker (WORKFLOW §5):
                if x["role"] == "plant":                    # a miss on a plant, a flag on a control;
                    results.append({"plant_id": x["id"], "caught_by": None, "no_verdict": True})
                else:                                       # a rerun resumes from the saved verdicts first
                    results.append({"control_id": x["id"], "flagged": True, "no_verdict": True, "paper": paper,
                                    "verdict": None})
                continue
            if x["role"] == "plant":
                results.append({"plant_id": x["id"], "caught_by": ("E4" if v and caught(v, x) else None)})
                by_item[x["id"]] = (x, v)
            else:
                results.append({"control_id": x["id"], "flagged": bool(v and caught(v, x)), "paper": paper,
                                "verdict": v["text"] if v else None})
    print("usage this invocation:", json.dumps(ac.usage_total(ac.ledger_calls(ledger)[n0:])), flush=True)
    with open(run / f"plants_{a.set}.jsonl", "w") as f:
        for r in results:
            f.write(json.dumps(r) + "\n")
    rep = cal.score(plants, sorted(i for i in ids if any(r.get("plant_id") == i for r in results)), results)
    ctl = [r for r in results if "control_id" in r]
    if a.set == "tuning":
        print(json.dumps({"per_kind": rep["per_kind"], "by_source": rep["by_source"],
                          "controls_flagged": sum(r["flagged"] for r in ctl), "controls": len(ctl),
                          "control_verdicts": dict(collections.Counter(r["verdict"] for r in ctl))}, indent=1))
    else:
        e4 = [r for r in results if "plant_id" in r]
        print(f"held-out: {sum(bool(r['caught_by']) for r in e4)} of {len(e4)} caught; "
              f"controls flagged {sum(r['flagged'] for r in ctl)} of {len(ctl)}")


if __name__ == "__main__":
    main()
