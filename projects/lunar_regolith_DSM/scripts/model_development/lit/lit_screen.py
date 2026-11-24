#!/usr/bin/env python3
"""Check screening rows against their abstracts, compute relevance, and pick the shortlist (literature workflow).

    venv_workflows/bin/python scripts/model_development/lit/lit_screen.py validate --manifest M --rows R [--batch ids]
    venv_workflows/bin/python scripts/model_development/lit/lit_screen.py coverage --manifest M --rows R
    venv_workflows/bin/python scripts/model_development/lit/lit_screen.py shortlist --manifest M --rows R [--n 25]

The counterpart of the course's Scenario C checker (scripts/common.py::validate_row, Lecture 10), for rows filled
from abstracts. The rules are in workflows/model-development/literature/ROW_SCHEMA.md; every rule marked there is
enforced here. Relevance is computed here from the yes/no/unclear claims, never taken from the screener.
Manifest: corpus/manifest.csv with at least paper_id, title, abstract. Rows: a JSON list, or JSON lines.
Prints counts and reasons only; abstracts are untrusted text and are not printed.
"""
import argparse
import csv
import json
import re
import sys
import unicodedata
from pathlib import Path

FAMILIES = ("embedded_boundary", "solid_as_phase", "boundary_condition_pf", "sharp_interface", "immersed_penalized",
            "other_method")
METHOD_FAMILIES = FAMILIES[:5]                  # the shortlist floor applies to these
APPLICATIONS = ("snow_ice", "solidification", "wetting", "corrosion", "sintering", "porous_transport", "other")
PHYSICS = ("sublimation_kinetics", "gibbs_thomson", "vapor_diffusion", "conduction", "latent_heat")
CLAIMS = ("fixed_solid", "moving_interface", "conservation", "curvature_gt", "contact_angle")
SOLID_REPS = ("embedded_field", "phase", "boundary_condition", "sharp_or_cut_cell", "penalization_or_forcing", "none",
              "unclear")
DECISIONS = ("shortlist_candidate", "out_of_scope", "needs_human")
KEYS = {"paper_id", "family", "also_fits", "applications", "physics", "claims", "solid_representation", "decision",
        "reason"}
# A 'yes' whose quote negates its claim (ROW_SCHEMA "Evidence rules"); 'no' exists for those statements.
NEGATION = re.compile(r"\b(not|no|never|without|unlike|neither|nor|cannot|can't|fails? to|lacks?|neglect\w*|"
                      r"ignor\w*|non-?conserv\w*)\b", re.I)


def norm(text):
    """Text as the quote check compares it: case, line breaks, end-of-line hyphenation, quote and dash types
    ignored (the same tolerances as Scenario C's checker), nothing else."""
    t = unicodedata.normalize("NFKC", str(text))
    t = t.replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"')
    t = re.sub(r"[‐-―−]", "-", t)
    t = re.sub(r"-\s*\n\s*", "", t)
    return re.sub(r"\s+", " ", t).strip().lower()


def load_manifest(path):
    with open(path, newline="", encoding="utf-8") as f:
        return {r["paper_id"]: r for r in csv.DictReader(f)}


def load_rows(path):
    text = Path(path).read_text().strip()
    if not text:
        return []
    if text.startswith("["):
        return json.loads(text)
    return [json.loads(line) for line in text.splitlines() if line.strip()]


def _quote_ok(quote, abstract_norm, field):
    q = str(quote or "")
    if not 15 <= len(q) <= 400:
        return [f"{field}: quote must be 15-400 characters (has {len(q)})"]
    if norm(q) not in abstract_norm:
        return [f"{field}: quote not found verbatim in the abstract"]
    return []


def validate_screen_row(row, manifest, batch_ids=None):
    """[] when the row passes; else the reasons, one per broken rule."""
    if not isinstance(row, dict):
        return ["row is not a JSON object"]
    errs = []
    keys = set(row)
    if keys != KEYS:
        errs.append(f"keys must be exactly {sorted(KEYS)}; missing {sorted(KEYS - keys)}, extra {sorted(keys - KEYS)}")
        return errs
    pid = row["paper_id"]
    if pid not in manifest:
        return [f"paper_id {pid!r} is not in the manifest"]
    if batch_ids is not None and pid not in batch_ids:
        errs.append(f"paper_id {pid!r} is not in this batch")
    abstract = norm((manifest[pid].get("title") or "") + " " + (manifest[pid].get("abstract") or ""))
    if row["family"] not in FAMILIES:
        errs.append(f"family {row['family']!r} is not one of {FAMILIES}")
    for key, allowed in (("also_fits", FAMILIES), ("applications", APPLICATIONS), ("physics", PHYSICS)):
        v = row[key]
        if not isinstance(v, list) or any(x not in allowed for x in v):
            errs.append(f"{key} must be a list of {allowed}")
    if row["family"] in (row["also_fits"] or []):
        errs.append("also_fits must not contain family")
    if row["decision"] not in DECISIONS:
        errs.append(f"decision must be one of {DECISIONS}")
    if not 5 <= len(str(row["reason"])) <= 200:
        errs.append("reason must be 5-200 characters")
    claims = row["claims"]
    if not isinstance(claims, dict) or set(claims) != set(CLAIMS):
        errs.append(f"claims must have exactly the keys {CLAIMS}")
        claims = {}
    for name, c in claims.items():
        if not isinstance(c, dict) or set(c) != {"value", "quote"} or c["value"] not in ("yes", "no", "unclear"):
            errs.append(f"claims.{name} must be {{value: yes|no|unclear, quote}}")
            continue
        if c["value"] == "unclear":
            if c["quote"]:
                errs.append(f"claims.{name}: unclear takes an empty quote")
            continue
        errs += _quote_ok(c["quote"], abstract, f"claims.{name}")
        if c["value"] == "yes" and NEGATION.search(str(c["quote"])):
            errs.append(f"claims.{name}: a 'yes' whose quote negates the claim; use 'no' or quote a positive statement")
    sr = row["solid_representation"]
    if not isinstance(sr, dict) or set(sr) != {"value", "quote"} or sr.get("value") not in SOLID_REPS:
        errs.append(f"solid_representation must be {{value: one of {SOLID_REPS}, quote}}")
    elif sr["value"] == "unclear":
        if sr["quote"]:
            errs.append("solid_representation: unclear takes an empty quote")
    else:
        errs += _quote_ok(sr["quote"], abstract, "solid_representation")
    return errs


def relevance(row):
    """(R, [c1, c2, c3, c4]) by ROW_SCHEMA: c1 = 2[fixed_solid] + [moving_interface], c2..c4 = 3[claim]."""
    y = {k: row["claims"][k]["value"] == "yes" for k in CLAIMS}
    c = [2 * y["fixed_solid"] + y["moving_interface"], 3 * y["conservation"], 3 * y["curvature_gt"],
         3 * y["contact_angle"]]
    return sum(c), c


def coverage(rows, manifest):
    """{'missing': ids without a valid row, 'duplicate': ids with several valid rows} over the manifest."""
    seen = {}
    for r in rows:
        if not validate_screen_row(r, manifest):
            seen[r["paper_id"]] = seen.get(r["paper_id"], 0) + 1
    return {"missing": sorted(set(manifest) - set(seen)), "duplicate": sorted(k for k, n in seen.items() if n > 1)}


def shortlist(rows, manifest, n=25, floor=3, background=()):
    """The papers to read in full: valid shortlist candidates only, ranked by relevance (ties by paper_id); at least
    `floor` from each method family that has them; background papers are listed separately and not counted.
    Returns {'shortlist': [...], 'background': [...], 'none_found': [...], 'short_of_floor': {...}}."""
    cand = {}
    for r in rows:
        if r.get("decision") == "shortlist_candidate" and not validate_screen_row(r, manifest):
            cand[r["paper_id"]] = r
    ranked = sorted(cand.values(), key=lambda r: (-relevance(r)[0], r["paper_id"]))
    bg = [r["paper_id"] for r in ranked if r["paper_id"] in set(background)]
    ranked = [r for r in ranked if r["paper_id"] not in set(background)]
    picked, short = [], {}
    for fam in METHOD_FAMILIES:
        of = [r for r in ranked if r["family"] == fam]
        picked += of[:floor]
        if len(of) < floor:
            short[fam] = len(of)
    chosen = {r["paper_id"] for r in picked}
    for r in ranked:
        if len(chosen) >= n:
            break
        if r["paper_id"] not in chosen:
            picked.append(r)
            chosen.add(r["paper_id"])
    picked = sorted(picked, key=lambda r: (-relevance(r)[0], r["paper_id"]))
    return {"shortlist": [{"paper_id": r["paper_id"], "family": r["family"], "relevance": relevance(r)[0],
                           "criteria": relevance(r)[1]} for r in picked],
            "background": bg, "none_found": [f for f, k in short.items() if k == 0], "short_of_floor": short}


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("validate", "coverage", "shortlist"):
        p = sub.add_parser(name)
        p.add_argument("--manifest", required=True)
        p.add_argument("--rows", required=True)
        if name == "validate":
            p.add_argument("--batch", help="comma-separated paper ids of the batch")
        if name == "shortlist":
            p.add_argument("--n", type=int, default=25)
            p.add_argument("--floor", type=int, default=3)
            p.add_argument("--background", default="", help="comma-separated paper ids read but not counted")
    a = ap.parse_args(argv)
    manifest, rows = load_manifest(a.manifest), load_rows(a.rows)
    if a.cmd == "validate":
        batch = set(a.batch.split(",")) if a.batch else None
        out = [{"paper_id": r.get("paper_id") if isinstance(r, dict) else None,
                "errors": validate_screen_row(r, manifest, batch)} for r in rows]
        print(json.dumps({"rows": len(out), "passed": sum(1 for o in out if not o["errors"]),
                          "failed": [o for o in out if o["errors"]]}, indent=1))
        return 0 if all(not o["errors"] for o in out) else 1
    if a.cmd == "coverage":
        cov = coverage(rows, manifest)
        print(json.dumps({"manifest": len(manifest), "missing": len(cov["missing"]), "duplicate": cov["duplicate"],
                          "missing_ids": cov["missing"]}, indent=1))
        return 0 if not cov["missing"] and not cov["duplicate"] else 1
    res = shortlist(rows, manifest, a.n, a.floor, [x for x in a.background.split(",") if x])
    print(json.dumps(res, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
