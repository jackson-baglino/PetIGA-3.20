#!/usr/bin/env python3
"""Fill the manuscript's final figure folder in iCloud with every main-text figure.

    venv_enceladus/bin/python studies/keff_sintering/figures/sync_final_figures.py [--dry-run]

build_batch.py runs this after every successful batch, so the folder always
holds the current manuscript version of each figure. Sources:

  figures on the figure system (manuscript variant in figure_registry.json):
      the <Figure>/ folder of the newest complete batch on the Seagate drive
  figures not ported yet (Figures 1-4):
      the live ManuscriptFigures round (LEGACY_ROUND below), until they are
      ported; then they come from the batch like the rest

Supporting-information figures come from ManuscriptFigures/supplement/
(filled by collect_manuscript_figures.py from their study folders) and from
the figure system (registry entries marked "supplement": true, once their
"manuscript" variant is set), and go to supplement/pdf/ and supplement/png/.

Each figure is copied under its canonical name (the names the Overleaf
project uses): PDFs into pdf/, PNGs into png/, and the caption, when it has
one, into captions/. NOTES.txt says
where each file came from. Only files this script wrote before are replaced
or removed (listed in .sync_manifest.json); anything else in the folder,
such as the user's own files, is left alone.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
FINAL = (Path.home() / "Library/Mobile Documents/com~apple~CloudDocs/Documents/Research/Projects"
         / "Enceladus_DSM/Manuscript/FinalFigures")
BATCH_ROOT = Path("/Volumes/Seagate/enceladus_DSM")
LEGACY_ROUND = BATCH_ROOT / "ManuscriptFigures/v6_2026-10-20"   # live round of collect_manuscript_figures.py
SUPPLEMENT = BATCH_ROOT / "ManuscriptFigures/supplement"

# Figure number -> canonical file stem (as in collect_manuscript_figures.CANON).
CANON = {
    "Figure1": "Figure1_mechanisms_aggregate",
    "Figure2": "Figure2_homogenization_method",
    "Figure3": "Figure3_molaro_validation",
    "Figure4": "Figure4_saturated_neck_growth",
    "Figure5": "Figure5_gallery",
    "Figure6": "Figure6_keff_collapse",
    "Figure7": "Figure7_state_law",
}
MANIFEST = ".sync_manifest.json"


def newest_batch(root: Path) -> Path | None:
    """The newest complete batch: EnceladusDSMFigures_<date>[_N], not .partial,
    not the scratch folder, ordered by (date, N)."""
    def key(p: Path):
        tail = p.name.split("_", 1)[1]
        date, _, n = tail.partition("_")
        return (date, int(n) if n.isdigit() else 1)
    cands = [p for p in root.glob("EnceladusDSMFigures_*")
             if p.is_dir() and not p.name.endswith(".partial") and (p / "batch_index.json").exists()]
    return max(cands, key=key) if cands else None


def plan():
    """[(source path, destination name, note)] for every file to copy."""
    reg = json.loads((HERE / "figure_registry.json").read_text())["figures"]
    batch = newest_batch(BATCH_ROOT)
    index = json.loads((batch / "batch_index.json").read_text()) if batch else {}
    items = []
    for fig, stem in CANON.items():
        var = (reg.get(fig) or {}).get("manuscript")
        folder = index.get(f"{fig}:{var}") if var else None
        if folder and batch:
            src = batch / folder
            note = f"{batch.name}/{folder} (figure build system)"
            for ext in ("pdf", "png"):
                items.append((src / f"{fig}.{ext}", f"{ext}/{stem}.{ext}", note))
            if (src / "caption.txt").exists():
                items.append((src / "caption.txt", f"captions/{stem}_caption.txt", note))
        else:
            note = f"ManuscriptFigures/{LEGACY_ROUND.name} (old script, not ported yet)"
            for ext in ("pdf", "png"):
                items.append((LEGACY_ROUND / f"{stem}.{ext}", f"{ext}/{stem}.{ext}", note))
    # Supplementary figures on the figure system ("supplement": true), once a
    # version is chosen (its "manuscript" variant): supplement/pdf and png.
    for fig, fentry in reg.items():
        var = fentry.get("manuscript")
        folder = index.get(f"{fig}:{var}") if (fentry.get("supplement") and var) else None
        if folder and batch:
            src = batch / folder
            note = f"{batch.name}/{folder} (figure build system, supporting information)"
            for ext in ("pdf", "png"):
                items.append((src / f"{fig}.{ext}", f"supplement/{ext}/{fig}.{ext}", note))
            if (src / "caption.txt").exists():
                items.append((src / "caption.txt", f"supplement/captions/{fig}_caption.txt", note))
    for f in sorted(SUPPLEMENT.glob("*")):
        if f.suffix in (".pdf", ".png"):
            items.append((f, f"supplement/{f.suffix[1:]}/{f.name}", "ManuscriptFigures/supplement (supporting information)"))
    return batch, items


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="list what would be copied, copy nothing")
    a = ap.parse_args()
    batch, items = plan()
    missing = [str(s) for s, _, _ in items if not s.exists()]
    if missing:
        raise SystemExit("sources missing, nothing copied:\n  " + "\n  ".join(missing))
    if a.dry_run:
        for s, d, _ in items:
            print(f"{d:45s} <- {s}")
        return
    FINAL.mkdir(parents=True, exist_ok=True)
    mpath = FINAL / MANIFEST
    old = set(json.loads(mpath.read_text())) if mpath.exists() else set()
    new = {d for _, d, _ in items} | {"NOTES.txt"}
    for name in sorted(old - new):                  # ours before, not produced now
        (FINAL / name).unlink(missing_ok=True)
    for s, d, _ in items:
        (FINAL / d).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(s, FINAL / d)
    lines = [f"Manuscript figures, refreshed {dt.datetime.now():%Y-%m-%d %H:%M} by "
             "studies/keff_sintering/figures/sync_final_figures.py",
             f"newest batch: {batch.name if batch else 'none'}", ""]
    seen = set()
    for _, d, note in items:
        stem = ("supplement: " if d.startswith("supplement/") else "") + Path(d).stem.removesuffix("_caption")
        if stem not in seen:
            seen.add(stem)
            lines.append(f"{stem:32s} {note}")
    (FINAL / "NOTES.txt").write_text("\n".join(lines) + "\n")
    mpath.write_text(json.dumps(sorted(new), indent=1))
    print(f"synced {len(items)} files to {FINAL}")


if __name__ == "__main__":
    main()
