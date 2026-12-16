#!/usr/bin/env python3
"""Make a batch of manuscript figures: rebuild what changed, copy the rest.

    venv_enceladus/bin/python studies/keff_sintering/figures/build_batch.py
        [--only Figure6 Figure7:7B_t0 ...] [--force] [--accept Figure6 ...]
        [--batch-root /Volumes/Seagate/enceladus_DSM]

Writes <batch root>/EnceladusDSMFigures_<YYYY-MM-DD>[_N]/ with
  <Figure>/                      each figure's manuscript variant
  candidates/<Figure>_<variant>/ every other variant
each holding <Figure>.pdf/.png, caption.txt, values.json, deps.json and
build_manifest.json, plus BATCH_NOTES.txt (what was rebuilt or copied and
why, and every number that changed), batch_index.json and contact_sheet.png
at the top.

For each target the fingerprint (figlib/build.py) is computed from the
dependency set recorded by the target's build in the most recent batch. Equal
-> the previous folder is copied and its files are checked against the hashes
in its manifest. Different, or no previous build -> rebuilt.

Refuses to run while figure code, postprocess code, the rules or the registry
have uncommitted changes (build_figures.py is the iteration path), so every
batch maps to a commit.

Frozen figures (registry "frozen": true): if a rebuild changes their values or
pixels, the batch fails unless the figure is named in --accept.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(FIG_DIR))
from figlib import build, captions, registry  # noqa: E402

PROJ = FIG_DIR.parents[2]
BATCH_ROOT = Path("/Volumes/Seagate/enceladus_DSM")
PREFIX = "EnceladusDSMFigures_"
OUT_FILES = ("pdf", "png")


def git(*args) -> str:
    return subprocess.run(["git", *args], cwd=PROJ, capture_output=True, text=True).stdout.strip()


def dirty_paths() -> list[str]:
    paths = [str(FIG_DIR.relative_to(PROJ)), "postprocess"]
    out = git("status", "--porcelain", "--", *paths)
    return [l for l in out.splitlines() if l.strip()]


def batch_key(p: Path):
    m = re.fullmatch(PREFIX + r"(\d{4}-\d{2}-\d{2})(?:_(\d+))?", p.name)
    return (m.group(1), int(m.group(2) or 1)) if m else None


def previous_batch(root: Path):
    cands = [p for p in root.glob(PREFIX + "*") if p.is_dir() and batch_key(p)
             and (p / "batch_index.json").is_file()]
    return max(cands, key=batch_key) if cands else None


def new_batch_dir(root: Path) -> Path:
    day = dt.date.today().isoformat()
    p, n = root / f"{PREFIX}{day}", 1
    while p.exists() or p.with_name(p.name + ".partial").exists():
        n += 1
        p = root / f"{PREFIX}{day}_{n}"
    return p


def png_pixels_equal(a: Path, b: Path):
    import matplotlib.image as mpimg
    import numpy as np
    A, B = mpimg.imread(a), mpimg.imread(b)
    if A.shape != B.shape:
        return False, None
    diff = np.abs(A.astype(float) - B.astype(float)).max(axis=-1)
    return bool(diff.max() == 0), diff


def write_pixel_diff(diff, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.imsave(path, diff > 0, cmap="gray_r")


def contact_sheet(items, path: Path):
    """One page of every target's PNG, labelled. A review aid only."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    if not items:
        return
    n = len(items)
    cols = min(3, n)
    rows = (n + cols - 1) // cols
    fig, axs = plt.subplots(rows, cols, figsize=(6 * cols, 5 * rows), squeeze=False)
    for ax in axs.ravel():
        ax.set_axis_off()
    for ax, (name, png, status) in zip(axs.ravel(), items):
        img = mpimg.imread(png)
        ax.imshow(img)
        ax.set_title(f"{name}  [{status}]", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110, facecolor="white")
    plt.close(fig)


def flat(d, prefix=""):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(flat(v, f"{prefix}{k}."))
    elif isinstance(d, list):
        for i, v in enumerate(d):
            out.update(flat(v, f"{prefix}{i}."))
    else:
        out[prefix[:-1]] = d
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--only", nargs="*", default=None, help="targets (<Figure> or <Figure>:<variant>)")
    ap.add_argument("--force", action="store_true", help="rebuild every target")
    ap.add_argument("--accept", nargs="*", default=[], help="frozen figures allowed to change")
    ap.add_argument("--batch-root", type=Path, default=BATCH_ROOT)
    ap.add_argument("--allow-dirty", action="store_true",
                    help="build on uncommitted code (the self-test only; recorded as dirty)")
    ap.add_argument("--no-sync", action="store_true",
                    help="do not refresh the manuscript's final figure folder in iCloud")
    a = ap.parse_args()

    dirty = dirty_paths()
    if dirty and not a.allow_dirty:
        raise SystemExit("uncommitted changes in figure or postprocess code; commit first "
                         "(or iterate with build_figures.py):\n  " + "\n  ".join(dirty))
    lint = build.lint()
    if lint.returncode != 0:
        raise SystemExit("figure modules fail tests/lint_figs.py:\n" + lint.stdout)
    reg = registry.load()
    targets = registry.targets(reg)
    carried = []
    if a.only:
        want = set(a.only)
        carried = [t for t in targets if not (t[0] in want or f"{t[0]}:{t[1]}" in want)]
        targets = [t for t in targets if t not in carried]
    a.batch_root.mkdir(parents=True, exist_ok=True)
    prev = previous_batch(a.batch_root)
    prev_index = json.loads((prev / "batch_index.json").read_text()) if prev else {}
    final = new_batch_dir(a.batch_root)
    work = final.with_name(final.name + ".partial")
    work.mkdir(parents=True)
    commit = git("rev-parse", "HEAD")

    index, notes, sheet, failures = {}, [], [], []
    for fig, var, _entry in targets:
        key = f"{fig}:{var}"
        folder = registry.target_folder(reg, fig, var)
        dst = work / folder
        old_dir = prev / prev_index[key] if prev and key in prev_index else None
        old_man = None
        if old_dir and (old_dir / "build_manifest.json").is_file():
            old_man = json.loads((old_dir / "build_manifest.json").read_text())
        status, reason = None, None

        if old_man and not a.force:
            old_deps = json.loads((old_dir / "deps.json").read_text())
            fp, parts = build.fingerprint(reg, fig, var, old_deps)
            if fp == old_man["fingerprint"]:
                dst.mkdir(parents=True, exist_ok=True)
                for name, sha in old_man["outputs"].items():
                    shutil.copy2(old_dir / name, dst / name)
                    if build.sha_file(dst / name) != sha:
                        failures.append(f"{key}: copied {name} does not match its recorded hash")
                for name in ("values.json", "deps.json", "build_manifest.json"):
                    shutil.copy2(old_dir / name, dst / name)
                status, reason = "copied", f"unchanged since {prev.name}"
            else:
                reason = "changed: " + "; ".join(build.changed_parts(old_man["parts"], parts))
        if status is None:
            reason = reason or ("forced" if a.force and old_man else "first build")
            p = build.run_target(fig, var, dst)
            if p.returncode != 0:
                failures.append(f"{key}: build failed\n{p.stderr}")
                notes.append(f"{key:34s} FAILED   {reason}")
                continue
            deps = json.loads((dst / "deps.json").read_text())
            fp, parts = build.fingerprint(reg, fig, var, deps)
            outputs = {f"{fig}.{e}": build.sha_file(dst / f"{fig}.{e}") for e in OUT_FILES}
            outputs["values.json"] = build.sha_file(dst / "values.json")
            man = {"target": key, "fingerprint": fp, "parts": parts, "outputs": outputs,
                   "commit": commit, "dirty": bool(dirty), "batch": final.name, "reason": reason}
            (dst / "build_manifest.json").write_text(json.dumps(man, indent=1, sort_keys=True))
            status = "rebuilt"
            # frozen figures: values and pixels must not move without --accept
            if reg["figures"][fig].get("frozen") and old_man:
                same_vals = (json.loads((dst / "values.json").read_text())
                             == json.loads((old_dir / "values.json").read_text()))
                same_px, diff = png_pixels_equal(dst / f"{fig}.png", old_dir / f"{fig}.png")
                if not (same_vals and same_px):
                    if diff is not None:
                        write_pixel_diff(diff, dst / "pixel_diff.png")
                    if fig not in a.accept:
                        failures.append(f"{key}: FROZEN figure changed (values equal: {same_vals}, "
                                        f"pixels equal: {same_px}); rerun with --accept {fig} to allow")
        captions.write(reg, fig, var, dst)
        index[key] = folder
        notes.append(f"{key:34s} {status:8s} {reason}")
        sheet.append((key, dst / f"{fig}.png", status))
        if old_dir and (old_dir / "values.json").is_file() and status == "rebuilt":
            ov = flat(json.loads((old_dir / "values.json").read_text()))
            nv = flat(json.loads((dst / "values.json").read_text()))
            ch = [f"    {k}: {ov.get(k)!r} -> {nv.get(k)!r}" for k in sorted(set(ov) | set(nv))
                  if ov.get(k) != nv.get(k)]
            if ch:
                notes.append(f"  values changed ({len(ch)}):")
                notes.extend(ch[:200])

    # Targets left out by --only are carried over unchanged from the previous
    # batch, so every batch is complete. They are not checked for changes.
    for fig, var, _entry in carried:
        key = f"{fig}:{var}"
        if prev and key in prev_index:
            folder = registry.target_folder(reg, fig, var)
            shutil.copytree(prev / prev_index[key], work / folder)
            index[key] = folder
            notes.append(f"{key:34s} carried  not checked (left out by --only); from {prev.name}")
            sheet.append((key, work / folder / f"{fig}.png", "carried"))

    (work / "batch_index.json").write_text(json.dumps(index, indent=1, sort_keys=True))
    contact_sheet(sheet, work / "contact_sheet.png")
    head = [f"{final.name}", f"commit {commit}{' (DIRTY)' if dirty else ''}",
            f"previous batch: {prev.name if prev else 'none'}", ""]
    (work / "BATCH_NOTES.txt").write_text("\n".join(head + notes + [""] + (["FAILURES:"] + failures if failures else [])) + "\n")
    print("\n".join(head + notes))
    if failures:
        print("\nFAILURES:\n" + "\n".join(failures))
        print(f"\nbatch left incomplete at {work}")
        sys.exit(1)
    work.rename(final)
    print(f"\nwrote {final}")
    # Refresh the manuscript's final figure folder in iCloud from this batch.
    # A failure here does not undo the batch; rerun sync_final_figures.py.
    # Only real batches: not the self-test (other batch root, dirty tree).
    if not a.no_sync and a.batch_root == BATCH_ROOT and not dirty:
        r = subprocess.run([sys.executable, str(FIG_DIR / "sync_final_figures.py")], capture_output=True, text=True)
        print((r.stdout or r.stderr).strip() if r.returncode == 0 else
              f"final figure folder NOT refreshed:\n{r.stdout}{r.stderr}")


if __name__ == "__main__":
    main()
