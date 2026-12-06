#!/usr/bin/env python3
"""Build figure targets for iteration -- no change detection, no batch folder.

    venv_enceladus/bin/python studies/keff_sintering/figures/build_figures.py Figure6:6C [Figure7 ...]
        [--out <dir>]

A target is <Figure>:<variant>, or <Figure> for all its variants. Each is
built by figlib.runner in a clean subprocess (rules applied, figure checks
enforced, deterministic save) into <out>/<Figure>_<variant>/, with its caption
rendered from values.json. Default --out: <batch root>/EnceladusDSMFigures_scratch/.

This is the iteration path: it may run on uncommitted code. Batches for the
manuscript are made by build_batch.py, which requires a clean tree.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(FIG_DIR))
from figlib import build, captions, registry  # noqa: E402

BATCH_ROOT = Path("/Volumes/Seagate/enceladus_DSM")


def expand(reg, names):
    out = []
    for n in names:
        fig, _, var = n.partition(":")
        if fig not in reg["figures"]:
            raise SystemExit(f"unknown figure {fig}")
        vs = [var] if var else list(reg["figures"][fig]["variants"])
        for v in vs:
            if v not in reg["figures"][fig]["variants"]:
                raise SystemExit(f"unknown variant {fig}:{v}")
            out.append((fig, v))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("targets", nargs="+")
    ap.add_argument("--out", type=Path, default=BATCH_ROOT / "EnceladusDSMFigures_scratch")
    a = ap.parse_args()
    lint = build.lint()
    if lint.returncode != 0:
        raise SystemExit("figure modules fail tests/lint_figs.py:\n" + lint.stdout)
    reg = registry.load()
    bad = 0
    for fig, var in expand(reg, a.targets):
        d = a.out / f"{fig}_{var}"
        p = build.run_target(fig, var, d)
        if p.returncode != 0:
            bad += 1
            print(f"FAILED {fig}:{var}\n{p.stderr}")
            continue
        captions.write(reg, fig, var, d)
        print(f"built  {fig}:{var} -> {d}")
        if p.stdout.strip():
            print("  " + p.stdout.strip().replace("\n", "\n  "))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
