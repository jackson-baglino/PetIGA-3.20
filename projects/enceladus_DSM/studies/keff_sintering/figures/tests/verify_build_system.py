#!/usr/bin/env python3
"""Self-test of the figure build system's change detection.

    venv_enceladus/bin/python studies/keff_sintering/figures/tests/verify_build_system.py

Builds a throw-away world in a temporary folder -- a fixture run copied from
the campaign (series, logs, opts and ONE stored snapshot), a registry naming
it, a copy of the rules, two figure modules (A reads the run, B reads nothing)
and their caption templates -- and runs build_batch.py against it case by
case. Each case states which targets must be rebuilt and which copied.

Writes the result table to tests/verify_build_system.txt (committed).
Exit 0 only if every case passes.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIG_DIR = HERE.parent
PY = sys.executable
SRC_RUN = Path("/Volumes/Seagate/enceladus_DSM/keff_sintering_campaign/"
               "packing_2D_phi0.325_Rave50um_LR40_seed1702_L2mm_eps1000nm_perxy_T-20__snow_T-20_h1.00_30d")
COPY = ["k_eff.csv", "SSA_evo.dat", "outp.txt", "igasol.dat", "solver.opts", "snow_T-20_h1.00_30d.opts",
        "packing_2D_phi0.325_Rave50um_LR40_seed1702_L2mm_eps1000nm_perxy_T-20.opts", "sol_00029.dat"]


def setup(T: Path):
    run = T / "data" / SRC_RUN.name
    run.mkdir(parents=True)
    for f in COPY:
        shutil.copy2(SRC_RUN / f, run / f)
    mods = T / "mods"
    shutil.copytree(HERE / "selftest_figs", mods)
    rules = tomllib.loads((FIG_DIR / "figure_rules.toml").read_text())
    text = (FIG_DIR / "figure_rules.toml").read_text().replace(
        'snapshot_frames = "thirds"', 'snapshot_frames = "any"')
    assert rules["content"]["snapshot_frames"] == "thirds"
    (T / "rules.toml").write_text(text)
    reg = {
        "schema": 1,
        "data_roots": {"fixture": str(T / "data")},
        "runs": {"fx": {"local": str(run), "hpc": None, "phi": 0.325, "T": -20, "seed": 1702}},
        "run_sets": {}, "inputs": {},
        "figures": {
            "TestA": {"manuscript": "a", "variants": {"a": {
                "module": "selftest_a:build", "args": {"run": "fx"}, "runs": ["fx"],
                "caption": str(mods / "caption_a.txt")}}},
            "TestB": {"manuscript": "b", "frozen": False, "variants": {"b": {
                "module": "selftest_b:build", "args": {}, "runs": [],
                "caption": str(mods / "caption_b.txt")}}},
        },
    }
    (T / "registry.json").write_text(json.dumps(reg, indent=1))
    return run, mods


def batch(T: Path, *extra) -> tuple[int, dict, str]:
    """Run build_batch.py; return (exit code, {target: status}, output)."""
    env = dict(os.environ, FIG_REGISTRY=str(T / "registry.json"), FIG_RULES=str(T / "rules.toml"),
               FIG_EXTRA_PATH=str(T / "mods"))
    p = subprocess.run([PY, str(FIG_DIR / "build_batch.py"), "--batch-root", str(T / "batches"),
                        "--allow-dirty", *extra], env=env, capture_output=True, text=True)
    status = {}
    for line in p.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 2 and ":" in parts[0] and parts[1] in ("rebuilt", "copied", "FAILED"):
            status[parts[0]] = parts[1]
    return p.returncode, status, p.stdout + p.stderr


def latest(T: Path) -> Path:
    bs = sorted((p for p in (T / "batches").iterdir() if p.is_dir() and not p.name.endswith(".partial")),
                key=lambda p: p.stat().st_mtime)
    return bs[-1]


def main():
    rows, ok_all = [], True

    def case(name, got, want, detail=""):
        nonlocal ok_all
        ok = got == want
        ok_all &= ok
        rows.append(f"{'PASS' if ok else 'FAIL'}  {name}\n      want {want}\n      got  {got}"
                    + (f"\n      {detail}" if detail and not ok else ""))

    with tempfile.TemporaryDirectory(prefix="figselftest_") as td:
        T = Path(td)
        run, mods = setup(T)
        A, B = "TestA:a", "TestB:b"

        rc, st, out = batch(T)
        case("first batch builds everything", (rc, st), (0, {A: "rebuilt", B: "rebuilt"}), out)
        rc, st, out = batch(T)
        case("second batch, nothing changed: everything copied", (rc, st), (0, {A: "copied", B: "copied"}), out)

        r = T / "rules.toml"
        r.write_text(r.read_text().replace('muted = "#5c5c5c"', 'muted = "#5d5d5d"'))
        rc, st, out = batch(T)
        case("rules changed: everything rebuilt", (rc, st), (0, {A: "rebuilt", B: "rebuilt"}), out)

        (mods / "selftest_a.py").write_text((mods / "selftest_a.py").read_text() + "\n# edited\n")
        rc, st, out = batch(T)
        case("figure A module edited: only A rebuilt", (rc, st), (0, {A: "rebuilt", B: "copied"}), out)

        (mods / "caption_b.txt").write_text((mods / "caption_b.txt").read_text() + "Edited.\n")
        rc, st, out = batch(T)
        case("caption B template edited: only B rebuilt", (rc, st), (0, {A: "copied", B: "rebuilt"}), out)

        with open(run / "k_eff.csv", "a") as fh:
            fh.write("")                                  # no-op write: content unchanged
        rc, st, out = batch(T)
        case("data file touched, content unchanged: copied", (rc, st), (0, {A: "copied", B: "copied"}), out)

        ssa = run / "SSA_evo.dat"
        lines = ssa.read_text().splitlines(keepends=True)
        ssa.write_text("".join(lines[:-1]))               # drop the last row: content changed
        rc, st, out = batch(T)
        case("data file content changed: only A rebuilt", (rc, st), (0, {A: "rebuilt", B: "copied"}), out)

        (run / "new_file.opts").write_text("# a new file in the run directory\n")
        rc, st, out = batch(T)
        case("file added to the run directory: only A rebuilt", (rc, st), (0, {A: "rebuilt", B: "copied"}), out)

        rc1, _, _ = batch(T, "--force"); b1 = latest(T)
        rc2, _, _ = batch(T, "--force"); b2 = latest(T)
        import matplotlib.image as mpimg
        import numpy as np
        same = {}
        for fig in ("TestA", "TestB"):
            pa, pb = b1 / fig / f"{fig}.png", b2 / fig / f"{fig}.png"
            same[f"{fig} png pixels"] = bool(np.array_equal(mpimg.imread(pa), mpimg.imread(pb)))
            same[f"{fig} pdf bytes"] = (b1 / fig / f"{fig}.pdf").read_bytes() == (b2 / fig / f"{fig}.pdf").read_bytes()
        case("two forced builds are identical (PNG pixels, PDF bytes)", (rc1, rc2, same),
             (0, 0, {k: True for k in same}))

        reg = json.loads((T / "registry.json").read_text())
        reg["figures"]["TestB"]["frozen"] = True
        (T / "registry.json").write_text(json.dumps(reg, indent=1))
        rc, st, out = batch(T)                            # registry entry changed -> rebuilt, pixels same
        case("frozen B rebuilt with identical output: passes", rc, 0, out)
        case("registry edit to B's entry leaves A copied", st.get(A), "copied", out)
        (mods / "selftest_b.py").write_text((mods / "selftest_b.py").read_text().replace("x ** 2, style", "x ** 3, style"))
        rc, st, out = batch(T)
        case("frozen B changes without --accept: batch fails", rc, 1, out)
        rc, st, out = batch(T, "--accept", "TestB")
        case("frozen B changes with --accept TestB: passes", rc, 0, out)

        reg["figures"]["TestC"] = {"manuscript": "c", "variants": {"c": {
            "module": "selftest_c:build", "args": {"stray": run.name + "/outp.txt"}, "runs": [],
            "caption": None}}}
        (T / "registry.json").write_text(json.dumps(reg, indent=1))
        rc, st, out = batch(T, "--only", "TestC")
        case("a figure reading an unregistered run is refused", (rc, "read files that are not in its registry entry" in out),
             (1, True), out)

    text = "Figure build system self-test\n\n" + "\n".join(rows) + f"\n\n{'ALL PASS' if ok_all else 'SOME FAILED'}\n"
    (HERE / "verify_build_system.txt").write_text(text)
    print(text)
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
