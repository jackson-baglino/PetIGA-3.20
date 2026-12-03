"""figlib.build -- run a figure target in a controlled subprocess, and
fingerprint what it depended on.

The fingerprint of a target is a SHA-256 over:
  * the rules file, the target's registry entry (with the entries of the
    runs and inputs it names) and its caption template;
  * every repo source file the build imported (deps.json "modules");
  * the full content of every data/input file it read ("files");
  * the sorted contents of every data directory it listed or globbed
    ("listings", "globs"), so a new or removed file is noticed;
  * the Python version and the versions of the packages it imported, and
    the versions of the external tools it ran (none yet; Figure 1 will add
    pdflatex and mutool).

The dependency set is the one recorded by the PREVIOUS build of the target
(make-style). Anything that could change the set itself -- a code change, a
registry change -- changes a hashed file first, so the target is rebuilt and
a fresh set is recorded. Nothing is cached by size or mtime: every file is
hashed by content every time.
"""
from __future__ import annotations

import glob as _glob
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

from . import registry

FIG_DIR = Path(__file__).resolve().parents[1]
PROJ = FIG_DIR.parents[2]
RULES = Path(os.environ.get("FIG_RULES", FIG_DIR / "figure_rules.toml"))
SOURCE_DATE_EPOCH = "1764547200"        # 2025-12-01 00:00 UTC: a fixed date, not a build time


def sha_file(p) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha_json(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def env() -> dict:
    """The environment every figure process gets."""
    e = dict(os.environ)
    # A dedicated config folder: no user matplotlibrc can leak in, and the font
    # cache (a list of the installed fonts, not a style setting) is kept
    # between builds instead of being rebuilt for every figure.
    cfg = Path.home() / ".cache" / "enceladus_figures_mpl"
    cfg.mkdir(parents=True, exist_ok=True)
    for f in cfg.glob("matplotlibrc*"):
        raise RuntimeError(f"{f}: a matplotlibrc in the figure config folder would override the rules")
    e["MPLCONFIGDIR"] = str(cfg)
    e["SOURCE_DATE_EPOCH"] = SOURCE_DATE_EPOCH
    e["PYTHONHASHSEED"] = "0"
    e["PYTHONDONTWRITEBYTECODE"] = "1"
    e.pop("MPLBACKEND", None)
    return e


def run_target(fig: str, var: str, out_dir: Path) -> subprocess.CompletedProcess:
    """Build one target into out_dir (PDF, PNG, values.json, deps.json)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    return subprocess.run([sys.executable, "-m", "figlib.runner", fig, var, str(out_dir)],
                          cwd=FIG_DIR, env=env(), capture_output=True, text=True)


def lint() -> subprocess.CompletedProcess:
    """tests/lint_figs.py over figs/ (the builds refuse to run if it fails)."""
    return subprocess.run([sys.executable, str(FIG_DIR / "tests" / "lint_figs.py")],
                          capture_output=True, text=True)


def entry_closure(reg: dict, fig: str, var: str) -> dict:
    """The target's registry entry plus the entries of everything it names."""
    e = reg["figures"][fig]["variants"][var]
    ids = registry.run_ids(reg, e.get("runs", []))
    return {"entry": e, "frozen": reg["figures"][fig].get("frozen", False),
            "runs": {i: reg["runs"][i] for i in ids},
            "inputs": {n: reg["inputs"][n] for n in e.get("inputs", [])}}


def listing(p: str) -> list[str]:
    try:
        return sorted(os.listdir(p))
    except OSError:
        return ["<missing>"]


def fingerprint(reg: dict, fig: str, var: str, deps: dict) -> tuple[str, dict]:
    """(sha, parts): parts are the per-input hashes, kept in the manifest so a
    rebuild can say WHAT changed."""
    e = reg["figures"][fig]["variants"][var]
    cap = FIG_DIR / e["caption"] if e.get("caption") else None
    parts = {
        "rules": sha_file(RULES),
        "registry_entry": sha_json(entry_closure(reg, fig, var)),
        "caption_template": sha_file(cap) if cap and cap.is_file() else "<none>",
        "modules": {m: (sha_file(m) if os.path.isfile(m) else "<missing>") for m in deps.get("modules", [])},
        "files": {f: (sha_file(f) if os.path.isfile(f) else "<missing>") for f in deps.get("files", [])},
        "listings": {d: sha_json(listing(d)) for d in deps.get("listings", [])},
        "globs": {g: sha_json(sorted(_glob.glob(g))) for g in deps.get("globs", [])},
        "env": sha_json(current_env(deps)),
    }
    return sha_json(parts), parts


def current_env(deps: dict) -> dict:
    """The CURRENT versions of the packages the previous build imported, and
    the current Python. Compared with the recorded ones through the hash, so a
    package upgrade rebuilds the figures that import it."""
    from importlib import metadata
    pk = {}
    for dist in sorted(deps.get("packages", {})):
        try:
            pk[dist] = metadata.version(dist)
        except metadata.PackageNotFoundError:
            pk[dist] = "<missing>"
    return {"python": sys.version.split()[0], "packages": pk, "tools": deps.get("tools", {})}


def changed_parts(old: dict, new: dict) -> list[str]:
    """Human-readable list of the inputs whose hash differs."""
    out = []
    for k in sorted(set(old) | set(new)):
        a, b = old.get(k), new.get(k)
        if a == b:
            continue
        if isinstance(a, dict) and isinstance(b, dict):
            for f in sorted(set(a) | set(b)):
                if a.get(f) != b.get(f):
                    out.append(f"{k}: {f}")
        else:
            out.append(k)
    return out
