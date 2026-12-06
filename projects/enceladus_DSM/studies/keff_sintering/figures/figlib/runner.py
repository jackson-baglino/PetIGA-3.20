"""figlib.runner -- build ONE figure target in a clean process and record
everything it depended on.

    python -m figlib.runner <Figure> <variant> <out_dir>

Run by build_figures.py / build_batch.py in a subprocess, never by hand. The
parent sets MPLCONFIGDIR to an empty directory and SOURCE_DATE_EPOCH. This
process:

  1. installs an audit hook (sys.addaudithook) that records every file opened
     and every directory listed or globbed;
  2. resets matplotlib and applies the rules (figlib.style.apply);
  3. imports the target's module and calls its function with the registry's
     arguments, which returns (fig, values);
  4. runs figlib.check and refuses to save a figure that fails it;
  5. saves PDF and PNG with fixed metadata;
  6. writes values.json (the numbers the figure shows; captions use these)
     and deps.json (files read, listings, repo modules, package versions).

Files read under a registered data root must belong to one of the target's
registered runs or inputs, otherwise the build fails: the registry cannot
drift from what a figure actually reads.
"""
from __future__ import annotations

import os
import sys

_OPENED: set[str] = set()
_LISTED: set[str] = set()
_GLOBBED: set[str] = set()


def _hook(event, args):
    try:
        if event == "open":
            p = args[0]
            if isinstance(p, (str, bytes, os.PathLike)):
                _OPENED.add(os.path.abspath(os.fsdecode(p)))
        elif event in ("os.listdir", "os.scandir"):
            p = args[0] if args and args[0] is not None else "."
            if isinstance(p, (str, bytes, os.PathLike)):
                _LISTED.add(os.path.abspath(os.fsdecode(p)))
        elif event == "glob.glob":
            _GLOBBED.add(os.path.abspath(os.fsdecode(args[0])))
    except Exception:
        pass


sys.addaudithook(_hook)

import importlib  # noqa: E402
import json  # noqa: E402
from importlib import metadata  # noqa: E402
from pathlib import Path  # noqa: E402

FIG_DIR = Path(__file__).resolve().parents[1]
PROJ = FIG_DIR.parents[2]


def _env_file(p: str) -> bool:
    """Inside the Python installation (venv, stdlib): covered by the package
    versions, not hashed file by file."""
    return any(_under(p, x) for x in {sys.prefix, sys.base_prefix, sys.exec_prefix})


def _under(p: str, root: str) -> bool:
    root = os.path.abspath(root)
    return p == root or p.startswith(root.rstrip(os.sep) + os.sep)


def _repo_modules() -> list[str]:
    """Source files of every imported module from the repo or FIG_EXTRA_PATH
    (not the Python installation, which the package versions cover)."""
    extra = [x for x in os.environ.get("FIG_EXTRA_PATH", "").split(os.pathsep) if x]
    out = set()
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if not isinstance(f, str) or not f.endswith(".py"):
            continue
        f = os.path.abspath(f)
        if _env_file(f):
            continue
        if _under(f, str(PROJ)) or any(_under(f, x) for x in extra):
            out.add(f)
    return sorted(out)


def _package_versions(mod_names) -> dict:
    dists = metadata.packages_distributions()
    out = {}
    for name in sorted({m.split(".")[0] for m in mod_names}):
        for dist in dists.get(name, []):
            try:
                out[dist] = metadata.version(dist)
            except metadata.PackageNotFoundError:
                pass
    return out


def main():
    fig_name, variant, out_dir = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    for extra in filter(None, os.environ.get("FIG_EXTRA_PATH", "").split(os.pathsep)):
        sys.path.insert(0, extra)
    sys.path.insert(0, str(FIG_DIR))
    from figlib import registry, style, check  # noqa: E402
    reg = registry.load()
    entry = reg["figures"][fig_name]["variants"][variant]
    style.apply()
    import matplotlib.pyplot as plt  # noqa: E402

    mod_name, func_name = entry["module"].split(":")
    fn = getattr(importlib.import_module(mod_name), func_name)
    fig, values = fn(**entry.get("args", {}))

    exempt = entry.get("check_exempt", [])
    problems = check.check(fig, exempt=exempt)
    if problems:
        sys.stderr.write(f"{fig_name}:{variant} fails the figure checks:\n  " + "\n  ".join(problems) + "\n")
        sys.exit(3)

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = out_dir / fig_name
    fig.savefig(f"{stem}.pdf", dpi=style.PAGE["dpi"], transparent=style.PAGE["transparent"],
                metadata={"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None})
    fig.savefig(f"{stem}.png", dpi=style.PAGE["dpi"], transparent=style.PAGE["transparent"],
                metadata={"Software": None})
    plt.close(fig)

    # ---- what the build depended on ----
    run_ids = registry.run_ids(reg, entry.get("runs", []))
    allowed = [registry.run_entry(reg, i)["local"] for i in run_ids]
    allowed += [str(registry.input_path(reg, n)) for n in entry.get("inputs", [])]
    roots = list(reg.get("data_roots", {}).values())
    data_files, stray = [], []
    # The registry and the rules are fingerprinted separately (the target's
    # own registry entry; the whole rules file), so they are not whole-file
    # inputs here: an edit to another figure's entry must not rebuild this one.
    from figlib.build import RULES  # noqa: E402
    covered = {os.path.abspath(str(registry.path())), os.path.abspath(str(RULES))}
    for p in sorted(_OPENED):
        if not os.path.isfile(p) or _env_file(p) or p in covered:
            continue
        if any(_under(p, r) for r in roots):
            if any(_under(p, a) for a in allowed):
                data_files.append(p)
            else:
                stray.append(p)
        elif _under(p, str(PROJ)) and not p.endswith((".py", ".pyc")):
            data_files.append(p)               # repo inputs: rules, registry, CSVs
    if stray:
        sys.stderr.write(f"{fig_name}:{variant} read files that are not in its registry entry:\n  "
                         + "\n  ".join(stray) + "\n")
        sys.exit(4)
    modules = _repo_modules()
    deps = {
        "files": data_files,
        "listings": sorted(p for p in _LISTED if os.path.isdir(p) and any(_under(p, r) for r in roots)),
        "globs": sorted(g for g in _GLOBBED if any(_under(g, r) for r in roots)),
        "modules": modules,
        "packages": _package_versions(list(sys.modules)),
        "python": sys.version.split()[0],
        "check_exempt": exempt,
    }
    with open(out_dir / "values.json", "w") as fh:
        json.dump(values, fh, indent=1, sort_keys=True)
    with open(out_dir / "deps.json", "w") as fh:
        json.dump(deps, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
