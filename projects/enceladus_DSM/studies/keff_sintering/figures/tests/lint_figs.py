#!/usr/bin/env python3
"""Lint for the figure modules in figs/: style values and data reading belong
to figlib, not to a figure.

    venv_enceladus/bin/python studies/keff_sintering/figures/tests/lint_figs.py [files ...]

Flags, in figs/*.py (or the files given):
  * a style keyword given a literal value: fontsize, color/c, lw/linewidth,
    ms/markersize, mew, mec, mfc, edgecolor, facecolor, alpha, dpi, figsize,
    fontweight, family;
  * rcParams, set_title, suptitle, savefig, plt.figure, plt.subplots,
    tight_layout, constrained_layout -- figures are made, laid out and saved
    by figlib;
  * reading or fitting directly: open, np.loadtxt, np.genfromtxt, read_csv,
    np.polyfit, curve_fit -- data come from figlib.data, numbers from
    figlib.analysis.

Literals in DATA coordinates are allowed: ticks, limits, positions, inset
boxes belong to the figure. Exit 1 on any finding (build_figures and
build_batch run it first).
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parents[1]
STYLE_KW = {"fontsize", "color", "c", "lw", "linewidth", "ms", "markersize", "mew", "mec", "mfc",
            "edgecolor", "facecolor", "alpha", "dpi", "figsize", "fontweight", "family"}
BANNED_ATTR = {"rcParams", "set_title", "suptitle", "savefig", "subplots", "tight_layout",
               "constrained_layout", "loadtxt", "genfromtxt", "read_csv", "polyfit", "curve_fit"}
BANNED_NAME = {"open"}


def literal(node) -> bool:
    if isinstance(node, ast.Constant) and node.value is not None and not isinstance(node.value, bool):
        return True
    if isinstance(node, (ast.Tuple, ast.List)):
        return bool(node.elts) and all(literal(e) for e in node.elts)
    if isinstance(node, ast.UnaryOp) and isinstance(node.operand, ast.Constant):
        return True
    return False


def lint(path: Path) -> list[str]:
    tree = ast.parse(path.read_text(), filename=str(path))
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            for kw in node.keywords:
                if kw.arg in STYLE_KW and literal(kw.value):
                    out.append(f"{path.name}:{node.lineno}: style keyword {kw.arg}= given a literal; "
                               "take it from figlib.style / the rules")
            f = node.func
            if isinstance(f, ast.Attribute) and f.attr in BANNED_ATTR:
                out.append(f"{path.name}:{node.lineno}: .{f.attr}() is figlib's job")
            if isinstance(f, ast.Attribute) and f.attr == "figure" and isinstance(f.value, ast.Name) \
                    and f.value.id == "plt":
                out.append(f"{path.name}:{node.lineno}: plt.figure(); use figlib.style.figure()")
            if isinstance(f, ast.Name) and f.id in BANNED_NAME:
                out.append(f"{path.name}:{node.lineno}: {f.id}(); read data through figlib.data")
        if isinstance(node, ast.Attribute) and node.attr == "rcParams":
            out.append(f"{path.name}:{node.lineno}: rcParams; style comes from the rules")
    return sorted(set(out))


def main():
    files = [Path(f) for f in sys.argv[1:]] or sorted((FIG_DIR / "figs").glob("*.py"))
    found = []
    for f in files:
        found += lint(f)
    print("\n".join(found) if found else f"lint_figs: {len(files)} file(s) clean")
    sys.exit(1 if found else 0)


if __name__ == "__main__":
    main()
