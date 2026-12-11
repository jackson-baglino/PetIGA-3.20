#!/usr/bin/env python3
"""Independent cross-check of the Figure 7 state-law exponents.

Reads every run's k_eff.csv, SSA_evo.dat and outp.txt directly with numpy,
without figlib or the postprocess readers, and refits the exponent of
k_eff against SSA in log-log space in three ways:

  whole record   from the first sample with t >= 1 s, line through that
                 sample (what the theta_r = 0 slide used, -1.46)
  theta >= 30    samples with theta >= 30, free intercept (manuscript fit)
  theta < 3      the early transient alone, free intercept

Fits use the raw samples (no resampling), pooled over the five temperatures
of each packing, then averaged over the packings with porosity <= 0.375.
SSA's constant scale factor cancels in every fit, so column 0 of
SSA_evo.dat is used as it is.

    venv_enceladus/bin/python studies/keff_sintering/figures/tests/crosscheck_exponent.py

Writes tests/crosscheck_exponent.txt next to this file.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PHI_MAX = 0.375


def read_run(d: Path):
    k = np.genfromtxt(d / "k_eff.csv", delimiter=",", names=True)
    s = np.loadtxt(d / "SSA_evo.dat")
    ssa_by_step = {int(row[3]): row[0] for row in s}          # last row wins on restart
    keep = np.array([int(st) in ssa_by_step for st in k["step"]])
    t = k["time"][keep]
    kk = k["k_iso"][keep]
    ss = np.array([ssa_by_step[int(st)] for st in k["step"][keep]])
    m = re.search(r"tau_sub\s+([0-9.eE+-]+)\s*s", (d / "outp.txt").read_text())
    return t, kk, ss, float(m.group(1))


def slope_free(x, y):
    A = np.column_stack([x, np.ones_like(x)])
    return float(np.linalg.lstsq(A, y, rcond=None)[0][0])


def slope_origin(x, y):
    return float(np.sum(x * y) / np.sum(x * x))


def main():
    reg = json.loads((HERE.parent / "figure_registry.json").read_text())["runs"]
    per = {}
    for e in reg.values():
        if e.get("campaign") != "keff_sintering":
            continue
        t, k, s, tau = read_run(Path(e["local"]))
        i0 = int(np.argmax(t >= 1.0))
        t, k, s = t[i0:], k[i0:], s[i0:]
        th = t / tau
        X, Y = np.log10(s / s[0]), np.log10(k / k[0])
        d = per.setdefault((e["phi"], e["seed"]), {"whole": [[], []], "late": [[], []], "early": [[], []]})
        for key, w in (("whole", np.ones_like(th, bool)), ("late", th >= 30), ("early", th < 3)):
            d[key][0].append(X[w]); d[key][1].append(Y[w])
    rows, res = [], {}
    for (phi, seed), d in sorted(per.items()):
        cat = {k: (np.concatenate(v[0]), np.concatenate(v[1])) for k, v in d.items()}
        res[(phi, seed)] = {"whole": slope_origin(*cat["whole"]), "late": slope_free(*cat["late"]),
                            "early": slope_free(*cat["early"])}
        r = res[(phi, seed)]
        rows.append(f"{phi:6.3f} {seed:5d}   {r['whole']:7.3f}   {r['late']:7.3f}   {r['early']:7.3f}")
    good = [k for k in res if k[0] <= PHI_MAX]
    mean = {k: float(np.mean([res[g][k] for g in good])) for k in ("whole", "late", "early")}
    text = ("Independent exponent check (raw files, raw samples, no figlib)\n\n"
            "   phi  seed   whole record   theta>=30   theta<3\n" + "\n".join(rows) +
            f"\n\nmean over {len(good)} packings with phi <= {PHI_MAX}:\n"
            f"  whole record, through the opening sample : {mean['whole']:.3f}\n"
            f"  theta >= 30, free intercept              : {mean['late']:.3f}\n"
            f"  theta < 3, free intercept                : {mean['early']:.3f}\n")
    (HERE / "crosscheck_exponent.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
