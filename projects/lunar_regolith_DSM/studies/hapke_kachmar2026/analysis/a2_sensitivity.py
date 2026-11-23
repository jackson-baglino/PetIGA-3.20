#!/usr/bin/env python3
"""A2. Table 2 made quantitative: how wrong is the inferred ice when a model assumption is wrong?

    venv_lunar/bin/python analysis/a2_sensitivity.py

For each sensitivity test of the paper (Section 3.2), "truth" spectra are computed under the alternative
assumption (ice grain size 10/100/1000 um, both mixing modes, 10-100 wt% in steps of 10). Each truth is then
interpreted with the assumed (default) model: the nearest model in a pair of metrics, each metric scaled by its
range over the assumed grid, is taken as the inferred ice (mixing mode, grain size, wt% on a 1 % grid).
Outputs per test and metric pair: median and 90th-percentile |inferred - true| wt%, the share of cases with the
wrong grain size and with the wrong mixing mode. results/a2_sensitivity.json, figures/a2_sensitivity.png.
No noise is added: this is the bias from the wrong assumption alone.
"""
import json
from dataclasses import replace

import numpy as np

from common import OUT, FIG, check_figure, plt, BLUE, ORANGE, AQUA, INK2
from hapke import metrics as hm, model

MIXES, SIZES = ("intimate", "areal"), (10, 100, 1000)
GRID = np.arange(0, 101, 1.0)
TRUE = np.arange(10, 101, 10.0)
PAIRS = {"2BD vs 2IBD": ("BD2", "IBD2"), "NIR slope vs 2BD": ("NIR_slope", "BD2"),
         "1.5BD vs 2BD": ("BD15", "BD2")}
BASE = model.Config()

# (name, assumed config, truth config, paper's Table 2 row: abundance / grain size / mixing mode)
TESTS = [
    ("crystallinity", BASE, replace(BASE, phase="amorphous"), "<<10 wt% / Y / Y (1.5 um band)"),
    ("regolith (highlands->maria)", BASE, replace(BASE, regolith_terrain="maria"), "<~10 wt% / N / N"),
    ("porosity 70->90 %", BASE, replace(BASE, porosity=0.90), "<~20 wt% / N / N"),
    ("temperature 150->20 K", replace(BASE, temperature=150), replace(BASE, temperature=20), "<<10 wt% / N / N"),
    ("temperature 160->270 K (I&Y)", replace(BASE, dataset="iy", temperature=160),
     replace(BASE, dataset="iy", temperature=270), "<<10 wt% / N / N"),
    ("optical constants (M 150 K -> I&Y 160 K)", replace(BASE, temperature=150),
     replace(BASE, dataset="iy", temperature=160), ">10 wt% / Y / Y"),
    ("illumination (sun -> shadow)", BASE, replace(BASE, illumination="shadow"), "<~10 wt% / Y / Y (NIR slope)"),
    ("anisotropic, g = 15 deg", replace(BASE, phase_angle_deg=15.0),
     replace(BASE, anisotropic=True, phase_angle_deg=15.0), ">10 wt% / N / N"),
    ("anisotropic, g = 90 deg", replace(BASE, phase_angle_deg=90.0),
     replace(BASE, anisotropic=True, phase_angle_deg=90.0), ">10 wt% / N / N"),
    ("anisotropic, g = 150 deg", replace(BASE, phase_angle_deg=150.0),
     replace(BASE, anisotropic=True, phase_angle_deg=150.0), ">10 wt% / N / N"),
]


def table(cfg, fr, noise=False):
    rows = []
    for mix in MIXES:
        for D in SIZES:
            r = model.run(replace(cfg, mixture=mix, D_ice_um=float(D), fractions_pct=fr))
            for j, (f, m) in enumerate(zip(fr, r["metrics"])):
                row = dict(mix=mix, D=D, wt=f, **m)
                if noise:   # paper's noise model (Eq 34, SNR 30, x1.15, 7-band mean): std of each metric
                    nm = hm.noise_metrics(r["wavelength_um"], r["spectra"][:, j], n_real=300, seed=j)
                    row["std"] = {k: v[1] for k, v in nm.items()}
                rows.append(row)
    return rows


def noise_baseline(assumed, truth, pair):
    """Correct assumption, metrics shifted by +-1 sigma of the SNR-30 noise (4 sign combinations)."""
    shifted = []
    for t in truth:
        for sx in (-1, 1):
            for sy in (-1, 1):
                u = dict(t)
                u[pair[0]] = t[pair[0]] + sx * t["std"][pair[0]]
                u[pair[1]] = t[pair[1]] + sy * t["std"][pair[1]]
                shifted.append(u)
    return infer(assumed, shifted, pair)


def infer(assumed, truth, pair):
    xa = np.array([[r[p] for p in pair] for r in assumed])
    span = xa.max(0) - xa.min(0)
    out = []
    for t in truth:
        x = np.array([t[p] for p in pair])
        j = int(np.argmin((((xa - x) / span) ** 2).sum(1)))
        a = assumed[j]
        out.append(dict(err=a["wt"] - t["wt"], D_wrong=a["D"] != t["D"], mix_wrong=a["mix"] != t["mix"],
                        true=(t["mix"], t["D"], t["wt"]), inferred=(a["mix"], a["D"], a["wt"])))
    return out


def main():
    res = {}
    for name, ca, ct, paper in TESTS:
        A, T = table(ca, GRID), table(ct, TRUE)
        res[name] = {"paper_table2": paper}
        for pname, pair in PAIRS.items():
            o = infer(A, T, pair)
            e = np.abs([x["err"] for x in o])
            res[name][pname] = dict(median_abs_wt=float(np.median(e)), p90_abs_wt=float(np.percentile(e, 90)),
                                    max_abs_wt=float(e.max()), D_wrong=float(np.mean([x["D_wrong"] for x in o])),
                                    mix_wrong=float(np.mean([x["mix_wrong"] for x in o])))
        print(f"{name:42s} paper: {paper}")
        for pname in PAIRS:
            v = res[name][pname]
            print(f"   {pname:17s} |dwt| median {v['median_abs_wt']:5.1f}  p90 {v['p90_abs_wt']:5.1f}  "
                  f"max {v['max_abs_wt']:5.1f}   wrong size {100*v['D_wrong']:4.0f} %   wrong mix {100*v['mix_wrong']:4.0f} %")
    # control: assumed = truth must give zero error; baseline: same, with SNR-30 noise of +-1 sigma
    A = table(BASE, GRID)
    T = table(BASE, TRUE, noise=True)
    res["noise baseline (correct model, SNR 30, +-1 sigma)"] = {"paper_table2": "-"}
    print("noise baseline (correct model, SNR 30, +-1 sigma)")
    for pname, pair in PAIRS.items():
        o = noise_baseline(A, T, pair)
        e = np.abs([x["err"] for x in o])
        v = dict(median_abs_wt=float(np.median(e)), p90_abs_wt=float(np.percentile(e, 90)), max_abs_wt=float(e.max()),
                 D_wrong=float(np.mean([x["D_wrong"] for x in o])), mix_wrong=float(np.mean([x["mix_wrong"] for x in o])))
        res["noise baseline (correct model, SNR 30, +-1 sigma)"][pname] = v
        print(f"   {pname:17s} |dwt| median {v['median_abs_wt']:5.1f}  p90 {v['p90_abs_wt']:5.1f}  "
              f"max {v['max_abs_wt']:5.1f}   wrong size {100*v['D_wrong']:4.0f} %   wrong mix {100*v['mix_wrong']:4.0f} %")
    ctrl = infer(A, T, PAIRS["2BD vs 2IBD"])
    res["control (no wrong assumption)"] = dict(max_abs_wt=float(np.abs([x["err"] for x in ctrl]).max()),
                                                D_wrong=float(np.mean([x["D_wrong"] for x in ctrl])))
    print("control, assumed = truth:", res["control (no wrong assumption)"])
    (OUT / "a2_sensitivity.json").write_text(json.dumps(res, indent=1))

    names = ["noise baseline (correct model, SNR 30, +-1 sigma)"] + [t[0] for t in TESTS]
    fig, ax = plt.subplots(figsize=(6.5, 4.4))
    y = np.arange(len(names))
    for k, (pname, c, mk) in enumerate(zip(PAIRS, (BLUE, ORANGE, AQUA), ("o", "s", "^"))):
        med = [res[n][pname]["median_abs_wt"] for n in names]
        p90 = [res[n][pname]["p90_abs_wt"] for n in names]
        yy = y + (k - 1) * 0.25
        ax.hlines(yy, med, p90, color=c, lw=1.4)
        ax.plot(med, yy, ls="none", marker=mk, color=c, ms=4.5, label=f"{pname}: marker = median, line = 90th percentile")
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel("Abundance error from the wrong assumption, |inferred − true| (wt%)")
    ax.axvline(10, color=INK2, lw=0.8, ls=":")
    ax.legend(loc="upper center", bbox_to_anchor=(0.35, -0.13), ncol=1, frameon=False)
    fig.tight_layout()
    check_figure(fig, FIG / "a2_sensitivity.png")


if __name__ == "__main__":
    main()
