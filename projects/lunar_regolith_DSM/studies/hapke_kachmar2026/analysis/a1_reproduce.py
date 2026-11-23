#!/usr/bin/env python3
"""A1. Reproduction: our default spectra and metrics against the authors' published example outputs.

    venv_lunar/bin/python analysis/a1_reproduce.py

Inputs: results/ours_default/ (run_default.py) and data/reference_hidden/EXAMPLE_* (CaltechDATA 10.22002/a9brj-t5d68).
Outputs: results/a1_reproduction.json (differences, printed too), figures/a1_spectra.png, figures/a1_metrics.png.
"""
import json

import numpy as np

from common import (FIG, MIX_COLOR, OUT, REF, SIZE_LS, SIZE_MARK, STUDY, INK2, check_figure, plt, read_table)

OURS = STUDY / "results" / "ours_default"
MIXES, SIZES = ("intimate", "areal"), (10, 100, 1000)
METRICS = ("NIR_slope", "BD15", "IBD15", "BD2", "IBD2")


def spectra(folder, prefix, mix, D):
    t = read_table(folder / f"{prefix}ModelSpectra_{mix}_{D}um_mass.txt")
    keys = list(t)
    return t[keys[0]], np.column_stack([t[k] for k in keys[1:]])


def main():
    out = {"spectra": {}, "metrics": {}}
    for mix in MIXES:
        for D in SIZES:
            wo, so = spectra(OURS, "", mix, D)
            wr, sr = spectra(REF, "EXAMPLE_", mix, D)
            sel = (wo >= wr.min()) & (wo <= wr.max())
            ri = np.column_stack([np.interp(wo[sel], wr, sr[:, j]) for j in range(sr.shape[1])])
            rel = np.abs(so[sel] - ri) / np.abs(ri)
            iw, jf = np.unravel_index(np.argmax(rel), rel.shape)
            out["spectra"][f"{mix}_{D}"] = dict(max_rel=float(rel.max()), median_rel=float(np.median(rel)),
                                                worst_wl_um=float(wo[sel][iw]), worst_wt=int(jf))
    mo, mr = read_table(OURS / "ModelMetrics_mass.txt"), read_table(REF / "EXAMPLE_ModelMetrics_mass.txt")
    for mix in MIXES:
        for D in SIZES:
            so = (mo["mixture_type"] == mix) & (mo["ice_grain_size_um"] == D)
            sr = (mr["mixture_type"] == mix) & (mr["ice_grain_size_um"] == D)
            row = {}
            for m in METRICS:
                d = mo[m][so] - mr[m][sr]
                row[m] = dict(max_abs=float(np.abs(d).max()), median_abs=float(np.median(np.abs(d))),
                              ref_range=float(np.ptp(mr[m][sr])))
            out["metrics"][f"{mix}_{D}"] = row
    (OUT / "a1_reproduction.json").write_text(json.dumps(out, indent=1))
    for k, v in out["spectra"].items():
        print(f"spectra {k:14s} max rel {v['max_rel']:.2e} median {v['median_rel']:.2e} "
              f"(worst at {v['worst_wl_um']:.3f} um, {v['worst_wt']} wt%)")
    for k, v in out["metrics"].items():
        print(f"metrics {k:14s} " + "  ".join(f"{m} {v[m]['max_abs']:.3g}" for m in METRICS))

    # Figure 1: spectra, ours (lines) and authors (markers), 10 um and 1 mm, 0/20/100 wt%
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.6), sharey=True)
    for ax, D in zip(axes, (10, 1000)):
        for mix in MIXES:
            wo, so = spectra(OURS, "", mix, D)
            wr, sr = spectra(REF, "EXAMPLE_", mix, D)
            for j in (20, 100):
                ax.plot(wo, so[:, j], color=MIX_COLOR[mix], lw=1.2, ls="-" if j == 100 else "--")
                k = slice(None, None, 6)
                ax.plot(wr[k], sr[k, j], ls="none", marker="o", ms=2.6, mfc="none", mec=INK2, mew=0.6)
        wo, so = spectra(OURS, "", "intimate", D)
        ax.plot(wo, so[:, 0], color="#888780", lw=1.0)
        ax.set_title(f"{D} µm ice grains")
        ax.set_xlabel("Wavelength (µm)")
        ax.set_xlim(1.15, 2.55)
    axes[0].set_ylabel("Reflectance factor")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=MIX_COLOR["intimate"], label="intimate"),
         Line2D([], [], color=MIX_COLOR["areal"], label="areal"),
         Line2D([], [], color="#888780", label="regolith (0 wt%)"),
         Line2D([], [], color=INK2, ls="--", label="20 wt%"), Line2D([], [], color=INK2, label="100 wt%"),
         Line2D([], [], ls="none", marker="o", mfc="none", mec=INK2, label="authors' output")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.08))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    check_figure(fig, FIG / "a1_spectra.png")

    # Figure 2: metric plots like the paper's Fig 6 (2BD vs 2IBD, NIR slope vs 2BD), ours lines, authors markers
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.8))
    pairs = (("IBD2", "BD2"), ("BD2", "NIR_slope"))
    for ax, (xm, ym) in zip(axes, pairs):
        for mix in MIXES:
            for D in SIZES:
                so = (mo["mixture_type"] == mix) & (mo["ice_grain_size_um"] == D)
                sr = (mr["mixture_type"] == mix) & (mr["ice_grain_size_um"] == D)
                ax.plot(mo[xm][so], mo[ym][so], color=MIX_COLOR[mix], ls=SIZE_LS[D], lw=1.2)
                ax.plot(mr[xm][sr][::10], mr[ym][sr][::10], ls="none", marker=SIZE_MARK[D], ms=3.2, mfc="none",
                        mec=MIX_COLOR[mix], mew=0.7)
        ax.set_xlabel({"IBD2": "2 µm band area, 2IBD (µm)", "BD2": "2 µm band depth, 2BD"}[xm])
        ax.set_ylabel({"BD2": "2 µm band depth, 2BD", "NIR_slope": "NIR slope (%/µm)"}[ym])
        ax.set_xlim(left=0)
    h = [Line2D([], [], color=MIX_COLOR["intimate"], label="intimate"),
         Line2D([], [], color=MIX_COLOR["areal"], label="areal")]
    h += [Line2D([], [], color=INK2, ls=SIZE_LS[D], marker=SIZE_MARK[D], mfc="none", label=f"{D} µm") for D in SIZES]
    h += [Line2D([], [], color=INK2, label="lines: this model"),
          Line2D([], [], ls="none", marker="o", mfc="none", mec=INK2, label="markers: authors (every 10 wt%)")]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.14))
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    check_figure(fig, FIG / "a1_metrics.png")


if __name__ == "__main__":
    main()
