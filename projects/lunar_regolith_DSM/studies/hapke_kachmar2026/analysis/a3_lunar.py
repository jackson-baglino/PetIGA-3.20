#!/usr/bin/env python3
"""A3. The lunar case study (paper Section 3.3, Fig 15) and what it implies.

    venv_lunar/bin/python analysis/a3_lunar.py

Model as in Section 2.6.1: the analog of Li et al.'s "true reflectance" is the hemispherical-directional
reflectance factor of the ice-regolith mixture, r_hd (Eq 15), isotropic, emission e = 0, with the M3 average
polar sunlit regolith (i = 30 deg, e = 0 deg) converted to single-scattering albedo; porosity 70 %, regolith 70 um.
Ice: Mastrapa crystalline 100 K (Fig 15a) and Iwabuchi & Yang 160 K (Fig 15b). Crater spectra: ICE_Li2018.txt.
For each crater and each model curve (mixing mode, grain size), the closest wt% in the scaled (2IBD, 2BD) plane.
Outputs: results/a3_lunar.json, figures/a3_lunar.png.
"""
import json

import numpy as np

from common import OUT, FIG, MIX_COLOR, SIZE_LS, INK, INK2, check_figure, plt
from hapke import data, metrics, mixing, optics, rt

MIXES, SIZES = ("intimate", "areal"), (10, 100, 1000)
WT = np.arange(0, 101, 1.0)
P, D_REG, RHO_REG, RHO_ICE = 0.70, 70.0, 2900.0, 920.0


def rhd_models(dataset, T, wl):
    wl_ice, n_raw, k_raw = data.load_ice_nk(dataset, "crystalline", T)
    wr, rr = data.load_regolith("m3", None)
    K = rt.porosity_K(P)
    w_reg = rt.invert_albedo_lut(np.interp(wl, wr, rr), np.cos(np.radians(30)), 1.0, K, 1.0)
    n, k = optics.interp_nk(wl, wl_ice, n_raw, k_raw)
    out = {}
    for mix in MIXES:
        for D in SIZES:
            w_ice = optics.single_scattering_albedo(n, k, wl, D, s=0.0)
            a = mixing.to_area_fraction(WT / 100, "mass", mix, D, D_REG, RHO_ICE, RHO_REG)[None, :]
            J0 = 0.0  # isotropic
            if mix == "areal":
                spec = mixing.areal_mix(a, rt.r_hd(w_ice[:, None], 1.0, K, J0), rt.r_hd(w_reg[:, None], 1.0, K, J0))
            else:
                spec = rt.r_hd(mixing.intimate_omega(a, w_ice[:, None], w_reg[:, None]), 1.0, K, J0)
            out[(mix, D)] = [metrics.all_metrics(wl, spec[:, j]) for j in range(spec.shape[1])]
    return out


def main():
    wl_li, li = data.load_li2018()
    sel = (wl_li >= 1.2) & (wl_li <= 2.5)
    wl = wl_li[sel]
    obs = {name: metrics.all_metrics(wl, s[sel]) for name, s in li.items()}
    res = {"crater_metrics": obs, "grid": f"{wl.size} M3 channels {wl.min():.3f}-{wl.max():.3f} um"}
    print(res["grid"])
    for name, m in obs.items():
        print(f"  {name:15s} 2BD {m['BD2']:.3f}  2IBD {m['IBD2']:.4f}  1.5BD {m['BD15']:.3f}  NIR {m['NIR_slope']:.1f}")
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.0), sharey=True)
    for ax, (label, ds, T) in zip(axes, (("Mastrapa et al., crystalline 100 K", "mastrapa", 100),
                                         ("Iwabuchi and Yang, 160 K", "iy", 160))):
        mods = rhd_models(ds, T, wl)
        allx = np.array([m["IBD2"] for v in mods.values() for m in v])
        ally = np.array([m["BD2"] for v in mods.values() for m in v])
        sx, sy = np.ptp(allx), np.ptp(ally)
        res[label] = {}
        for crater, m in obs.items():
            best = []
            for (mix, D), v in mods.items():
                d = np.hypot((np.array([x["IBD2"] for x in v]) - m["IBD2"]) / sx,
                             (np.array([x["BD2"] for x in v]) - m["BD2"]) / sy)
                j = int(np.argmin(d))
                best.append(dict(mix=mix, D=D, wt=float(WT[j]), dist=float(d[j])))
            best.sort(key=lambda b: b["dist"])
            res[label][crater] = best
            print(f"{label} | {crater}: " + "; ".join(f"{b['mix'][:3]} {b['D']} um {b['wt']:.0f} wt% (d={b['dist']:.3f})"
                                                   for b in best[:4]))
        for (mix, D), v in mods.items():
            ax.plot([x["IBD2"] for x in v], [x["BD2"] for x in v], color=MIX_COLOR[mix], ls=SIZE_LS[D], lw=1.2,
                    label=f"{mix}, {D} µm")
            for w in (10, 30, 50):
                ax.plot(v[w]["IBD2"], v[w]["BD2"], ls="none", marker="o", ms=2.5, color=MIX_COLOR[mix])
        for crater, m in obs.items():
            ax.plot(m["IBD2"], m["BD2"], ls="none", marker="*", ms=9, color=INK, mec="white", mew=0.6)
            lab, off = {"R": ("Rozh", (-30, 6)), "F": ("Faus", (-30, -5)), "d": ("deG", (-26, 4))}[crater[0]]
            ax.annotate(lab, (m["IBD2"], m["BD2"]), xytext=off, textcoords="offset points", fontsize=7.5, color=INK)
        ax.set_title(label)
        ax.set_xlabel("2 µm band area, 2IBD (µm)")
        ax.set_xlim(0, 0.12)
        ax.set_ylim(0, 0.6)
    axes[0].set_ylabel("2 µm band depth, 2BD")
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.1))
    fig.text(0.99, 0.02, "dots: 10, 30, 50 wt%", ha="right", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.12, 1, 1))
    check_figure(fig, FIG / "a3_lunar.png")
    (OUT / "a3_lunar.json").write_text(json.dumps(res, indent=1, default=str))


if __name__ == "__main__":
    main()
