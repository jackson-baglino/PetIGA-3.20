#!/usr/bin/env python3
"""A4-A7. Extensions beyond the paper, built on the reproduced model.

    venv_lunar/bin/python analysis/a4_extensions.py

A4  Why do 10-um ice abundances cluster? Area fraction against mass fraction (T42's inverse: area odds = mass
    odds x D_reg rho_reg / (D_ice rho_ice) for intimate; area = v' for areal), and 2BD against wt%. For areal
    mixtures, the band depth of a bright, featured ice patch next to a dark, featureless regolith patch is
    BD = 1 - (a r_i,min + (1-a) r_r) / (a r_i,c + (1-a) r_r); this closed form is compared with the model.
A5  Pore-filling ice: regolith of initial porosity P0 = 0.70 whose pores are a fraction s full of ice. Then the
    porosity is P = P0 (1 - s) and the ice volume fraction of the solids is v' = s P0 / (s P0 + 1 - P0).
    Intimate mixture, ice grains 10 and 100 um. Hapke's porosity model is valid only for P > 0.60 (10-um grains)
    and P > 0.50 (1-mm grains) at 1 um (paper p. 22), so s < 0.14 and s < 0.29.
A6  How thick a dry lag hides ice: an order-of-magnitude estimate, not from the paper's equations. Extinction
    coefficient of a particulate layer E = 1.5 (1 - P) / D (geometric cross-section of spheres per volume);
    two-way vertical transmission exp(-2 E L); L95 = ln(20) / (2 E) is the lag thickness that removes 95 %.
A7  Detection threshold at SNR 30: the smallest wt% whose 2BD minus 1 sigma exceeds the 0 wt% 2BD plus 1 sigma
    (paper's noise model, 300 realizations).
Outputs: results/a4_extensions.json, figures/a4_clustering.png, figures/a5_pore_filling.png.
"""
import json
from dataclasses import replace

import numpy as np

from common import OUT, FIG, MIX_COLOR, SIZE_LS, SIZE_MARK, INK2, AQUA, check_figure, plt
from hapke import metrics as hm, mixing, model

MIXES, SIZES = ("intimate", "areal"), (10, 100, 1000)
BASE = model.Config()
WT = np.arange(0, 101, 1.0)
res = {}

# ---------------------------------------------------------------- A4
a4 = {}
fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.5))
for mix in MIXES:
    for D in SIZES:
        a = mixing.to_area_fraction(WT / 100, "mass", mix, D, 70.0, 920.0, 2900.0)
        r = model.run(replace(BASE, mixture=mix, D_ice_um=float(D)))
        bd = np.array([m["BD2"] for m in r["metrics"]])
        a4[f"{mix}_{D}"] = dict(area_at_10wt=float(a[10]), area_at_50wt=float(a[50]), BD2_at_50=float(bd[50]),
                                BD2_at_100=float(bd[100]), BD2_ratio_50_100=float(bd[50] / bd[100]))
        if not (mix == "areal" and D != 10):
            axes[0].plot(WT, a, color=MIX_COLOR[mix], ls=SIZE_LS[D], label=f"{mix}, {D} µm" if mix == "intimate"
                         else "areal (any size)")
        axes[1].plot(WT, bd, color=MIX_COLOR[mix], ls=SIZE_LS[D], label=f"{mix}, {D} µm")
# closed form for the 10-um areal band depth
r = model.run(replace(BASE, mixture="areal", D_ice_um=10.0, fractions_pct=np.array([0.0, 100.0])))
wl, ri, rr = r["wavelength_um"], r["spectra"][:, 1], r["spectra"][:, 0]
x, rn, hull = hm.continuum_removed(wl, ri, 1.82, 2.24)
band = (wl >= 1.99) & (wl <= 2.056)
jmin = np.argmin(np.interp(wl[band], x, rn))
lam_min = wl[band][jmin]
ri_min = np.interp(lam_min, wl, ri)
ri_c = ri_min / np.interp(lam_min, x, rn)
rr_min = np.interp(lam_min, wl, rr)
a_ar = mixing.to_area_fraction(WT / 100, "mass", "areal", 10, 70.0, 920.0, 2900.0)
bd_closed = 1 - (a_ar * ri_min + (1 - a_ar) * rr_min) / (a_ar * ri_c + (1 - a_ar) * rr_min)
bd_model = np.array([m["BD2"] for m in model.run(replace(BASE, mixture="areal", D_ice_um=10.0))["metrics"]])
a4["areal10_closed_form_max_abs_diff"] = float(np.abs(bd_closed - bd_model).max())
a4["areal10_brightness"] = dict(r_ice_continuum=float(ri_c), r_ice_min=float(ri_min), r_reg=float(rr_min))
axes[1].plot(WT[::5], bd_closed[::5], ls="none", marker="o", ms=3, mfc="none", mec=INK2,
             label="closed form, areal 10 µm")
axes[0].set_xlabel("Ice mass fraction (wt%)")
axes[0].set_ylabel("Ice area fraction (cross-section)")
axes[1].set_xlabel("Ice mass fraction (wt%)")
axes[1].set_ylabel("2 µm band depth, 2BD")
axes[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
h, lab = axes[1].get_legend_handles_labels()
axes[1].legend(h, lab, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
fig.tight_layout()
check_figure(fig, FIG / "a4_clustering.png")
res["A4"] = a4
print("A4:", json.dumps(a4, indent=1))

# ---------------------------------------------------------------- A5
P0 = 0.70
s = np.linspace(0, 0.6, 61)
a5 = {"P0": P0, "valid_s_max_10um": float(1 - 0.60 / P0), "valid_s_max_1mm": float(1 - 0.50 / P0)}
fig, ax = plt.subplots(figsize=(4.6, 3.0))
for D in (10, 100):
    bd = []
    for si in s:
        P = P0 * (1 - si)
        v = si * P0 / (si * P0 + 1 - P0)
        rr_ = model.run(replace(BASE, mixture="intimate", D_ice_um=float(D), porosity=P, abundance_type="volume",
                                fractions_pct=np.array([100 * v])))
        bd.append(rr_["metrics"][0]["BD2"])
    bd = np.array(bd)
    m_wt = 100 * mixing.volume_prime_to_mass(s * P0 / (s * P0 + 1 - P0), 920.0, 2900.0)
    s_lo, s_hi = 1 - 0.60 / P0, 1 - 0.50 / P0     # paper p. 22: P > 60 % for 10-um grains, P > 50 % for 1-mm grains
    smax = s_lo if D == 10 else s_hi             # 100 um: between the two limits; the upper one is optimistic
    a5[f"D{D}"] = dict(BD2_at_s_lo=float(np.interp(s_lo, s, bd)), wt_at_s_lo=float(np.interp(s_lo, s, m_wt)),
                       BD2_at_s_hi=float(np.interp(s_hi, s, bd)), wt_at_s_hi=float(np.interp(s_hi, s, m_wt)),
                       BD2_at_s05=float(np.interp(0.5, s, bd)))
    ok = s <= s_lo
    mid = (s >= s_lo) & (s <= smax)
    out_ = s >= smax
    ax.plot(s[ok] * 100, bd[ok], color=MIX_COLOR["intimate"], ls=SIZE_LS[D], label=f"{D} µm ice, valid")
    if mid.sum() > 1:
        ax.plot(s[mid] * 100, bd[mid], color="#f2a27f", ls=SIZE_LS[D], label=f"{D} µm ice, validity uncertain")
    ax.plot(s[out_] * 100, bd[out_], color="#a8a7a1", ls=SIZE_LS[D], label=f"{D} µm ice, outside validity")
for smax in (a5["valid_s_max_10um"], a5["valid_s_max_1mm"]):
    ax.axvline(smax * 100, color=INK2, lw=0.8, ls=":")
ax.set_xlabel("Pore space filled with ice, s (%)")
ax.set_ylabel("2 µm band depth, 2BD")
ax.legend(frameon=False, loc="lower right", fontsize=7)
fig.tight_layout()
check_figure(fig, FIG / "a5_pore_filling.png")
res["A5"] = a5
print("A5:", json.dumps(a5, indent=1))

# ---------------------------------------------------------------- A6
a6 = []
for P in (0.70, 0.90):
    for D in (20.0, 70.0, 150.0):
        E = 1.5 * (1 - P) / (D * 1e-6)
        a6.append(dict(porosity=P, D_um=D, efold_um=float(1e6 / E), L95_um=float(1e6 * np.log(20) / (2 * E))))
res["A6"] = a6
print("A6:")
for row in a6:
    print(f"   P {row['porosity']:.2f}  D {row['D_um']:5.0f} um   1/E {row['efold_um']:6.0f} um   L95 {row['L95_um']:6.0f} um")

# ---------------------------------------------------------------- A7
a7 = {}
for mix in MIXES:
    for D in SIZES:
        r = model.run(replace(BASE, mixture=mix, D_ice_um=float(D), fractions_pct=np.arange(0, 31, 1.0)))
        st = [hm.noise_metrics(r["wavelength_um"], r["spectra"][:, j], n_real=300, seed=j)["BD2"]
              for j in range(r["spectra"].shape[1])]
        base = st[0][0] + st[0][1]
        thr = next((int(w) for w, (med, sd) in zip(r["fractions_pct"], st) if med - sd > base), None)
        a7[f"{mix}_{D}"] = dict(threshold_wt=thr, BD2_noise_at_0=st[0])
res["A7"] = a7
print("A7:", {k: v["threshold_wt"] for k, v in a7.items()})
(OUT / "a4_extensions.json").write_text(json.dumps(res, indent=1))
