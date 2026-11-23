"""Check 4: independent physics checks of the modeler's public functions.

Paper: Kachmar & Ehlmann 2026 (JGR Planets 131, e2025JE009415), Eqs 1-4 (pp. 3-5),
11-13, 15 (p. 7), 17-23 (p. 8), 25, 28 (pp. 9-10), convex hull (p. 13).
Exact Chandrasekhar H (isotropic): 1/H(mu) = sqrt(1-w) + (w/2) int_0^1 mu' H(mu')/(mu+mu') dmu'
(Chandrasekhar 1960, Radiative Transfer, ch. V), solved by Nystrom iteration on Gauss-Legendre nodes.
Usage: python check_physics.py [STUDY_DIR]
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

STUDY = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
sys.path.insert(0, str(STUDY))
from hapke import data, metrics, mixing, optics, rt  # noqa: E402

print(f"# study={STUDY}")
OK = True


def emit(check, claim, ok, det):
    global OK
    OK &= bool(ok)
    print(json.dumps({"check": check, "claim": claim, "pass": bool(ok), "details": det}, default=float))


# ---------------------------------------------------------------- inputs
wl_ice, n_raw, k_raw = data.load_ice_nk("mastrapa", "crystalline", 100)
wl_reg, _ = data.load_regolith("epoxi", "highlands")
wl = wl_reg[(wl_reg >= 1.2) & (wl_reg <= 2.5)]
n, k = np.interp(wl, wl_ice, n_raw), np.interp(wl, wl_ice, k_raw)
print(f"# Mastrapa crystalline 100 K, {wl.size} wavelengths {wl[0]}-{wl[-1]} um")

# ---------------------------------------------------------------- P1 omega
D = np.logspace(0, 4, 41)                      # 1 um .. 10 mm
W = np.array([optics.single_scattering_albedo(n, k, wl, d) for d in D])  # (nD, nwl)
dW = np.diff(W, axis=0)
pos = k > 0
emit("omega_range", "omega in [0,1] for D 1um-10mm, all wavelengths",
     (W.min() >= 0) and (W.max() <= 1), dict(min=W.min(), max=W.max(), nD=D.size))
emit("omega_monotone", "omega strictly decreasing in D wherever k>0",
     bool(np.all(dW[:, pos] < 0)), dict(n_k_pos=int(pos.sum()), max_dW=float(dW[:, pos].max()),
                                        n_flat_pairs=int((dW[:, pos] >= 0).sum()), n_pairs=int(dW[:, pos].size)))
# why flat: E = exp(-alpha <D>) underflows relative to Se, so omega -> Se exactly in float64
Dm_all = np.array([2 / 3 * (n ** 2 - (n ** 2 - 1) ** 1.5 / n) * d for d in D])
E_all = np.exp(-4 * np.pi * k / wl * Dm_all)
flat = np.zeros_like(W, bool)
flat[1:] = dW >= 0
emit("omega_nonincreasing", "omega non-increasing in D everywhere; every flat step has E=exp(-alpha<D>) < 1e-16 at both D",
     bool(np.all(dW <= 0) and np.all(E_all[1:][flat[1:]] < 1e-16) and np.all(E_all[:-1][flat[1:]] < 1e-16)),
     dict(max_dW=float(dW.max()), max_E_at_flat=float(max(E_all[1:][flat[1:]].max(initial=0), E_all[:-1][flat[1:]].max(initial=0))),
          smallest_D_flat_um=float(D[1:][flat[1:].any(1)].min()) if flat.any() else None))
# independent recomputation of Eqs 17-23 (s=0)
Se = 0.05 + ((n - 1) ** 2 + k ** 2) / ((n + 1) ** 2 + k ** 2)
Si = 1.014 - 4 / (n * (n + 1) ** 2)
alpha = 4 * np.pi * k / wl
Dm = 2 / 3 * (n ** 2 - (n ** 2 - 1) ** 1.5 / n) * 100.0
Th = np.exp(-alpha * Dm)
w_mine = Se + (1 - Se) * (1 - Si) * Th / (1 - Si * Th)
w_mod = optics.single_scattering_albedo(n, k, wl, 100.0)
emit("omega_eqs17_23", "modeler omega equals Eqs 17-23 recomputed here (D=100 um), max abs < 1e-12",
     np.abs(w_mine - w_mod).max() < 1e-12, dict(max_abs=np.abs(w_mine - w_mod).max()))

# ---------------------------------------------------------------- P2 omega->0
mu0, mu = np.cos(np.radians(30)), 1.0
K07 = -np.log(1 - 1.209 * 0.3 ** (2 / 3)) / (1.209 * 0.3 ** (2 / 3))
emit("K_eq3", "porosity_K(0.7) equals Eq 3 recomputed", abs(rt.porosity_K(0.7) - K07) < 1e-14,
     dict(K_mine=K07, K_mod=rt.porosity_K(0.7)))
ws = 10.0 ** -np.arange(1, 13)
r = rt.r_bidirectional(ws, mu0, mu, K07, 1.0)
lim = K07 / (4 * (mu0 + mu))
emit("r_omega0", "r -> 0 linearly as omega -> 0, r/omega -> K/(4(mu0+mu))",
     bool(r[-1] < 1e-12 and abs(r[-1] / ws[-1] / lim - 1) < 1e-9 and np.all(np.diff(r) < 0)),
     dict(r_at_w1e12=r[-1], ratio_over_limit=r[-1] / ws[-1] / lim))


# ---------------------------------------------------------------- exact H
def H_exact(w, N=200, it=None, tol=None):
    """Standard form H(mu) = 1 + (w/2) mu H(mu) int_0^1 H(mu')/(mu+mu') dmu' (Nystrom + Newton)."""
    from scipy.optimize import fsolve
    x, g = np.polynomial.legendre.leggauss(N)
    x, g = 0.5 * (x + 1), 0.5 * g
    Kmat = g / (x[:, None] + x)
    Hn = np.ones(N)
    for _ in range(300):                       # fixed-point start
        Hn = 1 / (1 - 0.5 * w * x * (Kmat @ Hn))
    Hn = fsolve(lambda h: h - 1 - 0.5 * w * x * h * (Kmat @ h), Hn, xtol=1e-14)
    f = lambda m: 1 / (1 - 0.5 * w * np.atleast_1d(m) * np.sum(g * Hn / (np.atleast_1d(m)[:, None] + x), 1))
    return f, x, g, Hn


# validate solver: zeroth moment identity and tabulated H(1; w=1)=2.90781
Hf, x, g, Hn = H_exact(0.9)
m0 = np.sum(g * Hn)
Hf1, *_ = H_exact(1.0, N=400, it=200000, tol=1e-13)
emit("H_solver_valid", "exact-H solver: int H = (2/w)(1-sqrt(1-w)) at w=0.9 and H(1;w=1)=2.9078 (Chandrasekhar table)",
     abs(m0 - 2 / 0.9 * (1 - np.sqrt(0.1))) < 1e-8 and abs(Hf1(1.0)[0] - 2.9078) < 5e-4,
     dict(moment=m0, moment_exact=2 / 0.9 * (1 - np.sqrt(0.1)), H1_w1=Hf1(1.0)[0]))

wgrid = np.concatenate([np.linspace(0.01, 0.99, 99), [0.999, 1.0]])
errs_r, errs_H = [], []
for w in wgrid:
    Hf, *_ = H_exact(w, it=200000, tol=1e-13)
    r_ex = w * Hf(mu0)[0] * Hf(mu)[0] / (4 * (mu0 + mu))
    r_ap = rt.r_bidirectional(w, mu0, mu, 1.0, 1.0)
    errs_r.append(r_ap / r_ex - 1)
    mm = np.linspace(0, 1, 51)
    errs_H.append(np.max(np.abs(rt.H(mm, w, 1.0) / Hf(mm) - 1)))
errs_r = np.array(errs_r)
i = int(np.argmax(np.abs(errs_r)))
emit("H_approx_r", "Eq 4 (K=1, i=30, e=0) with Eq 2 H is within 4 % of exact-H r for all omega",
     np.abs(errs_r).max() <= 0.04,
     dict(max_rel=errs_r[i], at_omega=wgrid[i], rel_at_w=dict(zip(["0.1", "0.5", "0.9", "1.0"],
          [errs_r[np.argmin(abs(wgrid - v))] for v in (0.1, 0.5, 0.9, 1.0)])),
          max_rel_H_any_mu=float(max(errs_H))))

# ---------------------------------------------------------------- Eq 13 vs integral
def iso_int(w, K, Hfun):
    # Eq 11 isotropic term: K w/(4 pi) int_0^2pi int_0^1 H(mu0)H(mu') mu'/(mu0+mu') dmu' dPhi
    xx, gg = np.polynomial.legendre.leggauss(2000)
    xx, gg = 0.5 * (xx + 1), 0.5 * gg
    return K * w / 2 * Hfun(mu0) * np.sum(gg * Hfun(xx) * xx / (mu0 + xx))


rows = {}
for K in (1.0, K07):
    rel = []
    for w in wgrid:
        num = float(np.squeeze(iso_int(w, K, lambda m: rt.H(np.asarray(m), w, K))))
        e13 = 1 - np.sqrt(1 - w) * rt.H(mu0, w, K)
        rel.append(num / e13 - 1)
        if round(w, 3) in (0.1, 0.5, 0.9, 1.0):
            rows[f"K{K:.4f}_w{w:.1f}"] = (round(float(num), 4), round(float(e13), 4))
    rel = np.array(rel)
    rows[f"K{K:.4f}_maxrel"] = (float(rel[np.argmax(abs(rel))]), float(wgrid[np.argmax(abs(rel))]))
# with exact H, K=1, Eq 13 must hold exactly (Chandrasekhar identity) -> validates the integration
Hf, *_ = H_exact(0.5, it=200000, tol=1e-14)
ex = iso_int(0.5, 1.0, lambda m: Hf(np.asarray(m, float)))
e13x = 1 - np.sqrt(0.5) * Hf(mu0)[0]
claimed = {"K1.0000_w0.1": (0.0178, 0.0194), "K1.0000_w0.5": (0.1220, 0.1317),
           "K1.0000_w0.9": (0.4239, 0.4418), "K1.0000_w1.0": (1.0308, 1.0),
           f"K{K07:.4f}_w0.5": (0.1654, 0.1583), f"K{K07:.4f}_w1.0": (0.9936, 1.0)}
match = all(abs(rows[kk][0] - v[0]) <= 1.5e-4 and abs(rows[kk][1] - v[1]) <= 1.5e-4 for kk, v in claimed.items() if kk in rows)
missing = [kk for kk in claimed if kk not in rows]
maxrel = max(abs(rows["K1.0000_maxrel"][0]), abs(rows[f"K{K07:.4f}_maxrel"][0]))
ex = float(np.squeeze(ex))
emit("eq13_exactH", "with exact H and K=1, numerical integral of Eq 11 iso term equals Eq 13 (to 1e-8)",
     abs(ex - e13x) < 1e-8, dict(num=ex, eq13=float(e13x)))
emit("eq13_vs_integral", "modeler: Eq 13 differs from the integral (approx H) by up to ~9 %, values as quoted",
     match and not missing and 0.07 <= maxrel <= 0.11, dict(rows=rows, missing=missing, max_abs_rel=maxrel,
                                                            note="K for P=0.7 is %.4f; notes quote 1.4405" % K07))

# ---------------------------------------------------------------- abundance round trip
m = np.linspace(0, 1, 1001)
for mix in ("areal", "intimate"):
    for Di in (10.0, 100.0, 1000.0):
        a = mixing.to_area_fraction(m, "mass", mix, Di, 70.0, 920.0, 2900.0)
        # MATLAB fractions() / Eq 25+28 independent forward form
        if mix == "intimate":
            a_ind = (m / Di / 920) / (m / Di / 920 + (1 - m) / 70 / 2900)
        else:
            a_ind = (m / 920) / (m / 920 + (1 - m) / 2900)
        back = mixing.volume_prime_to_mass(mixing.area_to_volume_prime(a, mix, Di, 70.0), 920.0, 2900.0)
        e1, e2 = np.abs(a - a_ind).max(), np.abs(back - m).max()
        emit("mass_area_roundtrip", f"{mix} D={Di:g}: mass->area matches independent form and Eq25->Eq28 returns m (1e-12)",
             e1 < 1e-12 and e2 < 1e-12, dict(max_abs_vs_independent=e1, max_abs_roundtrip=e2))

# ---------------------------------------------------------------- convex hull
worst_above, worst_shoulder, worst_hull = 0.0, 0.0, 0
nspec = 0
for mode in ("areal", "intimate"):
    for d in (10, 100, 1000):
        A = np.loadtxt(STUDY / f"results/ours_default/ModelSpectra_{mode}_{d}um_mass.txt", skiprows=1)
        lam = A[:, 0]
        for j in range(1, A.shape[1]):
            for hr, mw in ((metrics.HULL_15, metrics.MIN_15), (metrics.HULL_2, metrics.MIN_2)):
                xs, rn, h = metrics.continuum_removed(lam, A[:, j], *hr)
                worst_above = max(worst_above, float(rn.max() - 1))
                _, _, info = metrics.band_metrics(lam, A[:, j], hr, mw)
                for s in ("left", "right"):
                    worst_shoulder = max(worst_shoulder, float(abs(rn[xs == info[s]][0] - 1)))
                # independent upper hull (scipy Qhull): vertices on the upper side
                pts = np.column_stack([xs, A[(lam >= hr[0]) & (lam <= hr[1]), j]])
                cv = ConvexHull(pts).vertices
                # a vertex is on the upper hull if it lies on or above the chord between end points' upper chain
                ys_up = np.interp(xs[cv], xs[h], pts[h, 1])
                up = set(cv[np.abs(pts[cv, 1] - ys_up) < 1e-13])
                worst_hull = max(worst_hull, len(up ^ set(h)))
                nspec += 1
emit("hull_majorant", "continuum >= spectrum on every hull window (r_N <= 1 + 1e-12)",
     worst_above <= 1e-12, dict(max_rN_minus_1=worst_above, n_windows=nspec))
emit("hull_shoulders", "r_N = 1 (to 1e-12) at both band shoulders", worst_shoulder <= 1e-12,
     dict(max_abs=worst_shoulder))
emit("hull_vs_qhull", "modeler's upper-hull vertices equal Qhull's upper vertices", worst_hull == 0,
     dict(max_symmetric_difference=worst_hull))
sys.exit(0 if OK else 1)
