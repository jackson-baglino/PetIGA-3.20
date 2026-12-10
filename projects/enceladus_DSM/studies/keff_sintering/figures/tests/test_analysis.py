#!/usr/bin/env python3
"""Unit tests of figlib.analysis on synthetic runs with known answers.

    venv_enceladus/bin/python studies/keff_sintering/figures/tests/test_analysis.py

Each synthetic run follows an exact power law k = k0 (SSA/SSA0)^p, with SSA
falling as a power of time, sampled on a deliberately uneven cadence (dense
early, sparse late, as the solver writes). Writes tests/test_analysis.txt.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from figlib import analysis as A  # noqa: E402

ROWS, OK = [], True


def check(name, cond, detail=""):
    global OK
    OK &= bool(cond)
    ROWS.append(f"{'PASS' if cond else 'FAIL'}  {name}" + (f"   ({detail})" if detail else ""))


def run(p=-0.8, k0=0.5, s0=4e4, tau=100.0, T=-20, phi=0.325, seed=1, t_end=3e5, bend=0.0):
    t = np.concatenate([[0.0, 1e-4], np.geomspace(1.2, 1e4, 60), np.linspace(1.1e4, t_end, 40), [30 * tau]])
    t = np.unique(t)
    t = t[t <= t_end]
    ssa = s0 * (1 + t / (50 * tau)) ** -0.1
    k = k0 * (ssa / s0) ** p * (1 + bend * np.exp(-t / (5 * tau)))
    i_open = int(np.argmax(t >= 1.0))
    return {"t": t, "td": t / 86400, "th": t / tau, "kiso": k, "ssa": ssa, "tau": tau,
            "i_open": i_open, "i_legacy": i_open, "T": T, "phi": phi, "seed": seed}


def main():
    r = run()
    # normalization
    k_r, s_r = A.reference(r, 0)
    check("theta_r = 0 takes the opening sample, not t = 0", k_r == r["kiso"][r["i_open"]] and s_r == r["ssa"][r["i_open"]])
    n = A.normalized(r, 0)
    check("normalized series start at 1 at theta_r = 0", abs(n["kn"][0] - 1) < 1e-12 and abs(n["sn"][0] - 1) < 1e-12)
    k30, _ = A.reference(r, 30)
    check("theta_r = 30 interpolates at theta = 30", abs(k30 - np.interp(30, r["th"], r["kiso"])) < 1e-12)
    # fits recover the exponent
    for theta_r in (0, 2.8, 30):
        for method in ("raw", "resampled"):
            res = A.state_law([r], theta_r, method=method)[(0.325, 1)]
            check(f"exact power law recovered, theta_r={theta_r}, {method}",
                  abs(res["p_ref"] + 0.8) < 1e-6 and abs(res["p_free"] + 0.8) < 1e-6,
                  f"p_ref={res['p_ref']:.6f} p_free={res['p_free']:.6f}")
    # reaches: corrected vs legacy cutoff
    short = run(t_end=4300.0)                 # ends at theta = 43, like the -40 C runs
    check("run ending at theta 43 is kept at theta_r = 30", A.reaches(short, 30))
    check("legacy cutoff (1.5 theta_r = 45) drops it", not A.reaches(short, 30, legacy=True))
    # a fitting window after the reference: normalized at the opening frame,
    # fitted on theta >= 30 only, so an early transient does not enter
    bt = run(bend=0.3)
    win = A.state_law([bt], 0, theta_fit=30)[(0.325, 1)]
    whole = A.state_law([bt], 0)[(0.325, 1)]
    check("fit window theta >= 30 skips an early transient (p = -0.8 to 1e-3)",
          abs(win["p_ref"] + 0.8) < 1e-3 and abs(whole["p_free"] + 0.8) > 1e-2,
          f"window {win['p_ref']:.5f}, whole record {whole['p_free']:.5f}")
    X0, _ = A.law_samples(bt, 0)
    check("fit window keeps every sample for plotting", len(win["X"][0]) == len(X0))
    th_open = bt["th"][bt["i_open"]:]
    check("fit window holds only samples with theta >= 30",
          len(win["X_fit"][0]) == int(np.sum(th_open >= 30)))
    win30 = A.state_law([bt], 30, theta_fit=30)[(0.325, 1)]
    check("fit slope does not depend on the normalization", abs(win["p_ref"] - win30["p_free"]) < 1e-9,
          f"{win['p_ref']:.6f} vs {win30['p_free']:.6f}")
    # resampling removes cadence weighting
    b = run(bend=0.3)                         # early transient: k above the law at small theta
    raw = A.state_law([b], 0, method="raw")[(0.325, 1)]["p_free"]
    res = A.state_law([b], 0, method="resampled")[(0.325, 1)]["p_free"]
    X, Y = A.law_samples(b, 0)
    Xg, Yg = A.resample_log_ssa(X, Y)
    check("resampled grid is uniform in log SSA", np.allclose(np.diff(Xg), np.diff(Xg)[0]))
    check("resampling stays inside the measured range", Xg.min() >= X.min() - 1e-15 and Xg.max() <= X.max() + 1e-15)
    check("with a transient, raw and resampled fits differ (cadence weighting)", abs(raw - res) > 1e-3,
          f"raw {raw:.4f} resampled {res:.4f}")
    # local exponent of an exact law is the exponent
    g, le = A.local_exponent(r)
    check("local exponent of an exact law is p everywhere", np.allclose(le[2:-2], -0.8, atol=1e-3),
          f"range {le[2:-2].min():.4f}..{le[2:-2].max():.4f}")
    # collapse: a pure time rescaling gives dk = 0 and dev = 0
    r20 = run(tau=100.0)
    r40 = run(tau=800.0, T=-40, t_end=2.4e6)
    c = A.collapse(r20, r40, None)
    check("pure time rescaling: k at matched SSA identical", c["dk_max_pct"] < 1e-9, f"{c['dk_max_pct']:.2e}%")
    # t(SSA) is not a power law, so the interpolated time ratio carries a small
    # interpolation error; 0.05% is far below the few-% offsets it measures.
    check("pure time rescaling: speed-up equals the tau ratio (to 0.05%)", abs(c["dev_pct"]) < 0.05,
          f"{c['dev_pct']:.2e}%")
    cl = A.collapse(r20, r40, None, interp="linear")
    check("linear interpolation (collapse_check.py) shows a cadence artifact the log form removes",
          cl["dk_max_pct"] > 10 * max(c["dk_max_pct"], 1e-12), f"linear {cl['dk_max_pct']:.3f}%")
    text = "figlib.analysis unit tests\n\n" + "\n".join(ROWS) + f"\n\n{'ALL PASS' if OK else 'SOME FAILED'}\n"
    (HERE / "test_analysis.txt").write_text(text)
    print(text)
    sys.exit(0 if OK else 1)


if __name__ == "__main__":
    main()
