"""Exercise every setup script (on a fake checkout) and every check script (on synthetic run folders).

A synthetic run folder holds the staged geometry/experiment opts, aux.dat, contract_*.dat and gen_evo.dat
written from KNOWN physics (pass case) and from a planted error (fail case). Each check must pass the first
and fail the second.
"""
import contextlib
import importlib.util
import io
import json
import os
import shutil
import sys

import numpy as np

WS = os.path.abspath(".")
T = os.path.join(WS, "tests")
sys.path.insert(0, T)
import common as C  # noqa: E402

SCR = os.path.join(WS, "scratch", "tmp")
shutil.rmtree(SCR, ignore_errors=True)
os.makedirs(SCR)
P = C.PAR
RVS = float(C.rho_vs(-20.0))
results = []


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(T, name + ".py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def call(mod, argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        rc = mod.main(argv) if not hasattr(mod, "run_check") else mod.run_check(mod.main, argv)
    txt = buf.getvalue().strip().splitlines()
    return rc, txt


# ------------------------------------------------------------------------------------------- fake checkout
FP = os.path.join(SCR, "project")
os.makedirs(os.path.join(FP, "scripts", "model_development", "codegen"))
os.makedirs(os.path.join(FP, "src", "generated"))
os.makedirs(os.path.join(FP, "inputs"))
with open(os.path.join(FP, "scripts", "model_development", "codegen", "write_state.py"), "w") as f:
    f.write(open(os.path.join(WS, "inputs", "write_state.py")).read())
with open(os.path.join(FP, "inputs", "solver.opts"), "w") as f:
    f.write("-p 2\n-C 1\n")
with open(os.path.join(FP, "src", "generated", "gen_candidate_contract.py"), "w") as f:
    f.write('''import numpy as np
NAME = "candidate"
SHA256 = "0" * 64
FIELDS = ("phi", "T", "rho_v")
AUX = ("psi",)
AUX_DEFAULT = {"psi": 1.0}
def from_contract(c, aux, par, x=None, y=None, z=None):
    psi = aux["psi"]
    return {"phi": np.where(psi > 1e-12, c["ice_fraction"] / np.maximum(psi, 1e-12), 0.0), "T": c["T"],
            "rho_v": c["rho_v"]}
''')

setups = [("setup_W1", [], "W1", "fr_W1_box20um_N80"),
          ("setup_GT1", ["--id", "GT1_R5", "--geometry", "fr_GT_box22um_N88", "--radius", "5e-6"], "GT1_R5",
           "fr_GT_box22um_N88"),
          ("setup_GT1", ["--id", "GT1_R10", "--geometry", "fr_GT_box32um_N128", "--radius", "1e-5"], "GT1_R10",
           "fr_GT_box32um_N128"),
          ("setup_F1", [], "F1", "fr_F1_1D_L140um_N700"),
          ("setup_layers", ["--case", "k1_series", "--id", "K1_series"], "K1_series", "fr_K1_series_1D_L300um_N6000"),
          ("setup_layers", ["--case", "strip_heat", "--id", "K1_par_w05", "--width", "5e-7"], "K1_par_w05",
           "fr_strip_2D_10x100um_N4x4000"),
          ("setup_layers", ["--case", "d1_series", "--id", "D1_series", "--width", "1e-6"], "D1_series",
           "fr_D1_series_1D_L100um_N2000"),
          ("setup_layers", ["--case", "strip_vapor", "--id", "D1_par_w025", "--width", "2.5e-7"], "D1_par_w025",
           "fr_strip_2D_10x100um_N4x4000"),
          ("setup_DEMO_bridge", [], "DEMO_bridge", "fr_demo_2D_90x48um_N300x160")]
for mod, args, tid, geo in setups:
    rc, txt = call(load(mod), ["--project", FP] + args)
    mesh = C.Mesh(C.read_opts_files([os.path.join(FP, "inputs", "solver.opts"),
                                     os.path.join(T, "opts", "geometry", geo + ".opts")]))
    d = os.path.join(FP, "studies", "full_run", "data", tid)
    psi = C.read_nodes(os.path.join(d, "psi.dat"), mesh.shape, 1)[..., 0]
    st = C.read_nodes(os.path.join(d, "state.dat"), mesh.shape, 3)
    ice = st[..., 0] * psi
    info = {"psi_mean": mesh.integral(psi) / np.prod(mesh.L), "ice_int": mesh.integral(ice),
            "T": [float(st[..., 1].min()), float(st[..., 1].max())],
            "rho_v/rvs": [float(st[..., 2].min() / RVS), float(st[..., 2].max() / RVS)],
            "nodes": mesh.shape, "unknowns_3f": 3 * int(np.prod(mesh.shape))}
    print(f"SETUP {tid}: rc={rc} {json.dumps(info)}")
    results.append((f"setup {tid}", rc == 0))


# ------------------------------------------------------------------------------------------- synthetic runs
def stage(name, geo, exp):
    run = os.path.join(SCR, "runs", name)
    os.makedirs(run)
    shutil.copy(os.path.join(FP, "inputs", "solver.opts"), os.path.join(run, "a_solver.opts"))
    shutil.copy(os.path.join(T, "opts", "geometry", geo + ".opts"), os.path.join(run, "b_geom.opts"))
    shutil.copy(os.path.join(T, "opts", "experiment", exp + ".opts"), os.path.join(run, "c_exp.opts"))
    return run, C.Mesh(C.run_opts(run))


def wvec(path, arr):
    flat = np.moveaxis(np.asarray(arr, float), -1, 0).ravel(order="F")
    with open(path, "wb") as f:
        np.asarray([1211214, flat.size], dtype=">i4").tofile(f)
        flat.astype(">f8").tofile(f)


def snap(run, k, c):
    wvec(os.path.join(run, f"contract_{k:05d}.dat"),
         np.stack([np.asarray(c[q], float) for q in C.CONTRACT], axis=-1))


def evo(run, names, rows, fmt="%.10e"):
    with open(os.path.join(run, "gen_evo.dat"), "w") as f:
        f.write("# " + " ".join(names) + "\n")
        for r in rows:
            f.write(" ".join(fmt % v for v in r) + "\n")


def expect(label, mod, argv, want_pass):
    rc, txt = call(load(mod), argv)
    o = json.loads(txt[-1])
    ok = (o["pass"] == want_pass) and ((rc == 0) == want_pass)
    keys = {k: o[k] for k in o if k in ("dW_over_dV", "u_end", "err", "settle", "max_abs_ratio_err",
                                        "slope_times_D", "intercept_over_beta", "err_vs_sharp", "extrapolated_err",
                                        "ratio_err", "measured", "leak", "n_snapshots", "source", "error",
                                        "observed_order", "energy_balance", "leak_from_flux_col")}
    print(f"{'OK ' if ok else 'BAD'} {label}: pass={o['pass']} (want {want_pass}) {json.dumps(C._conv(keys))}")
    results.append((label, ok))


UM = 1e-6
# ---- W1
for case in ("good", "no_ice_loss", "grain_stores_vapor", "unsaturated"):
    run, m = stage("W1_" + case, "fr_W1_box20um_N80", "fr_W1_closed_20s")
    psi = 1 - C.tanh_step(np.hypot(m.X - 10 * UM, m.Y - 10 * UM), 5 * UM, 0.5 * UM)
    wvec(os.path.join(run, "aux.dat"), psi[..., None])
    ice0 = psi * C.tanh_step(np.hypot(m.X - 5.5 * UM, m.Y - 10 * UM), 3 * UM, P["eps"])
    r0 = 0.2 * RVS
    Tend = -20.0 - 0.0025
    r1 = float(C.rho_vs(Tend)) * (1 + 3e-4) if case != "unsaturated" else 0.6 * RVS
    G = lambda ice: m.integral(psi - ice)                    # noqa: E731
    dV = (r1 - r0) * G(ice0)
    ice1 = ice0 * (1 - dV / (P["rho_i"] * m.integral(ice0)))
    if case == "no_ice_loss":
        ice1 = ice0.copy()
    if case == "grain_stores_vapor":                         # model also fills the grain: ice loss too large
        ice1 = ice0 * (1 - 1.25 * dV / (P["rho_i"] * m.integral(ice0)))
    rows = []
    for k, (ice, r, Tm) in enumerate(((ice0, r0, -20.0), (ice1, r1, Tend))):
        c = {"ice_fraction": ice, "gas_fraction": psi - ice, "T": np.full(m.shape, Tm), "rho_v": np.full(m.shape, r)}
        snap(run, k * 100, c)
        rows.append([k * 100, k * 20.0, m.integral(ice), m.integral(psi - ice), m.integral(c["T"]),
                     m.integral(c["rho_v"]), m.integral((psi - ice) * r)])
    evo(run, ["step", "t", "int_ice_fraction", "int_gas_fraction", "int_T", "int_rho_v", "int_gas_fraction_rho_v"],
        rows)
    expect(f"W1 {case}", "check_W1", ["--run-folder", run, "--tol", "0.02", "--sat-tol", "0.05"], case == "good")
# W1 with a coarse print: must fall back to snapshots
run, m = stage("W1_coarse", "fr_W1_box20um_N80", "fr_W1_closed_20s")
shutil.copy(os.path.join(SCR, "runs", "W1_good", "aux.dat"), run)
for fn in ("contract_00000.dat", "contract_00100.dat"):
    shutil.copy(os.path.join(SCR, "runs", "W1_good", fn), run)
ev = C.Evo(os.path.join(SCR, "runs", "W1_good"))
evo(run, ev.head, ev.data, fmt="%.5e")
expect("W1 coarse gen_evo print -> snapshot source", "check_W1", ["--run-folder", run], True)

# ---- GT1
for R, geo in ((5 * UM, "fr_GT_box22um_N88"), (10 * UM, "fr_GT_box32um_N128")):
    for case, fac in (("good", 1.0), ("double_d0", 2.0), ("no_GT", 0.0), ("minus", -1.0)):
        run, m = stage(f"GT_{R*1e6:.0f}_{case}", geo, "fr_GT_isothermal_2e4s")
        wvec(os.path.join(run, "aux.dat"), np.ones(m.shape)[..., None])
        xc, yc = m.L[0] / 2, m.L[1] / 2
        ice = C.tanh_step(np.hypot(m.X - xc, m.Y - yc), R, P["eps"])
        rows = []
        for k, (t, uu) in enumerate(((0.0, 0.0), (1.8e4, fac * P["d0"] / R), (2e4, fac * P["d0"] / R))):
            rho = np.full(m.shape, RVS * (1 + uu))
            c = {"ice_fraction": ice, "gas_fraction": 1 - ice, "T": np.full(m.shape, -20.0), "rho_v": rho}
            snap(run, k, c)
            rows.append([k, t, m.integral(ice), m.integral(1 - ice), m.integral((1 - ice) * rho)])
        evo(run, ["step", "t", "int_ice_fraction", "int_gas_fraction", "int_gas_fraction_rho_v"], rows)
        expect(f"GT1 R={R*1e6:.0f} {case}", "check_GT1", ["--run-folder", run, "--radius", str(R), "--tol", "0.15"],
               case == "good")

# ---- F1
L = 140 * UM
rinf = 1.01 * RVS
for case, bf, Df in (("good", 1.0, 1.0), ("double_beta", 2.0, 1.0), ("double_D", 1.0, 2.0), ("no_kin", 0.0, 1.0)):
    run, m = stage("F1_" + case, "fr_F1_1D_L140um_N700", "fr_F1_front_6e4s")
    t, s, rows, dt = 0.0, 20 * UM, [], 300.0
    k = 0
    while t < 6e4 - 1e-9:
        v = (rinf - RVS) / (P["rho_i"] * (bf * P["beta"] + (L - s) / (Df * P["D_v"])))
        if t < 1.2e4:
            v *= 1 - np.exp(-t / 2000.0)                    # phase-field start-up transient
        s += v * dt
        t += dt
        k += 1
        rows.append([k, t, s + 0.3 * UM, L - s])           # 0.3 um diffuse-interface offset of int ice
    evo(run, ["step", "t", "int_ice_fraction", "int_gas_fraction"], rows, fmt="%.8e")
    expect(f"F1 {case}", "check_F1", ["--run-folder", run, "--rho-inf", "%.8e" % rinf], case == "good")

# ---- K1 series
def steady_T(x, psi, ka, kg, T0=-20.5, T1=-19.5):
    xf = np.linspace(0, x.max(), 600001)
    pf = np.interp(xf, x, psi)
    k = pf * ka + (1 - pf) * kg
    cum = np.concatenate([[0], np.cumsum(0.5 * (1 / k[1:] + 1 / k[:-1]) * np.diff(xf))])
    return T0 + (T1 - T0) * np.interp(x, xf, cum) / cum[-1], (T1 - T0) / cum[-1]


for case, ka, kg, law in (("good", P["k_a"], P["k_g"], "lin"), ("double_ka", 2 * P["k_a"], P["k_g"], "lin"),
                          ("no_psi_in_k", P["k_a"], P["k_a"], "lin"), ("harmonic", P["k_a"], P["k_g"], "harm")):
    run, m = stage("K1s_" + case, "fr_K1_series_1D_L300um_N6000", "fr_steady_heat_100s")
    x = m.X
    psi = (C.layer(x, 25 * UM, 75 * UM, UM) + C.layer(x, 125 * UM, 175 * UM, 0.5 * UM)
           + C.layer(x, 225 * UM, 275 * UM, 0.25 * UM))
    wvec(os.path.join(run, "aux.dat"), psi[:, None])
    if law == "harm":                                       # 1/k = psi/ka + (1-psi)/kg: exact series average
        xf = np.linspace(0, x.max(), 600001)
        pf = np.interp(xf, x, psi)
        rk = pf / ka + (1 - pf) / kg
        cum = np.concatenate([[0], np.cumsum(0.5 * (rk[1:] + rk[:-1]) * np.diff(xf))])
        Tn = -20.5 + np.interp(x, xf, cum) / cum[-1]
        q = 1 / cum[-1]
    else:
        Tn, q = steady_T(x, psi, ka, kg)
    for kk in (0, 1):
        snap(run, kk, {"ice_fraction": 0 * x, "gas_fraction": psi, "T": Tn, "rho_v": RVS + 0 * x})
    evo(run, ["step", "t", "int_ice_fraction", "int_F1_T_x"], [[1, 90.0, 0, q * x.max()], [2, 100.0, 0, q * x.max()]])
    expect(f"K1_series {case}", "check_K1_series", ["--run-folder", run], case in ("good", "harmonic"))

# ---- strips (K1_par, D1_par)
for quantity in ("heat", "vapor"):
    for w in (5e-7, 2.5e-7):
        for case in ("good", "harmonic", "no_psi", "double_g", "swap"):
            if quantity == "vapor" and case in ("harmonic", "swap"):
                continue
            run, m = stage(f"strip_{quantity}_{w}_{case}", "fr_strip_2D_10x100um_N4x4000",
                           "fr_steady_heat_100s" if quantity == "heat" else "fr_steady_vapor_1s")
            yf = np.linspace(0, 100 * UM, 400001)
            pf = C.layer(yf, 20 * UM, 80 * UM, w)
            if quantity == "heat":
                ka, kg = P["k_a"], P["k_g"]
                if case == "double_g":
                    kg = 2 * kg
                if case == "swap":
                    ka, kg = kg, ka
                if case == "no_psi":
                    kg = ka
                k = 1 / (pf / ka + (1 - pf) / kg) if case == "harmonic" else pf * ka + (1 - pf) * kg
                flux = np.trapezoid(k, yf) * 1.0
                col = "int_F1_T_x"
            else:
                Dl = P["D_v"] * (pf if case not in ("no_psi",) else 1.0 + 0 * pf) * (2 if case == "double_g" else 1)
                flux = np.trapezoid(Dl, yf) * (-0.2 * RVS)
                col = "int_F1_rho_v_x"
            psi = C.layer(m.Y, 20 * UM, 80 * UM, w)
            lin = (m.X - m.X.min()) / (m.X.max() - m.X.min())
            Tn = -20.5 + lin if quantity == "heat" else np.full(m.shape, -20.0)
            rn = RVS + 0 * lin if quantity == "heat" else RVS * (1.1 - 0.2 * lin)
            snap(run, 0, {"ice_fraction": 0 * psi, "gas_fraction": psi, "T": Tn, "rho_v": rn})
            evo(run, ["step", "t", col], [[1, 0.9, flux], [2, 1.0, flux]])
            want = case in ("good", "harmonic")             # tol_a + tol_b w covers a harmonic law's width error
            expect(f"strip {quantity} w={w*1e6}um {case}", "check_strip",
                   ["--run-folder", run, "--quantity", quantity, "--width", str(w)], want)

# ---- D1 series
for case in ("good", "leaky_floor_1e-3", "no_psi"):
    run, m = stage("D1s_" + case, "fr_D1_series_1D_L100um_N2000", "fr_steady_vapor_1s")
    x = m.X
    psi = C.layer(x, -1e-3, 30 * UM, UM) + C.layer(x, 70 * UM, 1e-3, UM)
    wvec(os.path.join(run, "aux.dat"), psi[:, None])
    xf = np.linspace(0, 100 * UM, 400001)
    pf = np.interp(xf, x, psi)
    Dl = {"good": pf, "leaky_floor_1e-3": pf + 1e-3, "no_psi": 1 + 0 * pf}[case]
    cum = np.concatenate([[0], np.cumsum(0.5 * (1 / Dl[1:] + 1 / Dl[:-1]) * np.diff(xf))])
    r = 1.1 * RVS - 0.2 * RVS * np.interp(x, xf, cum) / cum[-1]
    J = -0.2 * RVS * P["D_v"] / cum[-1]
    for kk in (0, 1):
        snap(run, kk, {"ice_fraction": 0 * x, "gas_fraction": psi, "T": -20 + 0 * x, "rho_v": r})
    evo(run, ["step", "t", "int_F1_rho_v_x"], [[1, 0.9, J * 100 * UM], [2, 1.0, J * 100 * UM]])
    expect(f"D1_series {case}", "check_D1_series", ["--run-folder", run], case != "no_psi")

# ---- DEMO
for case in ("good", "nan", "short"):
    run, m = stage("DEMO_" + case, "fr_demo_2D_90x48um_N300x160", "fr_demo_bridge_1d")
    n = 41 if case != "short" else 12
    for k in range(n):
        c = {q: np.zeros(m.shape) for q in C.CONTRACT}
        if case == "nan" and k == 7:
            c["rho_v"][3, 3] = np.nan
        snap(run, k * 10, c)
    evo(run, ["step", "t"], [[1, 100.0], [2, 8.64e4 if case != "short" else 2e4]])
    expect(f"DEMO {case}", "check_DEMO_bridge", ["--run-folder", run], case == "good")

# missing column -> a clean FAIL with a message
run, m = stage("strip_missing_col", "fr_strip_2D_10x100um_N4x4000", "fr_steady_heat_100s")
evo(run, ["step", "t", "int_F1_H_x"], [[1, 0.9, 1.0], [2, 1.0, 1.0]])
expect("strip missing flux column", "check_strip", ["--run-folder", run, "--quantity", "heat", "--width", "5e-7"], False)

bad = [l for l, ok in results if not ok]
print(f"\n{len(results) - len(bad)}/{len(results)} as expected" + (f"; UNEXPECTED: {bad}" if bad else ""))
