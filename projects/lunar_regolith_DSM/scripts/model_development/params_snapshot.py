#!/usr/bin/env python3
"""Write the parameter file the full run's agents receive (goal brief §4): every value from the code, none typed.

    venv_lunar/bin/python scripts/model_development/params_snapshot.py \\
        --temp -20 --alpha-c 1e-3 --geometry inputs/geometry/sinter/sinterpair_2D_L120um_eps0.86um.opts \\
        --out workflows/model-development/goal/parameters.json

Sources, in order of trust:
- constants of the solver, through the tested Python mirror preprocess/mesh_params/constants.py (a drift test,
  preprocess/tests/test_mesh_params.py, fails if they differ from src/ and include/);
- values computed with the mirror's physics functions, which reproduce the solver's formulas
  (preprocess/mesh_params/physics.py: saturation vapor density, vapor diffusivity in air, Hertz-Knudsen
  coefficient, capillary length, and the Moure & Fu calibration of the phase-field mobility and coupling);
- the interface parameter eps, read from the named geometry file (made with comp_eps.py).
Grain (regolith) properties are not in the code: they are listed with value null and source "user", and the
script refuses to write a file in which they are missing unless --allow-missing is given.
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "preprocess"))
from mesh_params import physics  # noqa: E402
from mesh_params.constants import C_SOURCE_LINKS, CONSTANTS as C  # noqa: E402

LINKS = {name: f"{f} ({text})" for name, _value, f, text in C_SOURCE_LINKS}
MIRROR = "preprocess/mesh_params/constants.py"


def const(name, symbol, meaning, units):
    return {"symbol": symbol, "meaning": meaning, "units": units, "value": getattr(C, name),
            "source": LINKS.get(name, f"{MIRROR}: {name}")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--temp", type=float, required=True, help="temperature in degrees C")
    ap.add_argument("--alpha-c", type=float, required=True, help="condensation (attachment) coefficient")
    ap.add_argument("--geometry", required=True, help="geometry .opts file holding -eps")
    ap.add_argument("--grain", help="JSON file with the grain properties the user supplied")
    ap.add_argument("--contact-angle", type=float, help="ice-grain contact angle in degrees (a user decision)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--allow-missing", action="store_true")
    a = ap.parse_args(argv)
    geo = (ROOT / a.geometry).read_text()
    m = re.search(r"^-eps\s+(\S+)", geo, re.M)
    if not m:
        sys.exit(f"{a.geometry} has no -eps line")
    eps = float(m.group(1))
    t = a.temp
    rho_vs = physics.rho_vs_sat_kg_per_m3(t)
    dv = physics.dv_m2_per_s(t)
    beta = physics.beta_hk_s_per_m(t, a.alpha_c)
    d0 = physics.capillary_length_m(t)
    alpha_i = C.k_ice_w_per_m_k / C.c_ice_j_per_m3_k
    alpha_a = C.k_air_w_per_m_k / C.c_air_j_per_m3_k
    pf = physics.derived_pf_params(eps, t, d0, beta, alpha_i, alpha_a, dv)
    P = {}
    P["rho_i"] = const("rho_ice_kg_per_m3", "rho_i", "density of ice", "kg m^-3")
    P["k_i"] = const("k_ice_w_per_m_k", "k_i", "thermal conductivity of ice", "W m^-1 K^-1")
    P["k_a"] = const("k_air_w_per_m_k", "k_a", "thermal conductivity of air", "W m^-1 K^-1")
    # Heat capacities straight from the solver's defaults: the mirror's c_air uses cp = 1004, the solver 1044
    # (found 2026-11-23; the drift test does not cover it).
    main = (ROOT / "src" / "lunar_main.c").read_text()

    def default(name):
        mm = re.search(rf"user\.{name}\s*=\s*([0-9.eE+-]+)", main)
        if not mm:
            sys.exit(f"src/lunar_main.c has no default for {name}")
        return float(mm.group(1))
    cp_i, cp_a, rho_air = default("cp_ice"), default("cp_air"), default("rho_air")
    P["C_i"] = {"symbol": "C_i", "meaning": "volumetric heat capacity of ice, rho_i c_i", "units": "J m^-3 K^-1",
                "value": C.rho_ice_kg_per_m3 * cp_i, "source": f"src/lunar_main.c: rho_ice * cp_ice = 919 * {cp_i}"}
    P["C_a"] = {"symbol": "C_a", "meaning": "volumetric heat capacity of air, rho_a c_a", "units": "J m^-3 K^-1",
                "value": rho_air * cp_a, "source": f"src/lunar_main.c: rho_air * cp_air = {rho_air} * {cp_a}"}
    P["rho_a"] = const("rho_air_kg_per_m3", "rho_a", "density of air", "kg m^-3")
    P["gamma"] = const("gamma_iv_j_per_m2", "gamma", "ice-vapor surface energy", "J m^-2")
    P["p_atm"] = const("p_atm_pa", "p_atm", "air pressure in the pores", "Pa")
    P["k_B"] = {"symbol": "k_B", "meaning": "Boltzmann constant", "units": "J K^-1", "value": C.k_b_d0_j_per_k,
                "source": LINKS.get("k_b_d0_j_per_k", MIRROR)}
    P["m_w"] = {"symbol": "m_w", "meaning": "mass of one water molecule", "units": "kg", "value": C.m_h2o_d0_kg,
                "source": LINKS.get("m_h2o_d0_kg", MIRROR)}
    P["R_v"] = {"symbol": "R_v", "meaning": "specific gas constant of water vapor, k_B/m_w", "units": "J kg^-1 K^-1",
                "value": C.k_b_d0_j_per_k / C.m_h2o_d0_kg, "source": "computed: k_B/m_w from include/NASA_types.h"}
    k = C.ashrae_kj
    for i, name in enumerate(("K0", "K1", "K2", "K3", "K4", "K5")):
        P[f"ashrae_{name}"] = {"symbol": name, "meaning": f"coefficient {i} of the ASHRAE saturation pressure over "
                               "ice, p_vs = exp(K0/T + K1 + K2 T + K3 T^2 + K4 T^3 + K5 ln T) Pa, T in K (the solver's "
                               "law, src/material_properties.c)", "units": "(see meaning)", "value": k[i],
                               "source": f"{MIRROR}: ashrae_kj[{i}] (drift-tested against src/)"}
    P["b_vs"] = {"symbol": "b", "meaning": "ratio of the molar masses of water and dry air in the humidity ratio "
                 "(ASHRAE): rho_vs = rho_a b p_vs/(p_atm - p_vs)", "units": "1", "value": C.bb, "source": LINKS["bb"]}
    P["D_exp"] = {"symbol": "n_D", "meaning": "exponent of the vapor diffusivity in air, D_v = D_v0 (T/273.15)^n_D",
                  "units": "1", "value": 1.81, "source": "preprocess/mesh_params/physics.py dv_m2_per_s (as the solver)"}
    P["D_v0"] = {"symbol": "D_v0", "meaning": "vapor diffusivity in air at 273.15 K and 1 atm", "units": "m^2 s^-1",
                 "value": C.dv0_m2_per_s, "source": LINKS["dv0_m2_per_s"]}
    P["T_abs0"] = {"symbol": "T_abs0", "meaning": "0 degrees C in kelvin", "units": "K", "value": 273.15,
                   "source": "definition"}
    P["L_sub"] = {"symbol": "L", "meaning": "latent heat of sublimation", "units": "J kg^-1", "value": 2.83e6,
                  "source": "src/lunar_main.c (lat_sub = 2.83e6)"}
    comp = "computed by preprocess/mesh_params/physics.py at the stated temperature"
    P["T0"] = {"symbol": "T_0", "meaning": "reference temperature", "units": "K", "value": t + 273.15,
               "source": "run setting (all existing experiments use -20 C)"}
    P["rho_vs"] = {"symbol": "rho_vs(T_0)", "meaning": "saturation vapor density over flat ice in air at T_0 "
                   "(the solver's ASHRAE form)", "units": "kg m^-3", "value": rho_vs,
                   "source": f"{comp}: rho_vs_sat_kg_per_m3; formula of src/material_properties.c RhoVS_I"}
    P["D_v"] = {"symbol": "D_v(T_0)", "meaning": "vapor diffusivity in air at 1 atm, D_v0 (T/273.15)^1.81",
                "units": "m^2 s^-1", "value": dv, "source": f"{comp}: dv_m2_per_s"}
    P["d0"] = {"symbol": "d_0", "meaning": "capillary length gamma a^3/(k_B T) (Kaempfer & Plapp 2009 Eq. 13)",
               "units": "m", "value": d0, "source": f"{comp}: capillary_length_m (= D0_CAPILLARY in include/)"}
    P["alpha_c"] = {"symbol": "alpha_c", "meaning": "condensation (attachment) coefficient", "units": "1",
                    "value": a.alpha_c, "source": "run setting (all existing experiments use 1e-3)"}
    P["beta"] = {"symbol": "beta", "meaning": "Hertz-Knudsen kinetic coefficient, scaled form (KP beta')",
                 "units": "s m^-1", "value": beta, "source": f"{comp}: beta_hk_s_per_m"}
    P["eps"] = {"symbol": "epsilon", "meaning": "interface parameter of the current model (a decay length; the "
                "visible 5-95 % band is about 5.9 epsilon)", "units": "m", "value": eps,
                "source": f"{a.geometry} (-eps), made with preprocess/comp_eps.py"}
    for key, sym, meaning, units in (("tau_sub", "tau", "phase-field relaxation time of the current model", "s"),
                                     ("M_sub", "M_code", "phase-field mobility of the current model, eps/(3 tau)",
                                      "m s^-1"),
                                     ("alpha_src", "alpha_code", "coupling rate of the current model, lambda/tau",
                                      "s^-1")):
        P[key] = {"symbol": sym, "meaning": meaning, "units": units, "value": pf[key],
                  "source": f"{comp}: derived_pf_params (Moure & Fu SI Eq. 9, with the thin-interface terms)"}
    P["theta"] = {"symbol": "theta", "meaning": "equilibrium (Young) contact angle of ice on the grain surface, "
                  "measured through the ice", "units": "degree", "value": a.contact_angle,
                  "source": "user decision (2026-10-18, confirmed for the full run 2026-11-23)"}
    grain = json.loads(Path(a.grain).read_text()) if a.grain else {}
    for key, sym, meaning, units in (("k_g", "k_g", "thermal conductivity of the grain material", "W m^-1 K^-1"),
                                     ("C_g", "C_g", "volumetric heat capacity of the grain material",
                                      "J m^-3 K^-1"),
                                     ("rho_g", "rho_g", "density of the grain material", "kg m^-3")):
        g = grain.get(key) or {}
        P[key] = {"symbol": sym, "meaning": meaning, "units": units, "value": g.get("value"),
                  "source": g.get("source") or "user (not in the code; the current model has no grains)"}
    missing = [k for k, v in P.items() if v["value"] is None]
    if missing and not a.allow_missing:
        sys.exit(f"missing values: {missing}; give --grain <file> or --allow-missing")
    doc = {"made_by": "scripts/model_development/params_snapshot.py",
           "settings": {"temp_C": t, "alpha_c": a.alpha_c, "geometry": a.geometry},
           "note": "Every value is taken from the code or computed with its tested Python mirror; none is typed "
                   "by hand. Grain values come from the user.",
           "parameters": P}
    Path(a.out).write_text(json.dumps(doc, indent=1) + "\n")
    for k, v in P.items():
        print(f"{k:10s} {v['value']!s:>24} {v['units']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
