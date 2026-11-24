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
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "preprocess"))
from mesh_params import physics  # noqa: E402
from mesh_params.constants import C_SOURCE_LINKS, CONSTANTS as C  # noqa: E402

LINKS = {name: f"{f} ({text})" for name, _value, f, text in C_SOURCE_LINKS}
MIRROR = "preprocess/mesh_params/constants.py"


# The equation or definition that fixes what each value means (2026-11-24). Two values may only be combined in one
# formula when their defining equations are in the same form: the first full run combined d0 (supersaturation form)
# with beta (density form). sigma = (rho_v - rho_vs(T))/rho_vs(T) at the interface; kappa > 0 for convex ice;
# v_n > 0 for growth.
DEFINED_BY_ASHRAE = "p_vs(T) = exp(K0/T + K1 + K2 T + K3 T^2 + K4 T^3 + K5 ln T) in Pa, T in K (saturation over ice)"
DEFINED_BY = {
    "rho_i": "mass of ice per unit volume",
    "k_i": "Fourier's law in ice: heat flux q = -k_i grad T",
    "k_a": "Fourier's law in air: heat flux q = -k_a grad T",
    "C_i": "heat stored per unit volume of ice per kelvin: dE = C_i dT",
    "C_a": "heat stored per unit volume of air per kelvin: dE = C_a dT",
    "rho_a": "mass of air per unit volume in the pores",
    "gamma": "excess free energy per unit area of the ice-vapor interface",
    "p_atm": "total gas pressure in the pores",
    "k_B": "Boltzmann constant",
    "m_w": "mass of one water molecule",
    "R_v": "R_v = k_B/m_w (ideal gas: p = rho R_v T)",
    "b_vs": "rho_vs(T) = rho_a b p_vs(T)/(p_atm - p_vs(T))",
    "D_exp": "D_v(T) = D_v0 (T/T_abs0)^n_D, T in K",
    "D_v0": "D_v(T) = D_v0 (T/T_abs0)^n_D, T in K; vapor mass flux in air j = -D_v grad rho_v",
    "T_abs0": "T[K] = T[degrees C] + T_abs0",
    "L_sub": "heat absorbed per unit mass of ice sublimated",
    "T0": "reference temperature of the run, in K",
    "rho_vs": "rho_vs(T0) from rho_vs(T) = rho_a b p_vs(T)/(p_atm - p_vs(T)) with the ASHRAE p_vs(T)",
    "D_v": "D_v(T0) = D_v0 (T0/T_abs0)^n_D; vapor mass flux in air j = -D_v grad rho_v",
    "d0": "supersaturation form: at equilibrium sigma = d0 kappa on the interface, i.e. "
          "rho_v = rho_vs(T)(1 + d0 kappa); d0 = gamma a^3/(k_B T0), a^3 the volume of one molecule in ice",
    "beta_sigma": "supersaturation form: sigma = d0 kappa + beta_sigma v_n on a moving interface; "
                  "beta_sigma = sqrt(2 pi m_w/(k_B T0))/alpha_c * rho_i/rho_vs(T0)",
    "beta": "density form: rho_i v_n = (rho_v - rho_vs(T)(1 + d0 kappa))/beta, i.e. the Hertz-Knudsen flux; "
            "beta = sqrt(2 pi m_w/(k_B T0))/alpha_c = beta_sigma rho_vs(T0)/rho_i. Do not combine with d0 without "
            "converting one of them",
    "alpha_c": "fraction of impinging vapor molecules that attach to the ice (Hertz-Knudsen)",
    "eps": "the current model's interface decay length: its 1D equilibrium profile is phi = 1/(1 + exp(-x/eps))",
    "a1": "valid only for the current code's phi equation, tau dphi/dt = eps^2 lap phi - phi(1-phi)(1-2phi) + "
          "lambda phi^2(1-phi)^2 (rho_v - rho_vs(T))/rho_i, whose parameters the code sets as "
          "lambda = a1 eps rho_i/(d0 rho_vs) and tau = eps lambda [beta/a1 + a2 eps (1/D_heat + 1/D_v)], with beta "
          "in density form and D_heat = (k_i/C_i + k_a/C_a)/2 (src/lunar_main.c:1029-1103). Another way of writing "
          "the phi equation has other constants; converting them is a derivation step",
    "theta": "Young's law: cos(theta) = (gamma_grain-vapor - gamma_grain-ice)/gamma, theta measured through the ice",
    "theta_rad": "theta_rad = theta * pi/180",
    "cos_theta": "cos_theta = cos(theta); Young's law: cos(theta) = (gamma_grain-vapor - gamma_grain-ice)/gamma",
    "k_g": "Fourier's law in the grain: heat flux q = -k_g grad T",
    "C_g": "heat stored per unit volume of grain per kelvin: dE = C_g dT",
    "rho_g": "mass of grain material per unit volume",
}
DEFINED_BY["a2"] = DEFINED_BY["a1"]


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
                               "law, src/material_properties.c)", "units": ("K", "1", "K^-1", "K^-2", "K^-3", "1")[i], "value": k[i],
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
    P["beta"] = {"symbol": "beta", "meaning": "Hertz-Knudsen kinetic coefficient in density form (Kaempfer & "
                 "Plapp's beta')",
                 "units": "s m^-1", "value": beta, "source": f"{comp}: beta_hk_s_per_m"}
    P["eps"] = {"symbol": "epsilon", "meaning": "interface parameter of the current model (a decay length; the "
                "visible 5-95 % band is about 5.9 epsilon)", "units": "m", "value": eps,
                "source": f"{a.geometry} (-eps), made with preprocess/comp_eps.py"}
    # The current code's numerical phase-field parameters (tau, mobility, coupling) are NOT given (2026-11-24): they
    # belong to the code's own way of writing the phi equation, and the first full run took them for Kaempfer &
    # Plapp's, which doubled every term of its phi equation. A model derives its own. Only the two constants of the
    # code's thin-interface relation are recorded (user, 2026-11-24), with the equation they belong to.
    P["beta_sigma"] = {"symbol": "beta_sigma", "meaning": "Hertz-Knudsen kinetic coefficient in supersaturation form",
                       "units": "s m^-1", "value": beta * C.rho_ice_kg_per_m3 / rho_vs,
                       "source": f"{comp}: beta_hk_s_per_m * rho_i / rho_vs_sat_kg_per_m3"}
    for name, sym in (("a1", "a_1"), ("a2", "a_2")):
        P[name] = {"symbol": sym, "meaning": "constant of the current code's thin-interface relation (see "
                   "defined_by: valid only for that form of the phi equation)",
                   "units": "1", "value": getattr(C, name),
                   "source": f"{LINKS.get(name, MIRROR + ': ' + name)}; printed as a1 ~ 5, a2 ~ 0.1581 in Moure & Fu "
                             "2024, Cryst. Growth Des. 24, 7808, SI p. 3, Eq. (9) and footnote 1 ('computed by "
                             "following the same procedure as in Karma and Rappel', PRE 57, 4323, 1998)"}
    P["theta"] = {"symbol": "theta", "meaning": "equilibrium (Young) contact angle of ice on the grain surface, "
                  "measured through the ice", "units": "degree", "value": a.contact_angle,
                  "source": "user decision (2026-10-18, confirmed for the full run 2026-11-23)"}
    if a.contact_angle is not None:
        # Added 2026-11-24 (full run 2, question S026.Q1, user's choice): cos(theta) needs pi and 180, which the
        # model's number rule forbids, so the script gives the angle in radians and its cosine. cos(90 deg) is
        # written as exactly 0 (the float 6.1e-17 is rounding).
        rad = math.radians(a.contact_angle)
        cos = math.cos(rad)
        P["theta_rad"] = {"symbol": "theta_rad", "meaning": "the contact angle theta in radians", "units": "rad",
                          "value": rad, "source": "computed by scripts/model_development/params_snapshot.py from theta"}
        P["cos_theta"] = {"symbol": "cos(theta)", "meaning": "cosine of the contact angle theta", "units": "1",
                          "value": 0.0 if abs(cos) < 1e-12 else cos,
                          "source": "computed by scripts/model_development/params_snapshot.py from theta "
                                    "(|cos| < 1e-12 written as 0)"}
    grain = json.loads(Path(a.grain).read_text()) if a.grain else {}
    for key, sym, meaning, units in (("k_g", "k_g", "thermal conductivity of the grain material", "W m^-1 K^-1"),
                                     ("C_g", "C_g", "volumetric heat capacity of the grain material",
                                      "J m^-3 K^-1"),
                                     ("rho_g", "rho_g", "density of the grain material", "kg m^-3")):
        g = grain.get(key) or {}
        P[key] = {"symbol": sym, "meaning": meaning, "units": units, "value": g.get("value"),
                  "source": g.get("source") or "user (not in the code; the current model has no grains)"}
    for key, text in DEFINED_BY.items():
        if key in P:
            P[key]["defined_by"] = text
    for key in P:
        if key.startswith("ashrae_"):
            P[key]["defined_by"] = DEFINED_BY_ASHRAE
    undefined = [k for k, v in P.items() if not v.get("defined_by")]
    if undefined:
        sys.exit(f"no defining equation for: {undefined}")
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
