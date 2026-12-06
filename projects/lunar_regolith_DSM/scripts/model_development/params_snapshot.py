#!/usr/bin/env python3
"""Write the physical-property file the model-development agents receive: material properties, constants and the
ranges of the conditions, nothing about any model.

    venv_workflows/bin/python scripts/model_development/params_snapshot.py \\
        --regolith workflows/model-development/goal/regolith_basalt.json \\
        --out workflows/model-development/goal/parameters.json

Rewritten 2026-11-25 at the user's direction (clean-slate run): the file gives what an experimentalist would
measure or look up, and leaves every modeling choice to the agents.
- Given: material properties (density, thermal conductivity, specific heat) of ice, pore air and regolith; the latent
  heat of sublimation, the ice-vapor surface energy, the mass of a water molecule, the Boltzmann constant, the
  melting temperature; the ranges of temperature, condensation coefficient and contact angle; the Hertz-Knudsen
  coefficient, the capillary length, the curvature, the interface velocity and the Gibbs-Thomson and
  Hertz-Knudsen relations, as relations only, with no values (user, 2026-11-25).
- Not given (the agents decide): an interface width or any numerical model parameter; a reference temperature; the
  saturation vapor density and any empirical law for it (the ASHRAE coefficients); the vapor diffusivity and its
  temperature law; thin-interface constants; the cosine of the contact angle.
Every value is read from the solver source (src/lunar_main.c, include/NASA_types.h) or from the user's regolith file,
with the file and line it came from; none is typed here. Prints the groups and values.
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAIN = ROOT / "src" / "lunar_main.c"
TYPES = ROOT / "include" / "NASA_types.h"

T_RANGE_C = (-80.0, 0.0)            # user, 2026-11-25: simulations span -80 C < T < 0 C
ALPHA_RANGE = (1e-4, 1.0)           # user, 2026-11-25: the model must work for 1e-4 <= alpha_c <= 1
ALPHA_EXPECTED = (1e-3, 1.0)        # user, 2026-11-25: the range expected in practice
M_AIR = 28.9644e-3                 # kg/mol, U.S. Standard Atmosphere 1976 (user to check), 2026-11-25
N_A = 6.02214076e23                 # 1/mol, exact by the 2019 SI definition
THETA_RANGE_DEG = (20.0, 160.0)     # user, 2026-11-25: confirmed; angles near 90 deg expected


def from_source(path, pattern, what):
    """(value, 'file:line (text)') of the first line matching pattern, whose first group is the number."""
    for i, line in enumerate(path.read_text().splitlines(), 1):
        m = re.search(pattern, line)
        if m:
            return float(m.group(1)), f"{path.relative_to(ROOT)}:{i} ({line.strip()[:80]})"
    sys.exit(f"{what}: not found in {path}")


def entry(symbol, meaning, units, value, source, defined_by=None, note=None):
    e = {"symbol": symbol, "meaning": meaning, "units": units, "value": value, "source": source}
    if defined_by:
        e["defined_by"] = defined_by
    if note:
        e["note"] = note
    return e


# Where the relations below are written (checked 2026-11-25): Kaempfer & Plapp 2009, Phys. Rev. E 79, 031502,
# p. 5, Eq. 11 (generalized Gibbs-Thomson condition), Eqs. 12-13 (Gibbs-Thomson relation, capillary length, and a^3
# from the number of molecules per unit volume of ice, below Eq. 13), Eq. 15 (Hertz-Knudsen). The agents' file
# names the standard relations, not this paper, so that it points the agents to no modeling approach.
KP2009 = ("standard relations (Gibbs-Thomson or Kelvin relation; Hertz-Knudsen law); provenance in "
          "scripts/model_development/params_snapshot.py")


USER_LAWS = "selected and checked by the user, 2026-11-27 (provenance in scripts/model_development/params_snapshot.py)"


def relation(symbol, meaning, units, defined_by, source=KP2009):
    """A quantity given only by its defining relation, with no value (user, 2026-11-25)."""
    return {"symbol": symbol, "meaning": meaning, "units": units, "defined_by": defined_by, "source": source}


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--regolith", required=True, help="JSON with the regolith (grain) material properties")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    num = r"([-0-9.eE+]+)"
    rho_i = from_source(MAIN, rf"user\.rho_ice\s*=\s*{num}", "rho_ice")
    k_i = from_source(MAIN, rf"user\.thcond_ice\s*=\s*{num}", "thcond_ice")
    c_i = from_source(MAIN, rf"user\.cp_ice\s*=\s*{num}", "cp_ice")
    k_a = from_source(MAIN, rf"user\.thcond_air\s*=\s*{num}", "thcond_air")
    c_a = from_source(MAIN, rf"user\.cp_air\s*=\s*{num}", "cp_air")
    L = from_source(MAIN, rf"user\.lat_sub\s*=\s*{num}", "lat_sub")
    T_m = from_source(MAIN, rf"user\.T_melt\s*=\s*{num}", "T_melt")
    gam = from_source(MAIN, rf"gamma_ia_bulk\s*=\s*{num}", "gamma_ia_bulk")
    m_w = from_source(TYPES, rf"#define M_H2O_KG\s+{num}", "M_H2O_KG")
    k_B = from_source(TYPES, rf"#define K_BOLTZ\s+{num}", "K_BOLTZ")
    reg = json.loads(Path(a.regolith).read_text())

    doc = {
        "made_by": "scripts/model_development/params_snapshot.py",
        "note": ("Physical properties, constants and the ranges of the conditions. Nothing here describes a model or a "
                 "numerical method. Values come from the solver source or the user's regolith file, with file and "
                 "line, or from the named standard; the air specific heat is flagged for the user's check."),
        "conditions": {
            "temperature": entry("T", "temperature range the model must cover", "degC", list(T_RANGE_C),
                                 "user, 2026-11-25",
                                 note=("Within one simulation, temperature differences are below 1 K (user, "
                                       "2026-11-25). Ice does not melt in this range: T_m is its upper bound.")),
            "pressure": entry("p", "gas pressure in the pores: air at 1 atm (Earth laboratory)", "Pa", 101325.0,
                              "standard atmosphere; Earth-laboratory scope of the goal brief"),
            "condensation_coefficient": entry("alpha_c", "condensation (attachment) coefficient: the fraction of "
                                              "vapor molecules striking the ice surface that attach", "1",
                                              list(ALPHA_RANGE), "user, 2026-11-25",
                                              note=f"expected in practice: {list(ALPHA_EXPECTED)}; the model must "
                                                   f"work over the whole range"),
            "contact_angle": entry("theta", "equilibrium (Young) contact angle of ice on the regolith grain surface, "
                                   "measured through the ice", "degree", list(THETA_RANGE_DEG),
                                   "user, 2026-11-25 (confirmed; angles near 90 degrees are expected)",
                                   defined_by="Young's law: gamma_rv - gamma_ri = gamma_iv cos(theta), with gamma_rv "
                                              "and gamma_ri the regolith-vapor and regolith-ice surface energies"),
        },
        "ice": {
            "rho_i": entry("rho_i", "density of ice", "kg m^-3", rho_i[0], rho_i[1]),
            "k_i": entry("k_i", "thermal conductivity of ice", "W m^-1 K^-1", k_i[0], k_i[1]),
            "c_i": entry("c_i", "specific heat capacity of ice", "J kg^-1 K^-1", c_i[0], c_i[1]),
            "T_m": entry("T_m", "melting temperature of ice", "degC", T_m[0], T_m[1]),
        },
        "pore_gas_air": {
            "M_a": entry("M_a", "molar mass of dry air", "kg mol^-1", M_AIR,
                         "U.S. Standard Atmosphere 1976 (NOAA/NASA/USAF), sea-level mean molecular weight "
                         "M0 = 28.9644 kg/kmol; to be checked by the user",
                         note="Given instead of an air density (user, 2026-11-25): the density of the pore air "
                              "depends on temperature and pressure, and the modeler computes it."),
            "k_a": entry("k_a", "thermal conductivity of the pore air", "W m^-1 K^-1", k_a[0], k_a[1]),
            "c_a": entry("c_a", "specific heat capacity of the pore air at constant pressure", "J kg^-1 K^-1", c_a[0],
                         c_a[1], note="FLAGGED for the user: dry air is about 1004-1005 J kg^-1 K^-1, and the "
                                      "solver's Python mirror uses 1004; the solver uses this value."),
        },
        "regolith": {
            "rho_r": entry("rho_r", "density of the regolith grains (basalt)", "kg m^-3", reg["rho_r"]["value"],
                           reg["rho_r"]["source"]),
            "k_r": entry("k_r", "thermal conductivity of the regolith grains (basalt)", "W m^-1 K^-1",
                         reg["k_r"]["value"], reg["k_r"]["source"]),
            "c_r": entry("c_r", "specific heat capacity of the regolith grains (basalt)", "J kg^-1 K^-1",
                         reg["c_r"]["value"], reg["c_r"]["source"]),
        },
        "water_vapor_and_phase_change": {
            "L_sub": entry("L_sub", "latent heat of sublimation of ice", "J kg^-1", L[0], L[1]),
            "gamma_iv": entry("gamma_iv", "surface energy of the ice-vapor interface", "J m^-2", gam[0], gam[1]),
            "m_w": entry("m_w", "mass of one water molecule", "kg", m_w[0], m_w[1]),
        },
        "interface_relations": {
            "v_n": relation("v_n", "normal velocity of the ice-vapor interface, positive when the ice grows", "m s^-1",
                            "the motion of the ice surface", source="definition"),
            "chi": relation("chi", "curvature of the ice-vapor interface, positive where the ice is convex", "m^-1",
                            "chi = 1/R with R the local radius of curvature (in three dimensions, the sum "
                            "1/R_1 + 1/R_2 of the two principal curvatures)", source="definition; user, 2026-11-25 "
                            "(symbol chi)"),
            "a": relation("a", "mean intermolecular spacing in ice (a^3 is the volume per molecule)", "m",
                          "a^3 = m_w / rho_i", source=KP2009),
            "d_0": relation("d_0", "capillary length of the ice-vapor interface", "m",
                            "d_0 = gamma_iv a^3 / (k_B T), T in K, evaluated at the local temperature"),
            "beta_sub": relation("beta_sub", "kinetic attachment coefficient of the ice surface", "s m^-1",
                                 "beta_sub = sqrt(2 pi m_w / (k_B T)) / alpha_c, T in K"),
            "hertz_knudsen": relation("HK", "Hertz-Knudsen law for the growth or sublimation of a flat ice surface "
                                      "(chi = 0)", "kg m^-2 s^-1",
                                      "rho_i v_n = (rho_v - rho_vs(T)) / beta_sub, with rho_v the actual vapor "
                                      "density at the ice surface and rho_vs(T) the saturation vapor density over "
                                      "flat ice, whose law the modeler chooses and cites"),
            "interface_condition": relation("GT", "generalized Gibbs-Thomson condition: the actual vapor density "
                                            "at a moving, curved ice surface", "kg m^-3",
                                            "rho_v = rho_vs(T) (1 + d_0 chi) + rho_i beta_sub v_n at the ice "
                                            "surface (the curvature term is the linearization of exp(d_0 chi), "
                                            "d_0 chi << 1); only at rest (v_n = 0) is rho_v the curvature-adjusted "
                                            "saturation density rho_vs(T) (1 + d_0 chi)",
                                            source=KP2009 + "; the Hertz-Knudsen law with the saturation density "
                                            "adjusted for curvature"),
        },
        # Two laws the agents chose in run 20261125-201254 (Murphy & Koop 2005 and Massman 1998) could not pass the
        # quote check (an equation line and an OCR text layer). The user chose (2026-11-27) to take them from Moure &
        # Fu 2024, Cryst. Growth Des. 24, 7808: Eq. 8 (p. 7810) with SI Table S2 (SI p. 9) for the vapor pressure
        # over ice, the same fit as the solver (src/material_properties.c:165-170) and within 0.09 % of Murphy &
        # Koop's Eq. 7 from -80 C to 0 C; Eq. 15 (p. 7811) with D_v0 from SI Table S1 (SI p. 9), after Massman
        # 1998, for the vapor diffusivity. Checked by the main session against the PDF and the SI. The agents' file
        # names no paper, so that it points to no modeling approach.
        "user_selected_laws": {
            "vapor_pressure_ice": relation("P_vs", "saturation vapor pressure over flat ice", "Pa",
                                           "P_vs(T) = (1 Pa) exp(k_p0/T + k_p1 + k_p2 T + k_p3 T^2 + k_p4 T^3 + "
                                           "k_p5 ln(T / (1 K))): an empirical fit, so the result is in Pa and T is "
                                           "taken in K inside the logarithm", source=USER_LAWS),
            "k_p0": entry("k_p0", "coefficient of the vapor-pressure fit", "K", -0.5865e4, USER_LAWS),
            "k_p1": entry("k_p1", "coefficient of the vapor-pressure fit", "1", 0.2224e2, USER_LAWS),
            "k_p2": entry("k_p2", "coefficient of the vapor-pressure fit", "K^-1", 0.1375e-1, USER_LAWS),
            "k_p3": entry("k_p3", "coefficient of the vapor-pressure fit", "K^-2", -0.3403e-4, USER_LAWS),
            "k_p4": entry("k_p4", "coefficient of the vapor-pressure fit", "K^-3", 0.2697e-7, USER_LAWS),
            "k_p5": entry("k_p5", "coefficient of the vapor-pressure fit (of ln T)", "1", 0.6918, USER_LAWS),
            "vapor_diffusivity": relation("D_wa", "diffusivity of water vapor in air at 1 atm", "m^2 s^-1",
                                          "D_wa(T) = D_wa0 (T / T_wa0)^n_wa, T in K", source=USER_LAWS),
            "D_wa0": entry("D_wa0", "diffusivity of water vapor in air at T_wa0 and 1 atm", "m^2 s^-1", 2.178e-5,
                           USER_LAWS),
            "T_wa0": entry("T_wa0", "reference temperature of the diffusivity law", "K", 273.15, USER_LAWS),
            "n_wa": entry("n_wa", "temperature exponent of the diffusivity law", "1", 1.81, USER_LAWS),
        },
        "constants": {
            "k_B": entry("k_B", "Boltzmann constant", "J K^-1", k_B[0], k_B[1]),
            "N_A": entry("N_A", "Avogadro constant", "mol^-1", N_A, "exact by the 2019 SI definition"),
        },
    }
    Path(a.out).write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    for group, items in doc.items():
        if isinstance(items, dict) and group not in ("note",):
            for k, e in items.items():
                if isinstance(e, dict):
                    print(f"{group:30s} {k:24s} {e.get('value', e.get('defined_by', ''))!s:>40.40} {e['units']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
