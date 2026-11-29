"""Unit check of the proposed unit fixes for the six S096 entries the grader failed.
S096's own answer is not among the inputs, so only these entries are checked here."""
import pint

u = pint.UnitRegistry()
m = u.meter
K = u.kelvin


def check_fixes():
    u_len = 1.0 * m                  # declared unit-length param, value 1 m
    T_off = 273.15 * K               # declared Celsius offset param
    R_gmin = 5 * u_len / 2000000     # 2.5 um
    xi_g = 3 * u_len / 20000000      # 0.15 um
    entries = {
        'eq12 kappa_gmax - 1/R_gmin': (400000 / m, 1 / R_gmin),
        'eq12 alt kappa_gmax - 400000/u_len': (400000 / m, 400000 / u_len),
        'eq17 ell_st - 1.59784e-6*u_len': (1.59784e-6 * m, 1.59784e-6 * u_len),
        'eq21 ell_sl - 2.50819e-6*u_len': (2.50819e-6 * m, 2.50819e-6 * u_len),
        'eq22 b_min - u_len/200000': (5e-6 * m, u_len / 200000),
        'eq23 delta_g - xi_g/2': (7.5e-8 * m, xi_g / 2),
        'eq24 xi_g - 3*u_len/20000000': (1.5e-7 * m, xi_g),
    }
    for name, (lhs, rhs) in entries.items():
        r = lhs - rhs
        print(name, '| units', r.units, '| value', r.magnitude)
    temp0 = -73.15 * u.delta_degC    # Celsius reading as a temperature interval
    T0 = (temp0 + T_off).to(K)
    print('T_0 - (temp0 + T_off) | units', T0.units, '| T_0 =', T0.magnitude)


if __name__ == '__main__':
    check_fixes()
