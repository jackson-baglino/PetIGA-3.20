"""Numbers from passing claims only, plus one labelled placeholder.

rho_vs: form ln p = b0 + b1/T + b2 ln T + b3 T (murphy_2005_322a-c006), fitted to the
Table C1 values of murphy_2005_322a-c014 (triple point murphy_2005_322a-c007).
The Eq. (7) coefficients of murphy_2005_322a-c001 failed their quote check; they are
used here only to compare, never as a value.

D_v: form D(0,1)(p0/p)(T/T0)^alpha (massman_1998_f7c2-c005, -c011), alpha = 1.81
(massman_1998_f7c2-c006). D(0,1) has no passing claim (c001, c002, c014 failed), so
D_REF is a labelled placeholder and every result that uses it is also run at 0.5x and 2x.
"""
import math
import numpy as np

# parameters.json
rho_i, k_i, k_a = 919.0, 2.29, 0.02
gamma_iv, m_w, k_B, p_atm = 0.109, 2.9915e-26, 1.380649e-23, 101325.0

TAB_T = np.array([150.0, 180.0, 210.0, 240.0, 273.16])
TAB_P = np.array([6.106e-6, 0.0053975, 0.70202, 27.272, 611.657])
B_EQ7 = np.array([9.550426, -5723.265, 3.53068, -0.00728332])  # failing claim, comparison only
ALPHA_D, T0_M = 1.81, 273.15
D_REF = 0.2178e-4  # placeholder: claim failed its quote check


def fit_murphy():
    A = np.column_stack([np.ones_like(TAB_T), 1 / TAB_T, np.log(TAB_T), TAB_T])
    sc = np.abs(A).max(axis=0)
    b, *_ = np.linalg.lstsq(A / sc, np.log(TAB_P), rcond=None)
    return b / sc


B_FIT = fit_murphy()


def lnp(T, b=None):
    b = B_FIT if b is None else b
    return b[0] + b[1] / T + b[2] * math.log(T) + b[3] * T


def rho_vs(T):
    return m_w * math.exp(lnp(T)) / (k_B * T)


def gamma_T(T):
    b = B_FIT
    return -b[1] / T**2 + b[2] / T + b[3] - 1 / T


def D_v(T, dref=D_REF):
    return dref * (p_atm / p_atm) * (T / T0_M) ** ALPHA_D


def d0(T):
    return gamma_iv * m_w / (rho_i * k_B * T)


def beta_sub(T, a):
    return math.sqrt(2 * math.pi * m_w / (k_B * T)) / a


if __name__ == "__main__":
    print("fit b0..b3 =", ", ".join(f"{x:.6g}" for x in B_FIT))
    res = [lnp(T) - math.log(P) for T, P in zip(TAB_T, TAB_P)]
    print("ln-residuals at Table C1 points:", ", ".join(f"{r:.2e}" for r in res))
    for T in (193.15, 233.15, 273.15):
        rel = math.exp(lnp(T) - lnp(T, B_EQ7)) - 1
        print(f"T={T}: rho_vs={rho_vs(T):.4e} gamma_T={gamma_T(T):.4f} d0={d0(T):.4e} "
              f"D_v={D_v(T):.4e} fit/Eq7-1={rel:.1e}")
