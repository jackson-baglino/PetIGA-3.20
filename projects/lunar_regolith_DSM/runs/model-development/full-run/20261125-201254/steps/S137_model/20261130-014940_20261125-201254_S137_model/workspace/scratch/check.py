"""S137 checks: numeric, self-contained, no symbolic simplification of the full system (< 1 s)."""
import numpy as np

d_w, d_a = 1e-6, 1e-5
T_off = 273.15
m_w, k_B = 2.9915e-26, 1.380649e-23
kp = (-5865.0, 22.24, 0.01375, -3.403e-05, 2.697e-08, 0.6918)


def rho_vs(T):
    P = np.exp(kp[0] / T + kp[1] + kp[2] * T + kp[3] * T**2 + kp[4] * T**3 + kp[5] * np.log(T))
    return m_w * P / (k_B * T)


def R(X):
    return np.minimum(np.maximum(X, 0), d_w) ** 2 / (2 * d_w) + np.maximum(X - d_w, 0)


def forward(phi, rho_v, T_K, p):
    """S135 to_contract (S4, S5): f_ice = phi_e, f_gas = w a_s, T = T_K - T_off."""
    S = np.minimum(np.maximum(p, 0), 1)
    w = d_w + (1 - d_w) * S
    phi_e = phi - R(phi - S + d_w) + R(phi - 1 + d_w * S) + R(d_w - S)
    a_s = d_a + (1 - d_a) * np.minimum(np.maximum(1 - phi_e / w, 0), 1)
    return phi_e, w * a_s, T_K - T_off, rho_v


def back(fi, fg, T, rv, p):
    """S135 S12 local back map, grain_value 0 for phi at p == 0."""
    phi = np.where(p == 0, 0.0, np.minimum(np.maximum(fi, 0), 1))
    return phi, rv, T + T_off


def check_noninjective():
    p = np.array([0.3, 0.3, 0.0, 0.0])
    phi = np.array([0.5, 0.7, 0.2, 0.8])
    T_K = np.full(4, 233.15)
    rv = rho_vs(T_K)
    c = forward(phi, rv, T_K, p)
    print("NONINJ: p=0.3, phi=0.5 vs 0.7 -> f_ice", c[0][0], c[0][1], "f_gas", c[1][0], c[1][1],
          "identical:", c[0][0] == c[0][1] and c[1][0] == c[1][1])
    print("NONINJ: p=0,   phi=0.2 vs 0.8 -> f_ice", c[0][2], c[0][3], "f_gas", c[1][2], c[1][3],
          "identical:", c[0][2] == c[0][3] and c[1][2] == c[1][3])
    # slope of phi_e in phi above the cap: finite difference
    S = 0.3; ph = np.linspace(S + 2 * d_w, 1, 1000)
    pe = forward(ph, 1e-4, 233.15, S)[0]
    print("NONINJ: max |d phi_e/d phi| for phi > S_g + delta_w at S_g=0.3:", np.max(np.abs(np.diff(pe))))


def check_roundtrip():
    rng = np.random.default_rng(1)
    n = 20000
    worst = {}
    for t0 in (-80.0, -40.0, 0.0):
        T0 = t0 + T_off
        p = rng.uniform(0, 1, n); p[: n // 10] = 0.0; p[n // 10: n // 5] = 1.0
        phi = rng.uniform(0.2, 0.8, n)
        T_K = rng.uniform(T0 - T_off / 5000, T0 + T_off / 5000, n)
        rv = rho_vs(T0) * rng.uniform(1 - 1e-3, 1 + 1e-3, n)
        c = forward(phi, rv, T_K, p)
        phb, rvb, Tb = back(*c, p)
        eT = np.max(np.abs(Tb - T_K) / T_K); er = np.max(np.abs(rvb - rv) / rv)
        ephi = np.abs(phb - phi) / phi
        S = np.clip(p, 0, 1)
        capped = phi > S - d_w
        worst[t0] = (eT, er, ephi.max(), np.max(ephi[~capped]) if np.any(~capped) else 0.0, capped.mean())
        print(f"ROUNDTRIP temp0={t0:+.0f} C: T_K {eT:.1e} ; rho_v {er:.1e} ; phi all {ephi.max():.3f} ;"
              f" phi where phi <= S_g - delta_w {worst[t0][3]:.1e} ; share of states with cap active {capped.mean():.3f}")


def check_grain_rate():
    # coefficient of phi_t in F0 of the phi equation at a grain point: w tau_phi with w = delta_w > 0
    print("GRAINRATE: w at pore_mask=0 =", d_w + (1 - d_w) * 0.0, "> 0 -> phi_t enters the phi equation at grain points")


if __name__ == "__main__":
    check_noninjective()
    check_roundtrip()
    check_grain_rate()
