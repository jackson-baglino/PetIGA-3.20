"""Steady traveling-wave (flat front) solver for the candidate-C equations at psi = 1.

Unknowns on s = xi/eps in [-Sg, Si]: phi, U = u/u_inf, Theta = theta/theta_ref, and V = v/v_ref.
phi : tau d_t phi = eps^2 phi'' - f'(phi) + lambda g(phi) (u - m theta)          (S015, rho_vs linearized at T0)
water: (rho_i - rho_v) d_t phi + ((1-phi)+delta_v) d_t rho_v = ((1-phi) D rho_v')'  (S043)
heat : C d_t T + (C_i - C_a) theta d_t phi - L rho_i d_t phi = (k T')'            (S016)
Growth moves the front toward the gas (-x): d_t = v d/dxi.
"""
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

P = {k: v["value"] for k, v in json.load(open("inputs/parameters.json"))["parameters"].items()}


def drho_vs0():
    T0 = P["T0"]
    K0, K2, K3, K4, K5 = [P["ashrae_K%d" % i] for i in (0, 2, 3, 4, 5)]
    dlnX = -K0 / T0**2 + K2 + 2 * K3 * T0 + 3 * K4 * T0**2 + K5 / T0
    r0 = P["rho_vs"]; rab = P["rho_a"] * P["b_vs"]
    return r0 * (rab + r0) / rab * dlnX


def I_k(r):
    # I(r) = int_0^1 (1-p)^2 (6p^2+3p+1)/(1+(r-1)p) dp, by quadrature
    p = np.linspace(0, 1, 200001)
    y = (1 - p)**2 * (6 * p**2 + 3 * p + 1) / (1 + (r - 1) * p)
    return np.trapezoid(y, p)


def solve(eps, tau, lam, heat=True, Sg=40.0, Si=12.0, h=0.05, lamu=1e-3, eps_b=None, Gi_bc=None, theta_gas=0.0):
    if eps_b is None:
        eps_b = eps
    rho_i = P["rho_i"]; D = P["D_v"]; beta = P["beta"]; dv = P["rho_vs"] / rho_i
    ki, ka, Ci, Ca, L = P["k_i"], P["k_a"], P["C_i"], P["C_a"], P["L_sub"]
    m = drho_vs0() / rho_i if heat else 0.0
    lam_b = P["a1"] * eps_b * rho_i / (P["d0"] * P["rho_vs"])
    uinf = lamu / lam_b                       # fixed physical drive for all eps
    vref = uinf / beta
    thref = rho_i * L * vref * eps_b / ka
    s = np.arange(-Sg, Si + 1e-12, h); N = s.size
    j0 = int(np.argmin(abs(s)))
    Pphi = tau * vref / eps
    Q = eps / (D * beta)                      # eps v_ref/(D u_inf)
    Hs = eps * vref / (ka * thref)            # prefactor of heat advection terms
    x = np.concatenate([1 / (1 + np.exp(-s)), np.ones(N), np.zeros(N), [1.0]])
    iP, iU, iT, iV = 0, N, 2 * N, 3 * N
    for it in range(30):
        ph = x[iP:iP + N]; U = x[iU:iU + N]; Th = x[iT:iT + N]; V = x[iV]
        R = np.zeros(3 * N + 1); rows = []; cols = []; vals = []

        def add(r, c, v):
            rows.append(r); cols.append(c); vals.append(v)
        for j in range(1, N - 1):
            dph = (ph[j + 1] - ph[j - 1]) / (2 * h)
            # phi equation
            f1 = ph[j] * (1 - ph[j]) * (1 - 2 * ph[j]); df1 = 1 - 6 * ph[j] + 6 * ph[j]**2
            g = ph[j]**2 * (1 - ph[j])**2; dg = 2 * ph[j] * (1 - ph[j]) * (1 - 2 * ph[j])
            drive = lam * (uinf * U[j] - m * thref * Th[j])
            r = iP + j
            R[r] = Pphi * V * dph - (ph[j + 1] - 2 * ph[j] + ph[j - 1]) / h**2 + f1 - g * drive
            add(r, iP + j + 1, Pphi * V / (2 * h) - 1 / h**2); add(r, iP + j - 1, -Pphi * V / (2 * h) - 1 / h**2)
            add(r, iP + j, 2 / h**2 + df1 - dg * drive)
            add(r, iU + j, -g * lam * uinf); add(r, iT + j, g * lam * m * thref); add(r, iV, Pphi * dph)
            # water equation (scaled by eps^2/(D u_inf))
            ap = 1 - 0.5 * (ph[j] + ph[j + 1]); am = 1 - 0.5 * (ph[j] + ph[j - 1])
            dU = (U[j + 1] - U[j - 1]) / (2 * h)
            src = (1 - dv - uinf * U[j]) * dph + ((1 - ph[j]) + dv) * uinf * dU
            r = iU + j
            R[r] = Q * V * src - (ap * (U[j + 1] - U[j]) - am * (U[j] - U[j - 1])) / h**2
            add(r, iU + j + 1, Q * V * ((1 - ph[j]) + dv) * uinf / (2 * h) - ap / h**2)
            add(r, iU + j - 1, -Q * V * ((1 - ph[j]) + dv) * uinf / (2 * h) - am / h**2)
            add(r, iU + j, Q * V * (-uinf * dph) + (ap + am) / h**2)
            add(r, iP + j + 1, Q * V * (1 - dv - uinf * U[j]) / (2 * h) + 0.5 * (U[j + 1] - U[j]) / h**2)
            add(r, iP + j - 1, -Q * V * (1 - dv - uinf * U[j]) / (2 * h) - 0.5 * (U[j] - U[j - 1]) / h**2)
            add(r, iP + j, Q * V * (-uinf * dU) + 0.5 * (U[j + 1] - U[j]) / h**2 - 0.5 * (U[j] - U[j - 1]) / h**2)
            add(r, iV, Q * src)
            # heat equation (scaled by eps^2/(k_a theta_ref))
            if True:
                kp = (ka + (ki - ka) * 0.5 * (ph[j] + ph[j + 1])) / ka
                km = (ka + (ki - ka) * 0.5 * (ph[j] + ph[j - 1])) / ka
                C = Ca + (Ci - Ca) * ph[j]
                dT = (Th[j + 1] - Th[j - 1]) / (2 * h)
                srcT = C * thref * dT + (Ci - Ca) * thref * Th[j] * dph - L * rho_i * dph
                r = iT + j
                R[r] = Hs * V * srcT - (kp * (Th[j + 1] - Th[j]) - km * (Th[j] - Th[j - 1])) / h**2
                add(r, iT + j + 1, Hs * V * C * thref / (2 * h) - kp / h**2)
                add(r, iT + j - 1, -Hs * V * C * thref / (2 * h) - km / h**2)
                add(r, iT + j, Hs * V * (Ci - Ca) * thref * dph + (kp + km) / h**2)
                dk = (ki - ka) / ka * 0.5
                coefP = Hs * V * ((Ci - Ca) * thref * Th[j] - L * rho_i) / (2 * h)
                add(r, iP + j + 1, coefP - dk * (Th[j + 1] - Th[j]) / h**2)
                add(r, iP + j - 1, -coefP + dk * (Th[j] - Th[j - 1]) / h**2)
                add(r, iP + j, Hs * V * (Ci - Ca) * thref * dT - dk * (Th[j + 1] - Th[j]) / h**2 + dk * (Th[j] - Th[j - 1]) / h**2)
                add(r, iV, Hs * srcT)
        # boundary rows
        R[iP] = ph[0] - ph[1]; add(iP, iP, 1); add(iP, iP + 1, -1)
        R[iP + N - 1] = ph[N - 1] - ph[N - 2]; add(iP + N - 1, iP + N - 1, 1); add(iP + N - 1, iP + N - 2, -1)
        R[iU] = U[0] - 1; add(iU, iU, 1)
        R[iU + N - 1] = U[N - 1] - U[N - 2]; add(iU + N - 1, iU + N - 1, 1); add(iU + N - 1, iU + N - 2, -1)
        R[iT] = Th[0] - theta_gas / thref; add(iT, iT, 1)
        if Gi_bc is None:
            R[iT + N - 1] = Th[N - 1]; add(iT + N - 1, iT + N - 1, 1)
        else:
            R[iT + N - 1] = (Th[N - 1] - Th[N - 2]) / h - Gi_bc; add(iT + N - 1, iT + N - 1, 1 / h); add(iT + N - 1, iT + N - 2, -1 / h)
        R[iV] = ph[j0] - 0.5; add(iV, iP + j0, 1)
        J = sp.csc_matrix((vals, (rows, cols)), shape=(3 * N + 1, 3 * N + 1))
        dx = spl.spsolve(J, -R)
        x = x + dx
        if np.max(abs(dx)) < 1e-11:
            break
    ph = x[iP:iP + N]; U = x[iU:iU + N]; Th = x[iT:iT + N]; V = x[iV]
    v = V * vref
    # gas-side outer fits (phi < 1e-4 there) and extrapolation to s = 0
    sel = (s > -Sg + 1) & (s < -12)
    cu = np.polyfit(s[sel], U[sel], 1); ct = np.polyfit(s[sel], Th[sel], 1)
    u_a = uinf * cu[1]; th_a = thref * ct[1]
    G_a = thref * ct[0] / eps
    seli = (s > 8) & (s < Si - 0.5)
    G_i = thref * np.polyfit(s[seli], Th[seli], 1)[0] / eps
    d_a = u_a - m * th_a
    return dict(v=v, beta_eff=d_a / v, G_a=G_a, G_i=G_i, its=it, lamu=lam * uinf, m=m)


def tau_S015(eps):
    lam = P["a1"] * eps * P["rho_i"] / (P["d0"] * P["rho_vs"])
    Dh = 0.5 * (P["k_i"] / P["C_i"] + P["k_a"] / P["C_a"])
    return lam, eps * lam * (P["beta"] / P["a1"] + P["a2"] * eps * (1 / Dh + 1 / P["D_v"]))


def tau_new(eps, heat=True):
    lam = P["a1"] * eps * P["rho_i"] / (P["d0"] * P["rho_vs"])
    r = P["k_i"] / P["k_a"]
    corr = drho_vs0() * P["L_sub"] * eps * r * I_k(r) / P["k_i"] if heat else 0.0
    return lam, eps * lam / P["a1"] * (P["beta"] + corr)
