"""Self-contained numerical experiments for S044 (nondimensional: lengths in W, time in tau_phi).

Static part of R2 with grains and wetting, divided by w:
  phi_t = [ div(psi grad phi) - psi f'(phi) + sqrt2 |grad psi| phi (1-phi) cos(theta)
            + psi g'(phi) mu ] / w
f' = 2 phi (1-phi)(1-2 phi), g' = 30 phi^2 (1-phi)^2, w = delta_w + (1-delta_w) psi.
psi is the flat-wall profile of S043 S1 (wall at y = 0, grain at y < 0).
"""
import numpy as np

SQ2 = np.sqrt(2.0)


def psi_flat(y, xi):
    return np.where(y < 0, 0.5 * np.exp(np.minimum(y, 0) / xi), 1 - 0.5 * np.exp(-np.maximum(y, 0) / xi))


def gpsi_flat(y, xi):
    return 0.5 * np.exp(-np.abs(y) / xi) / xi


def fp(p):
    return 2 * p * (1 - p) * (1 - 2 * p)


def gp(p):
    return 30 * p**2 * (1 - p) ** 2


def cap(theta_deg, xi, R=15.0, h=0.5, theta0_deg=None, tfac=6.0, delta_w=1e-6, Lg_xi=10.0, ycut=None):
    """Ice cap on a flat grain, volume kept by a global multiplier mu (uniform supersaturation).
    Half domain x >= 0 (mirror at x = 0). Returns the apparent contact angle from a circle fit."""
    th = np.radians(theta_deg)
    th0 = np.radians(theta0_deg if theta0_deg is not None else theta_deg - 15.0)
    cth = np.cos(th)
    Lx = R * max(1.0, np.sin(th0)) + 10.0
    Ly = R * (1 - np.cos(th0)) + 10.0
    Lg = Lg_xi * xi
    nx = int(round(Lx / h))
    ny = int(round((Ly + Lg) / h))
    x = (np.arange(nx) + 0.5) * h
    y = -Lg + (np.arange(ny) + 0.5) * h
    X, Y = np.meshgrid(x, y, indexing="ij")
    ps = psi_flat(Y, xi)
    gps = gpsi_flat(Y, xi)
    w = delta_w + (1 - delta_w) * ps
    yf = -Lg + np.arange(1, ny) * h  # interior y faces
    psf_y = psi_flat(yf, xi)[None, :]
    psf_x = psi_flat(y, xi)[None, :]
    yc0 = -R * np.cos(th0)
    r = np.sqrt(X**2 + (Y - yc0) ** 2)
    phi = 0.5 * (1 - np.tanh((r - R) / SQ2))
    dt = 0.2 * h * h
    nsteps = int(tfac * R * R / dt)
    for _ in range(nsteps):
        Fx = np.zeros((nx + 1, ny))
        Fx[1:-1, :] = psf_x * (phi[1:, :] - phi[:-1, :]) / h
        Fy = np.zeros((nx, ny + 1))
        Fy[:, 1:-1] = psf_y * (phi[:, 1:] - phi[:, :-1]) / h
        div = (Fx[1:, :] - Fx[:-1, :]) / h + (Fy[:, 1:] - Fy[:, :-1]) / h
        A = div - ps * fp(phi) + SQ2 * gps * phi * (1 - phi) * cth
        B = ps * gp(phi)
        mu = -A.sum() / B.sum()
        phi = phi + dt * (A + mu * B) / w
    # phi = 1/2 contour crossings
    pts = []
    for i in range(nx):
        c = phi[i, :]
        for j in range(ny - 1):
            if (c[j] - 0.5) * (c[j + 1] - 0.5) < 0:
                s = (0.5 - c[j]) / (c[j + 1] - c[j])
                pts.append((x[i], y[j] + s * h))
    for j in range(ny):
        c = phi[:, j]
        for i in range(nx - 1):
            if (c[i] - 0.5) * (c[i + 1] - 0.5) < 0:
                s = (0.5 - c[i]) / (c[i + 1] - c[i])
                pts.append((x[i] + s * h, y[j]))
    pts = np.array(pts)
    if ycut is None:
        ycut = 4 * xi + 3.0
    P = pts[pts[:, 1] > ycut]
    # circle centered on x = 0: x^2 + y^2 = 2 yc y + c
    M = np.column_stack([2 * P[:, 1], np.ones(len(P))])
    rhs = P[:, 0] ** 2 + P[:, 1] ** 2
    (yc, c), *_ = np.linalg.lstsq(M, rhs, rcond=None)
    rho = np.sqrt(c + yc**2)
    cos_app = -yc / rho
    resid = np.sqrt(np.mean((np.sqrt(P[:, 0] ** 2 + (P[:, 1] - yc) ** 2) - rho) ** 2))
    j0 = int(np.argmin(np.abs(y)))
    band = np.abs(y) <= 2 * xi
    gas_under = float(np.max((w * (1 - phi))[0, band]))
    return dict(theta=theta_deg, xi=xi, R=R, h=h, rho=rho, cos_app=cos_app,
                phi_wall_center=float(phi[0, j0]), gas_under=gas_under,
                theta_app=np.degrees(np.arccos(np.clip(cos_app, -1, 1))),
                dcos=cos_app - cth, fit_rms=resid, npts=len(P), mu=mu)


def gap1d(theta_deg, xi, gap, lamU=0.0, h=0.2, t_end=3000.0, delta_w=1e-6, Lg_xi=25.0, Ltop=15.0):
    """1D: grain (y<0) | gas gap (0<y<gap) | ice (y>gap). U fixed (lamU = lambda_c U).
    Returns gas content int w(1-phi) dy over y < gap+... (lengths in W)."""
    cth = np.cos(np.radians(theta_deg))
    Lg = Lg_xi * xi
    ny = int(round((Lg + Ltop) / h))
    y = -Lg + (np.arange(ny) + 0.5) * h
    ps = psi_flat(y, xi)
    gps = gpsi_flat(y, xi)
    w = delta_w + (1 - delta_w) * ps
    psf = psi_flat(-Lg + np.arange(1, ny) * h, xi)
    phi = 0.5 * (1 + np.tanh((y - gap) / SQ2))
    phi[y < 0] = 0.0  # initial value inside grains (S043 S12): 0
    gas0 = np.sum(w * (1 - phi) * (y < Ltop - 5)) * h
    dt = 0.2 * h * h
    for _ in range(int(t_end / dt)):
        F = np.zeros(ny + 1)
        F[1:-1] = psf * (phi[1:] - phi[:-1]) / h
        div = (F[1:] - F[:-1]) / h
        A = div - ps * fp(phi) + SQ2 * gps * phi * (1 - phi) * cth + ps * gp(phi) * lamU
        phi = phi + dt * A / w
    gas = np.sum(w * (1 - phi) * (y < Ltop - 5)) * h
    mask = ps > 0.01
    return dict(theta=theta_deg, lamU=lamU, gas0=gas0, gas=gas,
                max_gas_frac=float(np.max((w * (1 - phi))[mask])),
                max_fi_minus_w=float(np.max(w * phi - w)),
                ice_in_grain=float(np.sum((w * phi)[y < 0]) * h), psi_in_grain=float(np.sum(ps[y < 0]) * h),
                phi_min=float(phi.min()), phi_max=float(phi.max()))


if __name__ == "__main__":
    import time
    t0 = time.time()
    print(cap(135, 1.0))
    print("time", time.time() - t0)
    t0 = time.time()
    print(gap1d(160, 0.714, 2.14, t_end=500))
    print("time", time.time() - t0)
