"""1D simulation of the S039 ice/vapor phase-field model in Echebarria variables (k = 0 form, proven
identical in check_s3), to measure the kinetic coefficient of a planar front and compare it with
beta = a1 tau/(lambda W) - a1 a2 W/D. Units: W = tau = 1."""
import numpy as np


def run(lam=2.0, D=2.0, uB=-0.05, a=1 / (2 * np.sqrt(2)), L=60.0, x0=20.0, dx=0.1, dt=0.002, tend=500.0,
        delta=1e-4):
    x = np.arange(0.0, L + dx / 2, dx)
    phi = -np.tanh((x - x0) / np.sqrt(2))
    h = phi
    U = np.full_like(x, uB)
    C = ((1 - h + 2 * delta) * U - h) / 2
    phit = np.zeros_like(x)
    nsteps = int(round(tend / dt))
    rec = []
    for n in range(nsteps):
        # phase field (explicit), no-flux at both ends for phi
        lap = np.empty_like(phi)
        lap[1:-1] = (phi[2:] - 2 * phi[1:-1] + phi[:-2]) / dx**2
        lap[0] = 2 * (phi[1] - phi[0]) / dx**2
        lap[-1] = 2 * (phi[-2] - phi[-1]) / dx**2
        phit = lap + phi - phi**3 - lam * (1 - phi**2)**2 * U
        # mass flux at midpoints: Dq dU/dx + a (1+U) phi_t grad(phi)/|grad(phi)|
        pm = 0.5 * (phi[1:] + phi[:-1])
        q = (1 - pm) / 2
        dU = (U[1:] - U[:-1]) / dx
        dph = (phi[1:] - phi[:-1]) / dx
        nrm = np.sign(dph)
        at = a * (1 + 0.5 * (U[1:] + U[:-1])) * 0.5 * (phit[1:] + phit[:-1]) * nrm
        Fl = D * q * dU + at
        dC = np.zeros_like(C)
        dC[1:-1] = (Fl[1:] - Fl[:-1]) / dx
        dC[0] = Fl[0] / (dx / 2)
        phi = phi + dt * phit
        C = C + dt * dC
        h = phi
        U = (2 * C + h) / (1 - h + 2 * delta)
        U[-1] = uB
        C[-1] = ((1 - h[-1] + 2 * delta) * uB - h[-1]) / 2
        if n % int(round(5.0 / dt)) == 0:
            i = np.where(phi < 0)[0][0]
            xg = x[i - 1] + (x[i] - x[i - 1]) * phi[i - 1] / (phi[i - 1] - phi[i])
            rec.append((n * dt, xg, x.copy(), U.copy()))
    return rec


def measure(rec, D, window=(8.0, 25.0)):
    t1, x1, _, _ = rec[-3]
    t2, x2, xs, U = rec[-1]
    V = (x2 - x1) / (t2 - t1)
    m = (xs > x2 + window[0]) & (xs < x2 + window[1])
    c = np.polyfit(xs[m] - x2, U[m], 2)
    uG = c[-1]
    slope = c[-2]
    return V, uG, slope


if __name__ == '__main__':
    a1 = 5 * np.sqrt(2) / 8
    for lam, D, dt, a in [(2.0, 2.0, 0.002, 1 / (2 * np.sqrt(2))), (2.0, 4.0, 0.001, 1 / (2 * np.sqrt(2))),
                          (2.0, 2.0, 0.002, 0.0)]:
        print(f'--- anti-trapping a = {a:.4f}')
        rec = run(lam=lam, D=D, dt=dt, a=a)
        V, uG, slope = measure(rec, D)
        beta_meas = -uG / V
        for a2 in (0.6267, 0.482369):
            print(f'lam={lam} D={D}: a2={a2}: beta_pred = {a1/lam - a1*a2/D:.4f}', end='; ')
        print(f'\n  measured V={V:.5f}, u_Gamma={uG:.6f}, beta_meas={beta_meas:.4f}, classic a1/lam={a1/lam:.4f}, '
              f'Stefan check: V(1+uG)={V*(1+uG):.5f} vs -D dU/dx={-D*slope:.5f}')
