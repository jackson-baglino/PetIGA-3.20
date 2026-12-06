import numpy as np
from scipy.integrate import solve_ivp

delta_w = 1e-6
def Sg(s): return s**2/2 if s <= 1 else (1-(2-s)**2/2 if s <= 2 else 1.0)
def dSg(s): return s if s <= 1 else (2-s if s <= 2 else 0.0)

def shoot(theta, phi0, design="SBM"):
    c = np.sqrt(2)*np.cos(theta)
    def a(s):
        S = Sg(s)
        if design == "SBM":
            return S + (1 - min(1.0, S/delta_w))
        return 1.0
    def rhs(s, y):
        ph, F = y
        S = Sg(s); rho = dSg(s)
        return [F/a(s), S*2*ph*(1-ph)*(1-2*ph) - c*rho*ph*(1-ph)]
    s1 = np.sqrt(2*delta_w)
    sol = solve_ivp(rhs, [0, s1], [phi0, 0.0], method="Radau", rtol=1e-11, atol=1e-14, max_step=s1/200)
    y = sol.y[:, -1]
    sol2 = solve_ivp(rhs, [s1, 2.0], y, method="Radau", rtol=1e-10, atol=1e-13, max_step=1e-3)
    ph, F = sol2.y[:, -1]
    ph1, F1 = sol2.y[:, 0]
    r_entr = (F1/a(s1))/(np.sqrt(2)*ph1*(1-ph1))
    if not (0 < ph < 1):
        return np.nan, r_entr
    return (F/a(2.0))/(np.sqrt(2)*ph*(1-ph)), r_entr

if __name__ == "__main__":
    for th in [20, 60, 90, 120, 140, 150, 160]:
        t = np.radians(th)
        rs = []; re = []
        for p0 in np.linspace(0.01, 0.99, 50):
            r2, r1 = shoot(t, p0)
            rs.append(r2); re.append(r1)
        rs = np.array(rs); re = np.array(re)
        print("th=%3d r(2) in [%.4f, %.4f] (film needs +1, ice film needs -1); r at sliver end in [%.4f, %.4f], -cos(theta)=%.4f" % (
            th, np.nanmin(rs), np.nanmax(rs), re.min(), re.max(), -np.cos(t)))
