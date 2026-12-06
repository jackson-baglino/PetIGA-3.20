import numpy as np
from scipy.integrate import solve_bvp, trapezoid
s2 = np.sqrt(2)
fp = lambda p: 2 * p * (1 - p) * (1 - 2 * p)
gp = lambda p: 30 * p**2 * (1 - p)**2
L = 25.0
def solve(s, guess=None):
    x = np.linspace(-L, L, 4001)
    def f(x, y, p):
        c = p[0]
        return np.vstack([y[1], -c * y[1] + fp(y[0]) - s * gp(y[0])])
    def bc(ya, yb, p):
        return np.array([ya[0] - 1, yb[0], 0]) if False else np.array([ya[0] - 1, yb[0], 0.0])
    def bc2(ya, yb, p):
        return np.array([ya[0] - 1, yb[0] - 0.0, ya[1] * 0 + 0.0])
    # pin center: use extra condition through solution at x=0 not available; use three BCs: Phi(-L)=1, Phi(L)=0, Phi'(-L) small via exp decay
    def bc3(ya, yb, p):
        return np.array([ya[0] - 1, yb[0], ya[1] - 0.0 * yb[1]])
    y0 = np.vstack([0.5 * (1 - np.tanh(x / s2)), -1 / (2 * s2) / np.cosh(x / s2)**2])
    if guess is not None:
        y0 = guess
    # use Phi(-L) = 1 - tiny? Instead impose Phi(0)=1/2 by splitting: solve on [-L,L] with BCs Phi(-L)=1, Phi(L)=0 and the third BC Phi'(L) + kappa Phi(L)... use asymptotic decay at +L: Phi' = -mu Phi
    def bc4(ya, yb, p):
        c = p[0]
        # linearization at Phi=1: (1-Phi)'' + c (1-Phi)' - f''(1)(1-Phi) = 0, f''(1)=2 -> decay rate as eta-> -inf: r = (-c + sqrt(c^2+8))/2
        r1 = (-c + np.sqrt(c * c + 8)) / 2
        r2 = (-c - np.sqrt(c * c + 8)) / 2
        return np.array([ya[1] + r1 * (1 - ya[0]) , yb[1] - r2 * yb[0], 0.0])
    return None

# simpler: shooting on the phase plane is robust: integrate from near Phi=1 along unstable manifold, adjust c to hit Phi=0 with Phi'->0.
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def shoot(c, s):
    r = (-c + np.sqrt(c * c + 8)) / 2  # growth of (1-Phi) as eta increases from -inf: (1-Phi) ~ exp(r eta)
    e0 = 1e-7
    y0 = [1 - e0, -r * e0]
    def rhs(t, y):
        return [y[1], -c * y[1] + fp(y[0]) - s * gp(y[0])]
    def ev_low(t, y):
        return y[0] + 0.05
    ev_low.terminal = True
    def ev_turn(t, y):
        return y[1]
    ev_turn.terminal = True
    ev_turn.direction = 1
    sol = solve_ivp(rhs, [0, 200], y0, events=[ev_low, ev_turn], rtol=1e-12, atol=1e-14, dense_output=True)
    # overshoot (crosses below 0) -> return negative; turns before 0 -> positive (Phi at turn)
    if sol.t_events[0].size:
        return -1.0, sol
    if sol.t_events[1].size:
        return sol.y_events[1][0][0], sol
    return sol.y[0, -1], sol

def I_of_s(s):
    if s == 0:
        return s2 / 6, 0.0
    lo, hi = -2.0, 2.0
    g = lambda c: shoot(c, s)[0]
    c = brentq(g, lo, hi, xtol=1e-14)
    _, sol = shoot(c, s)
    t = np.linspace(0, sol.t[-1], 200001)
    y = sol.sol(t)
    mask = y[0] > 1e-9
    I = trapezoid(y[1][mask]**2, t[mask])
    return I, c

for s in [0.05, 0.1, 0.2, 0.3, 0.5]:
    I, c = I_of_s(s)
    print(s, c, I, c * I - s, I / (s2 / 6))
