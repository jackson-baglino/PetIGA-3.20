"""Checks for S014: regularization of the water equation (S013.Q2)."""
import json
import numpy as np
import sympy as sp
import pint

ureg = pint.UnitRegistry()
P = json.load(open("inputs/parameters.json"))["parameters"]
val = lambda k: P[k]["value"]

x, y, z, t = sp.symbols("x y z t")
psi = sp.Function("psi")(x, y, z)
phi = sp.Function("phi")(x, y, z, t)
rv = sp.Function("rho_v")(x, y, z, t)
T = sp.Function("T")(x, y, z, t)
Dv = sp.Function("D_v")(T)
rho_i = sp.Symbol("rho_i", positive=True)
X = (x, y, z)


def div(F):
    return sum(sp.diff(F[k], X[k]) for k in range(3))


Fl = [psi * (1 - phi) * Dv * sp.diff(rv, c) for c in X]          # S013 flux F_1
W = psi * (rho_i * phi + (1 - phi) * rv)                          # S013 stored water
R013 = psi * (rho_i - rv) * sp.diff(phi, t) + psi * (1 - phi) * sp.diff(rv, t) - div(Fl)


def check_s1():
    """Storage coefficient of d(rho_v)/dt in S013 vanishes in grain and in ice."""
    c = sp.diff(R013, sp.diff(rv, t))
    c = sp.simplify(c)
    print("S1: coefficient of d_t rho_v in S013:", c,
          "| psi=0 ->", c.subs(psi, 0), "| phi=1 ->", c.subs(phi, 1))
    # numerical size in a logistic tail: 1-phi = 1/(1+exp(x/eps))
    for n in (10, 20, 40):
        print(f"    1-phi at {n} eps inside ice = {1/(1+np.exp(n)):.3e}")
    print("    machine epsilon (double) =", np.finfo(float).eps)


def check_s3():
    """Ghost density: W_r = W + (1 - psi(1-phi)) rho_v = psi rho_i phi + rho_v."""
    G = (1 - psi * (1 - phi)) * rv
    Wr = W + G
    print("S3: W + (f_ice + f_grain) rho_v - (psi rho_i phi + rho_v) =",
          sp.simplify(sp.expand(Wr - (psi * rho_i * phi + rv))))
    # units
    q = {"rho_i": 919 * ureg("kg/m^3"), "rho_v": 8.5e-4 * ureg("kg/m^3")}
    terms = [q["rho_i"] * 0.5, q["rho_v"]]
    print("    units of terms:", [str(tt.to_base_units().units) for tt in terms])


def check_s4():
    """Regularized residual = S013 residual + d_t of ghost density; expanded form."""
    G = (1 - psi * (1 - phi)) * rv
    Rr = sp.diff(psi * rho_i * phi + rv, t) - div(Fl)
    d1 = sp.simplify(sp.expand(Rr - (R013 + sp.diff(G, t))))
    Rexp = psi * rho_i * sp.diff(phi, t) + sp.diff(rv, t) - div(Fl)
    d2 = sp.simplify(sp.expand(Rr - Rexp))
    print("S4: R_r - (R_013 + d_t G) =", d1, "; R_r - expanded form =", d2)
    print("    coefficient of d_t rho_v in R_r:", sp.diff(Rexp, sp.diff(rv, t)))


def check_s5():
    """Units of every term of R_r."""
    psi_q = 1 * ureg.dimensionless
    phi_q = 0.5 * ureg.dimensionless
    ri = 919 * ureg("kg/m^3")
    rvq = 8.5e-4 * ureg("kg/m^3")
    D = 1.9e-5 * ureg("m^2/s")
    s = 1 * ureg.s
    m = 1e-6 * ureg.m
    terms = {
        "psi rho_i d_t phi": psi_q * ri * phi_q / s,
        "d_t rho_v": rvq / s,
        "div(psi(1-phi) D grad rho_v)": psi_q * (1 - phi_q) * D * rvq / m / m,
    }
    for k, v in terms.items():
        print("S5:", k, "->", v.to("kg/m^3/s").units)


def jacobian_block(reg, n=400, L=60.0, shift=1.0):
    """1D finite-volume rho_v-rho_v block: shift*M + K, eps = 1 length unit.
    psi: grain on the left (x<-L/4), ice on the right (x>L/4)."""
    xs = np.linspace(-L / 2, L / 2, n)
    h = xs[1] - xs[0]
    psi_ = 1 / (1 + np.exp(-(xs + L / 4)))       # 0 in grain (left)
    phi_ = 1 / (1 + np.exp(-(xs - L / 4)))       # 1 in ice (right)
    gas = psi_ * (1 - phi_)
    store = np.ones(n) if reg else gas
    kf = 0.5 * (gas[1:] + gas[:-1])               # face conductance, D = 1
    K = np.zeros((n, n))
    for i in range(n - 1):
        a = kf[i] / h**2
        K[i, i] += a; K[i + 1, i + 1] += a; K[i, i + 1] -= a; K[i + 1, i] -= a
    J = shift * np.diag(store) + K
    return J, store, K


def check_s6():
    """Jacobian block nonsingular with unit storage, singular-in-practice without."""
    for reg in (False, True):
        J, store, K = jacobian_block(reg)
        ev = np.linalg.eigvalsh(J)
        print(f"S6: reg={reg}: min storage = {store.min():.3e}, "
              f"min eig(J) = {ev.min():.3e}, cond = {ev.max()/ev.min():.3e}")
    ek = np.linalg.eigvalsh(jacobian_block(True)[2])
    print(f"    K is positive semidefinite: min eig(K) = {ek.min():.3e}")


def check_s7():
    """Global conservation of W_r on a periodic 1D cell."""
    xx = sp.Symbol("xx", real=True)
    k = 2 * sp.pi
    ps = sp.Rational(1, 2) + sp.Rational(2, 5) * sp.cos(k * xx)
    ph = sp.Rational(1, 2) + sp.Rational(1, 3) * sp.sin(k * xx + 1) * sp.cos(t)
    rvv = 1 + sp.Rational(1, 5) * sp.sin(2 * k * xx) * sp.exp(-t)
    TT = sp.Rational(1, 10) * sp.cos(k * xx)
    D = 1 + TT**2
    F = ps * (1 - ph) * D * sp.diff(rvv, xx)
    Rr = sp.diff(ps * rho_i * ph + rvv, t) - sp.diff(F, xx)
    # residual = 0 means d_t W_r = d_x F; integral of d_x F over a period:
    I_flux = sp.integrate(sp.diff(F, xx), (xx, 0, 1))
    print("S7: integral over periodic cell of d_x F_1 =", sp.simplify(I_flux))
    xs = np.linspace(0, 1, 4001)[:-1]
    f = sp.lambdify((xx, t), sp.diff(F, xx).subs(rho_i, 919))
    print("    numeric mean of d_x F_1 at t=0.3:", float(np.mean(f(xs, 0.3))))


def check_s8():
    """Flux through the grain: F_1 carries psi; 1D sample across a grain surface."""
    eps = val("eps")
    D = val("D_v")
    xs = np.array([-20e-6, 0.0, 20e-6])
    psi_ = 1 / (1 + np.exp(xs / eps))            # pore at x<0, grain at x>0
    grad = val("rho_vs") / 10e-6                  # arbitrary gradient, kg m^-4
    F = psi_ * 1.0 * D * grad
    print("S8: |F1| at x = -20, 0, +20 um:", ["%.3e" % v for v in F], "kg m^-2 s^-1")
    print("    F1 = psi*(...): F1.subs(psi=0) =", [sp.simplify(c.subs(psi, 0)) for c in Fl])


def check_s9():
    """Reduction at psi=1: R_r = rho_i * K&P Eq.35 residual; difference to S013 and M&F."""
    p1 = {psi: 1}
    Rr = (psi * rho_i * sp.diff(phi, t) + sp.diff(rv, t) - div(Fl)).subs(p1).doit()
    rvs0 = sp.Symbol("rho_vs0", positive=True)
    u = (rv - rvs0) / rho_i
    phiKP = 2 * phi - 1
    DKP = Dv * (1 - phiKP) / 2
    KP = sp.diff(u, t) - sum(sp.diff(DKP * sp.diff(u, c), c) for c in X) + sp.diff(phiKP, t) / 2
    print("S9: R_r(psi=1) - rho_i*KP35 =", sp.simplify(sp.expand(Rr - rho_i * KP)))
    d013 = sp.simplify(sp.expand(Rr - R013.subs(p1).doit()))
    print("    R_r(psi=1) - R_013(psi=1) =", d013,
          "= d_t(phi rho_v)?", sp.simplify(d013 - sp.diff(phi * rv, t)) == 0)


def check_s10():
    """Size of the ghost-water drift of the contract water, from parameters.json."""
    r = val("rho_vs") / val("rho_i")
    print(f"S10: rho_vs/rho_i = {r:.4e}")
    eps = val("eps")
    print(f"    eps = {eps:.3e} m; eps * rho_vs / rho_i = {eps*r:.3e} m (ghost-layer equivalent ice thickness per unit Delta rho_v/rho_vs)")


if __name__ == "__main__":
    for f in (check_s1, check_s3, check_s4, check_s5, check_s6, check_s7, check_s8, check_s9, check_s10):
        f()
