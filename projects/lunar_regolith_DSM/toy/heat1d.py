"""heat1d-fd-be: 1D heat equation, 2nd-order finite differences, backward Euler.

DEV TOY DRY RUN ONLY. This is a plumbing test of the model line; it is not a result and must not be cited.

Spec: runs/model-development/dev-toy1/derivation/spec.md (M4-1 ... M4-9); term IDs T1-T5 follow code_map.json.

Unknown: theta' = T/T_0 at the interior nodes xi_j = j h, j = 1..N-1 (array index j-1). The end values
U_0 = g_L = 1 and U_N = g_R = 1 are data (S29), never unknowns.

Layer "infra" (this file so far):
  - residual F(tau, U, Udot) of M4-6, with the T5 MMS forcing behind params["mms"] (default None: the
    forcing code path is skipped, not evaluated as zero);
  - jacobian_tridiag: J = shift dF/dUdot + dF/dU (M4-7), as three diagonals;
  - mms_forcing f (M4-9) and mms_exact theta'_m (M4-9);
  - check_jacobian: full-Jacobian test, central difference along (v, shift v).
Layer "heat" (bottom of this file):
  - thomas_solve: tridiagonal LU without pivoting (J is a nonsingular M-matrix, M4-7);
  - step_be: one BE step as one Newton step U^{n+1} = U^n - J^{-1} R(U^n) plus a residual guard (M4-4, M4-6b);
  - solve(n, dt, t_end, params) -> (x, T): BE time loop from U^0 = 1, integer step count required;
  - solve_steady(n, params) -> (x, T): direct steady solve, shift = 0, f = 0 (M4-5);
  - end_fluxes: half-cell end fluxes in theta' form (spec "Auxiliary functions");
  - dt_for_tolerance: the dt rule M4-8.
The heat layer adds no option: T1-T4 and J are always on (code_map.json). Production behaviour of the infra
functions above is unchanged.
"""
import math
from collections import namedtuple

import numpy as np

G_L = 1.0  # Dirichlet data theta'(0, tau) (S29)
G_R = 1.0  # Dirichlet data theta'(1, tau) (S29)


# --------------------------------------------------------------------------- scales
class Scales(namedtuple("Scales", ["kappa", "Q", "t_c", "res_factor"])):
    """(kappa, Q, t_c, res_factor) in the order of the spec ("Auxiliary functions": `_scales(params)` returns kappa, Q,
    t_c = L^2/kappa and the factor k T_0/L^2). Also indexable by field name, e.g. s["Q"], as the infra layer uses."""
    __slots__ = ()

    def __getitem__(self, key):
        if isinstance(key, str):
            return getattr(self, key)
        return super().__getitem__(key)


def _scales(params):
    """Scales from params {L, k, rho, cp, q, T0} (spec table 'Grid and scales').

    Returns Scales(kappa, Q, t_c, res_factor): kappa = k/(rho cp) [m^2/s] (S16), Q = q L^2/(k T0) [1] (S27),
    t_c = L^2/kappa [s] (S20), res_factor = k T0/L^2 [W m^-3] (M4-1, dimensional row factor).
    """
    L = float(params["L"])
    k = float(params["k"])
    rho = float(params["rho"])
    cp = float(params["cp"])
    q = float(params["q"])
    T0 = float(params["T0"])
    kappa = k / (rho * cp)
    return Scales(kappa, q * L**2 / (k * T0), L**2 / kappa, k * T0 / L**2)


# --------------------------------------------------------------------------- MMS (M4-9)
def mms_exact(xi, tau, A=0.5, B=0.25):
    """theta'_m(xi, tau) = 1 + A sin(pi xi)(1 - e^-tau) + B xi(1 - xi) sin(2 pi tau)   (M4-9)."""
    xi = np.asarray(xi, dtype=float)
    return (1.0 + A * np.sin(np.pi * xi) * (1.0 - np.exp(-tau))
            + B * xi * (1.0 - xi) * np.sin(2.0 * np.pi * tau))


def mms_forcing(xi, tau, A=0.5, B=0.25, Q=1.0):
    """f = d_tau theta'_m - d_xixi theta'_m - Q   (M4-9):

    f = A sin(pi xi)[e^-tau + pi^2 (1 - e^-tau)] + 2 pi B xi(1 - xi) cos(2 pi tau) + 2 B sin(2 pi tau) - Q
    """
    xi = np.asarray(xi, dtype=float)
    e = np.exp(-tau)
    return (A * np.sin(np.pi * xi) * (e + np.pi**2 * (1.0 - e))
            + 2.0 * np.pi * B * xi * (1.0 - xi) * np.cos(2.0 * np.pi * tau)
            + 2.0 * B * np.sin(2.0 * np.pi * tau)
            - Q)


# --------------------------------------------------------------------------- residual (M4-6)
def residual(tau, U, Udot, n, params):
    """F_j(tau, U, Udot), j = 1..N-1 (M4-6), returned as an array of length n-1.

    F_j = Udot_j                                   T1 storage
          - (U_{j-1} - 2 U_j + U_{j+1}) / h^2      T2 (unknown neighbours) + T3 (g_L in row 1, g_R in row N-1)
          - Q                                      T4 source
          - f(xi_j, tau)                           T5 MMS forcing, only if params["mms"] is not None

    The BE residual R(U^{n+1}) of M4-6b is residual(tau^{n+1}, U^{n+1}, (U^{n+1} - U^n)/dtau, n, params).
    """
    n = int(n)
    U = np.asarray(U, dtype=float)
    Udot = np.asarray(Udot, dtype=float)
    if U.shape != (n - 1,) or Udot.shape != (n - 1,):
        raise ValueError("U and Udot must have length n-1 = %d" % (n - 1))
    h = 1.0 / n
    Q = _scales(params)["Q"]

    Uext = np.empty(n + 1)
    Uext[0] = G_L
    Uext[1:n] = U
    Uext[n] = G_R
    lap = (Uext[:-2] - 2.0 * Uext[1:-1] + Uext[2:]) / h**2   # T2 + T3

    F = Udot - lap - Q                                        # T1 + T2 + T3 + T4

    mms = params.get("mms")
    if mms is not None:                                       # T5, option on only
        xi = np.arange(1, n) * h
        F = F - mms_forcing(xi, tau, mms.get("A", 0.5), mms.get("B", 0.25), Q)
    return F


# --------------------------------------------------------------------------- Jacobian (M4-7)
def jacobian_tridiag(shift, n, params=None):
    """J = shift dF/dUdot + dF/dU for the residual above (M4-7), as (sub, diag, sup), each of length n-1.

    params is accepted for a uniform call signature and is not used: J is independent of the parameters.

    diag = shift + 2/h^2 (T1, T2); sub[j] = d R_j / d U_{j-1} = -1/h^2, sup[j] = d R_j / d U_{j+1} = -1/h^2 (T2).
    sub[0] and sup[-1] are unused and set to 0 (T3: g_L, g_R are data, no entry). T4 and T5: no entry.
    J does not depend on U, Udot, tau or the parameters.
    """
    n = int(n)
    h = 1.0 / n
    m = n - 1
    diag = np.full(m, shift + 2.0 / h**2)
    sub = np.full(m, -1.0 / h**2)
    sup = np.full(m, -1.0 / h**2)
    sub[0] = 0.0
    sup[-1] = 0.0
    return sub, diag, sup


def tridiag_matvec(sub, diag, sup, v):
    """y = J v for J stored as (sub, diag, sup) in the layout of jacobian_tridiag."""
    v = np.asarray(v, dtype=float)
    y = diag * v
    y[1:] += sub[1:] * v[:-1]
    y[:-1] += sup[:-1] * v[1:]
    return y


# --------------------------------------------------------------------------- full-Jacobian test
def _relerr(a, b):
    """max|a - b| / max(max|b|, max|a|); 0 if both are exactly zero."""
    den = max(np.max(np.abs(b)), np.max(np.abs(a)))
    if den == 0.0:
        return 0.0
    return float(np.max(np.abs(a - b)) / den)


def check_jacobian(n, params, U=None, Udot=None, shifts=(0, 1e1, 1e3, 1e5), eps=1e-6, seed=0,
                   tau=0.3, ndir=5, rtol=1e-6, jacobian=None):
    """Compare J v with the central difference of F along (v, shift v)   (spec Layer 0: infra).

    For each shift and each of ndir random directions v:
      full:  J(shift) v                        vs [F(U+eps v, Udot+shift eps v) - F(U-eps v, Udot-shift eps v)]/(2 eps)
      dFdU:  J(0) v                            vs [F(U+eps v, Udot) - F(U-eps v, Udot)]/(2 eps)
      dFdUdot (times shift): (J(shift)-J(0)) v vs [F(U, Udot+shift eps v) - F(U, Udot-shift eps v)]/(2 eps)
    Each is also split into the boundary-adjacent rows {1, N-1} and the interior rows 2..N-2.

    The toy has one field, so one block: theta'/theta'. Relative error = max|Jv - FD| / max(|FD|, |Jv|),
    worst over the directions. Pass: every reported error <= rtol. The rtol default (1e-6) is my choice for
    the report flag only; the tests apply their own tolerances to the reported numbers.

    jacobian: callable (shift, n, params) -> (sub, diag, sup); default the module's jacobian_tridiag, looked up at
    call time. Has no effect on any solve.
    """
    n = int(n)
    m = n - 1
    jac = jacobian if jacobian is not None else globals()["jacobian_tridiag"]
    rng = np.random.default_rng(seed)
    if U is None:
        U = 1.0 + 0.1 * rng.standard_normal(m)
    if Udot is None:
        Udot = 0.1 * rng.standard_normal(m)
    U = np.asarray(U, dtype=float)
    Udot = np.asarray(Udot, dtype=float)
    V = rng.standard_normal((ndir, m))

    rows_bnd = np.array(sorted({0, m - 1}))
    rows_int = np.arange(1, m - 1)

    def F(Ux, Udx):
        return residual(tau, Ux, Udx, n, params)

    J0 = jac(0.0, n, params)
    report = {"block": "theta'/theta'", "n": n, "eps": eps, "seed": seed, "rtol": rtol, "shifts": {}}
    ok_all = True
    for s in shifts:
        s = float(s)
        Js = jac(s, n, params)
        worst = {}
        for v in V:
            fd_full = (F(U + eps * v, Udot + s * eps * v) - F(U - eps * v, Udot - s * eps * v)) / (2 * eps)
            fd_u = (F(U + eps * v, Udot) - F(U - eps * v, Udot)) / (2 * eps)
            fd_ud = (F(U, Udot + s * eps * v) - F(U, Udot - s * eps * v)) / (2 * eps)
            jv_full = tridiag_matvec(*Js, v)
            jv_u = tridiag_matvec(*J0, v)
            jv_ud = jv_full - jv_u
            for part, (jv, fd) in {"full": (jv_full, fd_full), "dFdU": (jv_u, fd_u),
                                   "dFdUdot": (jv_ud, fd_ud)}.items():
                for grp, rows in (("all", slice(None)), ("boundary", rows_bnd), ("interior", rows_int)):
                    if not isinstance(rows, slice) and rows.size == 0:
                        continue
                    key = "%s/%s" % (part, grp)
                    worst[key] = max(worst.get(key, 0.0), _relerr(jv[rows], fd[rows]))
        passed = all(e <= rtol for e in worst.values())
        ok_all = ok_all and passed
        report["shifts"][s] = {"relerr": worst, "pass": passed}
    report["pass"] = ok_all
    return report


# =========================================================================== layer "heat"
# Constant c of the post-solve guard (spec "Solver settings": ||R(U^{n+1})||_inf <= c u (shift + 4/h^2) max(1, ||U||_inf)).
# The spec proposes c = 1e3 as a starting value and leaves the value to M5/the verifier; it is a module constant so it
# can be read and changed without touching the code.
GUARD_C = 1.0e3
_UNIT_ROUNDOFF = np.finfo(float).eps / 2.0
_STEP_RTOL = 1.0e-10  # t_end/dt must be an integer to within this relative amount (spec "Grid and scales")


def thomas_solve(sub, diag, sup, rhs):
    """Solve J x = rhs for J stored as (sub, diag, sup) (layout of jacobian_tridiag). Thomas algorithm, no pivoting.

    Valid without pivoting because J is a nonsingular M-matrix, diagonally dominant for every shift >= 0 (M4-7).
    O(m) work.
    """
    sub = np.asarray(sub, dtype=float)
    diag = np.asarray(diag, dtype=float)
    sup = np.asarray(sup, dtype=float)
    rhs = np.asarray(rhs, dtype=float)
    m = diag.size
    if sub.size != m or sup.size != m or rhs.size != m:
        raise ValueError("sub, diag, sup and rhs must have the same length")
    cp = np.empty(m)  # modified super-diagonal
    dp = np.empty(m)  # modified right-hand side
    beta = diag[0]
    if beta == 0.0:
        raise ZeroDivisionError("zero pivot in thomas_solve at row 0")
    cp[0] = sup[0] / beta
    dp[0] = rhs[0] / beta
    for i in range(1, m):
        beta = diag[i] - sub[i] * cp[i - 1]
        if beta == 0.0:
            raise ZeroDivisionError("zero pivot in thomas_solve at row %d" % i)
        cp[i] = sup[i] / beta
        dp[i] = (rhs[i] - sub[i] * dp[i - 1]) / beta
    x = np.empty(m)
    x[-1] = dp[-1]
    for i in range(m - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x


def _guard(R, U, shift, n, what):
    """Raise if ||R||_inf > GUARD_C u (shift + 4/h^2) max(1, ||U||_inf)   (spec "Solver settings", guard row)."""
    h = 1.0 / n
    bound = GUARD_C * _UNIT_ROUNDOFF * (shift + 4.0 / h**2) * max(1.0, float(np.max(np.abs(U))))
    rnorm = float(np.max(np.abs(R)))
    if not np.isfinite(rnorm) or rnorm > bound:
        raise RuntimeError("%s: residual guard failed, ||R||_inf = %.3e > %.3e" % (what, rnorm, bound))
    return rnorm


def step_be(U_prev, tau_new, dtau, n, params):
    """One backward-Euler step (M4-4) as one Newton step on R(U^{n+1}) of M4-6b, from the guess U^n.

    R(V) = residual(tau_new, V, (V - U_prev)/dtau, n, params); J = jacobian_tridiag(1/dtau) (M4-7).
    R is affine in V, so U^{n+1} = U^n - J^{-1} R(U^n) is exact up to roundoff; R(U^{n+1}) is then evaluated once as a
    guard. U_prev and the return value are the n-1 interior values.
    """
    n = int(n)
    dtau = float(dtau)
    if not dtau > 0.0:
        raise ValueError("dtau must be > 0")
    U_prev = np.asarray(U_prev, dtype=float)
    shift = 1.0 / dtau

    def R(V):
        return residual(tau_new, V, (V - U_prev) / dtau, n, params)

    J = jacobian_tridiag(shift, n, params)
    U_new = U_prev - thomas_solve(*J, R(U_prev))
    _guard(R(U_new), U_new, shift, n, "step_be(tau=%.6g)" % tau_new)
    return U_new


def _nodes_out(U_int, n, params):
    """x_j = L j h and T_j = T_0 U_j at j = 0..N, with the Dirichlet ends U_0 = g_L, U_N = g_R (S27 inverted)."""
    L = float(params["L"])
    T0 = float(params["T0"])
    Uext = np.empty(n + 1)
    Uext[0] = G_L
    Uext[1:n] = U_int
    Uext[n] = G_R
    x = L * np.arange(n + 1) / n
    return x, T0 * Uext


def solve(n, dt, t_end, params, callback=None):
    """BE solution of M4-4 from U^0 = 1 up to t_end. Returns (x, T), both of length n+1 (ends included).

    n: number of intervals N; dt, t_end in seconds; params {L, k, rho, cp, q, T0} and optional "mms".
    dtau = kappa dt / L^2 (S20). t_end/dt must be an integer to within 1e-10 relative, else ValueError (spec
    "Grid and scales"; the step is never shrunk silently).

    callback (optional, default None): called as callback(step, t, x, T) after the initial state (step 0) and after
    every step. It has no effect on the solution.
    """
    n = int(n)
    if n < 2:
        raise ValueError("n must be >= 2")
    dt = float(dt)
    t_end = float(t_end)
    if not dt > 0.0:
        raise ValueError("dt must be > 0")
    if t_end < 0.0:
        raise ValueError("t_end must be >= 0")
    ratio = t_end / dt
    nsteps = int(round(ratio))
    if abs(ratio - nsteps) > _STEP_RTOL * max(1.0, ratio):
        raise ValueError("t_end/dt = %.17g is not an integer to within %g relative" % (ratio, _STEP_RTOL))

    sc = _scales(params)
    L = float(params["L"])
    dtau = sc["kappa"] * dt / L**2

    U = np.ones(n - 1)  # U_j^0 = 1 (S7 via S27)
    if callback is not None:
        callback(0, 0.0, *_nodes_out(U, n, params))
    for k in range(nsteps):
        tau_new = (k + 1) * dtau
        U = step_be(U, tau_new, dtau, n, params)
        if callback is not None:
            callback(k + 1, (k + 1) * dt, *_nodes_out(U, n, params))
    return _nodes_out(U, n, params)


def solve_steady(n, params):
    """Direct steady solve (M4-5): residual with Udot = 0 and f = 0, J with shift = 0. Returns (x, T), length n+1.

    The MMS forcing is not part of the steady problem (M4-5 sets f = 0), so params["mms"] is ignored here.
    """
    n = int(n)
    if n < 2:
        raise ValueError("n must be >= 2")
    p = dict(params)
    p["mms"] = None  # f = 0 (M4-5)
    zero = np.zeros(n - 1)

    def R(V):
        return residual(0.0, V, zero, n, p)

    U0 = np.ones(n - 1)
    J = jacobian_tridiag(0.0, n, p)
    U = U0 - thomas_solve(*J, R(U0))
    _guard(R(U), U, 0.0, n, "solve_steady")
    return _nodes_out(U, n, params)


def end_fluxes(U, U_prev, dtau, h, Q, f_end=0.0):
    """Half-cell end fluxes in theta' form (spec "Auxiliary functions", V4). Returns (F'_0, F'_1), dimensionless.

    F'_0 = (U_1 - U_0)/h         + (h/2)(Q + f(0, tau)) - (h/2)(U_0 - U_0^prev)/dtau
    F'_1 = (U_{N-1} - U_N)/h     + (h/2)(Q + f(1, tau)) - (h/2)(U_N - U_N^prev)/dtau   (mirror formula)
    Both are the heat flux leaving the domain through that end, in units of k T_0 / L; the dimensional flux is
    (k T_0 / L) F' W m^-2. At steady state both equal Q/2, i.e. q L / 2 dimensionally (S45).

    U: nodal theta' values, either all N+1 nodes or the N-1 interior nodes (then the ends are g_L, g_R).
    U_prev: same layout at the previous step, or None (storage term dropped; it is zero anyway with fixed ends).
    dtau: step, or None / inf for the steady state. f_end: scalar f at both ends, or a pair (f(0), f(1)).
    """
    h = float(h)
    n = int(round(1.0 / h))

    def ext(V):
        V = np.asarray(V, dtype=float)
        if V.size == n + 1:
            return V
        if V.size == n - 1:
            out = np.empty(n + 1)
            out[0] = G_L
            out[1:n] = V
            out[n] = G_R
            return out
        raise ValueError("U must have length N+1 = %d or N-1 = %d" % (n + 1, n - 1))

    Ue = ext(U)
    if np.ndim(f_end) == 0:
        f0 = f1 = float(f_end)
    else:
        f0, f1 = (float(v) for v in f_end)

    s0 = s1 = 0.0
    if U_prev is not None and dtau is not None and np.isfinite(dtau):
        Up = ext(U_prev)
        s0 = (h / 2.0) * (Ue[0] - Up[0]) / float(dtau)
        s1 = (h / 2.0) * (Ue[n] - Up[n]) / float(dtau)

    F0 = (Ue[1] - Ue[0]) / h + (h / 2.0) * (Q + f0) - s0
    F1 = (Ue[n - 1] - Ue[n]) / h + (h / 2.0) * (Q + f1) - s1
    return F0, F1


def dt_for_tolerance(eps_theta_prime, n, t_end, params):
    """dt rule M4-8. Returns dt in seconds such that t_end/dt is an integer.

    lambda_1 = 4 N^2 sin^2(pi/(2N)); dtau_max = 2 e eps/(|Q| b_1 lambda_1), b_1 = 4/pi^3 (dtau_max = tau_end if Q = 0);
    n_steps = ceil(tau_end/dtau_max); dtau = tau_end/n_steps; dt = dtau L^2/kappa; tau_end = kappa t_end/L^2.
    A first-order mode-1 estimate, checked numerically, not a proved bound (spec "The dt rule").
    """
    eps = float(eps_theta_prime)
    if not eps > 0.0:
        raise ValueError("eps_theta_prime must be > 0")
    n = int(n)
    t_end = float(t_end)
    if not t_end > 0.0:
        raise ValueError("t_end must be > 0")
    sc = _scales(params)
    L = float(params["L"])
    tau_end = sc["kappa"] * t_end / L**2
    lam1 = 4.0 * n**2 * math.sin(math.pi / (2.0 * n)) ** 2
    b1 = 4.0 / math.pi**3
    Q = sc["Q"]
    if Q == 0.0:
        dtau_max = tau_end
    else:
        dtau_max = 2.0 * math.e * eps / (abs(Q) * b1 * lam1)
    n_steps = max(1, int(math.ceil(tau_end / dtau_max)))
    # dt = (tau_end/n_steps) L^2/kappa = t_end/n_steps; written in the second form so t_end/dt is an exact integer.
    return t_end / n_steps
