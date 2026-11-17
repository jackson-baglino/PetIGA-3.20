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
Layer "heat" (time stepping, solves, fluxes, dt rule) is not implemented yet.
"""
import numpy as np

G_L = 1.0  # Dirichlet data theta'(0, tau) (S29)
G_R = 1.0  # Dirichlet data theta'(1, tau) (S29)


# --------------------------------------------------------------------------- scales
def _scales(params):
    """Scales from params {L, k, rho, cp, q, T0} (spec table 'Grid and scales').

    Returns dict: kappa = k/(rho cp) [m^2/s] (S16), Q = q L^2/(k T0) [1] (S27),
    t_c = L^2/kappa [s] (S20), res_factor = k T0/L^2 [W m^-3] (M4-1, dimensional row factor).
    """
    L = float(params["L"])
    k = float(params["k"])
    rho = float(params["rho"])
    cp = float(params["cp"])
    q = float(params["q"])
    T0 = float(params["T0"])
    kappa = k / (rho * cp)
    return {
        "kappa": kappa,
        "Q": q * L**2 / (k * T0),
        "t_c": L**2 / kappa,
        "res_factor": k * T0 / L**2,
    }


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
