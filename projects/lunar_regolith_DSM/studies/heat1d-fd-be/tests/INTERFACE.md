# Interface the M5 tests assume (heat1d-fd-be, DEV TOY DRY RUN)

spec.md gives the full signatures of `solve`, `check_jacobian`, `end_fluxes` and `dt_for_tolerance`, and the
return order of `_scales`. It names `residual`, `jacobian_tridiag` and `solve_steady` but does not give their
arguments. The tests use the signatures below; the ones marked **(assumed)** need approval at G:Test lock.

The module is imported as `toy.heat1d` with `--project` (default: the current folder) first on `sys.path`.

| Function | Signature and return | Source |
|---|---|---|
| `_scales` | `_scales(params) -> (kappa, Q, t_c, k*T0/L**2)` (the first four items are used) | spec, Auxiliary functions |
| `residual` | `residual(tau, U, Udot, n, params) -> ndarray (n-1,)`: F_j of M4-6 for j = 1..n-1, dimensionless; `U`, `Udot` are the n-1 interior values; `tau` is dimensionless; T5 is added iff `params.get("mms") is not None`, with `A`, `B` from it and Q from the parameters; inputs are not modified | **(assumed)** argument order; content from M4-6 |
| `jacobian_tridiag` | `jacobian_tridiag(shift, n, params) -> (sub, diag, sup)`, three arrays of length n-1; row i is `sub[i]*U[i-1] + diag[i]*U[i] + sup[i]*U[i+1]`; `sub[0]` and `sup[-1]` are unused | **(assumed)** argument order and which end entries are unused; content from M4-7 |
| `check_jacobian` | `check_jacobian(n, params, U=None, Udot=None, shifts=(0, 1e1, 1e3, 1e5), eps=1e-6, seed=0) -> dict` with a boolean key `"pass"` (a plain bool is also accepted). It must call the module-level names `residual` and `jacobian_tridiag` at call time (infra-4 replaces `jacobian_tridiag` to plant errors) | spec Layer 0; **(assumed)** the `"pass"` key and the name lookup |
| `solve` | `solve(n, dt, t_end, params) -> (x, T)`, arrays of length n+1 including both end nodes; `ValueError` if `t_end/dt` is not an integer to 1e-10 relative | spec grid table, decision 2 (a) |
| `solve_steady` | `solve_steady(n, params) -> (x, T)`, as `solve`; ignores `params["mms"]` (f = 0, M4-5) | **(assumed)** signature |
| `end_fluxes` | `end_fluxes(U, U_prev, dtau, h, Q, f_end) -> (F0, F1)`, dimensionless, positive outward; `U`, `U_prev` are full arrays of length n+1; `f_end = (f(0, tau), f(1, tau))` | spec Auxiliary functions; **(assumed)** `f_end` is a pair and the return is the pair |
| `dt_for_tolerance` | `dt_for_tolerance(eps_theta_prime, n, t_end, params) -> dt` in seconds | spec M4-8 |

`params` is a dict with `L, k, rho, cp, q, T0` and an optional `mms` (`None` or `{"A": .., "B": ..}`).
