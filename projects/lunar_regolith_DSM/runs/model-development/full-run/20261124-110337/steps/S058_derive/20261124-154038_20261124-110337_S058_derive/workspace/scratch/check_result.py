import sys
sys.path.insert(0, "scratch")
import sympy as s
from tw import P, drho_vs0, I_k, tau_new

R = ("(lambda_phi - a1*eps*rho_i/(d0*rho_vs0), "
     "tau_phi - eps*lambda_phi*(beta + drho_vs0*L_sub*eps*I_k/k_a)/a1, "
     "drho_vs0 - rho_vs0*(rho_a*b_vs + rho_vs0)/(rho_a*b_vs)*(-K0/T0**2 + K2 + 2*K3*T0 + 3*K4*T0**2 + K5/T0), "
     "I_k - (3*(k_i/k_a)**3 - 21*(k_i/k_a)**2 + 21*(k_i/k_a) - 3 + 2*(k_i/k_a)**2*((k_i/k_a)**2 - 5*(k_i/k_a) + 10)*log(k_i/k_a))/(2*(k_i/k_a - 1)**5))")


def check_result():
    names = ["lambda_phi", "tau_phi", "drho_vs0", "I_k", "a1", "eps", "rho_i", "d0", "rho_vs0", "beta", "L_sub", "k_a", "k_i",
             "rho_a", "b_vs", "K0", "K2", "K3", "K4", "K5", "T0"]
    loc = {n: s.Symbol(n) for n in names}
    loc["log"] = s.log
    expr = s.sympify(R, locals=loc)
    e = P["eps"]
    lamv, tv = tau_new(e)
    vals = {"a1": P["a1"], "eps": e, "rho_i": P["rho_i"], "d0": P["d0"], "rho_vs0": P["rho_vs"], "beta": P["beta"],
            "L_sub": P["L_sub"], "k_a": P["k_a"], "k_i": P["k_i"], "rho_a": P["rho_a"], "b_vs": P["b_vs"],
            "K0": P["ashrae_K0"], "K2": P["ashrae_K2"], "K3": P["ashrae_K3"], "K4": P["ashrae_K4"], "K5": P["ashrae_K5"],
            "T0": P["T0"], "lambda_phi": lamv, "tau_phi": tv, "drho_vs0": drho_vs0(), "I_k": I_k(P["k_i"] / P["k_a"])}
    sub = {loc[k]: v for k, v in vals.items()}
    scale = [lamv, tv, drho_vs0(), I_k(P["k_i"] / P["k_a"])]
    rel = [float(ei.subs(sub)) / sc for ei, sc in zip(expr, scale)]
    print("RESULT: parsed", len(expr), "residuals; relative residuals at eps_b:", ["%.1e" % r for r in rel],
          "; free symbols:", sorted(str(z) for z in set().union(*[ei.free_symbols for ei in expr])))
    print("values: lambda_phi = %.6e, tau_phi = %.6e s, drho_vs0 = %.6e kg m^-3 K^-1, I_k = %.6e" % tuple(scale))
    # eps-scaling of tau_phi: tau(eps/2)/tau(eps)
    l2, t2 = tau_new(e / 2)
    print("tau_phi(eps/2)/tau_phi(eps) = %.6f (leading 0.25)" % (t2 / tv))


check_result()
