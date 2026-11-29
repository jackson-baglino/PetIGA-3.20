"""S054 checks, part 3: function dependence list, units of every bound, result parse."""
import sympy as sp
import pint

RESULT = (
    "(gphi_mag(x, y, z, t) - (Derivative(phi(x, y, z, t), x)**2 + Derivative(phi(x, y, z, t), y)**2 + Derivative(phi(x, y, z, t), z)**2 + eps_grad**2)**(1/2), "
    "gpsis_mag(x, y, z, t) - (Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2)/(Derivative(psi_s(x, y, z, t), x)**2 + Derivative(psi_s(x, y, z, t), y)**2 + Derivative(psi_s(x, y, z, t), z)**2 + eps_grad**2)**(1/2), "
    "dpsi_w(x, y, z, t) - m_sh*(2*Min(Max(psi_s(x, y, z, t), 0), 1/2))**(m_sh - 1) - m_sh*(2 - 2*Max(Min(psi_s(x, y, z, t), 1), 1/2))**(m_sh - 1) + m_sh, "
    "gpsi_mag(x, y, z, t) - dpsi_w(x, y, z, t)*gpsis_mag(x, y, z, t), "
    "J_at_c(x, y, z, t) - a_at*W*(rho_i - rho_v(x, y, z, t))*sigma_v(rho_v(x, y, z, t), T(x, y, z, t))*phi_t(x, y, z, t)/gphi_mag(x, y, z, t), "
    "G_lim(phi_t(x, y, z, t), rho_v(x, y, z, t), T(x, y, z, t)) - Max(0, eps_v*rho_vs(T(x, y, z, t))/Max(rho_v(x, y, z, t), eps_fl*eps_v*rho_vs(T(x, y, z, t))) - 1)*Max(phi_t(x, y, z, t), 0), "
    "c_g - 30, "
    "phi_0(x, y, z) - Min(1, f_ice0(x, y, z)/(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, 0)))), "
    "W - h_m, xi_g - h_m, ell_s - (2*delta_g/kappa_gmax)**(1/2), delta_g - h_m/2, m_sh - ell_s/xi_g, eps_grad - e_g/ell_s, eps_fl - eps_G, "
    "W - eps_chi**(1/2)*R_min, "
    "W - 6*s_cap*gamma_iv*m_w/(2**(1/2)*rho_i*k_B*T_run*U_imax), "
    "W - eps_q*ell_T/(2*J_k*(1 - k_a/k_i)), "
    "W - eps_q*ell_T/(2*G_g), "
    "h_m - W, "
    "xi_g - eps_q*ell_T/(2*m_ra), "
    "x_leak*xi_g - b_min, "
    "xi_g*(cos_theta**2)**(1/2) + a_ft*W - eps_c*ell_c*sin_theta, "
    "C_Y*xi_g + 2*c_ang*cos_theta**2*sin_theta*W**2/xi_g - eps_th*sin_theta*ell_c, "
    "kappa_gmax*xi_g - eps_kg, "
    "h_m - xi_g, "
    "2*xi_g - ell_s, "
    "ell_s - (2*delta_g/kappa_gmax)**(1/2), "
    "b_th - b_min, "
    "h_vox*(A_st/eps_s)**(1/b_st) - ell_s, "
    "delta_w - delta_max, "
    "e_min - eps_grad*ell_s, "
    "2*m_sh*(eps_grad*ell_s)**2/(m_sh - 2) - eps_wg, "
    "c_at*eps_grad*W - eps_at, "
    "1 - K_J*eps_fl, "
    "eps_fl - eps_G, "
    "eps_v - 1 + gamma_iv*m_w/(rho_i*k_B*T_lo*R_min), "
    "N_f*n_own - N_p, "
    "N_f*(n_x + 2)*(n_y + 2) - N_u)"
)

FUNCS = ["phi", "psi_s", "rho_v", "T", "phi_t", "gphi_mag", "gpsis_mag", "dpsi_w", "gpsi_mag", "J_at_c",
         "sigma_v", "G_lim", "rho_vs", "phi_0", "f_ice0", "S_sh"]
SYMS = ["x", "y", "z", "t", "eps_grad", "m_sh", "a_at", "W", "rho_i", "eps_v", "eps_fl", "c_g", "delta_w",
        "h_m", "xi_g", "ell_s", "delta_g", "kappa_gmax", "e_g", "eps_G", "eps_chi", "R_min", "s_cap", "gamma_iv",
        "m_w", "k_B", "T_run", "U_imax", "eps_q", "ell_T", "J_k", "k_a", "k_i", "G_g", "m_ra", "x_leak", "b_min",
        "cos_theta", "a_ft", "eps_c", "ell_c", "sin_theta", "C_Y", "c_ang", "eps_th", "eps_kg", "b_th", "h_vox",
        "A_st", "eps_s", "b_st", "delta_max", "e_min", "eps_wg", "c_at", "eps_at", "K_J", "T_lo", "N_f", "n_own",
        "N_p", "n_x", "n_y", "N_u"]
RESERVED = {"S", "N", "Q", "O", "I", "E", "pi", "beta", "gamma", "lambda", "zeta", "Symbol", "C"}


def check_result():
    ns = {n: sp.Function(n) for n in FUNCS}
    ns.update({n: sp.Symbol(n) for n in SYMS})
    ns.update({"Derivative": sp.Derivative, "Min": sp.Min, "Max": sp.Max})
    expr = sp.Tuple(*sp.sympify(RESULT, locals=ns))
    names = {s.name for s in expr.free_symbols} | {f.func.__name__ for f in expr.atoms(sp.Function) if isinstance(f, sp.core.function.AppliedUndef)}
    undeclared = sorted(names - set(FUNCS) - set(SYMS))
    reserved = sorted((set(FUNCS) | set(SYMS)) & RESERVED)
    print(f"RESULT: len {len(expr)} ; undeclared {undeclared} ; reserved {reserved}")


def check_s10():
    W, xi, ls, eg = sp.symbols("W xi_g ell_s eps_grad", positive=True)
    m = ls / xi
    deps = {
        "lam_c (S041 R1)": {W},
        "tau_S041 (S041 R2)": {W},
        "s_bar, Q, tau_phi (S049 S5, S050 S2)": {W},
        "m_sh (S049 S7)": {ls, xi},
        "S_sh / psi (S049 S7, S050 S1)": {ls, xi},
        "w_wt, C_vol, k_v, f_i, f_g, f_r (S043 S3, S050 S12)": {ls, xi},
        "dpsi_w (this step S8)": {ls, xi},
        "gpsis_mag (this step S3)": {eg},
        "gpsi_mag (this step S3)": {ls, xi, eg},
        "gphi_mag (this step S4)": {eg},
        "J_at_c (S039 S4, this step S4)": {W, eg},
        "wetting term (S046, S050 S3)": {W, ls, xi, eg},
        "psi_s field equation (S049 S7)": {ls},
        "eps_grad value rule (this step S11)": {ls},
    }
    print("S10:", " ; ".join(f"{k}: {sorted(str(s) for s in v)}" for k, v in deps.items()))


def check_s15():
    u = pint.UnitRegistry()
    m, K, kg, J, s = u.m, u.K, u.kg, u.J, u.s
    q = dict(W=1e-7 * m, xi_g=1e-7 * m, ell_s=6e-7 * m, h_m=1.6e-7 * m, R_min=2.5e-6 * m, ell_T=2.5e-5 * m,
             ell_c=7e-6 * m, b_min=5e-6 * m, kappa_gmax=4e5 / m, delta_g=8e-8 * m, gamma_iv=0.109 * J / m**2,
             m_w=3e-26 * kg, rho_i=919 * kg / m**3, k_B=1.38e-23 * J / K, T_run=200 * K, T_lo=193 * K,
             eps_grad=1e3 / m, h_vox=1.6e-7 * m, b_th=1.4e-6 * m)
    entries = {
        "W - sqrt(eps_chi) R_min": [q["W"], q["R_min"]],
        "W - 6 s_cap gamma m_w/(sqrt2 rho_i k_B T U)": [q["W"], q["gamma_iv"] * q["m_w"] / (q["rho_i"] * q["k_B"] * q["T_run"])],
        "W - eps_q ell_T/(...)": [q["W"], q["ell_T"]],
        "xi_g(...) + a_ft W - eps_c ell_c sin": [q["xi_g"], q["W"], q["ell_c"]],
        "C_Y xi_g + c W^2/xi_g - eps_th sin ell_c": [q["xi_g"], q["W"] ** 2 / q["xi_g"], q["ell_c"]],
        "kappa_gmax xi_g - eps_kg": [q["kappa_gmax"] * q["xi_g"], 1 * u.dimensionless],
        "ell_s - sqrt(2 delta_g/kappa)": [q["ell_s"], (2 * q["delta_g"] / q["kappa_gmax"]) ** 0.5],
        "e_min - eps_grad ell_s": [1 * u.dimensionless, q["eps_grad"] * q["ell_s"]],
        "c_at eps_grad W - eps_at": [q["eps_grad"] * q["W"], 1 * u.dimensionless],
        "eps_v - 1 + gamma m_w/(rho_i k_B T_lo R_min)": [1 * u.dimensionless, q["gamma_iv"] * q["m_w"] / (q["rho_i"] * q["k_B"] * q["T_lo"] * q["R_min"])],
        "b_th - b_min": [q["b_th"], q["b_min"]],
        "h_vox (...) - ell_s": [q["h_vox"], q["ell_s"]],
    }
    out = []
    for k, terms in entries.items():
        dims = {str(t.to_base_units().units) for t in terms}
        out.append(f"{k}: {'ok' if len(dims) == 1 else 'MISMATCH'} {dims.pop() if len(dims)==1 else dims}")
    print("S15:", " ; ".join(out))


if __name__ == "__main__":
    check_s10()
    check_s15()
    check_result()
