"""Builds the S069 result tuple as text, reparses it, and lists names (check_result)."""
import sympy as sp

X = "(x, y, z, t)"
phi = "phi" + X
phit = "phi_t" + X
rv = "rho_v" + X
T = "T" + X
pss = "psi_s" + X
S = "S_sh(%s)" % pss
w = "(delta_w + (1 - delta_w)*%s)" % S
gc = "Min(Max(1 - %s, 0), 1)" % phi
ga = "g_a(%s)" % phi
grad2 = "(Derivative(%s, x)**2 + Derivative(%s, y)**2 + Derivative(%s, z)**2)" % (phi, phi, phi)


def J(c):
    return ("(-D_v(%s)*%s*Derivative(%s*%s, %s)/%s + W*a_at*(rho_i - %s)*%s*sigma_v(%s, %s)*Derivative(%s, %s)/%s**(1/2))"
            % (T, ga, T, rv, c, T, rv, phit, rv, T, phi, c, grad2))


k = "(k_i*%s*%s + k_a*%s*(1 - %s) + k_r*(1 - %s))" % (w, phi, w, phi, w)
C = "(c_i*rho_i*%s*%s + C_g*%s*(1 - %s) + c_r*rho_r*(1 - %s))" % (w, phi, w, phi, w)

R_ga = "%s - (delta_a + (1 - delta_a)*%s)" % (ga, gc)
R_m = "-Derivative(%s*(rho_i*%s + %s*%s), t) - " % (w, phi, ga, rv) + " - ".join(
    "Derivative(%s*%s, %s)" % (S, J(c), c) for c in "xyz")
R_e = "-Derivative(%s*(%s - T_0) + L_sub*%s*%s*%s, t) - " % (C, T, w, ga, rv) + " - ".join(
    "Derivative(-%s*Derivative(%s, %s) + L_sub*%s*%s, %s)" % (k, T, c, S, J(c), c) for c in "xyz")
R_S = "%s - (2*Min(Max(%s, 0), 1/2))**m_sh*(2 - (2 - 2*Max(Min(%s, 1), 1/2))**m_sh)/2" % (S, pss, pss)
R_lk = "ell_kmax - 2.506628274631*(m_w/(k_B*T_hi))**(1/2)*D_v(T_hi)/alpha_cmin"
R_dmax = "delta_amax - eps_leak*ell_p/(ell_p + 2*ell_kmax)"
R_up = "delta_a - delta_amax"
R_er = "eps_rho - 0.01*d_0(T_lo)/R_d"
R_fth = "f_th - (eps_chi/15)**(1/3)"
R_tau = "tau_m - eps_rho*f_th*rho_vs(T_lo)*D_v(T_lo)/R_d**2"
R_dmin = "delta_amin - Max(eps_mach*rho_i/rho_vs(T_lo), eps_rho*f_th)"
R_lo = "delta_amin - delta_a"
R_def = "d_m - (1 - delta_a)*%s*Delta_rho*Delta_phi" % w
R_eta = "eta_m - rho_vmax/rho_i"
w0 = "(delta_w + (1 - delta_w)*S_sh(psi_s(x, y, z, 0)))"
R_phi0 = "phi(x, y, z, 0) - Min(1, f_ice0(x, y, z)/%s)" % w0
R_loss = "(1 - delta_w)*xi_g/2 - L_loss"
R_fi = "f_i%s - %s*(1 - %s)" % (X, w, gc)
R_fg = "f_g%s - %s*%s" % (X, w, gc)
R_fr = "f_r%s - (1 - %s)" % (X, w)
psi_back = "((f_i%s + f_g%s - delta_w)/(1 - delta_w))" % (X, X)
R_inv = "%s - (2*Min(%s, 1/2))**(1/m_sh)*(2 - (2 - 2*Max(%s, 1/2))**(1/m_sh))/2" % (pss, psi_back, psi_back)
R_phinv = "%s - f_i%s/(f_i%s + f_g%s)" % (phi, X, X, X)

items = [R_ga, R_m, R_e, R_S, R_lk, R_dmax, R_up, R_er, R_fth, R_tau, R_dmin, R_lo, R_def, R_eta, R_phi0, R_loss,
         R_fi, R_fg, R_fr, R_inv, R_phinv]
text = "(" + ", ".join(items) + ")"

declared_funcs = {'phi', 'phi_t', 'rho_v', 'T', 'psi_s', 'S_sh', 'g_a', 'D_v', 'sigma_v', 'd_0', 'rho_vs', 'f_ice0',
                  'f_i', 'f_g', 'f_r'}
declared_syms = {'x', 'y', 'z', 't', 'delta_w', 'delta_a', 'W', 'a_at', 'rho_i', 'k_i', 'k_a', 'k_r', 'c_i', 'C_g', 'c_r',
                 'rho_r', 'T_0', 'L_sub', 'm_sh', 'ell_kmax', 'm_w', 'k_B', 'T_hi', 'alpha_cmin', 'delta_amax',
                 'eps_leak', 'ell_p', 'eps_rho', 'T_lo', 'R_d', 'f_th', 'eps_chi', 'tau_m', 'delta_amin', 'eps_mach',
                 'd_m', 'Delta_rho', 'Delta_phi', 'eta_m', 'rho_vmax', 'xi_g', 'L_loss'}
loc = {n: sp.Function(n) for n in declared_funcs}
loc.update({n: sp.Symbol(n) for n in declared_syms})
loc.update({'Min': sp.Min, 'Max': sp.Max, 'Derivative': sp.Derivative})


def check_result():
    tup = sp.sympify(text, locals=loc)
    names_f = set()
    for e in tup:
        names_f |= {type(f).__name__ for f in e.atoms(sp.core.function.AppliedUndef)}
    names_s = set()
    for e in tup:
        names_s |= {s.name for s in e.free_symbols}
    undeclared = (names_f - declared_funcs) | (names_s - declared_syms)
    reserved = [n for n in names_s | names_f if n in ('pi', 'E', 'I', 'S', 'N', 'O', 'Q', 'beta', 'gamma', 'lambda')]
    again = sp.sympify(str(tup), locals=loc)
    diffs = [sp.simplify(a - b) for a, b in zip(again, tup)]
    # divergence-form test: R_m and R_e are -d_t(.) - sum d_c(.)
    form = []
    for e in (tup[1], tup[2]):
        terms = sp.Add.make_args(e)
        form.append(all(isinstance(-tt, sp.Derivative) for tt in terms))
    print("RESULT: len", len(tup), "; reparsed minus built:", diffs, "; undeclared", sorted(undeclared), "; reserved", reserved,
          "; R_m, R_e pure -d_t - div form:", form, "; chars", len(text))


if __name__ == '__main__':
    check_result()
    with open('scratch/result_expr.txt', 'w') as fh:
        fh.write(text)
