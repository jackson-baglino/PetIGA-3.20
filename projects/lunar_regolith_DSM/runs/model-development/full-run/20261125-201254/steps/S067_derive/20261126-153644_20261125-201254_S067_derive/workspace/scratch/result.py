"""check_result: build the result tuple, print it, parse it back, list names."""
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

x, y, z, t = sp.symbols('x y z t')
X = (x, y, z, t)
F = lambda n: sp.Function(n)(*X)
psi_s, phi, phi_t, rho_v, T = F('psi_s'), F('phi'), F('phi_t'), F('rho_v'), F('T')
f_i, f_g, f_r, psi_r = F('f_i'), F('f_g'), F('f_r'), F('psi_r')

names = ('rho_i delta_a delta_w W a_at L_sub T_0 C_g c_i c_r rho_r k_i k_a k_r m_sh eps_v t_sc '
         'eps_leak ell_p R_ice ell_kmax T_hi alpha_min K_tol eps_mach phit_max eps_rho f_th c_rho '
         'gamma_iv m_w k_B alpha_c tol_m xi_g S_c dM0_rel dMa_rel rho_vmax')
S = {n: sp.Symbol(n) for n in names.split()}
globals().update(S)

fn = lambda n: sp.Function(n)
g_a, Pi_c, S_sh, w_wt, S_inv = fn('g_a'), fn('Pi_c'), fn('S_sh'), fn('w_wt'), fn('S_inv')
D_v, rho_vs, sigma_v, G_lim, tau_phi, lam_c = fn('D_v'), fn('rho_vs'), fn('sigma_v'), fn('G_lim'), fn('tau_phi'), fn('lam_c')
Max, Min = sp.Max, sp.Min

half = sp.Rational(1, 2)
r = sp.Rational
gn = sp.sqrt(sum(sp.Derivative(phi, c)**2 for c in (x, y, z)))
w = w_wt(psi_s)
ps = S_sh(psi_s)
ga = g_a(phi)


def Jc(c):
    return (-D_v(T) * ga * sp.Derivative(T * rho_v, c) / T
            + W * a_at * (rho_i - (1 - delta_a) * rho_v) * phi_t * sigma_v(rho_v, T) * sp.Derivative(phi, c) / gn)


Cv = w * phi * rho_i * c_i + w * (1 - phi) * C_g + (1 - w) * rho_r * c_r
kv = w * phi * k_i + w * (1 - phi) * k_a + (1 - w) * k_r

R_m = -sp.Derivative(w * (rho_i * phi + ga * rho_v), t) - sum(sp.Derivative(ps * Jc(c), c) for c in (x, y, z))
R_e = (-sp.Derivative(Cv * (T - T_0) + L_sub * w * ga * rho_v, t)
       - sum(sp.Derivative(L_sub * ps * Jc(c) - kv * sp.Derivative(T, c), c) for c in (x, y, z)))
R_ga = ga - (delta_a + (1 - delta_a) * (1 - Pi_c(phi)))
R_Pi = Pi_c(phi) - Min(Max(phi, 0), 1)
R_S = ps - (half * (2 * Min(Max(psi_s, 0), half))**m_sh + half * (1 - (2 - 2 * Max(Min(psi_s, 1), half))**m_sh))
R_w = w - (delta_w + (1 - delta_w) * ps)
R_G = G_lim(phi_t, rho_v, T) - Max(0, eps_v * rho_vs(T) / rho_v - 1) * Max(t_sc * phi_t, 0) / t_sc
R_fi = f_i - w * Pi_c(phi)
R_fg = f_g - w * (1 - Pi_c(phi))
R_fr = f_r - (1 - w)
R_psir = psi_r - (f_i + f_g - delta_w) / (1 - delta_w)
R_phir = phi - f_i / (f_i + f_g)
R_inv = psi_s - S_inv(psi_r)
R_Sinv = S_inv(psi_r) - (half * (2 * Min(Max(psi_r, 0), half))**(1 / m_sh)
                         + half * (1 - (2 - 2 * Max(Min(psi_r, 1), half))**(1 / m_sh)))
sq2pi = sp.Float('2.506628274631')
R_lk = ell_kmax - sq2pi * sp.sqrt(m_w / (k_B * T_hi)) * D_v(T_hi) / alpha_min
cX = 1 + ell_kmax * ell_p / (R_ice * (ell_p + 2 * ell_kmax))
cJ = 2 * ell_kmax / ell_p + ell_kmax / R_ice - ell_kmax * ell_p / (R_ice * (ell_p + 2 * ell_kmax))
B_up = delta_a - eps_leak / Max(cX, cJ)
ell_k0 = sq2pi * sp.sqrt(m_w / (k_B * T_0)) * D_v(T_0) / alpha_c
R_pt = phit_max - sp.Float('0.3535533905933') * rho_vs(T_0) * D_v(T_0) / (rho_i * (ell_p + ell_k0) * W)
R_tol = tol_m - K_tol * eps_mach * rho_i * phit_max
R_er = eps_rho - c_rho * gamma_iv * m_w / (rho_i * k_B * T_0 * R_ice)
R_fth = f_th - tol_m * (2 * R_ice)**2 / (eps_rho * D_v(T_0) * rho_vs(T_0))
B_lo = tol_m * (2 * R_ice)**2 / (eps_v * D_v(T_0) * rho_vs(T_0)) - delta_a
B_Ma = dMa_rel - delta_a * rho_vmax / rho_i
B_M0 = dM0_rel - (1 - delta_w) * xi_g * S_c / 2

res = (R_m, R_e, R_ga, R_Pi, R_S, R_w, R_G, R_fi, R_fg, R_fr, R_psir, R_phir, R_inv, R_Sinv,
       R_lk, B_up, R_pt, R_tol, R_er, R_fth, B_lo, B_Ma, B_M0)


def check_result():
    txt = str(res)
    txt = txt.replace('sqrt(', '(').replace(')', ')')  # placeholder, sqrt handled below
    txt = sp.printing.str.sstr(res)
    # write powers instead of sqrt
    txt = txt.replace('sqrt', 'SQRT')
    import re
    # replace SQRT(arg) by (arg)**(1/2) with bracket matching
    out = ''
    i = 0
    while i < len(txt):
        if txt.startswith('SQRT(', i):
            j = i + 5; depth = 1
            while depth:
                if txt[j] == '(': depth += 1
                elif txt[j] == ')': depth -= 1
                j += 1
            inner = txt[i + 5:j - 1]
            out += '(' + inner + ')**(1/2)'
            i = j
        else:
            out += txt[i]; i += 1
    # nested SQRT
    while 'SQRT(' in out:
        txt2 = out; out = ''; i = 0
        while i < len(txt2):
            if txt2.startswith('SQRT(', i):
                j = i + 5; depth = 1
                while depth:
                    if txt2[j] == '(': depth += 1
                    elif txt2[j] == ')': depth -= 1
                    j += 1
                out += '(' + txt2[i + 5:j - 1] + ')**(1/2)'; i = j
            else:
                out += txt2[i]; i += 1
    loc = dict(S)
    for n in ['psi_s', 'phi', 'phi_t', 'rho_v', 'T', 'f_i', 'f_g', 'f_r', 'psi_r', 'g_a', 'Pi_c', 'S_sh', 'w_wt',
              'S_inv', 'D_v', 'rho_vs', 'sigma_v', 'G_lim', 'tau_phi', 'lam_c']:
        loc[n] = sp.Function(n)
    loc.update(dict(x=x, y=y, z=z, t=t, Max=sp.Max, Min=sp.Min, Abs=sp.Abs, Derivative=sp.Derivative))
    parsed = parse_expr(out, local_dict=loc, evaluate=True)
    diffs = [sp.simplify(a - b) for a, b in zip(parsed, res)]
    used = set()
    for e in parsed:
        used |= {s.name for s in e.free_symbols}
        used |= {type(f).__name__ for f in e.atoms(sp.Function)}
    reserved = [n for n in used if n in ('S', 'N', 'O', 'Q', 'E', 'I', 'beta', 'gamma', 'lambda', 'pi', 'zeta', 'Lambda', 'Chi')]
    print('RESULT: len', len(parsed), '; parsed minus built:', diffs, '; reserved', reserved, '; chars', len(out))
    print('NAMES:', sorted(used))
    with open('scratch/result_expr.txt', 'w') as fh:
        fh.write(out)


if __name__ == '__main__':
    check_result()
