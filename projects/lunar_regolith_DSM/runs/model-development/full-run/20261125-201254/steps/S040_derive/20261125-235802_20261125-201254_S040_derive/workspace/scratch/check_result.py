import sympy as sp

RES = ("(lam_c(T(x, y, z, t)) - 2**(1/2)*W/(6*d_0(T(x, y, z, t))), "
       "tau_phi(T(x, y, z, t)) - W**2/(rho_vs(T(x, y, z, t))*d_0(T(x, y, z, t)))*(rho_i*beta_sub(T(x, y, z, t)) "
       "+ 5*2**(1/2)/8*a_2*W*(rho_i - rho_vs(T(x, y, z, t)))/D_v(T(x, y, z, t)) "
       "+ s_T(T(x, y, z, t))*Xi_i*W*L_sub*rho_i*rho_vs(T(x, y, z, t))/k_i), "
       "a_at - 2**(1/2)/2, "
       "d_0(T(x, y, z, t)) - gamma_iv*m_w/(rho_i*k_B*T(x, y, z, t)), "
       "beta_sub(T(x, y, z, t)) - (6.283185307179586*m_w/(k_B*T(x, y, z, t)))**(1/2)/alpha_c, "
       "s_T(T(x, y, z, t)) - (-b_1/T(x, y, z, t)**2 + b_2/T(x, y, z, t) + b_3), "
       "Xi_i - 0.00911542, "
       "a_2 - 0.6267)")


def check_result():
    names = ['lam_c', 'T', 'd_0', 'tau_phi', 'rho_vs', 'beta_sub', 'D_v', 's_T']
    loc = {n: sp.Function(n) for n in names}
    for n in ['W', 'rho_i', 'a_2', 'L_sub', 'k_i', 'Xi_i', 'a_at', 'gamma_iv', 'm_w', 'k_B', 'alpha_c',
              'b_1', 'b_2', 'b_3', 'x', 'y', 'z', 't']:
        loc[n] = sp.Symbol(n)
    expr = sp.sympify(RES, locals=loc)
    print('result parses:', len(expr), 'residuals; free symbols:', sorted(str(s) for s in set().union(*[e.free_symbols for e in expr])))
    # numeric: W = 1 um, T = 193.15 K, alpha_c = 1 -> lambda_c and tau
    import mpmath as mp
    T = 193.15
    vals = {'W': 1e-6, 'rho_i': 919.0, 'gamma_iv': 0.109, 'm_w': 2.9915e-26, 'k_B': 1.380649e-23}
    d0 = vals['gamma_iv'] * vals['m_w'] / (vals['rho_i'] * vals['k_B'] * T)
    print('lambda_c(193.15 K, W=1um) =', 2**0.5 * vals['W'] / (6 * d0))


if __name__ == '__main__':
    check_result()
