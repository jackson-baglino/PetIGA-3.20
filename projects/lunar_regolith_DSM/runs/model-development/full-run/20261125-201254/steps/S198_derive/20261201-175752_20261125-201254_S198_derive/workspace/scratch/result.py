import sympy as sp
X = '(x, y, z, t)'; G = '(x, y, z)'
def D(f, v):
    return 'Derivative(%s, %s)' % (f, v)
phi = 'phi' + X; P = 'pore_mask' + G; S = 'S_g' + G
gdot = ' + '.join('%s*%s' % (D(P, v), D(phi, v)) for v in 'xyz')
R1 = 'phi_w%s - (%s + (1 - %s)*(%s)/N_g%s)' % (X, phi, S, gdot, G)
R2 = 'w_wt%s - (delta_w + (1 - delta_w)*%s**m_b)' % (G, S)
flux = {v: '(%s*J_%s%s + Jc_%s%s)' % (S, v, X, v, X) for v in 'xyz'}
R3 = '%s + %s' % (D('rho_i*%s*phi_w%s + rho_v%s*A_v%s' % (S, X, X, X), 't'), ' + '.join(D(flux[v], v) for v in 'xyz'))
R4 = '%s - (%s)' % (D('C_v%s*(T_K%s - T_0) + L_sub*rho_v%s*A_v%s' % (X, X, X, X), 't'),
                   ' + '.join(D('k_v%s*%s - L_sub*%s' % (X, D('T_K' + X, v), flux[v]), v) for v in 'xyz'))
R5 = ('w_wt%s*tau_phi%s*(%s + G_lim%s) + %s*f_dw%s - %s*lam_c%s*g_tl%s*U_s%s - F_wet%s - (%s)'
      % (G, X, D(phi, 't'), X, S, X, S, X, X, X, X,
         ' + '.join(D('%s*W**2*%s + Kphi_%s%s' % (S, D(phi, v), v, X), v) for v in 'xyz')))
res = '(' + ', '.join([R1, R2, R3, R4, R5]) + ')'
print(res)
names = ['phi', 'pore_mask', 'S_g', 'phi_w', 'N_g', 'w_wt', 'J_x', 'J_y', 'J_z', 'Jc_x', 'Jc_y', 'Jc_z', 'rho_v', 'A_v', 'C_v',
         'T_K', 'k_v', 'tau_phi', 'G_lim', 'f_dw', 'lam_c', 'g_tl', 'U_s', 'F_wet', 'Kphi_x', 'Kphi_y', 'Kphi_z']
ns = {n: sp.Function(n) for n in names}
for s in ['x', 'y', 'z', 't', 'delta_w', 'm_b', 'rho_i', 'T_0', 'L_sub', 'W']:
    ns[s] = sp.Symbol(s)
ns['Derivative'] = sp.Derivative
e = sp.sympify(res, locals=ns)
print('parsed; components:', len(e))
print('free symbols:', sorted(str(s) for s in set().union(*[c.free_symbols for c in e])))
# no-grain reduction of R1, R2
sub = {ns['S_g'](*sp.symbols('x y z')): 1}
r1 = e[0].subs(sub).doit()
print('R1 with S_g = 1:', sp.simplify(r1))
print('R2 with S_g = 1:', sp.simplify(e[1].subs(sub)))
