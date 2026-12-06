import re, sys
t = open('inputs/S087_answer.json').read()
pats = [r'delta_w', r'delta_a', r'eps_v', r'c_g', r's_cap', r'n_rho', r'h_m', r'T_hi', r'N_pr', r'Q_s', r'a_k', r'R_ref', r'eps_chi', r'ell_T', r'J_k', r'U_imax', r'q_4', r'R_min', r'eps_q']
for p in pats:
    ms = [m.start() for m in re.finditer(p, t)]
    print('=====', p, len(ms))
    for s in ms[:2]:
        print('   ...', t[max(0, s-80):s+160].replace('\n', ' '))
