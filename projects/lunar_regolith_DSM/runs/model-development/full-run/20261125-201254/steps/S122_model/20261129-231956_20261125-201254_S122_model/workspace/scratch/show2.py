import json, re
steps = ['S047','S048','S049','S050','S078','S085','S087','S091','S103','S107','S120']
names = ['T_off','delta_w','delta_a','a_k','eps_v','c_g','q_2','q_4','q_6','q_8','s_cap','n_rho','R_ref','h_m','R_gmin','eps_chi','R_min','eps_q','ell_T','J_k','G_g','U_imax','m_ra','b_min','x_leak','chi_c','ell_st','ell_sl','p_fl','kappa_gmax','delta_g','c_v','k_n','eps_n','eps_e','Q_max','T_lo','T_hi']
for s in steps:
    d = json.load(open(f'inputs/{s}_answer.json'))
    r = d['result_expr']
    # split top-level tuple entries roughly by ', ' at depth 1
    ents = []; depth = 0; cur = ''
    for ch in r:
        if ch == '(':
            depth += 1
            if depth == 1: continue
        if ch == ')':
            depth -= 1
            if depth == 0: continue
        if ch == ',' and depth == 1:
            ents.append(cur.strip()); cur = ''; continue
        cur += ch
    ents.append(cur.strip())
    for e in ents:
        for n in names:
            if re.match(r'^-?' + re.escape(n) + r'\s*[-+]\s*[0-9(]', e) or re.match(r'^[0-9./* ]+-\s*' + re.escape(n) + '$', e):
                print(s, '|', n, '|', e[:160])
# also symbols typical/meaning for names in S048, S049, S085, S091
for s in ['S048','S049','S085','S091','S103','S120']:
    d = json.load(open(f'inputs/{s}_answer.json'))
    for y in d['symbols']:
        if y['name'] in names:
            print('SYM', s, y['name'], y['typical'], '|', y['meaning'][:200])
