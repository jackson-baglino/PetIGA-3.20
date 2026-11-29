import json
names = {'J_k','G_g','m_ra','x_leak','C_Y','C_g','A_st','b_st','h_vox','eps_s','s_lam','eps_lam','c_W','c_xi','delta_max','chi_c','kappa_gmax','s_cap','eps_v','eps_rho','n_rho','R_ref','delta_w','delta_a','a_k','a_e','ln_t','ell_p','eps_leak','b_min','ell_T','ell_c','R_min','U_imax','eps_q','eps_c','eps_th','eps_chi','eps_kg','delta_g','B_m'}
for f in ['S048','S049','S071','S078','S085']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    for s in d['symbols']:
        if s['name'] in names:
            print(f, s['name'], '|', s['meaning'][:400], '|', s['units'], s['typical'])
    print('=====')
