import json, os, re, sys
files = sorted(f for f in os.listdir('inputs') if f.endswith('.json'))
txt = {f: open(os.path.join('inputs', f)).read() for f in files}
terms = sys.argv[1:] if len(sys.argv) > 1 else [
    'N_pr', 'Q_s', 's_bar', 'tau_S041', 'lam_c', 'G_n', 'gP_n', 'tau_phi', 'F_wet', 'G_lim',
    'a_e', 'eps_rho', 'rho_fl', 'U_s', 'J_x', 'gpsi_n',
    '0.5539003', '1.9582', '-7.5986', '24.7965', '-34.8477', '3.36120802', '3.352', '0.008', '2.5e-05', '25 um', '2.4e-05',
    '1e-06', '1e-05', '0.001', 'eps_chi', '0.04', '2.5e-06', '0.05', '1.5e-07', '273.15', 'c_g', 's_cap', 'n_rho', '100']
for t in terms:
    hits = [f.split('_')[0] for f in files if t in txt[f]]
    print(t, '->', ' '.join(hits))
