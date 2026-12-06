import json, re
pats = [r"c_ang", r"ell_thin", r"ell_leak", r"psi_s.*Derivative\(psi_s[^)]*t\)", r"J_k", r"G_g", r"m_ra"]
for f in ['S048','S049','S071','S078','S085']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    def walk(o, path):
        if isinstance(o, dict):
            for k, v in o.items(): walk(v, path + '.' + k)
        elif isinstance(o, list):
            for i, v in enumerate(o): walk(v, path + f'[{i}]')
        elif isinstance(o, str):
            for p in pats:
                if re.search(p, o):
                    if path.endswith('result_expr'):
                        # print only matching pieces
                        for m in re.finditer(p, o):
                            s = max(0, m.start()-200); print(f, path, '...', o[s:m.end()+300].replace('\n',' '))
                    else:
                        print(f, path, ':', o[:900].replace('\n', ' '))
                    print('---')
                    break
    walk(d, '')
