import os, re
for f, pats in [('S048_answer.json', [r'3\.361208']), ('S087_answer.json', [r'3\.3612', r'U_imax', r'elements_per_length|mesh rule|W\s*=\s*h', r'Min\(sqrt\(eps_chi'])]:
    t = open(os.path.join('inputs', f)).read()
    for p in pats:
        for mm in list(re.finditer(p, t))[:4]:
            s = max(0, mm.start() - 250)
            print(f, p, '>>', t[s:mm.end() + 150].replace('\n', ' '))
            print('-----')
