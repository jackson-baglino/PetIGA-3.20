import os, re
checks = {
    'S091_answer.json': [r'3\.36120802', r'G_g.{0,80}'],
    'S085_answer.json': [r'"W"', r'W bound', r'h_m'],
    'S087_answer.json': [r'W bounds', r'derived_in'],
    'S177_answer.json': [r'1e-4', r'0\.05'],
    'S179_answer.json': [r'5e-3', r'6\.2'],
    'S174_answer.json': [r'2\.5e-4'],
}
for f, pats in checks.items():
    txt = open(os.path.join('inputs', f), encoding='utf-8').read()
    for pat in pats:
        ms = list(re.finditer(pat, txt))
        print('==', f, pat, 'count', len(ms))
        for m in ms[:2]:
            s = max(0, m.start()-150); e = min(len(txt), m.end()+150)
            print('   ', txt[s:e].replace('\n', ' '))
for f in os.listdir('inputs'):
    if 'choice' in f: print('choice file', f)
