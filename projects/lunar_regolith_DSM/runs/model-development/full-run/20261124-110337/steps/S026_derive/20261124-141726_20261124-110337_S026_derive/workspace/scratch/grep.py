import os, re
pat = re.compile(r'(schema|radian|\b180\b|3\.14159|\bpi\b|cos_theta|"functions"|S025|model_format)', re.I)
for root, dirs, files in os.walk('inputs'):
    for f in files:
        p = os.path.join(root, f)
        if f in ('parameters.json', 'S015_answer.json', 'S022_answer.json'):
            continue
        txt = open(p).read()
        for m in pat.finditer(txt):
            s = max(0, m.start()-120); e = min(len(txt), m.end()+120)
            print(f, '::', m.group(0), '::', txt[s:e].replace('\n',' '))
            print('---')
