import json, re, glob, os
m = json.load(open('inputs/S142_model.json'))
files = sorted(glob.glob('inputs/S*_answer.json'))
texts = {os.path.basename(f).split('_')[0]: open(f).read() for f in files}

def forms(v):
    s = set()
    s.add(repr(v)); s.add(str(v)); s.add('%g' % v)
    if v == int(v):
        s.add(str(int(v)))
    s.add(('%.6g' % v)); s.add(('%.4g' % v)); s.add(('%e' % v))
    for k in range(1, 8):
        s.add(('%.*e' % (k, v)).replace('e-0', 'e-').replace('e+0', 'e+'))
        s.add(('%.*e' % (k, v)))
    return s

for p in m['params']:
    if 'source' not in p:
        continue
    v = p['value']
    hits = {}
    for sid, t in texts.items():
        found = [f for f in forms(v) if re.search(r'(?<![0-9.])' + re.escape(f) + r'(?![0-9])', t)]
        if found:
            hits[sid] = sorted(found)
    print(p['name'], v, p['source'], {k: hits[k] for k in hits})
for name in ['N_pr', 'Q_s']:
    print(name, [sid for sid, t in texts.items() if name in t])
