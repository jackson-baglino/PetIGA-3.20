import json, re
steps = ['S047','S048','S049','S050','S078','S085','S087','S091','S103','S107','S120']
txt = {s: open(f'inputs/{s}_answer.json', encoding='utf-8').read() for s in steps}
m = json.load(open('inputs/S107_model.json'))

def forms(v):
    out = set()
    out.add(repr(v))
    for fmt in ['%g', '%.1e', '%.2e', '%.3e', '%.4e', '%.5e', '%.6e', '%.7e', '%.8e', '%.4g', '%.5g', '%.6g', '%.7g', '%.8g', '%.9g', '%.3g', '%.2g']:
        s = fmt % v
        out.add(s)
        out.add(s.replace('e-0', 'e-').replace('e+0', 'e').replace('e+', 'e'))
    if v == int(v):
        out.add(str(int(v)))
    return [f for f in out if len(f) > 0]

for p in m['params']:
    if 'value' not in p or 'source' not in p:
        continue
    v = p['value']
    fs = forms(v)
    hits = {}
    for s in steps:
        found = [f for f in fs if re.search(r'(?<![0-9.])' + re.escape(f) + r'(?![0-9])', txt[s])]
        if found:
            hits[s] = sorted(set(found))
    print(p['name'], v, 'src', p['source'], '->', hits)
