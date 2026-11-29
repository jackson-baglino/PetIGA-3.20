import json, re
pats = [r"0\.2235", r"3\.7532", r"3\.3612|3\.361208", r"M_ra", r"C_g ?=|C_g=|1908"]
for f in ['S048','S049','S071','S078','S085']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    for st in d['steps']:
        txt = json.dumps(st)
        for p in pats:
            if re.search(p, txt):
                print(f, st['id'], st['title'], '|', st['why'][:700], '|', st['latex'][:500], '|', st['check']['printed'][:400])
                print('---')
                break
    for q in d.get('neglected', []):
        txt = json.dumps(q)
        if any(re.search(p, txt) for p in pats):
            print(f, 'neglected', txt[:600]); print('---')
