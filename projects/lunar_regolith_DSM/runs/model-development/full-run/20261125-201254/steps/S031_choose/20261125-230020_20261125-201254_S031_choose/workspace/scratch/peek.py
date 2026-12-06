import os, json
d = json.load(open('inputs/S003_claims.json'))
for k in d:
    if k not in ('claims', 'equations', 'symbols', 'section_map'):
        print(k, json.dumps(d[k])[:600])
print(json.dumps(d['claims'][0], indent=1)[:2000])
print(json.dumps(d['equations'][0], indent=1)[:800])
for f in sorted(os.listdir('inputs')):
    if f.endswith('read_summary.json'):
        print(f, open('inputs/' + f).read())
