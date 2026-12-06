import json, sys
for fn in ['S008','S011','S028','S035','S003']:
    d = json.load(open(f'inputs/{fn}_claims.json'))
    print('=====', fn, type(d), (list(d.keys()) if isinstance(d, dict) else len(d)))
    s = json.load(open(f'inputs/{fn}_read_summary.json'))
    print(json.dumps(s)[:600])
d = json.load(open('inputs/S011_claims.json'))
print(json.dumps(d, indent=1)[:3000])
