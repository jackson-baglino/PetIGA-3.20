import json, glob, sys
ids = sys.argv[1:] if len(sys.argv) > 1 else []
for f in sorted(glob.glob('inputs/S*_read_summary.json')):
    print(f, open(f).read()[:700])
print('----')
for f in sorted(glob.glob('inputs/S*_claims.json')):
    d = json.load(open(f))
    claims = d.get('claims', d) if isinstance(d, dict) else d
    if isinstance(d, dict):
        print(f, 'keys', list(d.keys())[:10])
    for c in claims:
        if not isinstance(c, dict):
            continue
        cid = c.get('id') or c.get('claim_id')
        if any(cid and cid.startswith(p) for p in ['murphy_2005_322a-c001', 'massman_1998_f7c2-c00', 'massman_1998_f7c2-c020', 'yu_chen_thornton_2012-c033', 'yu_chen_thornton_2012-c140', 'yu_chen_thornton_2012-c104']):
            print(f, json.dumps(c)[:1500])
            print()
