import json
for path in ['inputs/S060_claims.json', 'inputs/S061_claims.json']:
    d = json.load(open(path))
    print('=====', path, list(d.keys()))
    for c in d.get('claims', []):
        cid = c.get('id') or c.get('claim_id')
        if cid and (cid.endswith('c001') or cid.endswith('c007')):
            print(json.dumps(c, indent=1))
        else:
            print('other:', cid, str(c.get('quote', ''))[:150])
