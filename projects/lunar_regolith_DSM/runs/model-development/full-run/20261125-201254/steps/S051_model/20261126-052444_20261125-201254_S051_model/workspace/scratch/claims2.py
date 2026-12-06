import json, glob
nums = ['9.550426', '5723.265', '3.53068', '0.00728332', '0.2178', '1.81', '273.15', '101.325', '1e-5', '10-5', '10^-5', '1E', '0.5539', '1/sqrt']
for f in sorted(glob.glob('inputs/S*_claims.json')):
    d = json.load(open(f))
    for c in d['claims']:
        q = c.get('quote', '')
        hits = [n for n in nums if n in q]
        if hits:
            print(f, c['id'], c['quote_check']['ok'], hits, '|', q)
