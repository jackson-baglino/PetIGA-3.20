import json, glob
nums = ['9.550426', '5723.265', '3.53068', '0.00728332', '0.2178', '2.178', '1.81', '273.15', '1.013', '101325', '1013.25']
for f in sorted(glob.glob('inputs/*_claims.json')):
    d = json.load(open(f))
    step = f.split('/')[-1].split('_')[0]
    print('==', step, d.get('paper_id'))
    for c in d['claims']:
        ok = c.get('quote_check', {}).get('ok')
        q = c['quote']
        hits = [n for n in nums if n in q]
        print(f"  {c['id']} ok={ok} hits={hits} quote={q[:160]!r}")
