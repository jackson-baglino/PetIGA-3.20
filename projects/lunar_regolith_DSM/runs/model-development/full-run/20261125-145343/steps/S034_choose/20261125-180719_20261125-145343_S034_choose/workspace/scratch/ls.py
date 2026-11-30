import os, json
out = open('scratch/claims.txt', 'w')
n = 0
for f in sorted(os.listdir('inputs')):
    if not f.endswith('claims.json'):
        continue
    d = json.load(open(os.path.join('inputs', f)))
    out.write('#### %s %s\n' % (f, d['paper_id']))
    for c in d['claims']:
        if not c.get('quote_check', {}).get('ok'):
            continue
        n += 1
        out.write('[%s] %s\n   Q: %s\n' % (c['id'], c['text'], c['quote']))
print(n)
