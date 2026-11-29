import os, json, sys
files = sorted(f for f in os.listdir('inputs') if f.endswith('claims.json'))
sel = sys.argv[1:] or files
for f in files:
    if not any(s in f for s in sel):
        continue
    d = json.load(open('inputs/' + f))
    out = []
    out.append('### ' + d['paper_id'])
    for q in d['questions']:
        out.append('Q ' + q['id'] + ': ' + q['text'])
    for fl in d.get('flags', []):
        out.append('FLAG: ' + fl)
    for c in d['claims']:
        ok = c.get('quote_check', {}).get('ok')
        if not ok:
            continue
        out.append(c['id'].split('-')[-1] + ' p' + str(c.get('page_pdf')) + ' | ' + c['quote'])
    open('scratch/dig_' + d['paper_id'] + '.txt', 'w').write('\n'.join(out))
    print(d['paper_id'], len(out))
