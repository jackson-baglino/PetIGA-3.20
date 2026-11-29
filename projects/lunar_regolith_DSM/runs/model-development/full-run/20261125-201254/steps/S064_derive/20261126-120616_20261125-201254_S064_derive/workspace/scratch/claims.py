import json
for f in ['S055', 'S060', 'S061']:
    d = json.load(open(f'inputs/{f}_claims.json'))
    print('=====', f, d.get('paper_id'))
    for q in d.get('questions', []):
        print('Q', q['id'], q['text'][:300])
    for c in d['claims']:
        print(c['id'], c['quote_check']['ok'], c['quote_check']['on_cited_page'], '|', c['text'][:400])
        if 'equation' in c:
            print('    EQ', c['equation'])
        if 'parameter' in c:
            print('    PAR', c['parameter'])
    print('FLAGS', d.get('flags'))
