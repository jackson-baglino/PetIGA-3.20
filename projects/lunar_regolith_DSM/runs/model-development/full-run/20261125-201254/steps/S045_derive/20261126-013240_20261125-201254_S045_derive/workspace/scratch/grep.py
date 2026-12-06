import json, sys
for s in ['S017', 'S018', 'S030', 'S036']:
    d = json.load(open(f'inputs/{s}_claims.json'))
    print('=====', s, d['paper_id'])
    kws = ['contact angle', 'wetting', 'young', 'cos', 'theta', 'gas layer', 'wall energy', 'wall free energy', 'surface energ']
    for c in d['claims']:
        txt = (c.get('text', '') + ' ' + c.get('quote', '')).lower()
        if any(k in txt for k in kws):
            ok = c['quote_check']['ok']
            print('--', c['id'], 'OK' if ok else 'FAILED', 'p', c.get('page_pdf'))
            print('   CLAIM:', c.get('text', '')[:500])
            print('   QUOTE:', c.get('quote', '')[:300])
