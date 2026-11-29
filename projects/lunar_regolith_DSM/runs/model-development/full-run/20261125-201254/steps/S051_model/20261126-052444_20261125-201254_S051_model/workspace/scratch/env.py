import json, glob
for m in ['jsonschema', 'pint', 'sympy', 'numpy', 'scipy']:
    try:
        mod = __import__(m)
        print(m, getattr(mod, '__version__', '?'))
    except Exception as e:
        print(m, 'MISSING', e)
want = ['murphy_2005_322a-c001', 'massman_1998_f7c2-c001', 'massman_1998_f7c2-c003', 'massman_1998_f7c2-c004',
        'massman_1998_f7c2-c006', 'massman_1998_f7c2-c020', 'yu_chen_thornton_2012-c140', 'yu_chen_thornton_2012-c033',
        'yu_chen_thornton_2012-c104', 'yu_chen_thornton_2012-c063', 'yu_chen_thornton_2012-c139', 'yu_chen_thornton_2012-c119',
        'yu_chen_thornton_2012-c120', 'yu_chen_thornton_2012-c121', 'yang_2023_b568-c046', 'yu_chen_thornton_2012-c118',
        'yu_chen_thornton_2012-c071', 'yu_chen_thornton_2012-c122', 'yu_chen_thornton_2012-c126', 'yu_chen_thornton_2012-c034',
        'yu_chen_thornton_2012-c062', 'echebarria_2004_5e35-c001', 'echebarria_2004_5e35-c089', 'echebarria_2004_5e35-c095',
        'echebarria_2004_5e35-c152', 'echebarria_2004_5e35-c156', 'karma_2001_01ba-c001', 'plapp_2011-c022', 'plapp_2011-c039']
found = {}
for f in sorted(glob.glob('inputs/S*_claims.json')):
    d = json.load(open(f))
    step = f.split('/')[-1].split('_')[0]
    for c in d['claims']:
        if c['id'] in want:
            found[c['id']] = (step, c['quote_check']['ok'], c['quote_check'].get('on_cited_page'))
for w in want:
    print(w, found.get(w, 'NOT FOUND'))
