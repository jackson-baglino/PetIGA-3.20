import json
for s in ['S047','S048','S049','S050','S078','S085','S087','S091','S103','S107','S120']:
    d = json.load(open(f'inputs/{s}_answer.json'))
    print('########', s, d.get('status'), 'nsteps', len(d['steps']))
    print('  ', ' '.join(y['name'] for y in d.get('symbols', [])))
