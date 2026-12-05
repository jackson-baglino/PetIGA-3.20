import json
for f in ['S087', 'S091', 'S174', 'S177', 'S179', 'S200']:
    d = json.load(open(f'inputs/{f}_answer.json'))
    print('=====', f, d.get('status'), 'result_expr:', str(d.get('result_expr'))[:300])
    for s in d['steps']:
        print(f"  {s['id']}: {s['title']} || {s['latex'][:400]}")
