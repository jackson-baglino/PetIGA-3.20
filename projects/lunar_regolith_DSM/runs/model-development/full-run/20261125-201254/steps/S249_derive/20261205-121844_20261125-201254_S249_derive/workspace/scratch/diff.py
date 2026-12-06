import json
a = json.load(open('inputs/S202_model.json'))
b = json.load(open('inputs/S230_model.json'))
def idx(m, key):
    return {x['name']: x for x in m[key]}
for key in ['params', 'functions', 'fields']:
    A, B = idx(a, key), idx(b, key)
    for n in sorted(set(A) | set(B)):
        if n not in A:
            print(key, 'NEW in S230:', n, B[n].get('expr', B[n].get('value')))
        elif n not in B:
            print(key, 'REMOVED in S230:', n)
        else:
            for f in ['expr', 'value', 'bounds', 'grain_value']:
                if A[n].get(f) != B[n].get(f):
                    print(key, n, f, '\n  S202:', A[n].get(f), '\n  S230:', B[n].get(f))
for k in a['equations']:
    for f in ['F0', 'F1']:
        if a['equations'][k].get(f) != b['equations'][k].get(f):
            print('eq', k, f, '\n  S202:', a['equations'][k].get(f), '\n  S230:', b['equations'][k].get(f))
for k in ['to_contract', 'from_contract']:
    if a[k] != b[k]:
        print(k, a[k], b[k])
print('S202 eps_c desc:', idx(a,'params')['eps_c']['description'])
