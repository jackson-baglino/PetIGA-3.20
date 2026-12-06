import json, re
m = json.load(open('inputs/S180_model.json'))
try:
    import pint
    print('pint', pint.__version__)
except Exception as e:
    print('no pint', e)
import sympy
print('sympy', sympy.__version__)
for p in m['params']:
    if 'source' not in p:
        continue
    src = p['source'].split(':')[0]
    fn = f'inputs/{src}_answer.json'
    try:
        txt = open(fn).read()
    except Exception:
        print(p['name'], 'NO FILE', fn); continue
    v = p['value']
    cands = {repr(v), str(v), f'{v:g}', f'{v:.3g}', f'{v:e}'}
    if v == int(v):
        cands.add(str(int(v)))
    # scientific forms like 1.5e-07, 1.5\\times10^{-7}
    mant, ex = f'{v:e}'.split('e')
    mant = mant.rstrip('0').rstrip('.')
    cands.add(f'{mant}\\\\times10^{{{int(ex)}}}')
    cands.add(f'{mant}e{int(ex)}')
    cands.add(f'{mant}e-0{abs(int(ex))}' if int(ex) < 0 else '')
    found = [c for c in cands if c and c in txt]
    print(p['name'], v, src, 'FOUND' if found else 'MISSING', found[:3])
