import importlib
for m in ['numpy', 'scipy', 'sympy', 'pint', 'jax', 'autograd']:
    try:
        mod = importlib.import_module(m)
        print(m, getattr(mod, '__version__', '?'))
    except Exception as e:
        print(m, 'missing', e)
import json
p = json.load(open('inputs/parameters.json'))
print(json.dumps(p, indent=0)[:3000])
