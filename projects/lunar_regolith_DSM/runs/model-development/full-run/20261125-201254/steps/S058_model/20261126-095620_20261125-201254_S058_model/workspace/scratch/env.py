import importlib
for m in ['sympy', 'pint', 'jsonschema', 'numpy', 'scipy']:
    try:
        mod = importlib.import_module(m)
        print(m, getattr(mod, '__version__', '?'))
    except Exception as e:
        print(m, 'MISSING', e)
