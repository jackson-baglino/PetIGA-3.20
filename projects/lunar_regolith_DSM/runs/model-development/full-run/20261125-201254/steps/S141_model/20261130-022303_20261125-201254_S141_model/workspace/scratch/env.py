import sys
print(sys.version)
for m in ['sympy', 'pint', 'numpy', 'mpmath', 'jsonschema']:
    try:
        mod = __import__(m)
        print(m, getattr(mod, '__version__', '?'))
    except Exception as e:
        print(m, 'MISSING', e)
import json
txt = open('inputs/S087_answer.json').read()
for s in ['273.15', '1e-06', '1e-6', '1e-05', '1e-5', '0.5539003', '0.001', '1e-3', '30', '1.9582', '-7.5986', '24.7965', '-34.8477', '0.5', '100', '2.4e-05', '24', '1.5e-07', '0.15', '0.04', '2.5e-06', '0.05', '2.5e-05', '3.352', '0.008', '8e-3']:
    print(repr(s), s in txt)
t91 = open('inputs/S091_answer.json').read()
print('G_g 3.36120802 in S091', '3.36120802' in t91)
