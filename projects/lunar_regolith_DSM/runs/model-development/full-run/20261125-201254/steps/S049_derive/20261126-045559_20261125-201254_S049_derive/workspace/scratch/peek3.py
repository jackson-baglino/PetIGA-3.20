import json, re
for f in ['S031_answer', 'S031_choice', 'S038_answer', 'S039_answer', 'S041_answer', 'S042_answer', 'S043_answer', 'S046_answer', 'S047_answer', 'S048_answer']:
    s = open(f'inputs/{f}.json').read()
    for m in re.finditer(r'S045', s):
        print(f, '...', s[max(0, m.start()-300):m.start()+700].replace('\\n', ' '))
        print()
try:
    import scipy, pint, numpy, sympy
    print('scipy', scipy.__version__, 'pint', pint.__version__, 'numpy', numpy.__version__, 'sympy', sympy.__version__)
except Exception as e:
    print('import error', e)
