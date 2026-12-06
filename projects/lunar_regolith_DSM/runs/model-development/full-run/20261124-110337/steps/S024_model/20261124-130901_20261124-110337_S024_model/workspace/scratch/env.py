import sympy, pint
print(sympy.__version__, pint.__version__)
u = pint.UnitRegistry()
Q = u.Quantity
for a, b in [((-20, 'degC'), (273.15, 'K')), ((-20, 'delta_degC'), (273.15, 'K'))]:
    try:
        print(a, b, (Q(*a) + Q(*b)))
    except Exception as e:
        print(a, b, 'ERR', type(e).__name__, e)
try:
    print((Q(1, 'J/(m^3*K)') * Q(1, 'degC/s')).to('J/(m^3*s)'))
except Exception as e:
    print('mul ERR', type(e).__name__, e)
