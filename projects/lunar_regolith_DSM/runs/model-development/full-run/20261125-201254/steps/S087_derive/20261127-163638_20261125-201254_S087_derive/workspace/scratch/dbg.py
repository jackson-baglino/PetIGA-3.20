import sys
sys.path.insert(0, 'scratch')
import numpy as np
import check as C
for l in [0.15e-6, 0.2e-6, 0.6e-6, 1e-6, 2e-6, 5e-6]:
    try:
        print(l, C.b_th(l, C.dg))
    except Exception as ex:
        print(l, 'ERR', ex)
for mm in [1.0, 4.08, 10.0, 20.0, 40.0]:
    try:
        print(mm, C.x_leak(mm) * C.xi)
    except Exception as ex:
        print(mm, 'ERR', ex)
