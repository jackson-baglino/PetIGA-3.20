import sys
sys.path.insert(0, 'scratch')
import numpy as np
import check
for Tend in [1000., 3000.]:
    r = check._cap_sim(20, T_end=Tend)
    ph, xc, yc = r['ph'], r['xc'], r['yc']
    print('T', Tend, 'domain x max', xc[-1], 'A_half', r['A_half'], 'theta', r['theta_fit'])
    for yv in [-6, -4, -2, -1, 0, 1, 2, 4, 6, 8]:
        j = np.argmin(abs(yc - yv)); row = ph[:, j]
        k = np.where((row[:-1] >= 0.5) & (row[1:] < 0.5))[0]
        print('  y=%5.1f  phi(x=0)=%.3f  x(phi=.5)=%s  phi at right edge=%.3f' % (yc[j], row[0], xc[k], row[-1]))
