import numpy as np, sys
sys.path.insert(0, "scratch")
from explore import Sg, dSg, xm
from vcurve import curve

es = np.arange(0.1, 7.01, 0.1)
for b in [1.0, 0.5, 0.25, 0.1]:
    wfx = Sg(xm/b); sp = dSg(xm/b)/b
    for th in [140, 150, 160]:
        v = curve(np.radians(th), es, wfx=wfx, sp=sp)
        vinf = np.sqrt(2)/6*(1+np.cos(np.radians(th)))
        print("band factor %.2f theta %d: max V = %.5f at e=%.1f, V(7)=%.5f, Vinf=%.5f, barrier above Vinf = %.5f" % (
            b, th, v.max(), es[np.argmax(v)], v[-1], vinf, v.max()-vinf))
