import numpy as np, sys
sys.path.insert(0, "scratch")
from explore import Sg, dSg, xm
from vcurve import curve

es = np.arange(0.1, 7.01, 0.1)
designs = {
    "S202 (w_f=S_g)": Sg(xm),
    "w_f=1 for S_g>0": np.where(xm > 0, 1.0, 0.0),
    "w_f=S_g+(1-S_g)*S_g": Sg(xm) + (1-Sg(xm))*Sg(xm),
    "w_f=sqrt(S_g)": np.sqrt(Sg(xm)),
}
for name, wfx in designs.items():
    for th in [20, 90, 120, 140, 150, 160]:
        v = curve(np.radians(th), es, wfx=wfx, sp=dSg(xm))
        dv = np.diff(v)
        vinf = np.sqrt(2)/6*(1+np.cos(np.radians(th)))
        print("%-22s th=%3d  min dV/de = %+.2e  max V - Vinf = %+.2e  V(0.1)=%.4f" % (
            name, th, dv.min()/0.1, v.max()-vinf, v[0]))
