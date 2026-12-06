"""Plant a bubble in the ice shell and a gas film at the core in copies of a passing single-core run (RP_CORE_90),
to show check_spring.py catches both.  venv_workflows/bin/python studies/spring_rerun/plant_check_cases.py RUN OUTDIR"""
import glob
import os
import shutil
import sys
import numpy as np
sys.path.insert(0, "studies/run3_tests"); sys.path.insert(0, "studies/spring_rerun")
from common3 import C
import check_spring as CS
src, dst = sys.argv[1], sys.argv[2]
for kind in ("bubble", "film"):
    d = os.path.join(dst, kind); shutil.rmtree(d, ignore_errors=True); shutil.copytree(src, d)
    mesh = C.Mesh(C.run_opts(d)); mod = CS.contract_module(d); par = CS.run_params(d, mod)
    aux = np.squeeze(C.read_nodes(os.path.join(d, "aux.dat"), mesh.shape, 1))
    f = sorted(glob.glob(os.path.join(d, "sol_*.dat")))[-1]
    u = C.read_nodes(f, mesh.shape, 4); X, Y = np.squeeze(mesh.X), np.squeeze(mesh.Y)
    xc, yc = 10.5e-6, 10.5e-6
    r = np.hypot(X - xc, Y - yc)
    if kind == "bubble":
        hole = np.hypot(X - xc - 4.7e-6, Y - yc) < 0.8e-6          # inside the shell (core 3, ice 6.25 um)
    else:
        hole = (r > 3.0e-6) & (r < 3.0e-6 + 0.25e-6)               # a 0.25 um film around the core
    u[hole, 0] = 0.0; u[hole, 1] = 0.0
    C_ = mod.to_contract({n: u[..., k] for k, n in enumerate(mod.FIELDS)}, {"pore_mask": aux}, par)
    arr = np.stack([C_[k] for k in ("ice_fraction", "gas_fraction", "T", "rho_v")], axis=-1)
    for path, a in ((f, u), (f.replace("sol_", "contract_"), arr)):
        data = np.moveaxis(a.reshape(mesh.shape + (a.shape[-1],)), -1, 0).reshape(-1, order="F")
        with open(path, "wb") as fh:
            np.array([1211214, data.size], dtype=">i4").tofile(fh); data.astype(">f8").tofile(fh)
    print(kind, "planted at", int(hole.sum()), "nodes in", os.path.basename(f))
