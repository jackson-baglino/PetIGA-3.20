#!/usr/bin/env python3
"""Convert a diagnostic run (PETSc-binary sol_*.dat, dof 4, 2D, p=2 C=1) to ParaView files.
Writes XML .vtr (RectilinearGrid at the Greville points of the control values) and a .pvd time series.
Fields: phi_i, T, rho_v, phi_s, phi_a = 1 - phi_i - phi_s, phi_sum = phi_i + phi_s (values are the control-point values).

  python to_vtk.py RUN_DIR OUT_DIR --outp 3 [--every 2] [--tmax 6000]
Open OUT_DIR/series.pvd in ParaView (the phase field is a scalar on a 2D grid; 'phi_a' is negative where the model over-fills).
"""
import argparse, glob, re, struct, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent)); import film

def banner(log):
    t = open(log).read()
    nx, ny = (int(v) for v in re.search(r"Nx = (\d+),\s+Ny = (\d+)", t).groups())
    lx, ly = (float(v) for v in re.search(r"Lx = ([0-9.e+-]+) m,\s+Ly = ([0-9.e+-]+) m", t).groups())
    return nx, ny, lx, ly

def coords(n, L):
    """Greville abscissae of the open quadratic B-spline basis with n uniform elements: 0, h/2, 3h/2, ..., L - h/2, L (n + 2 points)."""
    h = L / n
    return np.array([0.0] + [(i - 0.5) * h for i in range(1, n + 1)] + [L])

def times(log, outp):
    t = {0: 0.0}
    for l in open(log):
        m = re.match(r"^\s+(\d+)\s+\|\s+([0-9.]+e[+-]\d+)\s+\|", l)
        if m: t[int(m.group(1))] = float(m.group(2))
    return lambda i: t.get(i * outp, float("nan"))

def _b64(arr):
    import base64
    raw = np.asarray(arr, dtype="<f4").tobytes()
    return base64.b64encode(struct.pack("<I", len(raw)) + raw).decode()

def write_vtk(path, x, y, fields):
    """XML RectilinearGrid (.vtr), inline base64 binary, little endian, 2D (z extent 0)."""
    nx, ny = len(x), len(y)
    arrs = "".join(f'<DataArray type="Float32" Name="{n}" format="binary">{_b64(a)}</DataArray>\n' for n, a in fields.items())
    xml = (f'<?xml version="1.0"?>\n<VTKFile type="RectilinearGrid" version="1.0" byte_order="LittleEndian" header_type="UInt32">\n'
           f'<RectilinearGrid WholeExtent="0 {nx-1} 0 {ny-1} 0 0">\n<Piece Extent="0 {nx-1} 0 {ny-1} 0 0">\n<PointData Scalars="phi_i">\n{arrs}</PointData>\n'
           f'<Coordinates>\n<DataArray type="Float32" Name="x" format="binary">{_b64(x)}</DataArray>\n'
           f'<DataArray type="Float32" Name="y" format="binary">{_b64(y)}</DataArray>\n'
           f'<DataArray type="Float32" Name="z" format="binary">{_b64(np.array([0.0]))}</DataArray>\n</Coordinates>\n'
           f'</Piece>\n</RectilinearGrid>\n</VTKFile>\n')
    Path(path).write_text(xml)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run"); ap.add_argument("out"); ap.add_argument("--outp", type=int, required=True)
    ap.add_argument("--every", type=int, default=1); ap.add_argument("--tmax", type=float, default=1e30)
    a = ap.parse_args()
    run, out = Path(a.run), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    nx, ny, lx, ly = banner(run / "log.txt"); x, y = coords(nx, lx), coords(ny, ly); tm = times(run / "log.txt", a.outp)
    files = sorted(glob.glob(str(run / "sol_*.dat"))); entries = []
    for i, fpath in enumerate(files):
        if i % a.every or tm(i) > a.tmax: continue
        v = film.load(fpath).reshape(ny + 2, nx + 2, 4)
        pi, T, rho, ps = (v[..., k].ravel() for k in range(4))
        name = f"field_{i:05d}.vtr"
        write_vtk(out / name, x, y, {"phi_i": pi, "T": T, "rho_v": rho, "phi_s": ps, "phi_a": 1 - pi - ps, "phi_sum": pi + ps})
        entries.append((tm(i), name))
    (out / "series.pvd").write_text('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n<Collection>\n' +
        "".join(f'<DataSet timestep="{t:.6g}" group="" part="0" file="{n}"/>\n' for t, n in entries) + "</Collection>\n</VTKFile>\n")
    print(f"{len(entries)} snapshots -> {out}/series.pvd  (grid {nx + 2} x {ny + 2}, {lx*1e6:.1f} x {ly*1e6:.1f} um)")

if __name__ == "__main__":
    main()
