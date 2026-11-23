"""Run the paper's default configuration (Sections 3.1-3.2) and write results.

Mastrapa crystalline 100 K; Deep Impact (EPOXI) highlands; P = 70 %;
regolith 70 um, 2900 kg/m3; ice 920 kg/m3; i = 30 deg, e = 0 deg; isotropic;
Sun-illuminated; ice 10, 100, 1000 um; areal and intimate; 0-100 wt% by 1 %.

Usage: <python> run_default.py [output_dir]
"""
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from hapke import model  # noqa: E402

COLS = ["NIR_slope", "BD15", "IBD15", "BD2", "IBD2"]


def main(out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for mixture in ("intimate", "areal"):
        for D in (10, 100, 1000):
            cfg = model.Config(mixture=mixture, D_ice_um=float(D))
            res = model.run(cfg)
            fr = res["fractions_pct"]
            header = "Lambda_um " + " ".join(f"mass_{int(x)}pct" for x in fr)
            np.savetxt(out_dir / f"ModelSpectra_{mixture}_{D}um_mass.txt",
                       np.column_stack([res["wavelength_um"], res["spectra"]]),
                       fmt="%.8g", header=header, comments="")
            for x, m in zip(fr, res["metrics"]):
                rows.append((mixture, "mass", D, int(x), *[m[c] for c in COLS]))
    with open(out_dir / "ModelMetrics_mass.txt", "w") as fh:
        fh.write("mixture_type abundance_type ice_grain_size_um ice_fraction_pct "
                 + " ".join(COLS) + "\n")
        for r in rows:
            fh.write(f"{r[0]} {r[1]} {r[2]} {r[3]} "
                     + " ".join(f"{v:.8g}" for v in r[4:]) + "\n")
    cfg = asdict(model.Config())
    cfg.pop("fractions_pct")
    with open(out_dir / "run_config.txt", "w") as fh:
        fh.write("# default configuration used (mixture and D_ice_um looped)\n")
        for kk, v in cfg.items():
            fh.write(f"{kk} = {v}\n")
        fh.write(f"n_wavelengths = {len(res['wavelength_um'])}\n")
        fh.write(f"wavelength_first_last_um = {res['wavelength_um'][0]} "
                 f"{res['wavelength_um'][-1]}\n")
    print(f"wrote {out_dir}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE / "results" / "ours_default")
