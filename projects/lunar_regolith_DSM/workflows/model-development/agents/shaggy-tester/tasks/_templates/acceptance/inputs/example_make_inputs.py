#!/usr/bin/env python3
"""Write the psi files and the one initial state the layered-composite tests use (studies/codegen/tests/data/).

    venv_lunar/bin/python studies/codegen/tests/make_inputs.py [--check]

Pore layer [25, 75] um (psi = 1) between grain (psi = 0), tanh edges of width w = 1.0 and 0.5 um:
  series_w*.dat    1D bar (inputs/geometry/codegen/layers_1D_L100um_N2000.opts), layer across x
  parallel_w*.dat  2D strip (inputs/geometry/codegen/layers_2D_L10x100um_N4x2000.opts), layer across y
  state_series_linear.dat  heat_psi state with T linear from -20.5 to -19.5 C along x (from_contract), used
                           as -initial_cond by one run to exercise the restart path.
--check rewrites into a temporary folder and exits 1 if any file differs from the committed one.
"""
import argparse
import filecmp
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "model_development" / "codegen"))
import write_state  # noqa: E402

SOLVER = ROOT / "inputs" / "solver.opts"
G1 = ROOT / "inputs" / "geometry" / "codegen" / "layers_1D_L100um_N2000.opts"
G2 = ROOT / "inputs" / "geometry" / "codegen" / "layers_2D_L10x100um_N4x2000.opts"
WIDTHS = {"w1.0": 1.0e-6, "w0.5": 0.5e-6}


def make(out):
    out.mkdir(parents=True, exist_ok=True)
    for tag, w in WIDTHS.items():
        write_state.main(["aux", "--opts", str(SOLVER), str(G1), "--layer", f"x:25e-6:75e-6:{w}",
                          "--out", str(out / f"series_{tag}.dat")])
        write_state.main(["aux", "--opts", str(SOLVER), str(G2), "--layer", f"y:25e-6:75e-6:{w}",
                          "--out", str(out / f"parallel_{tag}.dat")])
    write_state.main(["state", "--opts", str(SOLVER), str(G1),
                      "--contract-py", str(ROOT / "src" / "generated" / "gen_heat_psi_contract.py"),
                      "--aux", str(out / "series_w1.0.dat"), "--linear", "T:x:-20.5:-19.5", "--par", "temp0=-20",
                      "--out", str(out / "state_series_linear.dat")])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    if not a.check:
        make(HERE / "data")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        make(Path(tmp))
        bad = [p.name for p in sorted(Path(tmp).iterdir()) if not filecmp.cmp(p, HERE / "data" / p.name, shallow=False)]
    print("identical" if not bad else f"differs: {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
