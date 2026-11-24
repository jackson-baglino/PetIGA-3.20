"""Tests of write_state.py (run in venv_lunar: numpy, igakit).

    venv_lunar/bin/python -m unittest discover -s scripts/model_development/codegen/tests -p 'test_write_state.py'
"""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

CG = Path(__file__).resolve().parent.parent
ROOT = CG.parents[2]
sys.path.insert(0, str(CG))
import write_state  # noqa: E402


class TestWriteState(unittest.TestCase):
    def test_greville_uniform(self):
        g = write_state.greville(1.0, 4, 2, 1)       # knots 0 0 0 .25 .5 .75 1 1 1
        np.testing.assert_allclose(g, [0, 0.125, 0.375, 0.625, 0.875, 1.0])

    def test_vec_round_trip_and_igakit_order(self):
        rng = np.random.default_rng(0)
        a = rng.normal(size=(5, 4, 1, 3))
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "v.dat"
            write_state.write_vec(p, a)
            np.testing.assert_array_equal(write_state.read_vec(p, (5, 4, 1), 3), a)
            # igakit's reader (what postprocessing uses) sees the same layout: x fastest, dofs together
            from igakit.io import PetIGA
            from igakit.nurbs import NURBS
            nrb = NURBS([[0, 0, 0, 1 / 3, 2 / 3, 1, 1, 1], [0, 0, 0, 0.5, 1, 1, 1]])
            got = PetIGA().read_vec(p, nrb)
            np.testing.assert_array_equal(got, a[:, :, 0, :])

    def test_state_from_contract(self):
        opts = [str(ROOT / "inputs" / "solver.opts"),
                str(ROOT / "inputs" / "geometry" / "codegen" / "layers_1D_L100um_N2000.opts")]
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "s.dat"
            write_state.main(["state", "--opts", *opts, "--contract-py",
                              str(ROOT / "src" / "generated" / "gen_heat_psi_contract.py"),
                              "--linear", "T:x:-20.5:-19.5", "--par", "temp0=-20", "--out", str(out)])
            T = write_state.read_vec(out, (2002, 1, 1), 1)[:, 0, 0, 0]
            self.assertAlmostEqual(T[0], -20.5)
            self.assertAlmostEqual(T[-1], -19.5)
            self.assertTrue(np.all(np.diff(T) > 0))


if __name__ == "__main__":
    unittest.main()
