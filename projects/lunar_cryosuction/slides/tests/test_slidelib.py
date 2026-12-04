"""Tests for slides/slidelib.py, on synthetic data where the answer is known, plus the boundary reading
on the two droplet-pair runs when they are on this machine.

    venv_cryosuction/bin/python -m unittest discover -s slides/tests -t .
"""
from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import slidelib as sl  # noqa: E402

RUNS = ("/Users/jacksonbaglino/SimulationResults/HPC_results/lunar_ice_harvesting/batch_2026-11-30__11.50.32_type2v2/"
        "t2v2_box750x300um_pairBW_R150-50_th60_eps1.48um__t2v2_T-20_")


class Renderer(unittest.TestCase):
    def test_linear_field_exact(self):
        """Barycentric weights reproduce a linear field exactly at every pixel inside the mesh."""
        x, y = np.linspace(0, 750, 61), np.linspace(0, 300, 25)
        X, Y = np.meshgrid(x, y)
        pm = sl.PixelMap(X, Y, (0, 750, 0, 300), 300, 120)
        img = pm(2.0 * X - 3.0 * Y + 1.0)
        PX, PY = np.meshgrid(pm.px, pm.py)
        self.assertGreater(pm.mask.mean(), 0.99)
        err = np.nanmax(np.abs(img - (2.0 * PX - 3.0 * PY + 1.0))[pm.mask])
        self.assertLess(err, 1e-3)

    def test_outside_mesh_is_regolith(self):
        x, y = np.linspace(0, 100, 21), np.linspace(0, 50, 11)
        X, Y = np.meshgrid(x, y)
        pm = sl.PixelMap(X, Y, (0, 100, -10, 50), 100, 60)       # 10 um band below the mesh
        rgb = sl.compose(np.zeros(pm.shape), np.zeros(pm.shape), *sl.sigma_scale(1e-5), pm.mask)
        self.assertTrue(np.allclose(rgb[0, 0], sl.to_rgb(sl.COLOR["regolith"])))


class Colors(unittest.TestCase):
    def test_sigma_zero_is_white(self):
        norm, e = sl.sigma_scale(3.6e-5)
        rgb = sl.compose(np.zeros((2, 2)), np.zeros((2, 2)), norm, e, np.ones((2, 2), bool))
        self.assertTrue(np.all(rgb > 0.9), rgb[0, 0])

    def test_swatch_matches_ice(self):
        norm, e = sl.sigma_scale(1e-5)
        rgb = sl.compose(np.ones((2, 2)), np.zeros((2, 2)), norm, e, np.ones((2, 2), bool))
        self.assertTrue(np.allclose(rgb[0, 0], sl.ice_rgb(), atol=2e-3))


class Flux(unittest.TestCase):
    def test_time_weighted_not_sample_weighted(self):
        """Many short steps at a high flux, then long steps at a low one: the mean is the time average."""
        t = np.r_[np.linspace(0, 100, 1001), np.linspace(200, 86400, 50)]
        J = np.where(t <= 100, 10.0, 1.0)
        Jm, cJ = sl.running_mean_time(t, J, 86400.0)
        exact = (10.0 * 100 + 0.5 * (10.0 + 1.0) * 100 + 1.0 * (86400 - 200)) / 86400   # trapezoids
        self.assertAlmostEqual(cJ[-1] / 86400, exact, places=9)
        # first sample: window clipped to [0, 43200]; 1000 + 550 kg/m from the first 200 s, then J = 1
        first = (10.0 * 100 + 0.5 * 11.0 * 100 + 1.0 * (43200 - 200)) / 43200
        self.assertAlmostEqual(Jm[0], first, places=9)
        self.assertLess(Jm[0], 1.1)                       # a sample mean over the same window is about 8.6
        self.assertAlmostEqual(Jm[-1], 1.0, places=9)     # last half day: J = 1 throughout

    def test_constant(self):
        t = np.sort(np.r_[0, np.random.default_rng(1).uniform(0, 1e6, 300), 1e6])
        Jm, _ = sl.running_mean_time(t, np.full(t.size, 2.5), 86400.0)
        self.assertTrue(np.allclose(Jm, 2.5))


class Frames(unittest.TestCase):
    def test_even_in_time(self):
        t = np.r_[np.linspace(1, 10, 50), np.linspace(11, 1000, 10)]      # dense, then sparse
        snaps = [(ti, f"s{i}") for i, ti in enumerate(t)]
        tf, idx = sl.frame_plan(snaps, max_seconds=1.0)
        self.assertEqual(len(tf), min(30, len(snaps)))
        self.assertTrue(np.allclose(np.diff(tf), np.diff(tf)[0]))
        self.assertEqual(idx[-1], len(snaps) - 1)
        self.assertTrue(np.all(t[idx] <= tf + 1e-6))                     # nearest EARLIER snapshot

    def test_at_most_one_frame_per_snapshot(self):
        snaps = [(float(i), str(i)) for i in range(1, 11)]
        tf, _ = sl.frame_plan(snaps, max_seconds=8.0)
        self.assertEqual(len(tf), 10)

    def test_stamp_one_format(self):
        self.assertEqual(sl.stamp(0.4 * sl.DAY), "t = 0.4 days")
        self.assertEqual(sl.stamp(150.01 * sl.DAY), "t = 150.0 days")


@unittest.skipUnless(os.path.isdir(RUNS + "iso_closed_theta60_150d_ac1e-2"), "droplet-pair runs not here")
class Conditions(unittest.TestCase):
    def test_isothermal(self):
        c = sl.conditions(RUNS + "iso_closed_theta60_150d_ac1e-2", 7.5e-4, ["bottom"])
        self.assertEqual(c["G"], 0.0)
        self.assertIn("isothermal", c["header"])
        self.assertTrue(c["sealed_all"])
        self.assertEqual(c["wall_theta"], {"bottom": 60.0})

    def test_gradient(self):
        c = sl.conditions(RUNS + "G0.8warmtop_closed_theta60_150d_ac1e-2", 7.5e-4, ["bottom"])
        self.assertEqual((c["warm"], c["cold"]), ("left", "right"))
        self.assertAlmostEqual(c["G"], 0.8)
        self.assertAlmostEqual(c["T0"], -20.0, places=4)
        self.assertIn("top", c["insulated"])


if __name__ == "__main__":
    unittest.main()
