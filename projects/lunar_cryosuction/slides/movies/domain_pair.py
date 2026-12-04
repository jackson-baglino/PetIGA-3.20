"""domain_pair -- two runs side by side in one frame: one clock, one sigma scale, one ice key.

For a comparison the audience must watch at once (the isothermal grains next to the same grains in a
gradient). One movie keeps the two in step, which two movies on a slide do not, and its frame is built
at its placed size, so the fonts pass the same check as every other movie.

Registry entry: "kind": "domain_pair", "run": the left run (for the build record), and "panels": a list of
two specs as for 'domain' ({"run", "walls", "names"}). The frame times come from the left run; each panel
shows its nearest earlier snapshot, and the two runs must end within 1 % of each other.
"clock": "per_panel" instead plays each run over its own time span in the same number of frames, with
its own time stamp in its header (runs that end at different times, e.g. two gradients).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import domain
import slidelib as sl

REGISTRY = Path(__file__).resolve().parents[1] / "media_registry.json"


def _panels(spec):
    runs = json.loads(REGISTRY.read_text())["runs"]
    if len(spec.get("panels", [])) != 2:
        raise SystemExit("domain_pair: 'panels' must list two runs")
    return [(p, runs[p["run"]]["local"]) for p in spec["panels"]]


def prepare(spec, run):
    preps = [domain.prepare(p, r) for p, r in _panels(spec)]
    if spec.get("clock") == "per_panel":
        n = min(len(p[1]) for p in preps)
        out = []
        for snaps, _, _, rho_air in preps:
            tf, idx = sl.frame_plan(snaps, n / sl.VIDEO["fps"])
            out.append((snaps, tf, idx, rho_air))
        return out
    tf = preps[0][1]
    out = [preps[0]]
    for snaps, _, _, rho_air in preps[1:]:
        t = np.array([s[0] for s in snaps])
        if abs(t[-1] - tf[-1]) > 0.01 * tf[-1]:
            raise SystemExit(f"domain_pair: the runs end at {tf[-1] / sl.DAY:.2f} and {t[-1] / sl.DAY:.2f} days")
        idx = np.clip(np.searchsorted(t, tf * (1 + 1e-12) + 1e-9, side="right") - 1, 0, len(t) - 1)
        idx[-1] = len(t) - 1
        out.append((snaps, tf, idx, rho_air))
    return out


def sigma_samples(prep):
    return sl.sigma_samples([(p[0], p[2]) for p in prep], [p[3] for p in prep])


class Movie:
    def __init__(self, spec, run, prep, sigma):
        fig = sl.new_frame("pair")
        Wf, _ = fig.get_size_inches()
        self.fig = fig
        own = spec.get("clock") == "per_panel"
        self.panels = [domain.Movie(p, r, pr, sigma, fig=fig, region=(i * Wf / 2, Wf / 2), keys=(i == 0),
                                    compact=True, own_clock=own)
                       for i, ((p, r), pr) in enumerate(zip(_panels(spec), prep))]
        self.idx = [pr[2] for pr in prep]
        self.tfs = [pr[1] for pr in prep]
        self.tf = prep[0][1]
        conds = [m.cond for m in self.panels]
        self.cond = max(conds, key=lambda c: c["G"])
        self.flux_note = "panels     " + "; ".join(
            f"{p['run']}: T_0 {c['T0']:.4f} C, G {c['G']:g} K/m" for p, c in zip(spec["panels"], conds))

    def frames(self):
        """[(t_frame, frame number)]."""
        return [(float(t), i) for i, t in enumerate(self.tf)]

    def draw(self, t, i):
        for m, idx, tf in zip(self.panels, self.idx, self.tfs):
            m.draw(float(tf[i]), int(idx[i]))
