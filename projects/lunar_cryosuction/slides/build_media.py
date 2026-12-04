#!/usr/bin/env python3
"""build_media.py -- make slide movies from media_registry.json under slide_rules.toml.

    venv_cryosuction/bin/python slides/build_media.py <movie> [<movie> ...] [--out DIR] [--lowres]
    venv_cryosuction/bin/python slides/build_media.py --all [--out DIR]
    venv_cryosuction/bin/python slides/build_media.py <movie> --check-only

For each movie: the frames it shows (opening frame at t >= 1 s, frames evenly in time), one sigma limit
shared by every movie of its registry group, the hard checks (slides/check.py) on the first, middle and
last frame, then the encode. A movie that fails a check is not encoded.

Output (default: the registry's output_dir/<today>/, so the movies already in the deck are never
overwritten): <name>.mp4, <name>_poster.png (first frame as PowerPoint decodes it), <name>_lastframe.png,
<name>_build.txt (commit, rules hash, run, frames, sigma limit, T_0, G), and checks/<name>_{first,middle,
last}.png. --lowres also writes <run>/movies/slide_movie_lowres.mp4 at the rules' low-res width.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "movies"))
import numpy as np  # noqa: E402

import slidelib as sl  # noqa: E402


def load_registry():
    with open(HERE / "media_registry.json") as fh:
        return json.load(fh)


def run_dir(reg, spec):
    return reg["runs"][spec["run"]]["local"]


def commit():
    r = subprocess.run(["git", "-C", str(HERE), "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
    dirty = subprocess.run(["git", "-C", str(HERE), "status", "--porcelain", "--", "."], capture_output=True,
                           text=True).stdout.strip()
    return r.stdout.strip() + (" (slides/ has uncommitted changes)" if dirty else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("movies", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--lowres", action="store_true")
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()

    reg = load_registry()
    names = list(reg["movies"]) if a.all else a.movies
    unknown = [n for n in names if n not in reg["movies"]]
    if not names or unknown:
        sys.exit(f"build_media: give movies from the registry ({', '.join(reg['movies'])}); unknown: {unknown}")
    out = Path(a.out) if a.out else Path(reg["output_dir"]) / datetime.date.today().isoformat()
    (out / "checks").mkdir(parents=True, exist_ok=True)
    sl.apply()
    rules_hash = hashlib.sha256(sl.RULES_PATH.read_bytes()).hexdigest()[:12]

    # every movie of a requested movie's group is prepared, so a group shares one limit however it is built
    need = set(names)
    for n in names:
        g = reg["movies"][n].get("group")
        need |= {m for m, s in reg["movies"].items() if g and s.get("group") == g}
    mods, preps = {}, {}
    for n in sorted(need):
        spec = reg["movies"][n]
        try:
            mods[n] = importlib.import_module(spec["kind"])
        except ModuleNotFoundError:
            sys.exit(f"build_media: movie kind '{spec['kind']}' ({n}) has no module in slides/movies/ yet")
        preps[n] = mods[n].prepare(spec, run_dir(reg, spec))
    sigma = {}
    for n in names:
        g = reg["movies"][n].get("group")
        members = sorted(m for m in need if g and reg["movies"][m].get("group") == g) or [n]
        key = g or n
        if key not in sigma:
            if all(hasattr(mods[m], "sigma_samples") for m in members):
                lim, clipped = sl.limit_from_samples(np.concatenate([mods[m].sigma_samples(preps[m])
                                                                     for m in members]))
            else:
                lim, clipped = sl.sigma_limit([(preps[m][0], preps[m][2]) for m in members],
                                              [preps[m][3] for m in members])
            norm, e = sl.sigma_scale(lim)
            sigma[key] = (norm, e, clipped, lim, members)
            print(f"sigma limit +-{lim:.4g} for {', '.join(members)} ({100 * clipped:.2f} % of air samples beyond)")

    failed = []
    for n in names:
        spec = reg["movies"][n]
        run = run_dir(reg, spec)
        norm, e, clipped, lim, members = sigma[spec.get("group") or n]
        mv = mods[n].Movie(spec, run, preps[n], (norm, e, clipped))
        frames = mv.frames()
        probs = []
        for tag, i in (("first", 0), ("middle", len(frames) // 2), ("last", len(frames) - 1)):
            mv.draw(*frames[i])
            p = sl.check(mv.fig)
            mv.fig.savefig(out / "checks" / f"{n}_{tag}.png", facecolor=sl.COLOR["background"])
            probs += [f"{tag} frame: {x}" for x in p]
        if probs:
            print(f"{n}: CHECK FAILED, not encoded")
            for p in probs:
                print("   ", p)
            failed.append(n)
            continue
        print(f"{n}: checks pass; {len(frames)} frames, {len(set(f[1] for f in frames))} snapshots, "
              f"{frames[0][0] / sl.DAY:.2f}-{frames[-1][0] / sl.DAY:.2f} d, {len(frames) / sl.VIDEO['fps']:.2f} s")
        if a.check_only:
            continue
        fw, fh = mv.fig.canvas.get_width_height()           # the frame's own size (full or pair)
        encs = [sl.Encoder(out / f"{n}.mp4", fw, fh)]
        if a.lowres:
            w = sl.VIDEO["lowres_width_px"]
            h = int(round(w * fh / fw / 2)) * 2
            encs.append(sl.Encoder(Path(run) / "movies" / "slide_movie_lowres.mp4", w, h, sl.VIDEO["lowres_crf"]))
        for f in frames:
            mv.draw(*f)
            rgb = sl.rgb_of(mv.fig)
            for enc in encs:
                enc.add(rgb)
        for enc in encs:
            enc.close()
        c = mv.cond
        (out / f"{n}_build.txt").write_text(
            f"movie      {n} (slide {spec.get('slide')})\n"
            f"run        {run}\n"
            f"hpc        {reg['runs'][spec['run']]['hpc']}\n"
            f"commit     {commit()}\n"
            f"rules      slide_rules.toml sha256 {rules_hash}\n"
            f"frames     {len(frames)} at {sl.VIDEO['fps']} fps = {len(frames) / sl.VIDEO['fps']:.2f} s; "
            f"{len(set(f[1] for f in frames))} snapshots, {frames[0][0]:.6g}-{frames[-1][0]:.6g} s\n"
            f"sigma      +-{lim:.6g} (bar x 1e{e}), shared by {', '.join(members)}\n"
            f"T_0, G     {c['T0']:.4f} C, {c['G']:g} K/m (outp.txt end faces, checked against the options)\n"
            + (f"{mv.flux_note}\n" if hasattr(mv, "flux_note") else ""))
        print(f"   wrote {out / (n + '.mp4')}")
    if failed:
        sys.exit(f"build_media: {len(failed)} movie(s) failed the checks: {', '.join(failed)}")


if __name__ == "__main__":
    main()
