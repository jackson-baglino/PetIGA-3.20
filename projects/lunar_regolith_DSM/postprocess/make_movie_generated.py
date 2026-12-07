#!/usr/bin/env python3
"""
make_movie_generated.py — a minimal movie of a run of a GENERATED model (the full run's code generator:
-residual_model generated), drawn with matplotlib and encoded with ffmpeg.

    venv_lunar/bin/python postprocess/make_movie_generated.py --dir <run folder> --out movie.mp4
        [--sub 4] [--fps 30] [--px-per-point 1] [--pix-fmt yuv420p] [--rho-vs-law ideal|solver] [--ppm-max X]

A generated model writes the model-independent output contract (contract_*.dat: ice_fraction, gas_fraction, T in C,
rho_v) and the fixed grain field psi (aux.dat). Each snapshot is evaluated as the true B-spline field with igakit
(igasol.dat) at the element breaks (the mesh nodes), not read off the control points, and drawn one screen pixel
per node (--px-per-point): no downsampling or smoothing. The script checks this on the first frame.

What a frame shows (nothing else: no title, no legend boxes):
- Each point is a mix by volume fraction of three materials, so diffuse edges look as the model has them:
  sediment grain (1 - psi), cmocean "turbid" by the sediment fraction 1 - psi (its dark end is the charcoal of
  lunar soil); ice (ice_fraction), cmocean "ice" by the local ice fraction
  ice/psi; pore gas (gas_fraction), cmocean "balance" by the vapor supersaturation rho_v/rho_vs(T) - 1 in parts per
  million, on a scale symmetric about 0 (white = saturated).
- Three color bars (ice fraction; vapor supersaturation; sediment fraction), a 10 um scale bar, the time, the temperature in the
  domain (mean), and the boundary conditions read from the run's -gen_dirichlet flags in its job log.
- --sub frames are interpolated linearly between consecutive snapshots (display only; the clock shows the
  interpolated time). Snapshots less than 1 s after the previous one are skipped.

Checks it prints: the saturation law against the wall vapor value, when the walls hold rho_v at saturation.
Encodes H.264 (CRF 18; --pix-fmt). Writes <out>, <out>_midframe.png and <out>_lastframe.png.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import cmocean
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from igakit.io import PetIGA  # noqa: E402
from matplotlib.colors import Normalize  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")

# Ice: cmocean "ice", full range, bounds [0, 1] in ice fraction.
ICE_CMAP = cmocean.cm.ice
GAS_CMAP = cmocean.cm.balance
# Sediment: cmocean "turbid" (made for sediment), bounds [0, 1] in sediment fraction; its dark end (0.13, 0.12, 0.11)
# is a near-neutral charcoal, close to the dark gray of lunar soil.
SED_CMAP = cmocean.cm.turbid
WALLS = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top"}


def num(x, fmt):
    """A number formatted with a typographic minus sign."""
    return format(x, fmt).replace("-", "\u2212")


def time_map(run):
    """{solver step: time [s]} from gen_evo.dat (one row per step: step, t, ...)."""
    out = {}
    path = os.path.join(run, "gen_evo.dat")
    if os.path.isfile(path):
        for line in open(path):
            parts = line.split()
            if len(parts) >= 2 and not line.lstrip().startswith("#"):
                try:
                    out[int(float(parts[0]))] = float(parts[1])
                except ValueError:
                    continue
    return out


def dirichlet_flags(run):
    """{(field, wall): value} from the first '-gen_dirichlet <spec>' in the run's job logs (*.o<digits>), or {}."""
    logs = sorted(glob.glob(os.path.join(run, "*.o[0-9]*"))) + sorted(glob.glob(os.path.join(run, "*.log")))
    for path in logs:
        m = re.search(r"-gen_dirichlet\s+(\S+)", open(path, errors="replace").read())
        if m:
            out = {}
            for item in m.group(1).split(","):
                field, rest = item.split(":", 1)
                wall, val = rest.split("=", 1)
                out[(field, wall)] = float(val)
            print(f"boundary conditions from {path}: {m.group(1)}")
            return out
    print("no -gen_dirichlet flags found in the job logs; walls not annotated")
    return {}


def bc_text(bc, rho_vs):
    """Lines describing the wall conditions; checks a saturated wall value against rho_vs."""
    if not bc:
        return []
    lines = []
    for field in ("T_K", "rho_v"):
        vals = {w: v for (f, w), v in bc.items() if f == field}
        if not vals:
            continue
        same = len(set(vals.values())) == 1
        where = "All walls" if same and len(vals) == 4 else ", ".join(WALLS[w] for w in sorted(vals))
        v = next(iter(vals.values()))
        if field == "T_K":
            lines.append(f"{where}: $T$ = {num(v - 273.15, '.2f')} °C" if same else
                         ", ".join(f"{WALLS[w]} $T$ = {num(x - 273.15, '.2f')} °C" for w, x in sorted(vals.items())))
        else:
            T_wall = bc.get(("T_K", next(iter(vals))), None)
            if same and T_wall is not None:
                rvs = float(rho_vs(T_wall - 273.15))
                rel = v / rvs - 1.0
                print(f"check: wall rho_v {v:.9e} vs rho_vs({T_wall - 273.15:.2f} C) {rvs:.9e}: "
                      f"rel. difference {rel:.2e}")
                if abs(rel) < 1e-6:
                    lines.append(f"{where}: vapor held at saturation, $\\rho_v = \\rho_{{vs}}(T)$ = "
                                 f"{v:.4e} kg/m³")
                    continue
            lines.append(f"{where}: $\\rho_v$ = {v:.4e} kg/m³" if same else
                         ", ".join(f"{WALLS[w]} ρ_v = {x:.4e}" for w, x in sorted(vals.items())))
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sub", type=int, default=4, help="frames per snapshot interval (interpolated)")
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--dpi", type=int, default=200, help="sets the text size only; the field is sized in pixels")
    ap.add_argument("--px-per-point", type=int, default=1,
                    help="screen pixels per evaluated point along each axis (integer; 1 = one pixel per mesh node)")
    ap.add_argument("--pix-fmt", default="yuv420p",
                    help="ffmpeg pixel format: yuv420p (default; plays everywhere, color stored at half "
                         "resolution) or yuv444p (full color resolution; QuickTime and Keynote do not play it)")
    ap.add_argument("--hold", type=float, default=1.0, help="seconds to hold the first and last frame")
    ap.add_argument("--ppm-max", type=float, default=None,
                    help="half-range of the supersaturation scale in ppm (default: 99.5 %% quantile of |sigma| "
                         "in the gas over the movie, rounded up)")
    ap.add_argument("--rho-vs-law", choices=("ideal", "solver"), default="ideal",
                    help="saturation law for the gas color: the ideal-gas law of run 3's generated models "
                         "(studies/run3_tests/common3.rho_vs, default) or the hand-written solver's "
                         "(studies/full_run/tests/common.rho_vs, 4 percent higher)")
    a = ap.parse_args(argv)
    run = a.dir

    if a.rho_vs_law == "ideal":
        sys.path.insert(0, os.path.join(ROOT, "studies", "run3_tests"))
        from common3 import rho_vs
    else:
        sys.path.insert(0, os.path.join(ROOT, "studies", "full_run", "tests"))
        from common import rho_vs
    bc = bc_text(dirichlet_flags(run), rho_vs)

    nrb = PetIGA().read(os.path.join(run, "igasol.dat"))
    uv = [nrb.breaks(ax) for ax in range(nrb.dim)]
    tmap = time_map(run)
    snaps, times = [], []
    for p in sorted(glob.glob(os.path.join(run, "contract_*.dat")),
                    key=lambda p: int(re.search(r"contract_(\d+)\.dat$", p).group(1))):
        t = tmap.get(int(re.search(r"contract_(\d+)\.dat$", p).group(1)))
        if t is None:
            sys.exit(f"no time for {p} in gen_evo.dat")
        if times and t - times[-1] < 1.0:
            continue
        snaps.append(p)
        times.append(t)
    psi_c = PetIGA().read_vec(os.path.join(run, "aux.dat"), nrb)
    psi_c = psi_c[..., :1] if psi_c.ndim == 3 else psi_c[..., None]

    def evaluate(path):
        """(ice, gas, T [C], sigma, psi) on the break grid, transposed to image order (row = y)."""
        c = PetIGA().read_vec(path, nrb)
        _, F = nrb(*uv, fields=np.concatenate([c, psi_c], axis=-1))
        F = np.transpose(F, (1, 0, 2))
        rvs = rho_vs(F[..., 2])
        return {"ice": F[..., 0], "gas": F[..., 1], "T": F[..., 2], "sigma": (F[..., 3] - rvs) / rvs,
                "psi": F[..., 4]}

    C = nrb(*uv)
    Lx, Ly = float(C[..., 0].max()) * 1e6, float(C[..., 1].max()) * 1e6
    first = evaluate(snaps[0])
    shape = first["ice"].shape

    # supersaturation scale: from the contract control values of every snapshot (cheap; same range to within the
    # spline's smoothing)
    if a.ppm_max is None:
        q = []
        for p in snaps:
            c = PetIGA().read_vec(p, nrb)
            s = (c[..., 3] - rho_vs(c[..., 2])) / rho_vs(c[..., 2])
            q.append(np.abs(s[c[..., 1] > 0.5]))
        smax = float(np.quantile(np.concatenate(q), 0.995)) * 1e6
        step = 10 ** np.floor(np.log10(smax)) / 2 if smax > 0 else 1.0
        ppm_max = float(np.ceil(smax / step) * step) if smax > 0 else 1.0
    else:
        ppm_max = a.ppm_max
    print(f"{len(snaps)} snapshots, {shape[1]} x {shape[0]} points; supersaturation scale ±{ppm_max:g} ppm")
    gas_norm = Normalize(-ppm_max, ppm_max)

    def compose(F):
        ice = np.clip(F["ice"], 0, 1)
        gas = np.clip(F["gas"], 0, 1)
        psi = np.clip(F["psi"], 0, 1)
        grain = 1.0 - psi
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(psi > 1e-6, ice / psi, 0.0)
        ice_rgb = ICE_CMAP(np.clip(rel, 0, 1))[..., :3]
        gas_rgb = GAS_CMAP(gas_norm(F["sigma"] * 1e6))[..., :3]
        sed_rgb = SED_CMAP(grain)[..., :3]
        tot = np.maximum(ice + gas + grain, 1e-9)[..., None]
        return np.clip((ice[..., None] * ice_rgb + gas[..., None] * gas_rgb + grain[..., None] * sed_rgb) / tot, 0, 1)

    # Layout in pixels. The field gets exactly --px-per-point screen pixels per evaluated point (one per mesh node),
    # so the movie shows every point the mesh has: no downsampling, no smoothing. Color bars with titles on the
    # right, text below. Even pixel sizes for yuv420p.
    ny, nx = shape
    s_px = a.px_per_point
    fw_px, fh_px = nx * s_px, ny * s_px
    left, bottom, top, gap, bar_w, right = 100, 290, 120, 110, 45, 340
    W_px = left + fw_px + gap + bar_w + right
    H_px = bottom + fh_px + top
    W_px, H_px = W_px + W_px % 2, H_px + H_px % 2
    fig = plt.figure(figsize=(W_px / a.dpi, H_px / a.dpi), dpi=a.dpi, facecolor="white")
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})

    def frac(x, y, w, h):
        return (x / W_px, y / H_px, w / W_px, h / H_px)

    ax = fig.add_axes(frac(left, bottom, fw_px, fh_px))
    hx, hy = Lx / (nx - 1), Ly / (ny - 1)                  # one image pixel is centered on each node
    ext = (-hx / 2, Lx + hx / 2, -hy / 2, Ly + hy / 2)
    im = ax.imshow(compose(first), origin="lower", extent=ext, interpolation="nearest", resample=False)
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_linewidth(0.8)
    bar_x1, bar_y = 0.95 * Lx, 0.04 * Ly
    bar_line, = ax.plot([bar_x1 - 10, bar_x1], [bar_y, bar_y], color="black", lw=3, solid_capstyle="butt")
    bar_lbl = ax.text(bar_x1 - 5, bar_y + 0.012 * Ly, "10 µm", ha="center", va="bottom", fontsize=10)
    t_txt = fig.text(left / W_px, (bottom + fh_px + top / 2) / H_px, "", fontsize=13, ha="left", va="center")
    T_txt = fig.text(left / W_px, (bottom - 50) / H_px, "", fontsize=9, ha="left", va="center")
    bc_txt = fig.text(left / W_px, (bottom - 90) / H_px, "Boundary conditions\n" + "\n".join(bc) if bc else "",
                      fontsize=9, ha="left", va="top", linespacing=1.5)
    bars = [("ice fraction in the pore\n$\\phi$", Normalize(0, 1), ICE_CMAP),
            ("vapor supersaturation\n$\\rho_v/\\rho_{vs}(T) - 1$ (ppm)", gas_norm, GAS_CMAP),
            ("sediment fraction\n$1 - \\psi$", Normalize(0, 1), SED_CMAP)]
    block = fh_px / len(bars)
    title_h = 110
    caxes = []
    for j, (label, norm, cmap) in enumerate(bars):
        y_top = bottom + fh_px - j * block
        bar_h = block - title_h - 40
        cax = fig.add_axes(frac(left + fw_px + gap, y_top - title_h - bar_h, bar_w, bar_h))
        cb = fig.colorbar(plt.cm.ScalarMappable(norm, cmap), cax=cax)
        cb.ax.tick_params(labelsize=9)
        cax.text(0.0, 1.0 + 25 / bar_h, label, transform=cax.transAxes, ha="left", va="bottom", fontsize=10,
                 linespacing=1.4)
        caxes.append(cax)

    # layout check (smallest font is 9 pt): no two blocks overlap and all stay inside the frame, with the longest
    # texts the movie shows
    t_txt.set_text("t = 24.00 h")
    T_txt.set_text("Temperature in the domain: −20.00 °C")
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    boxes = {"time": t_txt.get_window_extent(r), "temperature": T_txt.get_window_extent(r),
             "field": ax.get_window_extent(r)}
    for j, cax in enumerate(caxes):
        boxes[f"color bar {j + 1}"] = cax.get_tightbbox(r)
    if bc:
        boxes["boundary conditions"] = bc_txt.get_window_extent(r)
    frame = fig.bbox
    names = list(boxes)
    for i, n1 in enumerate(names):
        b1 = boxes[n1]
        if b1.x0 < frame.x0 or b1.y0 < frame.y0 or b1.x1 > frame.x1 or b1.y1 > frame.y1:
            sys.exit(f"layout check: {n1} runs off the frame")
        for n2 in names[i + 1:]:
            if b1.overlaps(boxes[n2]):
                sys.exit(f"layout check: {n1} overlaps {n2}")
    print(f"layout check passed: {len(names)} blocks, no overlaps, all inside the frame")

    # resolution check: the rendered field, pixel for pixel, equals the composed image (each point repeated
    # s_px x s_px), away from the 2-pixel frame line; scale bar hidden for the check
    bar_line.set_visible(False)
    bar_lbl.set_visible(False)
    fig.canvas.draw()
    rendered = np.asarray(fig.canvas.buffer_rgba())[..., :3].astype(int)
    fb = ax.get_window_extent(r)
    x0, y0 = int(round(fb.x0)), int(round(H_px - fb.y1))
    crop = rendered[y0:y0 + fh_px, x0:x0 + fw_px]
    expect = np.round(np.repeat(np.repeat(compose(first)[::-1], s_px, 0), s_px, 1) * 255).astype(int)
    diff = np.abs(crop - expect)[2:-2, 2:-2].max()
    if (round(fb.width), round(fb.height)) != (fw_px, fh_px) or diff > 1:
        sys.exit(f"resolution check failed: field {fb.width:.1f} x {fb.height:.1f} px for {nx} x {ny} points "
                 f"x {s_px}; max color difference {diff}")
    print(f"resolution check passed: field {fw_px} x {fh_px} px for {nx} x {ny} points (x {s_px}); "
          f"rendered field equals the data to within {diff}/255")
    bar_line.set_visible(True)
    bar_lbl.set_visible(True)

    ffmpeg = shutil.which("ffmpeg") or "/opt/homebrew/bin/ffmpeg"
    proc = subprocess.Popen([ffmpeg, "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba",
                             "-s", f"{W_px}x{H_px}", "-r", str(a.fps), "-i", "-",
                             "-c:v", "libx264", "-pix_fmt", a.pix_fmt, "-crf", "18",
                             "-preset", "slow", "-movflags", "+faststart", a.out], stdin=subprocess.PIPE)
    stem = os.path.splitext(a.out)[0]
    n_frames = (len(snaps) - 1) * a.sub + 1
    hold = int(a.hold * a.fps)
    count = 0

    def draw(F, t_s, k):
        nonlocal count
        im.set_data(compose(F))
        h = t_s / 3600.0
        t_txt.set_text(f"t = {h:5.2f} h")
        T_txt.set_text(f"Temperature in the domain: {num(F['T'].mean(), '.2f')} °C")
        fig.canvas.draw()
        buf = fig.canvas.buffer_rgba()
        reps = (1 + hold) if k in (0, n_frames - 1) else 1
        for _ in range(reps):
            proc.stdin.write(bytes(buf))
            count += 1
        if k == n_frames // 2:
            fig.savefig(stem + "_midframe.png", dpi=a.dpi)
        if k == n_frames - 1:
            fig.savefig(stem + "_lastframe.png", dpi=a.dpi)

    k = 0
    F0 = first
    for i in range(len(snaps) - 1):
        F1 = evaluate(snaps[i + 1])
        for s in range(a.sub):
            w = s / a.sub
            draw({key: (1 - w) * F0[key] + w * F1[key] for key in F0}, (1 - w) * times[i] + w * times[i + 1], k)
            k += 1
        F0 = F1
        if i % 10 == 0:
            print(f"  snapshot {i + 1}/{len(snaps) - 1}", flush=True)
    draw(F0, times[-1], k)
    proc.stdin.close()
    if proc.wait() != 0:
        sys.exit("ffmpeg failed")
    plt.close(fig)
    print(f"wrote {a.out} ({count} frames at {a.fps} fps, {count / a.fps:.1f} s); {stem}_midframe.png, "
          f"{stem}_lastframe.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
