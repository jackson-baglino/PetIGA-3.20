#!/usr/bin/env python3
"""
make_movie_generated.py — a presentation-quality movie of a run of a GENERATED model (the full run's code
generator: -residual_model generated), rendered with igakit and VTK.

    venv_lunar/bin/python postprocess/make_movie_generated.py --dir <run folder> --out movie.mp4
        [--title "..."] [--note "..."] [--sub 4] [--n-per-elem 3] [--fps 30] [--size 1920x1080]

A generated model writes its own unknowns (sol_*.dat) and the model-independent output contract
(contract_*.dat: ice_fraction, gas_fraction, T, rho_v) plus the fixed grain field psi (aux.dat). This script reads
the contract and psi, so it works for any generated model; plot_fields_highres.py and make_movie.py serve the
current model's sol_*.dat layout instead.

How a frame is made:
- Fields: every snapshot is evaluated as the true B-spline field with igakit (the IGA in igasol.dat, `fields=`),
  --n-per-elem points per element, as plot_fields_highres.py does; not the control points.
- Color: each point is a mix by volume fraction of three materials, so diffuse edges show as the model has them:
  grain (1 - psi) textured with postprocess/textures/lunar_regolith.png (warm gray-tan, lunar-soil tones),
  ice (ice_fraction) from glacial blue at its surface to frost white inside, pore gas (gas_fraction) colored by its supersaturation
  sigma = (rho_v - rho_vs(T))/rho_vs(T), on a sequential dark-blue-to-amber scale over the movie's range, with a
  color bar.
- Light: the surface is lifted slightly by ice and grain fraction and lit, so ice reads as glossy and grains as
  matte relief. Thin outlines mark the ice edge (ice/psi = 0.5) and the grain edge (psi = 0.5).
- Time: --sub frames are interpolated linearly between consecutive snapshots for smooth motion (display only;
  the time counter shows the interpolated time).
- Overlays: title, time counter, a 10 um scale bar, and a provenance note.
Encodes H.264 (yuv420p, CRF 18) with ffmpeg. Prints the file written.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pyvista as pv
from igakit.io import PetIGA
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "studies", "full_run", "tests"))
from common import rho_vs  # noqa: E402  (the solver's saturation law, as the locked tests use it)
TEXTURE = os.path.join(HERE, "textures", "lunar_regolith.png")
GAS_RGB = np.array([0.075, 0.098, 0.135])          # dark slate: saturated pore gas (sigma = 0)
# Supersaturation of the pore gas on a sequential scale over the movie's own range (0.5-99.5 % quantiles of the gas
# values): dark slate-blue = lowest, warm amber = highest. In a sealed isothermal box the gas sits above flat-ice
# saturation everywhere (it equilibrates with curved ice), so the information is in the differences, which drive the
# vapor from high to low sigma (2026-11-24, after a zero-centred scale turned the whole gas one color).
SIGMA_CMAP = LinearSegmentedColormap.from_list(
    "sigma", [(0.0, (0.06, 0.10, 0.19)), (0.45, (0.16, 0.20, 0.30)), (1.0, (0.78, 0.50, 0.22))])
BG_TOP, BG_BOTTOM = "#0b0f15", "#131a24"
ICE_DEEP, ICE_LIGHT = np.array([0.55, 0.74, 0.86]), np.array([0.86, 0.94, 0.98])   # glacial blue to frost white


def time_map(run):
    """{solver step: time} from gen_evo.dat (one row per step: step, t, ...); contract_<step>.dat is written at
    that step."""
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


def dense_uv(nrb, n):
    uv = []
    for axis in range(nrb.dim):
        b = nrb.breaks(axis)
        uv.append(np.unique(np.concatenate([np.linspace(b[i], b[i + 1], n, endpoint=False)
                                            for i in range(len(b) - 1)] + [[b[-1]]])))
    return uv


def regolith_rgb(X, Y, tile_m=14e-6):
    """Regolith texture sampled at the points (bilinear), tiled every tile_m."""
    img = np.asarray(Image.open(TEXTURE).convert("RGB"), dtype=float) / 255.0
    h, w = img.shape[:2]
    u = (X / tile_m) % 1.0 * (w - 1)
    v = (1.0 - (Y / tile_m) % 1.0) * (h - 1)
    i0, j0 = np.floor(v).astype(int), np.floor(u).astype(int)
    i1, j1 = np.minimum(i0 + 1, h - 1), np.minimum(j0 + 1, w - 1)
    fv, fu = (v - i0)[..., None], (u - j0)[..., None]
    rgb = (1 - fv) * ((1 - fu) * img[i0, j0] + fu * img[i0, j1]) + fv * ((1 - fu) * img[i1, j0] + fu * img[i1, j1])
    m = rgb.mean(axis=-1, keepdims=True)
    return np.clip(m + 1.8 * (rgb - m) + 1.6 * (m - m.mean()), 0, 1)      # stronger grain contrast


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="Ice sintering around regolith grains")
    ap.add_argument("--note", default="")
    ap.add_argument("--sub", type=int, default=4, help="frames per snapshot interval (interpolated)")
    ap.add_argument("--n-per-elem", type=int, default=3)
    ap.add_argument("--fps", type=int, default=30)
    ap.add_argument("--size", default="1920x1080")
    ap.add_argument("--hold", type=float, default=1.0, help="seconds to hold the first and last frame")
    ap.add_argument("--rho-vs-law", choices=("solver", "ideal"), default="solver",
                    help="saturation law for the gas color: the hand-written solver's (default) or the ideal-gas law "
                         "of run 3's generated models (studies/run3_tests/common3.rho_vs; 2026-12-06: the solver's "
                         "law is 4 percent high against it, which showed run 3's gas as 4 percent supersaturated)")
    a = ap.parse_args(argv)
    W, H = (int(x) for x in a.size.split("x"))
    run = a.dir
    nrb = PetIGA().read(os.path.join(run, "igasol.dat"))
    u, v = dense_uv(nrb, a.n_per_elem)
    snaps = sorted(glob.glob(os.path.join(run, "contract_*.dat")),
                   key=lambda p: int(re.search(r"contract_(\d+)\.dat$", p).group(1)))
    tmap = time_map(run)
    times = [tmap.get(int(re.search(r"contract_(\d+)\.dat$", p).group(1))) for p in snaps]
    psi_c = PetIGA().read_vec(os.path.join(run, "aux.dat"), nrb)
    psi_c = psi_c[..., :1] if psi_c.ndim == 3 else psi_c[..., None]

    def dense(path):
        c = PetIGA().read_vec(path, nrb)                     # (nx, ny, 4): ice, gas, T, rho_v
        C, F = nrb(u, v, fields=np.concatenate([c, psi_c], axis=-1))
        return C, F
    C, F0 = dense(snaps[0])
    X, Y = C[..., 0], C[..., 1]
    Lx, Ly = float(X.max()), float(Y.max())
    reg = regolith_rgb(X, Y)
    fields = [F0] + [dense(p)[1] for p in snaps[1:]]

    law = rho_vs
    if a.rho_vs_law == "ideal":
        sys.path.insert(0, os.path.join(HERE, "..", "studies", "run3_tests"))
        from common3 import rho_vs as law  # noqa: E402

    def sigma_of(Fk):
        rvs = law(Fk[..., 2])
        return (Fk[..., 3] - rvs) / rvs
    gas_pts = np.concatenate([sigma_of(Fk)[(Fk[..., 1] > 0.5)] for Fk in fields])
    slo, shi = (float(np.quantile(gas_pts, 0.005)), float(np.quantile(gas_pts, 0.995))) if gas_pts.size else (0.0, 1e-6)
    shi = shi if shi > slo else slo + 1e-9
    print(f"evaluated {len(snaps)} snapshots on a {X.shape[0]} x {X.shape[1]} dense grid", flush=True)

    grid = pv.StructuredGrid(X * 1e6, Y * 1e6, np.zeros_like(X))
    pl = pv.Plotter(off_screen=True, window_size=(W, H))
    pl.set_background(BG_BOTTOM, top=BG_TOP)
    pl.enable_anti_aliasing("ssaa")
    actor = None
    texts = {}
    tmp = tempfile.mkdtemp(prefix="movie_")
    frame_paths = []

    def color_and_height(Fk):
        ice = np.clip(Fk[..., 0], 0, 1)
        gas = np.clip(Fk[..., 1], 0, 1)
        psi = np.clip(Fk[..., 4], 0, 1)
        grain = 1.0 - psi
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = np.where(psi > 1e-6, ice / psi, 0.0)
        r = np.clip(rel, 0, 1)[..., None]
        ice_rgb = ICE_DEEP + (ICE_LIGHT - ICE_DEEP) * r ** 3
        tot = np.maximum(ice + gas + grain, 1e-9)
        gas_rgb = np.asarray(SIGMA_CMAP(np.clip((sigma_of(Fk) - slo) / (shi - slo), 0, 1)))[..., :3]
        rgb = (ice[..., None] * ice_rgb + gas[..., None] * gas_rgb + grain[..., None] * reg) / tot[..., None]
        height = 1.6 * ice + 1.6 * grain
        return np.clip(rgb, 0, 1), height, rel, psi

    def render(Fk, t_s, k):
        nonlocal actor
        rgb, height, rel, psi = color_and_height(Fk)
        g = grid.copy()
        g.points[:, 2] = height.ravel(order="F")
        g["rgb"] = (rgb.reshape(-1, 3, order="F") * 255).astype(np.uint8)
        g["gas"] = np.clip(Fk[..., 1], 0, 1).ravel(order="F")
        g["psi"] = psi.ravel(order="F")
        surf = g.extract_surface().compute_normals(cell_normals=False, split_vertices=False)
        if actor is not None:
            pl.remove_actor(actor)
            for name in ("ice_edge", "grain_edge"):
                pl.remove_actor(name)
        actor = pl.add_mesh(surf, scalars="rgb", rgb=True, smooth_shading=True, specular=0.45, specular_power=40,
                            diffuse=0.8, ambient=0.32, show_scalar_bar=False)
        flat = g.copy()
        flat.points[:, 2] = 6.0
        pl.add_mesh(flat.contour([0.5], scalars="gas"), color="#eaf6ff", line_width=1.4, name="ice_edge",
                    lighting=False, opacity=0.85)
        pl.add_mesh(flat.contour([0.5], scalars="psi"), color="#2b2219", line_width=1.8, name="grain_edge",
                    lighting=False)
        for key in [k for k in texts if k != "swatches"]:
            pl.remove_actor(texts.pop(key))
        texts["title"] = pl.add_text(a.title, position=(int(0.04 * W), int(0.90 * H)), font_size=22, color="#e9eef3",
                                     font="arial")
        hours = t_s / 3600.0
        texts["time"] = pl.add_text(f"t = {hours:5.1f} h   ({hours / 24:3.1f} d)", position=(int(0.04 * W), int(0.06 * H)),
                                    font_size=16, color="#c9d3dc", font="arial")
        if a.note:
            texts["note"] = pl.add_text(a.note, position=(int(0.04 * W), int(0.855 * H)), font_size=11,
                                        color="#8b98a5", font="arial")
        texts["legend"] = pl.add_text("colors mixed by volume fraction", position=(int(0.79 * W), int(0.02 * H)),
                                      font_size=10, color="#6f7d8b", font="arial")
        if "swatches" not in texts:
            pl.add_legend([["ice", tuple(ICE_LIGHT)], ["regolith (basalt)", tuple(np.clip(reg.reshape(-1, 3).mean(0) * 1.3, 0, 1))],
                           ["pore gas", (0.45, 0.42, 0.40)]], bcolor=None, border=False,
                          loc="lower right", size=(0.13, 0.11), face="rectangle")
            texts["swatches"] = None
            # the supersaturation color bar, through an invisible carrier mesh with the same map and range
            exp = int(np.floor(np.log10(max(abs(slo), abs(shi)))))
            pl.add_text(f"vapor supersaturation\n(x 1e{exp})", position=(int(0.83 * W), int(0.75 * H)),
                        font_size=12, color="#c9d3dc", font="arial")
            carrier = pv.PolyData(np.array([[0.0, 0.0, -50.0], [1e-3, 0.0, -50.0]]))
            carrier["sigma"] = np.array([slo, shi]) / 10.0 ** exp
            pl.add_mesh(carrier, scalars="sigma", cmap=SIGMA_CMAP, clim=[slo / 10.0 ** exp, shi / 10.0 ** exp],
                        opacity=0.0, show_scalar_bar=True, name="sigma_carrier",
                        scalar_bar_args={"title": " ", "vertical": True,
                                         "position_x": 0.86, "position_y": 0.30, "width": 0.035, "height": 0.42,
                                         "color": "#c9d3dc", "title_font_size": 14, "label_font_size": 13,
                                         "n_labels": 5, "fmt": "%.1f", "font_family": "arial"})
        pl.camera_position = "xy"
        pl.camera.parallel_projection = True
        pl.camera.focal_point = (Lx * 1e6 / 2, Ly * 1e6 * 0.54, 0)
        pl.camera.position = (Lx * 1e6 / 2, Ly * 1e6 * 0.54, 500)
        pl.camera.parallel_scale = 0.72 * Ly * 1e6
        frame = pv.Rectangle([(0, 0, 7), (Lx * 1e6, 0, 7), (Lx * 1e6, Ly * 1e6, 7)])
        pl.add_mesh(frame.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False),
                    color="#3b4756", line_width=1.2, name="frame", lighting=False)
        # scale bar: 10 um, bottom right inside the frame
        x1 = Lx * 1e6 * 0.97
        bar = pv.Line((x1 - 10, Ly * 1e6 * 0.05, 8), (x1, Ly * 1e6 * 0.05, 8))
        pl.add_mesh(bar, color="#e9eef3", line_width=4, name="bar", lighting=False)
        pl.add_point_labels([(x1 - 5, Ly * 1e6 * 0.05 + 1.8, 8)], ["10 µm"], font_size=20, text_color="#e9eef3",
                            shape=None, show_points=False, name="bar_label", always_visible=True)
        path = os.path.join(tmp, f"f{k:05d}.png")
        pl.screenshot(path)
        frame_paths.append(path)

    k = 0
    for i in range(len(snaps) - 1):
        t0, t1 = times[i] or 0.0, times[i + 1] or 0.0
        for s in range(a.sub):
            w = s / a.sub
            render((1 - w) * fields[i] + w * fields[i + 1], (1 - w) * t0 + w * t1, k)
            k += 1
    render(fields[-1], times[-1] or 0.0, k)
    pl.close()
    hold = int(a.hold * a.fps)
    seq = [frame_paths[0]] * hold + frame_paths + [frame_paths[-1]] * hold
    listfile = os.path.join(tmp, "frames.txt")
    with open(listfile, "w") as f:
        for p in seq:
            f.write(f"file '{p}'\nduration {1.0 / a.fps:.6f}\n")
    ffmpeg = shutil.which("ffmpeg") or "/opt/homebrew/bin/ffmpeg"
    subprocess.run([ffmpeg, "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", listfile, "-vsync", "cfr",
                    "-r", str(a.fps), "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-preset", "slow",
                    "-movflags", "+faststart", a.out], check=True)
    shutil.copy(frame_paths[len(frame_paths) // 2], os.path.splitext(a.out)[0] + "_midframe.png")
    shutil.copy(frame_paths[-1], os.path.splitext(a.out)[0] + "_lastframe.png")
    shutil.rmtree(tmp)
    print(f"wrote {a.out} ({len(seq)} frames at {a.fps} fps, {len(seq) / a.fps:.1f} s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
