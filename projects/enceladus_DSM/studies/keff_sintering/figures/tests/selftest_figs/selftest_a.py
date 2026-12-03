"""Self-test figure A: reads the fixture run (k_eff series and its one stored
snapshot) through figlib.data, as a real figure does."""
from figlib import data, style


def build(run):
    r = data.load_run(run)
    frames = data.snapshots(run)
    fig = style.figure(60.0)
    ax = fig.add_axes([0.08, 0.2, 0.4, 0.7])
    style.curve(ax, r["td"][r["i_open"]:], r["kiso"][r["i_open"]:], style.COLOR["ink"])
    ax.set(xlabel=style.label("time_days"), ylabel=style.label("k_abs"))
    style.panel_label(ax, "a", -0.2, 1.02)
    f = frames[0]
    norm, ext = style.sigma_norm(data.pore_sigma(frames))
    axs = fig.add_axes([0.58, 0.2, 0.35, 0.7])
    style.field(axs, f["sigma"], f["phi"], f["X"], f["Y"], norm, style.sigma_cmap(norm), style.ice_cmap())
    return fig, {"k_last": float(r["kiso"][-1]), "n_samples": int(len(r["t"]))}
