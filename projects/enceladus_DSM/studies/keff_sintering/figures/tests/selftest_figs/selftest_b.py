"""Self-test figure B: reads no data, so only code, rules, caption and
environment changes can rebuild it."""
import numpy as np

from figlib import style


def build():
    x = np.linspace(0.0, 1.0, 50)
    fig = style.figure(50.0)
    ax = fig.add_axes([0.1, 0.2, 0.8, 0.7])
    style.curve(ax, x, x ** 2, style.COLOR["muted"])
    ax.set(xlabel=style.label("porosity"), ylabel=style.label("exponent"))
    return fig, {"mean_x2": float(np.mean(x ** 2))}
