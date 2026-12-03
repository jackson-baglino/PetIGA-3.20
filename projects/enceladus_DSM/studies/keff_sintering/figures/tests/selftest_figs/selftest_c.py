"""Self-test figure C: reads a file under the data root that its registry
entry does not name. The runner must refuse it (exit 4)."""
from pathlib import Path

from figlib import data, registry, style


def build(stray):
    root = Path(registry.load()["data_roots"]["fixture"])
    (root / stray).read_text()
    fig = style.figure(40.0)
    data.reg()
    return fig, {}
