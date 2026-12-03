"""figlib.captions -- render a target's caption from its template and the
numbers in its values.json. No number in a caption is typed by hand.

A template is plain text with {placeholders}; nested values are reached as
{key[sub]}. A placeholder with no value is an error, not a blank.
"""
from __future__ import annotations

import json
from pathlib import Path

FIG_DIR = Path(__file__).resolve().parents[1]


def render(template: str, values: dict) -> str:
    return template.format_map(values)


def write(reg: dict, fig: str, var: str, folder: Path):
    e = reg["figures"][fig]["variants"][var]
    folder = Path(folder)
    if not e.get("caption"):
        return None
    tpl = (FIG_DIR / e["caption"]).read_text()
    values = json.loads((folder / "values.json").read_text())
    try:
        txt = render(tpl, values)
    except (KeyError, IndexError) as err:
        raise SystemExit(f"{fig}:{var} caption needs a value that values.json lacks: {err}") from None
    out = folder / "caption.txt"
    out.write_text(txt)
    return out
