#!/usr/bin/env python3
"""Write the model-file schema the clean-slate run's agents read (model.schema.agents.json) from the full schema.

    venv_workflows/bin/python scripts/model_development/codegen/agent_schema.py [--check]

The full schema (model.schema.json) also serves the older models and names the previous model's quantities in
its descriptions. The agents' copy (2026-11-25) is a restriction of it, so a file valid for the agents is valid
for the code generator:
- neutral title and descriptions, with no name of the previous model's fields or parameters;
- the grain geometry is the aux field 'pore_mask' (1 = pore space, 0 = grain), never 'psi';
- 'from' allows only temp0 (the run temperature); 'compare_with' (a check against the previous model) is removed.
--check exits 1 when the written file is not current. Prints what it wrote.
"""
import argparse
import copy
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FULL = HERE / "model.schema.json"
OUT = HERE / "model.schema.agents.json"


def agent_schema(full):
    s = copy.deepcopy(full)
    s["$id"] = "lunar_regolith_DSM/codegen/model.schema.agents.json"
    s["title"] = "A model as data (model.json)"
    s["description"] = s["description"].replace("A model for -residual_model generated. ", "")
    pr = s["properties"]
    pr.pop("compare_with", None)
    pr["aux"]["description"] = ("Fixed fields the solver supplies on its mesh, in this order. Must contain the grain "
                                "geometry, named pore_mask: the gridded geometry of the sample, 1 in the pore space "
                                "and 0 in a grain, sampled at the mesh nodes (so between nodes it varies over one "
                                "element).")
    pr["aux"]["items"]["properties"]["default"]["description"] = ("Value everywhere when the solver is given no "
                                                                  "geometry (pore_mask: 1, no grains).")
    f = pr["fields"]["items"]["properties"]
    f["grain_value"]["description"] = ("Optional. Value of this field inside a grain (pore_mask = 0), where its map "
                                       "in from_contract may be undefined (for example a ratio that is 0/0 there). "
                                       "from_contract uses it at points with pore_mask == 0 exactly, and the map "
                                       "everywhere else. Number or expression in params and the contract quantities.")
    p = pr["params"]["items"]["properties"]
    p["from"] = {"description": "The run temperature temp0 (degrees C), which the solver supplies.", "enum": ["temp0"]}
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    text = json.dumps(agent_schema(json.loads(FULL.read_text())), indent=2) + "\n"
    if a.check:
        ok = OUT.exists() and OUT.read_text() == text
        print(json.dumps({"agent_schema": "current" if ok else "stale"}))
        return 0 if ok else 1
    OUT.write_text(text)
    print(json.dumps({"wrote": str(OUT)}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
