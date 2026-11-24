"""A small JSON Schema validator for model.schema.json (no jsonschema package in either venv).

Supports the keywords that schema uses: type, required, properties, additionalProperties (bool or schema),
items, minItems, maxItems, minLength, maxLength, pattern, enum, oneOf, $ref to #/$defs/... An unsupported
keyword is an error, so the schema cannot silently ask for a check this file does not make.
"""
import re

from exprparse import Reject

SUPPORTED = {"$schema", "$id", "title", "description", "type", "required", "properties", "additionalProperties",
             "items", "minItems", "maxItems", "minLength", "maxLength", "pattern", "enum", "oneOf", "$ref", "$defs"}
TYPES = {"object": dict, "array": list, "string": str, "boolean": bool}


def _type_ok(v, t):
    if t == "number":
        return isinstance(v, (int, float)) and not isinstance(v, bool)
    if t == "integer":
        return isinstance(v, int) and not isinstance(v, bool)
    return isinstance(v, TYPES[t])


def _errors(v, s, root, path):
    unknown = set(s) - SUPPORTED
    if unknown:
        raise ValueError(f"schema keyword(s) {sorted(unknown)} at {path} not supported by schema_check.py")
    if "$ref" in s:
        ref = s["$ref"]
        if not ref.startswith("#/$defs/"):
            raise ValueError(f"unsupported $ref {ref}")
        yield from _errors(v, root["$defs"][ref.split("/")[-1]], root, path)
    if "type" in s and not _type_ok(v, s["type"]):
        yield f"{path}: expected {s['type']}, got {type(v).__name__}"
        return
    if "enum" in s and v not in s["enum"]:
        yield f"{path}: {v!r} not one of {s['enum']}"
    if isinstance(v, str):
        if len(v) < s.get("minLength", 0):
            yield f"{path}: shorter than {s['minLength']}"
        if "maxLength" in s and len(v) > s["maxLength"]:
            yield f"{path}: longer than {s['maxLength']}"
        if "pattern" in s and not re.search(s["pattern"], v):
            yield f"{path}: {v!r} does not match {s['pattern']}"
    if isinstance(v, list):
        if len(v) < s.get("minItems", 0):
            yield f"{path}: fewer than {s['minItems']} items"
        if "maxItems" in s and len(v) > s["maxItems"]:
            yield f"{path}: more than {s['maxItems']} items"
        if "items" in s:
            for i, x in enumerate(v):
                yield from _errors(x, s["items"], root, f"{path}[{i}]")
    if isinstance(v, dict):
        for k in s.get("required", []):
            if k not in v:
                yield f"{path}: missing {k!r}"
        props = s.get("properties", {})
        extra = s.get("additionalProperties", True)
        for k, x in v.items():
            if k in props:
                yield from _errors(x, props[k], root, f"{path}.{k}")
            elif extra is False:
                yield f"{path}: unexpected key {k!r}"
            elif isinstance(extra, dict):
                yield from _errors(x, extra, root, f"{path}.{k}")
    if "oneOf" in s:
        n = sum(1 for sub in s["oneOf"] if not list(_errors(v, sub, root, path)))
        if n != 1:
            yield f"{path}: matches {n} of the oneOf alternatives, expected exactly 1"


def validate(data, schema):
    """Raise Reject listing every violation of schema by data."""
    errs = list(_errors(data, schema, schema, "model"))
    if errs:
        raise Reject("schema: " + "; ".join(errs[:20]))
