import sys
print(sys.version)
for m in ("sympy", "pint", "numpy", "jsonschema"):
    try:
        mod = __import__(m)
        print(m, getattr(mod, "__version__", "?"))
    except Exception as ex:
        print(m, "MISSING", ex)
