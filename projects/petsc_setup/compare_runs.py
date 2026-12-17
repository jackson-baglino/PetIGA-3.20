"""compare_runs.py BASE NEW: compare solver_evo.dat and SSA_evo.dat step by step."""
import sys, pathlib
base, new = (pathlib.Path(p) for p in sys.argv[1:3])

def rows(path):
    return [[float(x) for x in line.split()] for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]

for name in ("solver_evo.dat", "SSA_evo.dat"):
    a, b = rows(base / name), rows(new / name)
    print(f"{name}: {len(a)} rows in the baseline, {len(b)} in the new run")
    n = min(len(a), len(b))
    worst = []
    for col in range(len(a[0])):
        rel = 0.0
        for i in range(n):
            x, y = a[i][col], b[i][col]
            d = abs(x - y) / max(abs(x), abs(y), 1e-300) if (x or y) else 0.0
            rel = max(rel, d)
        worst.append(rel)
    print("  largest relative difference per column:", " ".join(f"{w:.1e}" for w in worst))
    if name == "solver_evo.dat":
        same_its = sum(a[i][3] == b[i][3] for i in range(n))
        print(f"  Newton iterations identical on {same_its} of {n} steps; "
              f"Krylov total {sum(r[4] for r in a[:n]):.0f} vs {sum(r[4] for r in b[:n]):.0f}; "
              f"rejections {sum(r[6] for r in a):.0f} vs {sum(r[6] for r in b):.0f}")
        print(f"  final t: {a[-1][1]:.6e} vs {b[-1][1]:.6e}; final dt: {a[-1][2]:.6e} vs {b[-1][2]:.6e}")
