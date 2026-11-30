import json, glob
import sympy as sp


def _claims():
    CL = {}
    for f in glob.glob("inputs/*_claims.json"):
        for c in json.load(open(f))["claims"]:
            CL[c["id"]] = c
    return CL


def check_choice():
    d = json.load(open("choice.json"))
    assert set(d) == {"candidates", "chosen", "reason", "fields", "equations"}, set(d)
    CL = _claims()
    assert len(d["candidates"]) >= 4
    totals = {}
    for c in d["candidates"]:
        assert set(c) == {"name", "description", "scores"}
        assert set(c["scores"]) == {str(i) for i in range(1, 8)}, (c["name"], c["scores"].keys())
        for k, s in c["scores"].items():
            assert s["score"] in (0, 1, 2, 3), (c["name"], k)
            assert s["why"].strip()
            for cid in s["claims"]:
                assert CL[cid]["quote_check"]["ok"] is True, cid
                assert CL[cid]["quote"] in s["why"], ("verbatim quote missing", cid)
        totals[c["name"]] = sum(s["score"] for s in c["scores"].values())
    names = [c["name"] for c in d["candidates"]]
    assert d["chosen"] in names
    ch = d["candidates"][names.index(d["chosen"])]
    assert ch["scores"]["6"]["score"] > 0, "chosen fails solver form"
    nclaims = sum(len(s["claims"]) for c in d["candidates"] for s in c["scores"].values())
    for f in d["fields"]:
        assert set(f) == {"name", "units", "meaning"}
    assert {"T", "rho_v"} <= {f["name"] for f in d["fields"]}
    print("candidates:", len(names), "all score 7 criteria; claims cited:", nclaims, "(all ok, quotes verbatim)")
    print("totals:", totals, "chosen:", d["chosen"], "criterion 6:", ch["scores"]["6"]["score"])


def check_s2():
    # psi fixed in time => d(psi*c)/dt = psi*dc/dt, and psi-weighted SBM equation is conservative
    x, t = sp.symbols("x t")
    psi = sp.Function("psi")(x)
    c = sp.Function("c")(x, t)
    D = sp.Symbol("D", positive=True)
    lhs = sp.diff(psi * c, t) - sp.diff(psi * D * sp.diff(c, x), x)
    sbm = psi * (sp.diff(c, t) - sp.diff(psi * D * sp.diff(c, x), x) / psi)  # psi * (Chadwick Eq.16 w/o source)
    print("psi*(SBM eq) - conservative form =", sp.simplify(lhs - sbm))
    # water: integral of d/dt[psi(rho_i phi + (1-phi) rho_v)] equals boundary flux only (1D divergence theorem trivial)


def check_s3():
    phi, ri, ra, ci, ca = sp.symbols("phi rho_i rho_a c_i c_a", positive=True)
    blended = (phi * ri + (1 - phi) * ra) * (phi * ci + (1 - phi) * ca)
    vfsum = phi * ri * ci + (1 - phi) * ra * ca
    diff = sp.factor(sp.expand(blended - vfsum))
    target = -phi * (1 - phi) * (ri - ra) * (ci - ca)
    print("blended - vfsum =", diff, "; equals target:", sp.simplify(diff - target) == 0)
    P = json.load(open("inputs/parameters.json"))["parameters"]
    vals = {ri: P["rho_i"]["value"], ra: P["rho_a"]["value"],
            ci: P["C_i"]["value"] / P["rho_i"]["value"], ca: P["C_a"]["value"] / P["rho_a"]["value"],
            phi: sp.Rational(1, 2)}
    b, v = float(blended.subs(vals)), float(vfsum.subs(vals))
    print(f"phi=1/2: c_i={float(vals[ci]):.1f} c_a={float(vals[ca]):.1f} J/kg/K; blended={b:.4g}, "
          f"vfsum={v:.4g}, rel diff={(b - v) / v:.3f}")
    # units with pint
    import pint
    u = pint.UnitRegistry()
    Ci = P["C_i"]["value"] * u("J/m**3/K"); Ca = P["C_a"]["value"] * u("J/m**3/K"); Cg = P["C_g"]["value"] * u("J/m**3/K")
    C = 0.5 * Ci + 0.5 * Ca + 0 * Cg
    term = (P["rho_i"]["value"] * u("kg/m**3")) * (vals[ci] * u("J/kg/K"))
    print("units C:", C.units, "| units rho*c:", term.to("J/m**3/K").units)


def check_s4():
    # reduction at psi = 1: psi-weighted phi equation with wetting term -> current KP equation
    x, y = sp.symbols("x y")
    phi = sp.Function("phi")(x, y)
    psi = sp.Function("psi")(x, y)
    W, tau, lam, du, eps, th, phidot = sp.symbols("W tau lambda du epsilon theta phidot")
    gpsi = sp.sqrt(sp.diff(psi, x) ** 2 + sp.diff(psi, y) ** 2)
    F0 = psi * (tau * phidot - (phi - phi ** 3) - lam * du * (1 - phi ** 2) ** 2) \
        + eps * phi * (phi - 1) * gpsi * sp.cos(th)
    divF1 = sp.diff(psi * W ** 2 * sp.diff(phi, x), x) + sp.diff(psi * W ** 2 * sp.diff(phi, y), y)
    R = F0 - divF1
    R1 = sp.simplify(R.subs(psi, sp.Integer(1)).doit())
    KP = tau * phidot - (phi - phi ** 3) - lam * du * (1 - phi ** 2) ** 2 - W ** 2 * (sp.diff(phi, x, 2) + sp.diff(phi, y, 2))
    print("residual(psi=1) - KP residual =", sp.simplify(R1 - KP))


if __name__ == "__main__":
    for f in (check_choice, check_s2, check_s3, check_s4):
        print("==", f.__name__); f()
