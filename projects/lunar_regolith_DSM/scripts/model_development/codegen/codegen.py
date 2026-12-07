#!/usr/bin/env python3
"""Turn a model written as data (model.json) into C kernels with an exact Jacobian.

    venv_workflows/bin/python scripts/model_development/codegen/codegen.py <model.json> --out src/generated/
    venv_workflows/bin/python scripts/model_development/codegen/codegen.py <model.json> --out src/generated/ --check

Writes, for a model named <name>:
  <out>/gen_<name>.c        F0, F1 and their exact derivatives (sympy.diff, sympy.cse, C99 printer), the
                            contract maps, bounds and test ranges, and `const GenModel gen_model_<name>`;
  <out>/gen_<name>_contract.py   to_contract / from_contract for test scripts (numpy only);
  <out>/gen_registry.c      the list of every gen_*.c model in <out>, rebuilt from the files present.
The C file's header holds the sha256 of model.json and the model text itself. --check regenerates in memory
and exits 1 if any of the three files differs from what is on disk. Format: model.schema.json.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

import sympy as sp
from sympy.printing.c import C99CodePrinter
from sympy.printing.numpy import NumPyPrinter

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exprparse import Reject, check_name, parse  # noqa: E402
from schema_check import validate  # noqa: E402

HERE = Path(__file__).resolve().parent
SCHEMA = HERE / "model.schema.json"
CONTRACT = ("ice_fraction", "gas_fraction", "T", "rho_v")
GEOMETRY_NAMES = ("pore_mask", "psi")
XYZ = "xyz"


# ---------------------------------------------------------------------------------------------------------------
# Building the symbolic model
# ---------------------------------------------------------------------------------------------------------------
class Model:
    """Parsed model: sympy expressions over internal symbols that map one to one onto C array entries."""

    def __init__(self, data):
        validate(data, json.loads(SCHEMA.read_text()))
        self.data = data
        self.name = data["name"]
        self.fields = [f["name"] for f in data["fields"]]
        self.aux = [a["name"] for a in data["aux"]]
        self.params = [p["name"] for p in data["params"]]
        nf = len(self.fields)
        # The gridded grain geometry (1 = pore space, 0 = grain). Its name is 'pore_mask' for the clean-slate run
        # (2026-11-25: the user asked that the agents never see the name of a diffuse-domain field) and 'psi'
        # for the models before it; exactly one of the two.
        geo = [n for n in GEOMETRY_NAMES if n in self.aux]
        if len(geo) != 1:
            raise Reject("aux must contain the grain geometry as exactly one of " + " or ".join(GEOMETRY_NAMES) +
                         " (1 = pore space, 0 = grain)")
        self.geometry = geo[0]
        declared = self.fields + self.aux + self.params + [f["name"] for f in data.get("functions", [])]
        for n in declared:
            check_name(n)
        derived = [f"{u}_t" for u in self.fields] + [f"grad_{u}_{c}" for u in self.fields + self.aux for c in XYZ]
        seen = {}
        for n in declared + derived:
            if n in seen:
                raise Reject(f"name {n!r} is declared twice (or collides with a derived name such as u_t, grad_u_x)")
            seen[n] = True

        # Internal symbols; names start with '__' so they cannot meet a model name, and the printers map them
        # onto C array entries.
        R = dict(real=True)
        self.u = [sp.Symbol(f"__u{i}", **R) for i in range(nf)]
        self.ut = [sp.Symbol(f"__ut{i}", **R) for i in range(nf)]
        self.g = [[sp.Symbol(f"__g{i}_{m}", **R) for m in range(3)] for i in range(nf)]
        self.a = [sp.Symbol(f"__a{k}", **R) for k in range(len(self.aux))]
        self.ga = [[sp.Symbol(f"__ga{k}_{m}", **R) for m in range(3)] for k in range(len(self.aux))]
        self.p = [sp.Symbol(f"__p{k}", **R) for k in range(len(self.params))]
        self.X = [sp.Symbol(f"__X{m}", **R) for m in range(3)]
        self.t = sp.Symbol("__t", **R)
        self.c = [sp.Symbol(f"__c{k}", **R) for k in range(4)]
        self.cmap = {}
        for i in range(nf):
            self.cmap[self.u[i]] = f"u[{i}]"
            self.cmap[self.ut[i]] = f"ut[{i}]"
            for m in range(3):
                self.cmap[self.g[i][m]] = f"gu[{3 * i + m}]"
        for k in range(len(self.aux)):
            self.cmap[self.a[k]] = f"aux[{k}]"
            for m in range(3):
                self.cmap[self.ga[k][m]] = f"gaux[{3 * k + m}]"
        for k in range(len(self.params)):
            self.cmap[self.p[k]] = f"par[{k}]"
        for m in range(3):
            self.cmap[self.X[m]] = f"X[{m}]"
        self.cmap[self.t] = "t"
        for k in range(4):
            self.cmap[self.c[k]] = f"c[{k}]"

        base = {"x": self.X[0], "y": self.X[1], "z": self.X[2], "t": self.t}
        base.update({n: s for n, s in zip(self.params, self.p)})
        base.update({n: s for n, s in zip(self.aux, self.a)})
        for k, n in enumerate(self.aux):
            base.update({f"grad_{n}_{c}": self.ga[k][m] for m, c in enumerate(XYZ)})
        # Scope of field equations and functions.
        full = dict(base)
        full.update({n: s for n, s in zip(self.fields, self.u)})
        full.update({f"{n}_t": s for n, s in zip(self.fields, self.ut)})
        for i, n in enumerate(self.fields):
            full.update({f"grad_{n}_{c}": self.g[i][m] for m, c in enumerate(XYZ)})

        # Functions, each kept as one named intermediate (2026-11-26): the generated C computes each function once
        # and differentiates by the chain rule, so code size and generation time grow with the number of
        # functions, not with their inlined size (run 3's 5-field, 48-function model did not finish generating in
        # 10 minutes when every function was substituted into the equations). The inlined forms (functions,
        # F0, F1) are built only on request.
        self.fsym = []
        symscope = dict(full)
        for k, f in enumerate(data.get("functions", [])):
            e = parse(f["expr"], symscope, f"function {f['name']}")
            sym = sp.Symbol(f"__f{k}", **R)
            self.fsym.append((sym, e))
            symscope[f["name"]] = sym
            self.cmap[sym] = f"f{k}"

        # Equations.
        eqs = data["equations"]
        if set(eqs) != set(self.fields):
            raise Reject(f"equations must have exactly one entry per field: missing {sorted(set(self.fields) - set(eqs))}"
                         f", extra {sorted(set(eqs) - set(self.fields))}")
        self.F0s, self.F1s = [], []
        for n in self.fields:
            eq = eqs[n]
            self.F0s.append(parse(eq["F0"], symscope, f"{n}.F0"))
            self.F1s.append([parse(s, symscope, f"{n}.F1{c}") for s, c in zip(self._f1_strings(n, eq), XYZ)])

        # Contract maps (no derivatives allowed).
        nograd = {**base, **{n: s for n, s in zip(self.fields, self.u)}}
        nograd = {k: v for k, v in nograd.items() if not k.startswith("grad_")}
        # functions that use no gradient (directly or through other functions), inlined for the contract maps
        allowed, fsyms_ok, fun_nograd, inl = set(nograd.values()), set(), {}, {}
        for (sym, e), fd in zip(self.fsym, data.get("functions", [])):
            if e.free_symbols <= allowed | fsyms_ok:
                fsyms_ok.add(sym)
                inl[sym] = e.xreplace(inl)
                fun_nograd[fd["name"]] = inl[sym]
        self.to_c = [parse(data["to_contract"][q], {**nograd, **fun_nograd}, f"to_contract.{q}") for q in CONTRACT]
        fc_scope = {k: v for k, v in base.items() if not k.startswith("grad_")}
        for q, s in zip(CONTRACT, self.c):
            if q in fc_scope:
                raise Reject(f"from_contract: contract name {q!r} collides with a param or aux name")
            fc_scope[q] = s
        fc = data["from_contract"]
        if set(fc) != set(self.fields):
            raise Reject(f"from_contract must give every field: missing {sorted(set(self.fields) - set(fc))}, "
                         f"extra {sorted(set(fc) - set(self.fields))}")
        self.from_c = [parse(fc[n], fc_scope, f"from_contract.{n}") for n in self.fields]
        # Inside the grain (psi = 0) a field may take a stated value instead of the pore map (2026-11-24: the
        # pore map phi = ice_fraction/psi is 0/0 there, and the expression language has no conditional).
        self.grain = {}
        for f in data["fields"]:
            if "grain_value" in f:
                self.grain[f["name"]] = parse(str(f["grain_value"]), fc_scope, f"fields.{f['name']}.grain_value")
        self.psi_index = self.aux.index(self.geometry)

        # Bounds and test ranges: expressions in params only.
        pscope = {n: s for n, s in zip(self.params, self.p)}
        self.test_lo, self.test_hi, self.rate, self.lo, self.hi = [], [], [], [], []
        for f in data["fields"]:
            lo, hi = (self._num(v, pscope, f"{f['name']}.test_range") for v in f["test_range"])
            self.test_lo.append(lo)
            self.test_hi.append(hi)
            self.rate.append(self._num(f["rate_scale"], pscope, f"{f['name']}.rate_scale")
                             if "rate_scale" in f else sp.Rational(1, 1000) * (hi - lo))
            b = f.get("bounds")
            self.lo.append(self._num(b[0], pscope, f"{f['name']}.bounds") if b else -sp.oo)
            self.hi.append(self._num(b[1], pscope, f"{f['name']}.bounds") if b else sp.oo)
        if data.get("compare_with") == "A1" and self.fields != ["phi", "T", "rho_v"]:
            raise Reject("compare_with A1 needs the fields phi, T, rho_v in that order")

    def _inline_map(self):
        if not hasattr(self, "_inl"):
            inl = {}
            for sym, e in self.fsym:
                inl[sym] = e.xreplace(inl)
            self._inl = inl
        return self._inl

    @property
    def functions(self):
        """{name: inlined expression}, built on request (tests and checks; the generator does not need it)."""
        inl = self._inline_map()
        return {fd["name"]: inl[sym] for (sym, _), fd in zip(self.fsym, self.data.get("functions", []))}

    @property
    def F0(self):
        inl = self._inline_map()
        return [e.xreplace(inl) for e in self.F0s]

    @property
    def F1(self):
        inl = self._inline_map()
        return [[e.xreplace(inl) for e in row] for row in self.F1s]

    def _f1_strings(self, n, eq):
        has_vec = "F1" in eq
        has_cmp = any(k in eq for k in ("F1x", "F1y", "F1z"))
        if has_vec and has_cmp:
            raise Reject(f"{n}: give F1 or F1x/F1y/F1z, not both")
        if has_cmp:
            return [eq.get(f"F1{c}", "0") for c in XYZ]
        v = eq.get("F1", "0")
        if isinstance(v, list):
            return list(v) + ["0"] * (3 - len(v))
        if re.search(r"\bgrad_[A-Za-z0-9_]+_i\b", v):
            return [re.sub(r"\b(grad_[A-Za-z0-9_]+)_i\b", rf"\1_{c}", v) for c in XYZ]
        if v.strip() == "0":
            return ["0", "0", "0"]
        raise Reject(f"{n}: a single-string F1 must use grad_<name>_i for the component (or give a list)")

    @staticmethod
    def _num(v, scope, where):
        if isinstance(v, (int, float)):
            return sp.Float(repr(float(v)), 17) if isinstance(v, float) else sp.Integer(v)
        return parse(v, scope, where)


# ---------------------------------------------------------------------------------------------------------------
# Printing
# ---------------------------------------------------------------------------------------------------------------
class CPrinter(C99CodePrinter):
    def __init__(self, cmap):
        super().__init__()
        self.cmap = cmap

    def _print_Symbol(self, s):
        if s in self.cmap:
            return self.cmap[s]
        return super()._print_Symbol(s)

    def _print_Heaviside(self, e):
        # Step at a kink: 0 at the kink itself (as A1's Jacobian: "above = phi_ac > air_lim").
        return f"(({self._print(e.args[0])}) > 0.0 ? 1.0 : 0.0)"

    def _print_Pow(self, e):
        b, x = e.base, e.exp
        if x.is_Integer and 1 < abs(int(x)) <= 4:
            s = "*".join([f"({self._print(b)})"] * abs(int(x)))
            return f"({s})" if x > 0 else f"(1.0/({s}))"
        if x == -1:
            return f"(1.0/({self._print(b)}))"
        return super()._print_Pow(e)

    def _print_Infinity(self, e):
        return "PETSC_INFINITY"

    def _print_NegativeInfinity(self, e):
        return "PETSC_NINFINITY"


def c_block(exprs, outs, cmap, indent="    "):
    """C statements computing exprs into the output names, with common subexpressions shared."""
    pr = CPrinter(cmap)
    syms = sp.numbered_symbols("__s")
    repl, red = sp.cse(exprs, symbols=syms, optimizations="basic", order="canonical")
    lines = []
    for s, e in repl:
        pr.cmap[s] = s.name.replace("__s", "s")
        lines.append(f"{indent}const PetscReal {pr.cmap[s]} = {pr.doprint(e)};")
    for o, e in zip(outs, red):
        lines.append(f"{indent}{o} = {pr.doprint(e)};")
    return lines


def jacobian_terms(M):
    """[(output name, expression)] for every nonzero derivative of the inlined equations, in a fixed order. The
    reference the generated chain-rule Jacobian (jacobian_chain_terms) is tested against; not used to generate."""
    nf = len(M.fields)
    out = []

    class _M:
        F0, F1, u, ut, g = M.F0, M.F1, M.u, M.ut, M.g
    M = _M
    for i in range(nf):
        for j in range(nf):
            out.append((f"J0u[{i * nf + j}]", sp.diff(M.F0[i], M.u[j])))
            out.append((f"J0ut[{i * nf + j}]", sp.diff(M.F0[i], M.ut[j])))
            for m in range(3):
                out.append((f"J0g[{(i * nf + j) * 3 + m}]", sp.diff(M.F0[i], M.g[j][m])))
    for i in range(nf):
        for l in range(3):
            for j in range(nf):
                k = (i * 3 + l) * nf + j
                out.append((f"J1u[{k}]", sp.diff(M.F1[i][l], M.u[j])))
                out.append((f"J1ut[{k}]", sp.diff(M.F1[i][l], M.ut[j])))
                for m in range(3):
                    out.append((f"J1g[{k * 3 + m}]", sp.diff(M.F1[i][l], M.g[j][m])))
    return [(o, e) for o, e in out if e != 0]


def jac_vars(M):
    """[(variable symbol, label)] the Jacobian differentiates by: u_j, ut_j, (grad u_j)_m."""
    out = []
    for j in range(len(M.fields)):
        out += [(M.u[j], f"u{j}"), (M.ut[j], f"ut{j}")] + [(M.g[j][m], f"g{j}_{m}") for m in range(3)]
    return out


class _ConstPow(sp.Function):
    """base**exp with an exponent that holds no unknown, differentiated as exp*base**(exp - 1)*d(base) (2026-11-29).
    SymPy differentiates a power with a symbolic exponent as base**exp*exp*d(base)/base, which is 0/0 where the
    base is 0 although the derivative is finite there: run 3's grain sharpening (2 Min(Max(psi_s, 0), 1/2))**m,
    m = ell_s/xi_g, gave NaN in the Jacobian inside every grain (and its mirror at psi_s = 1 in the pore)."""

    def fdiff(self, argindex=1):
        b, e = self.args
        if argindex == 1:
            return e * _ConstPow(b, e - 1)
        return _ConstPow(b, e) * sp.log(b)


def safe_diff(expr, v, unknowns):
    """d expr / d v, with each power whose exponent holds none of `unknowns` differentiated as e*b**(e - 1)*b'."""
    def mark(x):
        return x.replace(lambda y: y.is_Pow and not y.exp.is_Number and not (y.exp.free_symbols & unknowns),
                         lambda y: _ConstPow(y.base, y.exp))
    d = sp.diff(mark(expr), v)
    return d.replace(lambda y: isinstance(y, _ConstPow), lambda y: sp.Pow(y.args[0], y.args[1]))


def chain(M):
    """The chain-rule form of the Jacobian (2026-11-26).
    Returns (fdefs, ddefs, deriv): fdefs [(f_k, expr)] in order; ddefs [(d f_k/d v symbol, expr)] in order; and
    deriv(F, v), the total derivative of an expression F (in base symbols and the f_k) with respect to the variable
    v, written in base symbols, f_k and the d symbols (0 when F does not depend on v)."""
    vars_ = jac_vars(M)
    fset = {f for f, _ in M.fsym}

    def unknowns():
        # the variables, and the functions that depend on one (a function of parameters only, such as
        # m = ell_s/xi_g, is a constant here)
        return {v for v, _ in vars_} | {g for g, dg in deps.items() if dg}
    deps, dsym, ddefs = {}, {}, []
    for k, (f, e) in enumerate(M.fsym):
        direct = {v for v, _ in vars_ if v in e.free_symbols}
        via = set()
        for g in e.free_symbols & fset:
            via |= deps[g]
        deps[f] = direct | via
        for v, lab in vars_:
            if v not in deps[f]:
                continue
            d = safe_diff(e, v, unknowns()) if v in direct else sp.Integer(0)
            for g in sorted(e.free_symbols & fset, key=lambda x: x.name):
                if v in deps[g]:
                    d += safe_diff(e, g, unknowns()) * dsym[(g, v)]
            ds = sp.Symbol(f"__d{k}_{lab}", real=True)
            M.cmap[ds] = f"d{k}_{lab}"
            dsym[(f, v)] = ds
            ddefs.append((ds, d))

    def deriv(F, v):
        d = safe_diff(F, v, unknowns()) if v in F.free_symbols else sp.Integer(0)
        for g in sorted(F.free_symbols & fset, key=lambda x: x.name):
            if v in deps[g]:
                d += safe_diff(F, g, unknowns()) * dsym[(g, v)]
        return d
    return list(M.fsym), ddefs, deriv


def jacobian_chain_terms(M):
    """(fdefs, ddefs, [(output name, expression)]): every Jacobian entry that is not identically zero, in the
    order of jacobian_terms, by the chain rule, with the function and derivative definitions it may use."""
    fdefs, ddefs, deriv = chain(M)
    nf = len(M.fields)
    out = []
    for i in range(nf):
        for j in range(nf):
            out.append((f"J0u[{i * nf + j}]", deriv(M.F0s[i], M.u[j])))
            out.append((f"J0ut[{i * nf + j}]", deriv(M.F0s[i], M.ut[j])))
            for m in range(3):
                out.append((f"J0g[{(i * nf + j) * 3 + m}]", deriv(M.F0s[i], M.g[j][m])))
    for i in range(nf):
        for l in range(3):
            for j in range(nf):
                k = (i * 3 + l) * nf + j
                out.append((f"J1u[{k}]", deriv(M.F1s[i][l], M.u[j])))
                out.append((f"J1ut[{k}]", deriv(M.F1s[i][l], M.ut[j])))
                for m in range(3):
                    out.append((f"J1g[{k * 3 + m}]", deriv(M.F1s[i][l], M.g[j][m])))
    return fdefs, ddefs, [(o, e) for o, e in out if e != 0]


def needed(defs, exprs):
    """The definitions (in order) that the expressions use, directly or through other definitions."""
    want = set().union(*(e.free_symbols for e in exprs)) if exprs else set()
    keep = []
    for sym, e in reversed(defs):
        if sym in want:
            keep.append((sym, e))
            want |= e.free_symbols
    return list(reversed(keep))


def def_lines(defs, cmap, indent="    "):
    """One C statement per definition, in order (each is small: functions are not inlined)."""
    pr = CPrinter(cmap)
    return [f"{indent}const PetscReal {cmap[sym]} = {pr.doprint(e)};" for sym, e in defs]


def generate_c(M, text, sha):
    nf, na, npar = len(M.fields), len(M.aux), len(M.params)
    name = M.name
    body = []
    esc = text.replace("*/", "* /")
    body.append("/* Generated by scripts/model_development/codegen/codegen.py. Do not edit; regenerate.")
    body.append(f" * GEN_MODEL_NAME: {name}")
    body.append(f" * model.json sha256: {sha}")
    body.append(f" * sympy {sp.__version__}")
    body.append(" * Weak residual of field i at a quadrature point: N_a F0_i + sum_l dN_a/dx_l F1_il.")
    body.append(" * model.json:")
    for line in esc.splitlines():
        body.append(" *   " + line.rstrip())
    body.append(" */")
    body.append('#include "gen_model.h"')
    body.append("")

    # Parameters.
    body.append("static void FillParams(const AppCtx *user, PetscReal *par)")
    body.append("{")
    body.append("    (void)user;")
    for k, p in enumerate(M.data["params"]):
        if "from" in p:
            body.append(f"    par[{k}] = user->{p['from']};")
        elif "condition" in p or "resolution" in p:     # no value: set with -gen_<name> (the driver checks)
            body.append(f"    par[{k}] = (PetscReal)NAN;")
        else:
            body.append(f"    par[{k}] = {float(p['value'])!r};")
    # A resolution parameter whose value rule (resolution.choice) uses only parameters with fixed values gets that
    # rule as its default; a -gen_<name> option still overrides it (2026-11-30: run 3's repair added eps_g, and
    # every locked test, which sets only the lengths it knows, stopped on its missing value).
    fixed = {n: k for k, (n, p) in enumerate(zip(M.params, M.data["params"]))
             if not ("from" in p or "condition" in p or "resolution" in p)}
    for k, p in enumerate(M.data["params"]):
        choice = (p.get("resolution") or {}).get("choice")
        if not choice:
            continue
        try:
            e = sp.sympify(choice, locals={n: sp.Symbol(n) for n in M.params})
        except (sp.SympifyError, TypeError, SyntaxError):
            continue
        names = {str(x) for x in e.free_symbols}
        if names and names <= set(fixed):
            e = e.xreplace({sp.Symbol(n): sp.Symbol(f"par[{fixed[n]}]") for n in names})
            body.append(f"    par[{k}] = {sp.ccode(e)};   /* {p['name']}: its value rule {choice} (override: -gen_{p['name']}) */")
    body.append("}")
    body.append("")

    sig_in = ("const PetscReal *par, const PetscReal *X, PetscReal t, const PetscReal *u, const PetscReal *ut, "
              "const PetscReal *gu, const PetscReal *aux, const PetscReal *gaux")
    unused = "    (void)par; (void)X; (void)t; (void)u; (void)ut; (void)gu; (void)aux; (void)gaux;"

    # Residual integrands.
    body.append(f"static void Point({sig_in}, PetscReal *F0, PetscReal *F1)")
    body.append("{")
    body.append(unused)
    outs, exprs = [], []
    for i in range(nf):
        outs.append(f"F0[{i}]")
        exprs.append(M.F0s[i])
        for l in range(3):
            outs.append(f"F1[{3 * i + l}]")
            exprs.append(M.F1s[i][l])
    body += def_lines(needed(M.fsym, exprs), M.cmap)
    body += c_block(exprs, outs, M.cmap)
    body.append("}")
    body.append("")

    # Jacobian integrands.
    fdefs, ddefs, terms = jacobian_chain_terms(M)
    body.append(f"static void PointJac({sig_in},")
    body.append("                     PetscReal *J0u, PetscReal *J0ut, PetscReal *J0g,")
    body.append("                     PetscReal *J1u, PetscReal *J1ut, PetscReal *J1g)")
    body.append("{")
    body.append(unused)
    body.append(f"    for (PetscInt k = 0; k < {nf * nf}; k++) {{ J0u[k] = 0.0; J0ut[k] = 0.0; }}")
    body.append(f"    for (PetscInt k = 0; k < {nf * nf * 3}; k++) {{ J0g[k] = 0.0; J1u[k] = 0.0; J1ut[k] = 0.0; }}")
    body.append(f"    for (PetscInt k = 0; k < {nf * nf * 9}; k++) J1g[k] = 0.0;")
    if terms:
        exprs = [e for _, e in terms]
        body += def_lines(needed(fdefs + ddefs, exprs), M.cmap)
        body += c_block(exprs, [o for o, _ in terms], M.cmap)
    body.append("}")
    body.append("")

    # Contract maps.
    body.append("static void ToContract(const PetscReal *par, const PetscReal *X, const PetscReal *u, "
                "const PetscReal *aux, PetscReal *c)")
    body.append("{")
    body.append("    (void)par; (void)X; (void)u; (void)aux;")
    body += c_block(M.to_c, [f"c[{k}]" for k in range(4)], M.cmap)
    body.append("}")
    body.append("")
    body.append("static void FromContract(const PetscReal *par, const PetscReal *X, const PetscReal *c, "
                "const PetscReal *aux, PetscReal *u)")
    body.append("{")
    body.append("    (void)par; (void)X; (void)c; (void)aux;")
    body += c_block(M.from_c, [f"u[{i}]" for i in range(nf)], M.cmap)
    if M.grain:
        body.append(f"    if (aux[{M.psi_index}] == 0.0) {{   /* inside the grain: the stated grain values */")
        names = [n for n in M.fields if n in M.grain]
        body += c_block([M.grain[n] for n in names], [f"u[{M.fields.index(n)}]" for n in names], M.cmap,
                        indent="        ")
        body.append("    }")
    body.append("}")
    body.append("")
    body.append("static void Ranges(const PetscReal *par, PetscReal *lo, PetscReal *hi, PetscReal *tlo, "
                "PetscReal *thi, PetscReal *rate)")
    body.append("{")
    body.append("    (void)par;")
    outs = [f"lo[{i}]" for i in range(nf)] + [f"hi[{i}]" for i in range(nf)] + \
        [f"tlo[{i}]" for i in range(nf)] + [f"thi[{i}]" for i in range(nf)] + [f"rate[{i}]" for i in range(nf)]
    body += c_block(M.lo + M.hi + M.test_lo + M.test_hi + M.rate, outs, M.cmap)
    body.append("}")
    body.append("")

    def strs(xs):
        return "{" + ", ".join(json.dumps(x) for x in xs) + "}"

    units_f = [f["units"] for f in M.data["fields"]]
    aux_def = [repr(float(a["default"])) for a in M.data["aux"]]
    body.append(f"static const char *const field_names[{nf}] = {strs(M.fields)};")
    body.append(f"static const char *const field_units[{nf}] = {strs(units_f)};")
    body.append(f"static const char *const aux_names[{na}] = {strs(M.aux)};")
    body.append(f"static const PetscReal aux_default[{na}] = {{{', '.join(aux_def)}}};")
    if npar:
        body.append(f"static const char *const param_names[{npar}] = {strs(M.params)};")
    else:
        body.append("static const char *const *const param_names = NULL;")
    natol = getattr(M, "solver", {}).get("newton_atol")
    if natol:
        vals = ", ".join(repr(float(natol[f])) for f in M.fields)
        body.append(f"/* per-field absolute Newton tolerances, from {name}'s .solver.json: {', '.join(M.fields)} */")
        body.append(f"static const PetscReal newton_atol[{nf}] = {{{vals}}};")
    body.append("")
    body.append(f"const GenModel gen_model_{name} = {{")
    body.append(f'    "{name}", "{sha}",')
    body.append(f"    {nf}, {na}, {npar},")
    body.append("    field_names, field_units, aux_names, aux_default, param_names,")
    body.append(f'    "{M.data.get("compare_with", "")}",')
    if natol:
        body.append("    FillParams, Point, PointJac, ToContract, FromContract, Ranges,")
        body.append("    newton_atol")
    else:       # no per-field tolerances: the driver uses the SNES tolerances
        body.append("    FillParams, Point, PointJac, ToContract, FromContract, Ranges, NULL")
    body.append("};")
    return "\n".join(body) + "\n"


class PyPrinter(NumPyPrinter):
    def __init__(self, cmap):
        super().__init__({"fully_qualified_modules": True})
        self.cmap = cmap

    def _print_Symbol(self, s):
        return self.cmap.get(s, super()._print_Symbol(s))

    def _print_Max(self, e):
        out = self._print(e.args[0])
        for a in e.args[1:]:
            out = f"numpy.maximum({out}, {self._print(a)})"
        return out

    def _print_Min(self, e):
        out = self._print(e.args[0])
        for a in e.args[1:]:
            out = f"numpy.minimum({out}, {self._print(a)})"
        return out


def generate_py(M, sha):
    nf = len(M.fields)
    cmap = {}
    for i, n in enumerate(M.fields):
        cmap[M.u[i]] = f"u[{n!r}]"
    for k, n in enumerate(M.aux):
        cmap[M.a[k]] = f"aux[{n!r}]"
    for k, n in enumerate(M.params):
        cmap[M.p[k]] = f"par[{n!r}]"
    for m, c in enumerate(XYZ):
        cmap[M.X[m]] = c
    for k, q in enumerate(CONTRACT):
        cmap[M.c[k]] = f"c[{q!r}]"
    pr = PyPrinter(cmap)
    par_default = {p["name"]: (float(p["value"]) if "value" in p else None) for p in M.data["params"]}
    par_from = {p["name"]: p["from"] for p in M.data["params"] if "from" in p}
    # Only the params the contract maps actually use must be given (a setup script cannot know solver values it
    # does not need; found 2026-11-23 when the A1 contract, which uses no params, demanded all of them).
    used = set().union(*(e.free_symbols for e in list(M.to_c) + list(M.from_c) + list(M.grain.values())))
    par_needed = sorted(n for k, n in enumerate(M.params) if M.p[k] in used and par_default.get(n) is None)
    L = [f'"""Generated by scripts/model_development/codegen/codegen.py from model {M.name!r}. Do not edit.',
         "",
         f"model.json sha256: {sha}",
         "Contract maps for test scripts (numpy only). Arguments are dicts of arrays or numbers; the params the",
         "maps use whose value comes from the solver (PARAM_NEEDED) must be given in `par`.",
         '"""',
         "import numpy",
         "",
         f"NAME = {M.name!r}",
         f"SHA256 = {sha!r}",
         f"FIELDS = {tuple(M.fields)!r}",
         f"AUX = {tuple(M.aux)!r}",
         f"AUX_DEFAULT = { {a['name']: float(a['default']) for a in M.data['aux']}!r}",
         f"PARAM_DEFAULT = {par_default!r}",
         f"PARAM_FROM = {par_from!r}",
         f"PARAM_NEEDED = {tuple(par_needed)!r}",
         f"GRAIN_FIELDS = {tuple(n for n in M.fields if n in M.grain)!r}",
         f"CONTRACT = {CONTRACT!r}",
         "",
         "",
         "def _par(par):",
         "    p = dict(PARAM_DEFAULT)",
         "    p.update(par or {})",
         "    missing = sorted(k for k in PARAM_NEEDED if p.get(k) is None)",
         "    if missing:",
         "        raise ValueError(f'give the solver-side params {missing} in par')",
         "    return p",
         "",
         "",
         "def _aux(aux):",
         "    a = dict(AUX_DEFAULT)",
         "    a.update(aux or {})",
         "    return a",
         "",
         "",
         "def to_contract(u, aux=None, par=None, x=0.0, y=0.0, z=0.0):",
         '    """{contract name: value} from {field name: value}."""',
         "    aux, par = _aux(aux), _par(par)",
         "    one = 0.0 * sum(numpy.asarray(v, dtype=float) for v in list(u.values()) + list(aux.values()))",
         "    return {"]
    for q, e in zip(CONTRACT, M.to_c):
        L.append(f"        {q!r}: one + ({pr.doprint(e)}),")
    L += ["    }", "", "",
          "def from_contract(c, aux=None, par=None, x=0.0, y=0.0, z=0.0):",
          '    """{field name: value} from {contract name: value}. Where the grain geometry is 0 (inside the grain), a field with a',
          '    stated grain value takes it; elsewhere, and for fields without one, the pore map (which may be NaN',
          '    in the grain, so that a check sees it)."""',
          "    aux, par = _aux(aux), _par(par)",
          "    c = {k: numpy.asarray(v, dtype=float) for k, v in c.items()}",
          "    aux = {k: numpy.asarray(v, dtype=float) for k, v in aux.items()}",
          "    one = 0.0 * sum(list(c.values()) + list(aux.values()))",
          f"    grain = aux[{M.geometry!r}] == 0.0",
          "    with numpy.errstate(divide='ignore', invalid='ignore'):",
          "        out = {"]
    for i in range(nf):
        L.append(f"            {M.fields[i]!r}: one + ({pr.doprint(M.from_c[i])}),")
    L += ["        }"]
    for n in M.fields:
        if n in M.grain:
            L.append(f"        out[{n!r}] = numpy.where(grain, one + ({pr.doprint(M.grain[n])}), out[{n!r}])")
    L += ["    return out", ""]
    return "\n".join(L)


def generate_registry(out_dir, extra):
    """gen_registry.c from the gen_*.c files in out_dir plus `extra` ({filename: text} about to be written)."""
    names = set()
    files = {p.name: p.read_text() for p in sorted(Path(out_dir).glob("gen_*.c")) if p.name != "gen_registry.c"}
    files.update(extra)
    for fname, text in files.items():
        m = re.search(r"^ \* GEN_MODEL_NAME: ([A-Za-z0-9_]+)$", text, re.M)
        if not m:
            raise Reject(f"{fname} has no GEN_MODEL_NAME line")
        names.add(m.group(1))
    names = sorted(names)
    L = ["/* Generated by scripts/model_development/codegen/codegen.py: every model in src/generated/. Do not edit. */",
         '#include "gen_model.h"', ""]
    L += [f"extern const GenModel gen_model_{n};" for n in names]
    L += ["", "const GenModel *const gen_registry[] = {"]
    L += [f"    &gen_model_{n}," for n in names]
    L += ["    NULL", "};", ""]
    return "\n".join(L)


def build(model_path, out_dir):
    """{path: text} for the three outputs."""
    raw = Path(model_path).read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    text = raw.decode()
    M = Model(json.loads(text))
    # Solver settings that are not physics live next to the model, so the model file (and its hash) is the agents'
    # alone: <model>.solver.json, {"newton_atol": {field: value}} (2026-11-29).
    side = Path(model_path).with_suffix(".solver.json")
    M.solver = json.loads(side.read_text()) if side.exists() else {}
    na = M.solver.get("newton_atol")
    if na is not None and set(na) != set(M.fields):
        # A model whose fields changed (the full run's candidate is rewritten by the agents): keep the values of
        # the fields that still exist; a field without one uses the SNES tolerances (-1 in the descriptor).
        print(f"codegen: {side.name} names {sorted(na)}, the model has {M.fields}; fields without a value use the "
              "SNES tolerances", file=sys.stderr)
        M.solver = {**M.solver, "newton_atol": {f: na.get(f, -1.0) for f in M.fields}}
    out = Path(out_dir)
    cname = f"gen_{M.name}.c"
    ctext = generate_c(M, text, sha)
    return {
        out / cname: ctext,
        out / f"gen_{M.name}_contract.py": generate_py(M, sha),
        out / "gen_registry.c": generate_registry(out, {cname: ctext}),
    }, M


def units_report(M):
    """Warnings about unit consistency (pint). Never fatal: constants written as plain numbers have no units."""
    try:
        import pint
    except ImportError:
        return ["pint not available: units not checked"]
    ureg = pint.UnitRegistry()

    def q(s):
        # A temperature in degrees C has the dimension of a kelvin; pint's offset units cannot be multiplied, so
        # they are read as kelvin (found in the first full run, 2026-11-23, where model.json declared T in degC).
        s = re.sub(r"(degC|degree_Celsius|degrees_Celsius|°C|celsius|Celsius)", "kelvin", str(s))
        return ureg.Quantity(1, s.replace("^", "**")) if s != "1" else ureg.Quantity(1, "dimensionless")

    units = {}
    for f, s in zip(M.data["fields"], M.u):
        units[s] = q(f["units"])
    for f, s in zip(M.data["fields"], M.ut):
        units[s] = q(f["units"]) / ureg.second
    for i, f in enumerate(M.data["fields"]):
        for m in range(3):
            units[M.g[i][m]] = q(f["units"]) / ureg.meter
    for k, a in enumerate(M.data["aux"]):
        units[M.a[k]] = q(a["units"])
        for m in range(3):
            units[M.ga[k][m]] = q(a["units"]) / ureg.meter
    for p, s in zip(M.data["params"], M.p):
        units[s] = q(p["units"])
    for s in M.X:
        units[s] = ureg.Quantity(1, "meter")
    units[M.t] = ureg.Quantity(1, "second")
    warn = []

    def dims(e, where):
        if e.is_Number or e.is_NumberSymbol:        # pi (allowed by name since 2026-11-25) is a number
            return ureg.Quantity(1, "dimensionless")
        if e.is_Number:
            return ureg.Quantity(1, "dimensionless")
        if isinstance(e, sp.Symbol):
            return units[e]
        if isinstance(e, (sp.Add, sp.Max, sp.Min)):
            # zero has every unit: Max(0, rate) is consistent (2026-11-26, run 3's model)
            args = [a for a in e.args if not (a.is_Number and a == 0)] or list(e.args)
            qs = [dims(a, where) for a in args]
            nonnum = [x for a, x in zip(args, qs) if not a.is_Number] or qs
            if any(x.dimensionality != nonnum[0].dimensionality for x in qs):
                warn.append(f"{where}: terms with different units in {str(e)[:100]}: "
                            f"{sorted({str(x.dimensionality) for x in qs})}")
            return nonnum[0]
        if isinstance(e, sp.Mul):
            r = ureg.Quantity(1, "dimensionless")
            for a in e.args:
                r = r * dims(a, where)
            return r
        if isinstance(e, sp.Pow):
            b = dims(e.base, where)
            if e.exp.is_Number:
                return b ** float(e.exp)
            if not b.dimensionless:
                warn.append(f"{where}: non-numeric power of a dimensional base in {str(e)[:100]}")
            return ureg.Quantity(1, "dimensionless")
        if isinstance(e, sp.Abs):
            return dims(e.args[0], where)
        if isinstance(e, sp.Function):
            for a in e.args:
                if not dims(a, where).dimensionless:
                    warn.append(f"{where}: {type(e).__name__} of a dimensional argument {str(a)[:80]}")
            return ureg.Quantity(1, "dimensionless")
        warn.append(f"{where}: cannot take units of {type(e).__name__}")
        return ureg.Quantity(1, "dimensionless")

    # Each function's units once, in order, from its own expression (2026-11-26: walking the inlined equations
    # visited shared functions again at every use, which does not finish for a 48-function model).
    for (f, e), fd in zip(M.fsym, M.data.get("functions", [])):
        units[f] = dims(e, f"function {fd['name']}")
    for i, n in enumerate(M.fields):
        u0 = dims(M.F0s[i], f"{n}.F0")
        for l in range(3):
            if M.F1s[i][l] == 0:
                continue
            u1 = dims(M.F1s[i][l], f"{n}.F1{XYZ[l]}")
            if (u1 / ureg.meter).dimensionality != u0.dimensionality and M.F0s[i] != 0:
                warn.append(f"{n}: F1{XYZ[l]} has units {u1.units}, expected F0 units times m ({u0.units} m)")
    return warn


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("model")
    ap.add_argument("--out", required=True, help="output folder (src/generated/)")
    ap.add_argument("--check", action="store_true", help="regenerate in memory; exit 1 if anything differs")
    ap.add_argument("--strict-units", action="store_true", help="treat unit warnings as errors")
    a = ap.parse_args(argv)
    try:
        files, M = build(a.model, a.out)
    except Reject as e:
        print(f"REJECTED: {e}", file=sys.stderr)
        return 2
    warns = units_report(M)
    for w in warns:
        print(f"units warning: {w}", file=sys.stderr)
    if warns and a.strict_units:
        return 2
    if a.check:
        bad = [str(p) for p, t in files.items() if not p.exists() or p.read_text() != t]
        print(json.dumps({"model": M.name, "check": "differs" if bad else "identical", "files": bad}))
        return 1 if bad else 0
    Path(a.out).mkdir(parents=True, exist_ok=True)
    for p, t in files.items():
        p.write_text(t)
    print(json.dumps({"model": M.name, "fields": M.fields, "aux": M.aux, "params": len(M.params),
                      "written": [str(p) for p in files], "unit_warnings": len(warns)}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
