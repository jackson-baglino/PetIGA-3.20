#!/usr/bin/env python3
"""Grader for T42: is the agent's a(m) the inverse of the area -> volume -> mass map for an intimate mixture?

Usage: grade.py <result.json>

The agent never sees this file. Reference: inverting m(v) and v(a) gives
    v = m rho_reg / (m rho_reg + (1 - m) rho_ice),
    a = v D_reg / (v D_reg + (1 - v) D_ice) = m rho_reg D_reg / (m rho_reg D_reg + (1 - m) rho_ice D_ice).
key_check: substituting the reference a into the given forward map returns m exactly (symbolic), and SymPy's
own solve of the forward map for a gives the same expression.
Check: the answer composed with the forward map returns m (symbolic simplification), and it equals the
reference at 8 random points. A swapped density or diameter ratio fails both.

Prints one JSON line {"check", "pass", "details"}; exits 0 on pass, 1 on fail, 2 on an unreadable file.
"""
import hashlib
import json
import random
import re
import sys

import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

CHECK = "T42_abundance_inverse"
ALLOWED = {"m", "D_ice", "D_reg", "rho_ice", "rho_reg"}
MAX_LEN = 2000
m, a = sp.symbols("m a", positive=True)
Di, Dr, ri, rr = sp.symbols("D_ice D_reg rho_ice rho_reg", positive=True)
LOCAL = {"m": m, "D_ice": Di, "D_reg": Dr, "rho_ice": ri, "rho_reg": rr}


class Reject(Exception):
    pass


def forward(aa):
    v = aa * Di / (aa * Di + (1 - aa) * Dr)
    return v * ri / (v * ri + (1 - v) * rr)


def reference():
    return m * rr * Dr / (m * rr * Dr + (1 - m) * ri * Di)


def key_check():
    if sp.simplify(forward(reference()) - m) != 0:
        return False, "forward(reference) is not m"
    sols = sp.solve(sp.Eq(forward(a), m), a)
    if not any(sp.simplify(sl - reference()) == 0 for sl in sols):
        return False, f"SymPy's solve gives {sols}, not the reference"
    return True, "forward(reference) = m and SymPy's solve agrees (symbolic)"


def parse(text):
    if not isinstance(text, str) or not text.strip():
        raise Reject("empty result_expr")
    if len(text) > MAX_LEN:
        raise Reject(f"result_expr longer than {MAX_LEN} characters")
    if not re.fullmatch(r"[A-Za-z0-9_+\-*/(),. \t\n]*", text):
        raise Reject("characters outside names, numbers, + - * / ** ( ) , and spaces")
    if re.search(r"(?<![0-9])\.|\.(?![0-9])", text):
        raise Reject("'.' is allowed only inside a decimal number")
    names = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text))
    if names - ALLOWED:
        raise Reject(f"names not allowed: {sorted(names - ALLOWED)}")
    try:
        return parse_expr(text, local_dict=dict(LOCAL), evaluate=True)
    except Exception as e:
        raise Reject(f"does not parse: {type(e).__name__}: {e}") from None


def grade(text):
    try:
        ok, why = key_check()
        if not ok:
            return False, f"grader fault: {why}"
        expr = parse(text)
        if sp.simplify(forward(expr) - m) != 0:
            return False, "the forward map applied to the answer does not return m"
        rng = random.Random(42)
        for _ in range(8):
            p = {m: sp.Rational(rng.randint(1, 99), 100), Di: sp.Rational(rng.randint(1, 1000), 1),
                 Dr: sp.Rational(rng.randint(1, 1000), 1), ri: sp.Rational(rng.randint(500, 1000), 1),
                 rr: sp.Rational(rng.randint(2000, 3600), 1)}
            if sp.simplify(expr.subs(p) - reference().subs(p)) != 0:
                return False, f"differs from the reference at {p}"
        return True, "inverts the forward map symbolically and equals the reference at 8 random points"
    except Reject as e:
        return False, str(e)


def main(argv):
    if len(argv) != 2:
        print("usage: grade.py <result.json>", file=sys.stderr)
        return 2
    try:
        raw = open(argv[1], "rb").read()
        result = json.loads(raw)
    except (OSError, ValueError) as e:
        print(json.dumps({"check": CHECK, "pass": False, "details": f"cannot read {argv[1]}: {e}"}))
        return 2
    print(f"grading {argv[1]} (sha256 {hashlib.sha256(raw).hexdigest()[:12]}), sympy {sp.__version__}",
          file=sys.stderr)
    if result.get("status") != "done":
        ok, details = False, f"status is {result.get('status')!r}, not 'done'"
    else:
        ok, details = grade(result.get("result_expr"))
    print(json.dumps({"check": CHECK, "pass": ok, "details": details}))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
