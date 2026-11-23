#!/usr/bin/env python3
"""Grader for T41: is the agent's omega the s = 0 closed form of Hapke's equivalent-slab albedo?

Usage: grade.py <result.json>

The agent never sees this file. Its answer is untrusted text, so only the allowed names, numbers and
arithmetic are accepted before SymPy parses it.

Reference: with s = 0, r_i = (1 - 1)/(1 + 1) = 0 and Theta = exp(-alpha*Dm), so
    omega = S_e + (1 - S_e)(1 - S_i) E / (1 - S_i E),  E = exp(-(4 pi k / lam) * (2/3)(n^2 - (n^2-1)^(3/2)/n) D).
key_check: the reference equals the given system after SymPy takes the limit s -> 0+ of r_i and Theta
(symbolic), so the key does not rest on hand algebra.
Check: at 8 random physical points (n in [1.2, 1.4], k log-uniform in [1e-7, 1e-2], lam in [1, 2.6] um,
D log-uniform in [10, 1000] um) the answer equals the reference to a relative 1e-9 (30-digit evaluation).
A kept r_i, a lost factor 2/3, 4 pi or a sign error changes the value by far more than that.

Prints one JSON line {"check", "pass", "details"}; exits 0 on pass, 1 on fail, 2 on an unreadable file.
"""
import hashlib
import json
import random
import re
import sys

import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

CHECK = "T41_hapke_ssa_s0"
ALLOWED = {"n", "k", "lam", "D", "pi", "exp", "sqrt"}
MAX_LEN = 3000
n, k, lam, D, s = sp.symbols("n k lam D s", positive=True)
LOCAL = {"n": n, "k": k, "lam": lam, "D": D, "pi": sp.pi, "exp": sp.exp, "sqrt": sp.sqrt}


class Reject(Exception):
    pass


def parts():
    S_e = sp.Rational(1, 20) + ((n - 1)**2 + k**2) / ((n + 1)**2 + k**2)
    S_i = sp.Rational(507, 500) - 4 / (n * (n + 1)**2)
    alpha = 4 * sp.pi * k / lam
    Dm = sp.Rational(2, 3) * (n**2 - (n**2 - 1)**sp.Rational(3, 2) / n) * D
    return S_e, S_i, alpha, Dm


def reference():
    S_e, S_i, alpha, Dm = parts()
    E = sp.exp(-alpha * Dm)
    return S_e + (1 - S_e) * (1 - S_i) * E / (1 - S_i * E)


def key_check():
    S_e, S_i, alpha, Dm = parts()
    r_i = (1 - sp.sqrt(alpha / (alpha + s))) / (1 + sp.sqrt(alpha / (alpha + s)))
    r0 = sp.limit(r_i, s, 0, "+")
    if sp.simplify(r0) != 0:
        return False, f"limit of r_i at s -> 0+ is {r0}, not 0"
    E_s = sp.exp(-sp.sqrt(alpha * (alpha + s)) * Dm)
    theta0 = sp.limit((r_i + E_s) / (1 + r_i * E_s), s, 0, "+")
    omega0 = S_e + (1 - S_e) * (1 - S_i) * theta0 / (1 - S_i * theta0)
    if sp.simplify(omega0 - reference()) != 0:
        return False, "reference differs from the s -> 0+ limit of the given system"
    return True, "reference equals the s -> 0+ limit of the given system (symbolic)"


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


def points(nsamp=8):
    rng = random.Random(41)
    for _ in range(nsamp):
        yield {n: sp.Float(rng.uniform(1.2, 1.4), 30), k: sp.Float(10**rng.uniform(-7, -2), 30),
               lam: sp.Float(rng.uniform(1.0e-6, 2.6e-6), 30), D: sp.Float(10**rng.uniform(-5, -3), 30)}


def grade(text):
    try:
        ok, why = key_check()
        if not ok:
            return False, f"grader fault: {why}"
        expr = parse(text)
        ref = reference()
        worst = 0
        for p in points():
            a, b = sp.N(expr.subs(p), 30), sp.N(ref.subs(p), 30)
            if not a.is_number or a.free_symbols:
                raise Reject(f"does not reduce to a number at a sample point (left: {a})")
            worst = max(worst, abs(float((a - b) / b)))
        if worst > 1e-9:
            return False, f"differs from the reference: worst relative difference {worst:.3e} over 8 samples"
        return True, f"equals the reference at 8 random physical points (worst relative difference {worst:.1e})"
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
