"""Whitelisted expression parser for model.json.

Mirrors `parse` in workflows/model-development/agents/beth-mathematician/tasks/_shared/blind.py:
a character whitelist, '.' only inside a decimal number, only declared names, then sympy's parse_expr with a
local dictionary. Additions here: a name may not start with '_', numbers with an exponent (2.5e-3) are
recognized before names are collected, and a small set of math functions is allowed.
"""
import re

import sympy as sp
from sympy.parsing.sympy_parser import parse_expr

MAX_LEN = 6000
# Functions an expression may call. Max/Min/Abs have kinks; their derivative is taken as a step.
FUNCTIONS = {
    "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt, "tanh": sp.tanh, "sinh": sp.sinh, "cosh": sp.cosh,
    "sin": sp.sin, "cos": sp.cos, "Abs": sp.Abs, "Max": sp.Max, "Min": sp.Min,
}
# Named constants an expression may use (2026-11-25: beta_sub = sqrt(2 pi m_w/(k_B T))/alpha_c needs pi, which a
# model could otherwise only write as a bare number the number rule refuses).
CONSTANTS = {"pi": sp.pi}
# Names no model may declare: sympy and Python names that parse_expr would otherwise resolve, the
# coordinates and time, and the function names above.
RESERVED = {"Derivative", "Integral", "Subs", "Function", "Symbol", "Lambda", "lambda", "import", "I", "E",
            "S", "N", "O", "Q", "pi", "oo", "nan", "zoo", "x", "y", "z", "t", "True", "False", "None"} \
    | set(FUNCTIONS)
NUMBER = re.compile(r"(?<![A-Za-z_0-9])(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?")
NAME = re.compile(r"[A-Za-z_][A-Za-z_0-9]*")


class Reject(Exception):
    """An expression or model that does not meet the rules."""


def check_name(name, what="name"):
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name):
        raise Reject(f"{what} {name!r} is not a name ([A-Za-z][A-Za-z0-9_]*)")
    if name in RESERVED:
        raise Reject(f"{what} {name!r} is reserved")


def names_in(text):
    """The names an expression uses (numbers, including their exponents, removed first)."""
    return set(NAME.findall(NUMBER.sub(" ", text)))


def parse(text, symbols, where="expression"):
    """Parse text with only the names in `symbols` ({name: sympy object}) and FUNCTIONS."""
    if not isinstance(text, str) or not text.strip():
        raise Reject(f"{where}: empty expression")
    if len(text) > MAX_LEN:
        raise Reject(f"{where}: longer than {MAX_LEN} characters")
    if not re.fullmatch(r"[A-Za-z0-9_+\-*/(),. \t\n]*", text):
        raise Reject(f"{where}: characters outside names, numbers, + - * / ** ( ) , and spaces")
    stripped = NUMBER.sub(" ", text)
    if "." in stripped:
        raise Reject(f"{where}: '.' is allowed only inside a decimal number")
    names = names_in(text)
    under = sorted(n for n in names if n.startswith("_"))
    if under:
        raise Reject(f"{where}: names starting with '_' are not allowed: {under}")
    unknown = names - set(symbols) - set(FUNCTIONS) - set(CONSTANTS)
    if unknown:
        raise Reject(f"{where}: undeclared names {sorted(unknown)}")
    local = dict(FUNCTIONS)
    local.update(CONSTANTS)
    local.update(symbols)
    try:
        e = parse_expr(text, local_dict=local, global_dict={"Integer": sp.Integer, "Float": sp.Float,
                                                            "Rational": sp.Rational, "Symbol": sp.Symbol},
                       evaluate=True)
    except Exception as exc:  # a parse error is the model's fault
        raise Reject(f"{where}: does not parse: {type(exc).__name__}: {exc}") from None
    if not isinstance(e, sp.Expr):
        raise Reject(f"{where}: not a scalar expression")
    bad = [f for f in e.atoms(sp.Function) if type(f) not in FUNCTIONS.values()]
    if bad:
        raise Reject(f"{where}: functions outside the whitelist: {sorted(str(b) for b in bad)}")
    return e
