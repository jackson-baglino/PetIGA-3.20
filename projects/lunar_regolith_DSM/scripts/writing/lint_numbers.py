#!/usr/bin/env python3
"""Fail on any number in a LaTeX document's prose that does not come from facts.json.

    lint_numbers.py <file.tex> [<more.tex> ...] --facts <facts.json>

Every number in the body text must be \\Fact{key} (a value with a recorded source).
Numbers inside math, \\cite, \\ref, \\label, graphics options and tabular column
specs are ignored. \\Lit{...} marks a number that is deliberately not a fact (a
year in a title, "Section 2"); it passes, but every use is listed for the reviewer.

Fails (exit 1) on:
  - a bare number in prose (digits, with or without a decimal point or exponent);
  - \\Fact{key} where key is not in facts.json.
Reports, without failing: facts never used, and each \\Lit use.
Prints what it read and the failing lines, never whole paragraphs.
"""
import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import texlib  # noqa: E402
from facts_to_tex import load_facts  # noqa: E402

NUMBER = re.compile(r"(?<![A-Za-z\\])\d+(?:[.,]\d+)*")
LIT = re.compile(r"\\Lit\{([^}]*)\}")


def check(tex, facts):
    b = texlib.body(tex)
    p = texlib.prose(b)
    res = {"bare": [], "unknown_facts": [], "lit": [], "facts_used": set()}
    for n, line in enumerate(p.split("\n"), 1):
        for m in NUMBER.finditer(line):
            res["bare"].append((n, m.group(0), " ".join(b.split("\n")[n - 1].split())[:100]))
    for n, key in texlib.facts_used(b):
        res["facts_used"].add(key)
        if key not in facts:
            res["unknown_facts"].append((n, key))
    for m in LIT.finditer(b):
        res["lit"].append((b[:m.start()].count("\n") + 1, m.group(1)))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tex", nargs="+")
    ap.add_argument("--facts", required=True)
    a = ap.parse_args(argv)
    facts, _ = load_facts(a.facts)
    print(f"lint_numbers: facts {a.facts} ({len(facts)} facts)")
    fail, used = False, set()
    for f in a.tex:
        r = check(Path(f).read_text(), facts)
        used |= r["facts_used"]
        print(f"  {f}: {len(r['bare'])} bare numbers, {len(r['unknown_facts'])} unknown facts, "
              f"{len(r['facts_used'])} facts used, {len(r['lit'])} \\Lit uses")
        for n, num, ctx in r["bare"]:
            print(f"    FAIL {f}:{n}: bare number {num!r} in: {ctx}")
        for n, key in r["unknown_facts"]:
            print(f"    FAIL {f}:{n}: unknown fact {key!r}")
        for n, val in r["lit"]:
            print(f"    note {f}:{n}: \\Lit{{{val}}} (not a fact; the reviewer checks it)")
        fail |= bool(r["bare"] or r["unknown_facts"])
    unused = sorted(set(facts) - used)
    if unused:
        print(f"  facts not used: {', '.join(unused)}")
    print("lint_numbers: " + ("FAIL" if fail else "PASS"))
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
