#!/usr/bin/env python3
"""Check that the body of a LaTeX paper ends within a page limit.

    check_pages.py <main.aux> [--max 4] [--log main.log]

The body ends at \\label{endofbody}, placed right after the last sentence of the
Conclusion (before the references and any disclosure). The label's page is read
from the .aux file that LaTeX writes; with hyperref the entry is
\\newlabel{endofbody}{{...}{PAGE}...}. With --log, the total page count from
"Output written on ... (N pages" is printed too. Fails (exit 1) when the label is
missing or its page is above --max.
"""
import argparse
import re
import sys
from pathlib import Path

LABEL = re.compile(r"\\newlabel\{endofbody\}\{\{[^}]*\}\{(\d+)\}")
OUTPUT = re.compile(r"Output written on .*?\((\d+) pages?")


def body_page(aux_text):
    m = LABEL.search(aux_text)
    return int(m.group(1)) if m else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("aux")
    ap.add_argument("--max", type=int, default=4)
    ap.add_argument("--log")
    a = ap.parse_args(argv)
    page = body_page(Path(a.aux).read_text())
    total = None
    if a.log:
        m = OUTPUT.search(Path(a.log).read_text(errors="replace"))
        total = int(m.group(1)) if m else None
    print(f"check_pages: aux {a.aux}; body ends on page {page}; limit {a.max}"
          + (f"; total pages {total}" if a.log else ""))
    if page is None:
        print("check_pages: FAIL (no \\label{endofbody} in the .aux; place it after the Conclusion)")
        return 1
    print("check_pages: " + ("PASS" if page <= a.max else "FAIL"))
    return 0 if page <= a.max else 1


if __name__ == "__main__":
    sys.exit(main())
