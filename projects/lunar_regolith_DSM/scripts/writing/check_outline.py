#!/usr/bin/env python3
"""Check that a LaTeX draft says what its approved outline says, paragraph by paragraph.

    check_outline.py --outline outline.json <file.tex> [...] [--section ID] [--reverse reverse.json --out side.md]

Each paragraph in the .tex carries a tag comment on the line before it:  % para: intro-problem
The outline (schema: .claude/agents/daphne-writer/schemas/outline.schema.json) gives, for each
paragraph id, its claim and its evidence (fact:<key>, cite:<key>, fig:/tab:/eq:<label>, src:<path>).

Fails (exit 1) on:
  - an outline that does not match its schema;
  - an outline paragraph with no tagged paragraph in the .tex (claim not written);
  - a tagged paragraph that is not in the outline (prose nobody approved);
  - outline evidence (fact, cite, fig, tab, eq) that the paragraph does not use.
Warns on: a \\Fact or \\cite in a paragraph that its outline entry does not list.

With --reverse (a reverse outline written from the prose alone by a reviewer who never saw the
outline; schema reverse_outline.schema.json) it writes a side-by-side table of approved claim and
reverse claim to --out, with a word-overlap score. The score is a lexical heuristic, not a verdict:
whether the two claims agree is for a person (or a flagging reviewer) to judge. Paragraphs the
reviewer marked unclear are failures. --reverse also accepts a review findings file (findings.schema.json)
and reads its "reverse_outline" field. --section limits the check to one outline section (a draft of one
section at a time).
"""
import argparse
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import texlib  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
SCHEMAS = ROOT / ".claude/agents/daphne-writer/schemas"
STOP = set("a an the of to in on for and or with by from as at is are was were be been it its this that "
           "these those we our not no than then so which who what when where how into over under".split())


def content_words(s):
    return {w for w in re.findall(r"[a-z0-9]+", s.lower()) if w not in STOP and len(w) > 2}


def overlap(a, b):
    wa, wb = content_words(a), content_words(b)
    return len(wa & wb) / len(wa | wb) if wa | wb else 0.0


def used(text):
    facts = {k for _, k in texlib.facts_used(text)}
    cites = {k for _, k in texlib.cites(text)}
    refs = set(re.findall(r"\\(?:eq|auto|c|C)?ref\{([^}]*)\}", text))
    return facts, cites, refs


def check(outline, texts, reverse=None, section=None):
    from agentlib import validate
    errs = validate(outline, json.loads((SCHEMAS / "outline.schema.json").read_text()), "outline")
    if errs:
        return {"fail": errs, "warn": [], "rows": []}
    fail, warn, rows = [], [], []
    paras = {}
    for name, tex in texts.items():
        for tag, text in texlib.paragraphs(tex).items():
            if tag in paras:
                fail.append(f"{name}: paragraph tag {tag!r} used twice")
            paras[tag] = text
    secs = [s for s in outline["sections"] if section is None or s["id"] == section]
    if section is not None and not secs:
        return {"fail": [f"outline has no section {section!r}"], "warn": [], "rows": []}
    planned = {p["id"]: p for s in secs for p in s["paragraphs"]}
    for pid in planned:
        if pid not in paras:
            fail.append(f"outline paragraph {pid!r} has no '% para: {pid}' paragraph in the draft")
    for tag in paras:
        if tag not in planned:
            fail.append(f"draft paragraph {tag!r} is not in the outline (not approved)")
    for pid, p in planned.items():
        if pid not in paras:
            continue
        facts, cites, refs = used(paras[pid])
        listed = {"fact": set(), "cite": set(), "ref": set()}
        for ev in p["evidence"]:
            kind, _, val = ev.partition(":")
            if kind == "fact":
                listed["fact"].add(val)
                if val not in facts:
                    fail.append(f"{pid}: outline evidence {ev} is not used in the paragraph")
            elif kind == "cite":
                listed["cite"].add(val)
                if val not in cites:
                    fail.append(f"{pid}: outline evidence {ev} is not cited in the paragraph")
            elif kind in ("fig", "tab", "eq"):
                listed["ref"].add(val)
                if val not in refs and f"{kind}:{val}" not in refs:
                    fail.append(f"{pid}: outline evidence {ev} is not referenced in the paragraph")
        for k in sorted(facts - listed["fact"]):
            warn.append(f"{pid}: uses \\Fact{{{k}}}, not listed in the outline")
        for k in sorted(cites - listed["cite"]):
            warn.append(f"{pid}: cites {k}, not listed in the outline")
    if reverse is not None and "reverse_outline" in reverse:
        reverse = reverse["reverse_outline"]
    if reverse is not None:
        rerrs = validate(reverse, json.loads((SCHEMAS / "reverse_outline.schema.json").read_text()), "reverse")
        if rerrs:
            return {"fail": fail + rerrs, "warn": warn, "rows": []}
        rev = {r["id"]: r for r in reverse["paragraphs"]}
        for pid, p in planned.items():
            r = rev.get(pid)
            if r is None:
                fail.append(f"{pid}: the reverse outline has no entry")
                continue
            if r.get("unclear"):
                fail.append(f"{pid}: the reviewer could not state this paragraph's claim")
            rows.append((pid, p["claim"], r["claim"], overlap(p["claim"], r["claim"])))
    return {"fail": fail, "warn": warn, "rows": rows}


def table(rows):
    out = ["| paragraph | approved claim | claim read from the prose | word overlap |", "|---|---|---|---|"]
    for pid, a, b, o in rows:
        out.append(f"| {pid} | {a.replace('|', '/')} | {b.replace('|', '/')} | {o:.2f} |")
    return "\n".join(out) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tex", nargs="+")
    ap.add_argument("--outline", required=True)
    ap.add_argument("--reverse")
    ap.add_argument("--out")
    ap.add_argument("--section")
    a = ap.parse_args(argv)
    outline = json.loads(Path(a.outline).read_text())
    reverse = json.loads(Path(a.reverse).read_text()) if a.reverse else None
    r = check(outline, {f: Path(f).read_text() for f in a.tex}, reverse, a.section)
    print(f"check_outline: outline {a.outline}; tex {', '.join(a.tex)}"
          + (f"; reverse {a.reverse}" if a.reverse else ""))
    for f in r["fail"]:
        print("  FAIL " + f)
    for w in r["warn"]:
        print("  warn " + w)
    if r["rows"] and a.out:
        Path(a.out).write_text(table(r["rows"]))
        low = [pid for pid, *_, o in r["rows"] if o < 0.15]
        print(f"  side by side: {a.out} ({len(r['rows'])} paragraphs; low word overlap, read first: "
              f"{', '.join(low) or 'none'})")
    print("check_outline: " + ("FAIL" if r["fail"] else "PASS"))
    return 1 if r["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
