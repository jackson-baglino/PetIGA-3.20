#!/usr/bin/env python3
"""Check a LaTeX document's prose against a style profile (daphne-writer/style/profile.yaml).

    lint_style.py <file.tex> [...] [--profile <profile.yaml>]
    lint_style.py --measure <file.tex>        print sentence statistics of a reference text

What it checks, each with the severity the profile gives (error fails, exit 1; warn is listed):
  banned           filler and hype words
  needs_evidence   comparatives and intensifiers ("significantly", "outperforms") in a sentence
                   with no \\Fact, \\cite, \\ref or math
  habits           weaker habits (transition filler, "this demonstrates that") - warn
  spelling         British spellings, with the American form
  hyphen           hyphenated compounds not on the allow list - warn
  codes            internal codes used as names (S230, T04, RP_CA_90)
  acronyms         an all-capitals word not defined at first use as "... (ABC)" - warn
  questions        rhetorical questions in body text
  sentence length  the document mean and any very long sentence - warn
Only prose is checked: math, \\cite, \\ref, \\Fact and \\Lit are blanked out first (texlib.prose).
"""
import argparse
import re
import statistics
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import texlib  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PROFILE = ROOT / ".claude/agents/daphne-writer/style/profile.yaml"


def word(rx):
    return re.compile(r"(?<![\w-])(?:" + rx + r")(?![\w-])", re.I)


def load_profile(path):
    p = yaml.safe_load(Path(path).read_text())
    for key in ("banned", "needs_evidence", "habits", "spelling", "hyphen_allow", "codes", "acronyms"):
        if key not in p:
            raise ValueError(f"profile {path}: missing {key!r}")
    return p


def _sentences(body):
    """(line, sentence without markup, has evidence) for each sentence of the body."""
    marked = texlib.plain(texlib.prose(texlib.mark_evidence(body)))
    out = []
    for line, s in texlib.sentences(marked):
        has = texlib.EVIDENCE_TOKEN in s
        s = " ".join(s.replace(texlib.EVIDENCE_TOKEN, "").split())
        out.append((line, s, has))
    return out


def check(tex, profile):
    b = texlib.body(tex)
    plain_lines = texlib.plain(texlib.prose(b)).split("\n")
    issues = []

    def add(sev, line, kind, text, why=""):
        issues.append({"severity": sev, "line": line, "kind": kind, "text": text, "why": why})

    for n, line in enumerate(plain_lines, 1):
        for item in profile["banned"]["patterns"]:
            for m in word(item["re"]).finditer(line):
                add(profile["banned"]["severity"], n, "banned", m.group(0), item["why"])
        for item in profile["habits"]["patterns"]:
            for m in word(item["re"]).finditer(line):
                add(profile["habits"]["severity"], n, "habit", m.group(0), item["why"])
        for item in profile["spelling"]["british"]:
            for m in word(item["re"]).finditer(line):
                add(profile["spelling"]["severity"], n, "spelling", m.group(0), "American: " + item["us"])
        for m in re.finditer(r"(?<![\w-])[A-Za-z]+(?:-[A-Za-z]+)+(?![\w-])", line):
            if m.group(0).lower() not in {h.lower() for h in profile["hyphen_allow"]}:
                add("warn", n, "hyphen", m.group(0), "not an established compound on the allow list")
        for m in re.finditer(profile["codes"]["re"], line):
            if m.group(0) not in profile["codes"]["allow"]:
                add(profile["codes"]["severity"], n, "code", m.group(0), "name the thing, not its code")

    sents = _sentences(b)
    pats = [word(rx) for rx in profile["needs_evidence"]["patterns"]]
    for n, s, has_evidence in sents:
        hits = [m.group(0) for rx in pats for m in rx.finditer(s)]
        if hits and not has_evidence:
            add(profile["needs_evidence"]["severity"], n, "needs_evidence", ", ".join(hits),
                "give the number, citation or figure in the same sentence")
        if s.rstrip().endswith("?"):
            add(profile["questions"]["severity"], n, "question", s[:60], "no rhetorical questions")

    lengths = [len(s.split()) for _, s, _ in sents]
    sw = profile["sentence_words"]
    for n, s, _ in sents:
        if len(s.split()) > sw["max"]:
            add("warn", n, "long_sentence", f"{len(s.split())} words", f"max {sw['max']}")
    mean = statistics.mean(lengths) if lengths else 0.0
    if mean > sw["mean_max"]:
        add("warn", 0, "mean_sentence", f"{mean:.1f} words", f"target {sw['mean_target']}, max {sw['mean_max']}")

    # acronyms: first use must be "(ABC)" right after its expansion, or on the allow list
    seen = set()
    allow = set(profile["acronyms"]["allow"])
    for n, line in enumerate(plain_lines, 1):
        for m in re.finditer(r"(?<![\w-])([A-Z]{2,}s?)(?![\w-])", line):
            ac = m.group(1).rstrip("s") if m.group(1).endswith("s") and len(m.group(1)) > 2 else m.group(1)
            if ac in allow or ac in seen or re.fullmatch(profile["codes"]["re"], ac):
                continue
            seen.add(ac)
            before = line[max(0, m.start() - 1):m.start()]
            if before != "(":
                add(profile["acronyms"]["severity"], n, "acronym", ac, "define at first use: 'full name (ABC)'")
    stats = {"sentences": len(lengths), "mean_words": round(mean, 1),
             "median_words": statistics.median(lengths) if lengths else 0,
             "we": sum(len(re.findall(r"\b[Ww]e\b", ln)) for ln in plain_lines),
             "I": sum(len(re.findall(r"\bI\b", ln)) for ln in plain_lines)}
    return issues, stats


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tex", nargs="+")
    ap.add_argument("--profile", default=str(DEFAULT_PROFILE))
    ap.add_argument("--measure", action="store_true", help="print statistics only")
    a = ap.parse_args(argv)
    profile = load_profile(a.profile)
    print(f"lint_style: profile {a.profile}")
    fail = False
    for f in a.tex:
        issues, stats = check(Path(f).read_text(), profile)
        print(f"  {f}: {stats}")
        if a.measure:
            continue
        for i in sorted(issues, key=lambda i: (i["severity"] != "error", i["line"])):
            tag = "FAIL" if i["severity"] == "error" else "warn"
            print(f"    {tag} {f}:{i['line']}: {i['kind']}: {i['text']!r} ({i['why']})")
        errs = sum(i["severity"] == "error" for i in issues)
        print(f"  {f}: {errs} errors, {len(issues) - errs} warnings")
        fail |= errs > 0
    if not a.measure:
        print("lint_style: " + ("FAIL" if fail else "PASS"))
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
