#!/usr/bin/env python3
"""Check a LaTeX document's citations against the .bib file, a citation ledger and the sources.

    check_cites.py <file.tex> [...] --bib refs.bib --ledger citations.yaml [--crossref] [--index PATH]

The ledger (YAML) has one entry per use of a citation:
    - key: kaempfer_plapp_2009          # the \\cite key
      sentence: "the thin-interface limit of the phase-field model"   # at least 4 words of the citing sentence
      paper: kaempfer_plapp_2009        # library paper id, when the paper is in the library
      page: 7                           # PDF page of the quote
      quote: "verbatim words from that page"
      note: "why there is no quote"     # required when paper, page or quote is missing
      abstract: "arxiv:2503.13657"      # instead of paper/page: the quote is in the published abstract
                                        # (arxiv:<id> from the arXiv API, or doi:<doi> from Crossref)

Fails (exit 1) on:
  - a \\cite key that is not in the .bib;
  - a \\cite whose sentence has no ledger entry for that key (matched by the ledger's sentence words);
  - a ledger entry whose sentence is not found in the document (stale ledger);
  - a ledger quote not found on its page (library_search.quote_on_page, verbatim after case and
    whitespace normalization; no model call);
  - a ledger quote marked `abstract` that is not in that abstract (fetched from arXiv or Crossref; with
    --no-network these are reported, not checked);
  - a ledger entry with neither a full quote (paper, page, quote), an abstract quote, nor a note;
  - with --crossref: a DOI that Crossref does not know, or whose title or year differs from the .bib.
Reports, without failing: .bib entries never cited, .bib entries without a DOI, ledger entries
without a quote (their note is shown; a person checks them).

Whether a quote *supports* its sentence is a judgment this script does not make; the reviewer
may flag it. Paper text is never printed: only found / not found.
"""
import argparse
import difflib
import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import texlib  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
DEFAULT_INDEX = ROOT / "index/library_fts.sqlite"
ENTRY = re.compile(r"@(\w+)\s*\{\s*([^,\s]+)\s*,(.*?)(?=\n@|\Z)", re.S)
LEDGER_SCHEMA = {
    "type": "array",
    "items": {"type": "object", "required": ["key", "sentence"], "additionalProperties": False,
              "properties": {"key": {"type": "string"}, "sentence": {"type": "string"},
                             "paper": {"type": "string"}, "page": {"type": "integer"},
                             "quote": {"type": "string"}, "note": {"type": "string"},
                             "abstract": {"type": "string"}}},
}


def norm(s):
    s = texlib.plain(s) if "\\" in s else s
    return " ".join(re.sub(r"[^\w\s]", " ", s.lower()).split())


def field(body, name):
    """The value of a .bib field, braces balanced, one-line or multi-line entries alike."""
    m = re.search(r"(?<![\w])" + name + r"\s*=\s*", body, re.I)
    if not m:
        return None
    s, i = body, m.end()
    if i < len(s) and s[i] == "{":
        depth, j = 0, i
        while j < len(s):
            depth += {"{": 1, "}": -1}.get(s[j], 0)
            if depth == 0:
                break
            j += 1
        val = s[i + 1:j]
    elif i < len(s) and s[i] == '"':
        j = s.index('"', i + 1)
        val = s[i + 1:j]
    else:
        val = re.match(r"[^,}\s]*", s[i:]).group(0)
    return " ".join(val.replace("{", "").replace("}", "").split())


def parse_bib(text):
    out = {}
    for m in ENTRY.finditer(text):
        typ, key, body = m.group(1).lower(), m.group(2), m.group(3)
        if typ in ("comment", "string", "preamble"):
            continue
        out[key] = {"type": typ, "doi": field(body, "doi"), "title": field(body, "title"),
                    "year": field(body, "year")}
    return out


def cite_sentences(body):
    """[(line, key, normalized sentence)] for every key of every \\cite in the body."""
    occ = []

    def tok(m):
        occ.append([k.strip() for k in m.group(1).split(",") if k.strip()])
        return f" zzcite{len(occ) - 1}zz "
    marked = texlib.CITE.sub(tok, body)
    text = texlib.plain(texlib.prose(marked))
    out = []
    for line, s in texlib.sentences(text):
        for i in map(int, re.findall(r"zzcite(\d+)zz", s)):
            clean = norm(re.sub(r"zzcite\d+zz", " ", s))
            out += [(line, k, clean) for k in occ[i]]
    return out


def crossref_check(entry, key, fetch):
    try:
        m = fetch(entry["doi"])
    except Exception as e:          # network or 404: report, do not guess
        return f"{key}: Crossref lookup of {entry['doi']} failed ({type(e).__name__}: {e})"
    title = (m.get("title") or [""])[0]
    year = str(((m.get("issued") or {}).get("date-parts") or [[None]])[0][0])
    a, b = norm(title), norm(entry["title"] or "")
    ratio = difflib.SequenceMatcher(None, a, b).ratio()
    # Crossref sometimes drops a subtitle ("Solving PDEs in complex geometries" for "...: a diffuse domain
    # approach"); a title that is the other's leading words, at least 3 of them, is the same title
    subtitle_only = min(len(a.split()), len(b.split())) >= 3 and (a.startswith(b) or b.startswith(a))
    probs = []
    if ratio < 0.9 and not subtitle_only:
        probs.append(f"title differs (similarity {ratio:.2f})")
    if entry["year"] and year != "None" and entry["year"] != year:
        probs.append(f"year .bib {entry['year']} vs Crossref {year}")
    return f"{key}: {'; '.join(probs)}" if probs else None


def fetch_crossref(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi)
    req = urllib.request.Request(url, headers={"User-Agent": "scripts/writing/check_cites.py"})
    with urllib.request.urlopen(req, timeout=20) as r:
        return json.load(r)["message"]


def fetch_abstract(ref):
    """Plain text of a published abstract: 'arxiv:<id>' (arXiv API) or 'doi:<doi>' (Crossref, JATS tags removed)."""
    kind, _, ident = ref.partition(":")
    if kind == "arxiv":
        url = "https://export.arxiv.org/api/query?id_list=" + urllib.parse.quote(ident)
        with urllib.request.urlopen(url, timeout=20) as r:
            m = re.search(r"<summary>(.*?)</summary>", r.read().decode(), re.S)
        return m.group(1) if m else ""
    if kind == "doi":
        m = fetch_crossref(ident)
        return re.sub(r"<[^>]+>", " ", m.get("abstract") or "")
    raise ValueError(f"abstract source {ref!r}: use arxiv:<id> or doi:<doi>")


def check(texts, bib, ledger, quote_fn=None, crossref_fn=None, abstract_fn=None):
    """texts: {name: tex}. Returns {"fail": [...], "warn": [...], "counts": {...}}."""
    from agentlib import validate
    fail, warn = [], []
    errs = validate(ledger, LEDGER_SCHEMA, "ledger")
    if errs:
        return {"fail": errs, "warn": [], "counts": {}}
    uses, all_sentences = [], []
    for name, tex in texts.items():
        b = texlib.body(tex)
        uses += [(name, line, key, s) for line, key, s in cite_sentences(b)]
        all_sentences += [norm(s) for _, s in texlib.sentences(texlib.plain(texlib.prose(b)))]
    cited = {k for *_, k, _ in uses}
    for name, line, key, s in uses:
        if key not in bib:
            fail.append(f"{name}:{line}: \\cite key {key!r} is not in the .bib")
        if not any(e["key"] == key and norm(e["sentence"]) in s for e in ledger):
            fail.append(f"{name}:{line}: \\cite{{{key}}} has no ledger entry whose sentence matches this sentence")
    for e in ledger:
        if len(norm(e["sentence"]).split()) < 4:
            fail.append(f"ledger {e['key']}: sentence {e['sentence']!r} has fewer than 4 words")
        elif not any(norm(e["sentence"]) in s for s in all_sentences):
            fail.append(f"ledger {e['key']}: sentence {e['sentence']!r} is not in the document (stale entry)")
        full = all(e.get(k) not in (None, "") for k in ("paper", "page", "quote"))
        if e.get("abstract") and e.get("quote"):
            if abstract_fn is None:
                warn.append(f"ledger {e['key']}: abstract quote not checked (no network)")
            elif norm(e["quote"]) not in norm(abstract_fn(e["abstract"])):
                fail.append(f"ledger {e['key']}: quote not found in the abstract {e['abstract']}")
            continue
        if full and quote_fn is not None:
            if not quote_fn(e["quote"], e["paper"], e["page"]):
                fail.append(f"ledger {e['key']}: quote not found on {e['paper']} page {e['page']}")
        elif not full:
            if not e.get("note"):
                fail.append(f"ledger {e['key']}: no quote (paper, page, quote) and no note saying why")
            else:
                warn.append(f"ledger {e['key']}: no quote; a person checks it. Note: {e['note']}")
    for k, v in bib.items():
        if k not in cited:
            warn.append(f".bib {k}: never cited")
        if not v["doi"] and v["type"] not in ("misc", "online", "software", "manual", "techreport"):
            warn.append(f".bib {k}: no DOI")
        if v["doi"] and crossref_fn is not None and k in cited:
            p = crossref_check(v, k, crossref_fn)
            if p:
                fail.append("Crossref " + p)
    return {"fail": fail, "warn": warn,
            "counts": {"cite_uses": len(uses), "keys_cited": len(cited), "bib_entries": len(bib),
                       "ledger_entries": len(ledger)}}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tex", nargs="+")
    ap.add_argument("--bib", required=True)
    ap.add_argument("--ledger", required=True)
    ap.add_argument("--index", default=str(DEFAULT_INDEX))
    ap.add_argument("--crossref", action="store_true", help="check DOIs on Crossref (network)")
    ap.add_argument("--no-quotes", action="store_true", help="skip the quote check (no library index)")
    ap.add_argument("--no-network", action="store_true", help="do not fetch abstracts")
    a = ap.parse_args(argv)
    texts = {f: Path(f).read_text() for f in a.tex}
    bib = parse_bib(Path(a.bib).read_text())
    ledger = yaml.safe_load(Path(a.ledger).read_text()) or []
    quote_fn = None
    if not a.no_quotes:
        sys.path.insert(0, str(ROOT / "scripts/model_development"))
        from library_search import quote_on_page
        index = Path(a.index)

        def quote_fn(text, paper, page):
            return quote_on_page(index, text, paper, int(page))["found"]
    print(f"check_cites: tex {', '.join(a.tex)}; bib {a.bib}; ledger {a.ledger}; "
          f"quotes {'off' if a.no_quotes else a.index}; Crossref {'on' if a.crossref else 'off'}")
    r = check(texts, bib, ledger, quote_fn, fetch_crossref if a.crossref else None,
              None if a.no_network else fetch_abstract)
    print(f"  {r['counts']}")
    for f in r["fail"]:
        print("  FAIL " + f)
    for w in r["warn"]:
        print("  warn " + w)
    print("check_cites: " + ("FAIL" if r["fail"] else "PASS"))
    return 1 if r["fail"] else 0


if __name__ == "__main__":
    sys.exit(main())
