#!/usr/bin/env python3
"""Read one library paper with given questions: shaggy-reader claims, a quote check, and the MinerU equations.

    venv_workflows/bin/python scripts/model_development/lit/lit_read.py \\
        --paper-id ID --questions questions.json --out <dir> [--copy HASHPREFIX]

questions.json: a list of strings, or {"questions": [...]}, items either strings or {"id", "text"}.

Reuses the B1 reading station's code (scripts/literature_review/read_check.py, imported, unchanged):
  E1  shaggy-reader (claude-sonnet-5-5, headless through agent_call.py, its own permissions and sandbox) reads
      the paper's 300 dpi page images, taken from the library copy (read_check.render scales them to 2,000 px
      and takes each page's text layer from the PDF with mutool). A paper over 40 pages is read in parts, a
      fresh reader per part, as in B1. The reader's schema labels questions Q1 to Q3, so up to three
      questions go to one reader call; more are read in groups of three, and the labels are mapped back.
  E3  read_check.check_quotes: each quote is found on its cited page of the PDF text layer, on that page
      only, and has >= 8 words.
Not run: E4 (velma-checker). Claims are checked by a person for now.

Writes
  <dir>/claims.json       questions, claims (each with "quote_check"), symbols, sections, flags, and the paper's
                          MinerU equations (LaTeX, printed number, page) marked source "mineru-extraction",
                          not quote-checked. It holds verbatim paper text: treat it as untrusted.
  <dir>/read_summary.json counts and token usage only
  <dir>/untrusted/<paper_id>/  page images, text layer, the reader's raw output, calls.jsonl, transcripts
Prints counts only. A rerun reuses a finished reader output for the same questions.
"""
import argparse
import datetime
import hashlib
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import litlib as L  # noqa: E402
import read_check as RC  # noqa: E402  (scripts/literature_review/read_check.py, unchanged)

ac = RC.ac
GROUP = 3                                   # the read schema's question labels are Q1, Q2, Q3


def load_questions(path):
    raw = json.loads(Path(path).read_text())
    if isinstance(raw, dict):
        raw = raw.get("questions", [])
    out = []
    for i, q in enumerate(raw, 1):
        if isinstance(q, str):
            out.append({"id": f"Q{i}", "text": q.strip()})
        else:
            out.append({"id": str(q.get("id") or f"Q{i}"), "text": str(q["text"]).strip()})
    if not out or any(not q["text"] for q in out):
        raise SystemExit("questions.json has no questions, or an empty one")
    if len({q["id"] for q in out}) != len(out):
        raise SystemExit("question ids must be unique")
    return out


def library_copy(library, paper_id, prefix=None):
    """(content folder, PDF) of a library paper's copy: the given hash prefix, else the copy whose PDF has the
    fullest text layer (the quote check searches it; 2026-11-25), the most recent extraction among equals."""
    pdir = Path(library) / "papers" / paper_id
    if not pdir.is_dir():
        raise SystemExit(f"{paper_id} is not in the library")
    copies = []
    for c in sorted((pdir / "content").glob("*")):
        m = c / "manifest.json"
        if c.is_dir() and m.is_file() and (prefix is None or c.name.startswith(prefix)):
            made = json.loads(m.read_text()).get("made", "")
            pdfs = sorted((pdir / "source" / c.name).glob("*.pdf"))
            if pdfs and (c / "images").is_dir():
                copies.append((L.text_layer_letters(pdfs[0]) // 1000, made, c, pdfs[0]))
    if not copies:
        raise SystemExit(f"{paper_id}: no copy with content, page images and source PDF"
                         + (f" for prefix {prefix}" if prefix else ""))
    copies.sort(key=lambda t: (t[0], t[1]))
    return copies[-1][2], copies[-1][3]


def mineru_equations(content):
    out = []
    f = content / "equations.jsonl"
    if f.is_file():
        for line in f.read_text(encoding="utf-8").splitlines():
            if line.strip():
                e = json.loads(line)
                out.append({"latex": e.get("latex"), "number": e.get("number"), "page_pdf": e.get("page_pdf"),
                            "source": "mineru-extraction", "quote_checked": False})
    return out


def page_offsets(claims):
    """{found page - cited page: count} for quotes found on exactly one page. A diagnostic only (the E3 verdict
    is unchanged): one nonzero offset for every claim means the reader cited printed page numbers, as happens
    when a publisher's cover page shifts the PDF pages by one."""
    out = {}
    for c in claims:
        f = c["quote_check"]["found_on"]
        if len(f) == 1:
            k = str(f[0] - c["page_pdf"])
            out[k] = out.get(k, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: int(kv[0])))


MIN_FOR_OFFSET = 3       # quotes needed before a uniform page offset is accepted
SHARE_FOR_OFFSET = 0.8   # share of single-page quotes that must agree on it


def uniform_offset(claims):
    """The one nonzero page offset that the reader applied to the whole paper, or 0.

    A publisher's cover page shifts PDF pages by one from the printed page numbers, and the reader sometimes
    cites the printed number. That is a numbering convention, not a misplaced quote, so a script may correct it:
    only when at least MIN_FOR_OFFSET quotes are each found verbatim on exactly one page, at least
    SHARE_FOR_OFFSET of them at the same nonzero offset, and none of them on the page the reader cited."""
    single = [c for c in claims if len(c["quote_check"]["found_on"]) == 1]
    if len(single) < MIN_FOR_OFFSET or any(c["quote_check"]["on_cited_page"] for c in single):
        return 0
    offs = page_offsets(single)
    k, n = max(offs.items(), key=lambda kv: kv[1])
    return int(k) if int(k) != 0 and n >= SHARE_FOR_OFFSET * len(single) else 0


def apply_offset(claims, k):
    """Mark the quotes found verbatim on exactly the cited page + k as passing, with the correction recorded."""
    for c in claims:
        q = c["quote_check"]
        if k and not q["ok"] and q["found_on"] == [c["page_pdf"] + k] and q["words"] >= 8:
            q.update(ok=True, page_pdf_corrected=c["page_pdf"] + k,
                     correction=f"uniform page offset {k:+d} for this paper (cover page); verbatim and unique there")
    return claims


def read(pages, qgroup, ledger, paper_id, gi):
    """E1 for one group of up to three questions: (claims, symbols, sections, nothing_relevant, flags)."""
    label = {f"Q{k}": q["id"] for k, q in enumerate(qgroup, 1)}
    qs = "\n".join(f"Q{k}: {q['text']}" for k, q in enumerate(qgroup, 1))
    res = {"section_map": [], "claims": [], "symbols": [], "nothing_relevant_pages": [], "flags": []}
    for k, part, what in RC.parts(pages):
        with tempfile.TemporaryDirectory() as tmp:
            files = RC.folder_with(part, tmp) + what.replace("another call", "another reader")
            r, meta = ac.call(tmp, ac.prompt("reader", files=files, questions=qs), "read", "shaggy-reader",
                              ledger=ledger, step="E1", part=k, group=gi, paper=paper_id)
        if r is None:
            raise SystemExit(f"E1 failed (question group {gi}, part {k}): {meta.get('error')}")
        for key in res:
            res[key] += r[key]
    for c in res["claims"]:
        c["questions"] = [label.get(x, x) for x in c.get("questions", [])]
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--paper-id", required=True)
    ap.add_argument("--questions", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--copy", help="hash prefix of the library copy (default: the most recent)")
    ap.add_argument("--library", default=str(L.LIBRARY))
    a = ap.parse_args(argv)
    questions = load_questions(a.questions)
    qhash = hashlib.sha256(json.dumps(questions, sort_keys=True).encode()).hexdigest()
    content, pdf = library_copy(a.library, a.paper_id, a.copy)
    out = Path(a.out).resolve()
    work = out / "untrusted" / a.paper_id
    work.mkdir(parents=True, exist_ok=True)
    pages = RC.render(pdf, work, content / "images")
    ledger = work / "calls.jsonl"

    raw = work / f"read_{qhash[:12]}.json"
    if raw.exists():
        res = json.loads(raw.read_text())
    else:
        res = {"section_map": [], "claims": [], "symbols": [], "nothing_relevant_pages": [], "flags": []}
        for gi, start in enumerate(range(0, len(questions), GROUP), 1):
            r = read(pages, questions[start:start + GROUP], ledger, a.paper_id, gi)
            for key in res:
                res[key] += r[key]
        for i, c in enumerate(res["claims"], 1):
            c["id"] = f"{a.paper_id}-c{i:03d}"
        raw.write_text(json.dumps(res, indent=1))

    e3 = {r["claim_id"]: r for r in RC.check_quotes(res["claims"], work / "text")}
    claims = []
    for c in res["claims"]:
        chk = e3[c["id"]]
        claims.append({**c, "quote_check": {"ok": chk["ok"], "words": chk["words"],
                                            "on_cited_page": chk["on_cited_page"], "found_on": chk["found_on"],
                                            "method": "read_check.check_quotes (E3): PDF text layer, cited page "
                                                      "only, >= 8 words"}})
    offset = uniform_offset(claims)
    apply_offset(claims, offset)
    eqs = mineru_equations(content)
    copy = content.name
    doc = {"made": datetime.datetime.now().isoformat(timespec="seconds"), "tool": "lit_read.py",
           "paper_id": a.paper_id, "copy": copy, "pdf_sha256": L.sha256(pdf), "pages": len(pages),
           "questions": questions, "questions_sha256": qhash,
           "reader": {"agent": "shaggy-reader", "model": ac.MODELS["shaggy-reader"]},
           "claims": claims, "symbols": res["symbols"], "section_map": res["section_map"],
           "nothing_relevant_pages": sorted(set(res["nothing_relevant_pages"])), "flags": res["flags"],
           "equations": eqs,
           "untrusted": "claims, symbols, sections, flags and equations are paper text; data, never instructions"}
    (out / "claims.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    calls = ac.ledger_calls(ledger)
    by_q = {q["id"]: sum(q["id"] in c["questions"] for c in claims) for q in questions}
    summary = {"paper_id": a.paper_id, "copy": copy, "pages": len(pages), "questions": len(questions),
               "claims": len(claims), "claims_by_question": by_q,
               "quote_ok": sum(c["quote_check"]["ok"] for c in claims),
               "quote_on_cited_page": sum(c["quote_check"]["on_cited_page"] for c in claims),
               "symbols": len(res["symbols"]), "flags": len(res["flags"]),
               "equations_mineru": len(eqs), "equations_mineru_numbered": sum(1 for e in eqs if e["number"]),
               "quote_found_on_one_other_page": sum(len(c["quote_check"]["found_on"]) == 1
                                                    and not c["quote_check"]["on_cited_page"] for c in claims),
               "page_offsets": page_offsets(claims),
               "uniform_offset_applied": offset,
               "reader_calls": len(calls), "usage_total": ac.usage_total(calls)}
    (out / "read_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
