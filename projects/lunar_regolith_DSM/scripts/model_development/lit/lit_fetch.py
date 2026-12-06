#!/usr/bin/env python3
"""Get the PDFs of picked candidates and add them to the library (extraction by add_paper.py).

    venv_workflows/bin/python scripts/model_development/lit/lit_fetch.py \\
        --candidates candidates.json --pick c03,c07 --out <run folder> [--dry-run]

--pick takes candidate ids from lit_search.py (c01, ...), DOIs or arXiv ids, comma separated.
For each pick, in order:
  1. Skip it if the library already has its DOI (journal or arXiv DOI).
  2. The PDF: the published PDF stored in Zotero first (local API, read only; zotero_pull.Local finds the
     stored file); else the publisher's PDF of its journal DOI, fetched from this machine (the Caltech
     subscription grants access by campus IP; added 2026-11-24, user's instruction), saved under
     <out>/untrusted/downloads/<doi>/; else the arXiv PDF (export.arxiv.org, rate-limited, generic User-Agent), saved under
     <out>/untrusted/downloads/<arxiv id>/.
  3. Check it: PDF signature, %%EOF marker, size. Skip it if the library already has a copy with this sha256.
  4. Add it with add_paper.py's main(), in this process, unchanged: MinerU2.5-Pro extraction (pages,
     equations.jsonl with LaTeX and printed numbers, page map), Crossref card, library event. A paper with only
     an arXiv DOI (10.48550/...) has no Crossref record, so for those DOIs the card's bibliographic data comes
     from the arXiv API instead (marked source "arxiv-api"); and the copy's kind is relabeled from add_paper's
     fixed "published PDF" to "arXiv preprint PDF", with a second library event recording the relabel.
After any addition, the search index is rebuilt (library_search.py build).

Writes <out>/fetch.json (per pick: paper_id, source, sha256, pages, equations, status) and
<out>/fetch_logs/<pick>.log (add_paper's own output). Prints counts, statuses and paper ids only.
A rerun skips what is already in the library, so it is safe to repeat.
"""
import argparse
import contextlib
import datetime
import getpass
import io
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import litlib as L  # noqa: E402
import add_paper as AP  # noqa: E402  (scripts/model_development/add_paper.py, unchanged)
import library_search as LS  # noqa: E402

_crossref = AP.crossref


def bib(doi):
    """Crossref for a journal DOI (add_paper's own function); the arXiv API for an arXiv DOI (10.48550/...)."""
    d = L.norm_doi(doi) or ""
    if not d.startswith("10.48550/"):
        return _crossref(doi)
    aid = L.norm_arxiv(d)
    import urllib.parse
    feed = L.parse_arxiv_feed(L.arxiv_get(L.ARXIV_API + "?" + urllib.parse.urlencode({"id_list": aid})))
    if not feed:
        raise SystemExit(f"arXiv has no record for {aid}")
    e = feed[0]
    authors = []
    for name in e["authors"]:
        parts = name.rsplit(" ", 1)
        authors.append({"family": parts[-1], "given": parts[0] if len(parts) > 1 else None})
    return {"doi": doi, "title": e["title"], "authors": authors, "container": "arXiv", "volume": None,
            "article": f"arXiv:{aid}v{e['arxiv_version']}" if e["arxiv_version"] else f"arXiv:{aid}",
            "year": e["year"], "publisher": "arXiv", "journal_doi": e["doi"], "source": "arxiv-api",
            "fetched": datetime.datetime.now().isoformat(timespec="seconds")}


def resolve(cands, pick):
    p = pick.strip()
    for c in cands:
        if p == c["id"] or (L.norm_doi(p) and L.norm_doi(p) == L.norm_doi(c.get("doi"))) \
                or (L.norm_arxiv(p) and L.norm_arxiv(p) == L.norm_arxiv(c.get("arxiv_id"))):
            return c
    return None


def zotero_pdf(c, z):
    """(path, attachment key) of a stored PDF in Zotero that passes the check, or (None, reason)."""
    keys = (c.get("zotero") or {}).get("item_keys") or []
    if not keys:
        return None, "not in Zotero"
    why = "no stored PDF in Zotero"
    good = []
    for item in keys:
        for att, path in L.zotero_pdf_attachments(z, item):
            if not path:
                continue
            ok, reason = L.check_pdf(path)
            if ok:
                good.append((L.text_layer_letters(path), att, path))
            else:
                why = f"Zotero attachment {att}: {reason}"
    if good:
        # the copy with the fullest text layer: the quote check searches it (2026-11-25, a scan without one)
        good.sort(key=lambda g: -g[0])
        return good[0][2], good[0][1]
    return None, why


def publisher_pdf(c, out):
    """(path, None) of the publisher's PDF of a journal DOI, fetched from this machine (campus access by IP), or
    (None, reason). A publisher that answers scripts with a block page is reported as needing the user (add the
    PDF to Zotero, which this script reads first)."""
    doi = L.norm_doi(c.get("doi"))
    if not doi or doi.startswith("10.48550/"):
        return None, "no journal DOI"
    urls, notes = L.publisher_pdf_urls(doi)
    d = Path(out) / "untrusted" / "downloads" / doi.replace("/", "_")
    d.mkdir(parents=True, exist_ok=True)
    dest = d / "publisher.pdf"
    for u in urls:
        try:
            _final, _ctype, data = L.publisher_get(u, timeout=120)
        except Exception as e:  # noqa: BLE001
            notes.append(f"{urllib.parse.urlparse(u).hostname}: {type(e).__name__}: {str(e)[:100]}")
            continue
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(data)
        tmp.replace(dest)
        ok, reason = L.check_pdf(dest)
        if ok:
            return dest, None
        notes.append(f"{urllib.parse.urlparse(u).hostname}: not a PDF ({reason})")
    if dest.exists():
        dest.unlink()
    return None, ("publisher PDF not reachable by script; NEEDS THE USER (add the PDF to Zotero): "
                  + "; ".join(notes or ["no PDF link found"]))[:400]


def arxiv_pdf(c, out):
    """(path, None) of the downloaded arXiv PDF, or (None, reason)."""
    aid = L.norm_arxiv(c.get("arxiv_id"))
    if not aid:
        return None, "no arXiv id"
    d = Path(out) / "untrusted" / "downloads" / aid.replace("/", "_")
    d.mkdir(parents=True, exist_ok=True)
    dest = d / (aid.replace("/", "_") + ".pdf")
    if not dest.exists():
        data = L.arxiv_get(L.ARXIV_PDF.format(aid), timeout=120)
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(data)
        tmp.replace(dest)
    ok, reason = L.check_pdf(dest)
    return (dest, None) if ok else (None, f"arXiv download: {reason}")


def relabel_arxiv_copy(library, paper_id, sha):
    """Mark the copy add_paper just recorded as an arXiv preprint (add_paper writes 'published PDF')."""
    card_path = Path(library) / "papers" / paper_id / "card.v1.json"
    card = json.loads(card_path.read_text())
    for cp in card.get("copies", []):
        if cp.get("copy_sha256") == sha:
            cp["kind"] = "arXiv preprint PDF"
    card_path.write_text(json.dumps(card, indent=1, ensure_ascii=False) + "\n")
    event = {"time": datetime.datetime.now().isoformat(timespec="seconds"), "who": getpass.getuser(),
             "what": "relabel copy kind: arXiv preprint PDF", "paper_id": paper_id, "copy_sha256": sha,
             "card_sha256": L.sha256(card_path), "tool": "scripts/model_development/lit/lit_fetch.py"}
    with open(Path(library) / "events.jsonl", "a", encoding="utf-8") as f:
        f.write(json.dumps(event) + "\n")


def add(pdf, doi, library, logfile):
    """Run add_paper.main in this process with bib() for metadata. Returns (exit code, meta, message)."""
    seen = {}

    def bib_recording(d):
        seen["meta"] = bib(d)
        return seen["meta"]
    buf = io.StringIO()
    AP.crossref = bib_recording
    try:
        with contextlib.redirect_stdout(buf):
            code, msg = AP.main(["--doi", doi, "--pdf", str(pdf), "--library", str(library)]), None
    except SystemExit as e:     # add_paper refuses with sys.exit(message)
        code = 0 if e.code in (None, 0) else 2
        msg = None if code == 0 else str(e.code)[:300]
    except Exception as e:      # MinerU or I/O failure: recorded, the other picks go on
        code, msg = 2, f"{type(e).__name__}: {e}"[:300]
    finally:
        AP.crossref = _crossref
    Path(logfile).parent.mkdir(parents=True, exist_ok=True)
    Path(logfile).write_text(buf.getvalue() + (f"\nexit: {msg}\n" if msg else ""))
    return code, seen.get("meta"), msg


def ingest_record(paper_id):
    f = AP.ROOT / "runs" / "model-development" / "ingest" / f"{paper_id}.json"
    return json.loads(f.read_text()) if f.exists() else {}


def fetch(cands, picks, out, library=L.LIBRARY, index=L.INDEX, dry_run=False, z=None, log=print, zotero_only=False):
    out = Path(out)
    lib = L.library_index(library)
    results, added = [], 0
    for pick in picks:
        c = resolve(cands, pick)
        r = {"pick": pick, "status": None}
        if c is None:
            r["status"] = "not_in_candidates"
            results.append(r)
            log(f"{pick}: not in candidates")
            continue
        r.update({"id": c["id"], "title": c["title"], "doi": c.get("doi"), "arxiv_id": c.get("arxiv_id")})
        have = L.in_library(lib, c.get("doi"), c.get("arxiv_id"))
        if have:
            r.update(status="already_in_library", paper_id=have)
            results.append(r)
            log(f"{pick}: already in library as {have}")
            continue
        path, att = (None, "not in Zotero")
        if c.get("in_zotero"):
            z = z if z is not None else L.zotero()
            path, att = zotero_pdf(c, z)
        source = "zotero" if path else None
        zwhy = None if path else att
        if not path and c.get("doi") and not dry_run and not zotero_only:
            path, why = publisher_pdf(c, out)
            source = "publisher" if path else None
            att = None
            if not path:
                zwhy = f"{zwhy}; {why}"
        if not path and c.get("arxiv_id") and dry_run and not zotero_only:
            r.update(status="would_add", source="arxiv", message=f"{zwhy}; would download arXiv:{c['arxiv_id']}")
            results.append(r)
            log(f"{pick}: would add from arxiv")
            continue
        if not path and c.get("arxiv_id") and not zotero_only:
            path, why = arxiv_pdf(c, out)
            source = "arxiv" if path else None
            att = None
            if not path:
                zwhy = f"{zwhy}; {why}"
        if not path:
            r.update(status="no_pdf", message=zwhy)
            results.append(r)
            log(f"{pick}: no PDF ({zwhy})")
            continue
        sha = L.sha256(path)
        r.update(source=source, zotero_attachment_key=att if source == "zotero" else None, sha256=sha,
                 size=Path(path).stat().st_size)
        have = L.in_library(lib, sha=sha)
        if have:
            r.update(status="already_in_library", paper_id=have)
            results.append(r)
            log(f"{pick}: same file already in library as {have}")
            continue
        doi = c.get("doi") if source in ("zotero", "publisher") else L.arxiv_doi(L.norm_arxiv(c["arxiv_id"]))
        if source == "zotero" and not doi and c.get("arxiv_id"):
            doi = L.arxiv_doi(L.norm_arxiv(c["arxiv_id"]))
        if not doi:
            r.update(status="no_doi", message="add_paper.py needs a DOI for the card")
            results.append(r)
            log(f"{pick}: no DOI")
            continue
        r["doi_used"] = doi
        if dry_run:
            r["status"] = "would_add"
            results.append(r)
            log(f"{pick}: would add from {source}")
            continue
        log(f"{pick}: adding from {source} (MinerU extraction; this takes minutes)")
        code, meta, msg = add(path, doi, library, out / "fetch_logs" / f"{pick.replace('/', '_')}.log")
        pid = AP.default_paper_id(meta) if meta else None
        rec = ingest_record(pid) if pid and code in (0, 1) else {}
        r.update(paper_id=pid, metadata_source=(meta or {}).get("source"), pages=rec.get("pages"),
                 equations=rec.get("equations"), numbered_equations=rec.get("numbered_equations"),
                 failed_pages=len(rec.get("failed_pages") or []))
        if code in (0, 1) and rec:
            r["status"] = "added" if code == 0 else "added_with_failed_pages"
            added += 1
            if source == "arxiv" or doi.startswith("10.48550/"):
                relabel_arxiv_copy(library, pid, sha)
            lib = L.library_index(library)
        else:
            r.update(status="failed", message=msg)
        results.append(r)
        log(f"{pick}: {r['status']} {pid or ''} pages={r.get('pages')} equations={r.get('equations')}")
    index_counts = None
    if added:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            LS.main(["--index", str(index), "build", "--library", str(library)])
        built = json.loads(buf.getvalue())
        index_counts = {k: built.get(k) for k in ("papers", "n_chunks", "by_kind", "built_at", "files_sha256")}
    return results, index_counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--pick", required=True, help="comma-separated candidate ids, DOIs or arXiv ids")
    ap.add_argument("--out", required=True, help="run folder: fetch.json, fetch_logs/, untrusted/downloads/")
    ap.add_argument("--library", default=str(L.LIBRARY))
    ap.add_argument("--index", default=str(L.INDEX))
    ap.add_argument("--dry-run", action="store_true", help="find and check sources; add nothing")
    ap.add_argument("--zotero-only", action="store_true",
                    help="take PDFs only from the user's Zotero, never from a publisher or arXiv (user, 2026-11-25)")
    a = ap.parse_args(argv)
    cf = Path(a.candidates)
    cands = json.loads(cf.read_text())["candidates"]
    picks = [p for p in a.pick.split(",") if p.strip()]
    Path(a.out).mkdir(parents=True, exist_ok=True)
    results, index_counts = fetch(cands, picks, a.out, Path(a.library), Path(a.index), a.dry_run,
                                  zotero_only=a.zotero_only)
    statuses = {}
    for r in results:
        statuses[r["status"]] = statuses.get(r["status"], 0) + 1
    rec = {"made": datetime.datetime.now().isoformat(timespec="seconds"), "tool": "lit_fetch.py",
           "candidates": str(cf), "candidates_sha256": L.sha256(cf), "picks": picks, "dry_run": a.dry_run,
           "zotero_only": a.zotero_only, "statuses": statuses, "papers": results, "index": index_counts}
    (Path(a.out) / "fetch.json").write_text(json.dumps(rec, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({"fetch": str(Path(a.out) / "fetch.json"), "statuses": statuses,
                      "papers": [{k: r.get(k) for k in ("pick", "paper_id", "source", "status", "pages", "equations")}
                                 for r in results],
                      "index_papers": (index_counts or {}).get("papers")}, indent=1))
    return 0 if all(r["status"] in ("added", "already_in_library", "would_add") for r in results) else 1


if __name__ == "__main__":
    sys.exit(main())
