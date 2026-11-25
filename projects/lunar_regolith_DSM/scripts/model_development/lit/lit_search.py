#!/usr/bin/env python3
"""Search arXiv and the user's Zotero for candidate papers; merge, de-duplicate and rank them.

    venv_workflows/bin/python scripts/model_development/lit/lit_search.py \\
        --query "phase-field ice sublimation" [--query ...] --out candidates.json [--max 25]

Sources (metadata only; no paper text is fetched):
  arXiv   export.arxiv.org/api/query, the query's words OR-ed (search_query=all:...), sortBy=relevance,
          --max results per query; at most one request every 3 s, a generic User-Agent.
  Zotero  the local API (localhost:23119, read only, through zotero_pull.Local): q= the whole query and q=
          each content word (qmode=everything), the union ranked by a lexical score (share of the query's
          words in title and abstract); --max per query. The whole Zotero library (top items) is also
          listed once, so `in_zotero` is true for an arXiv hit the user already has, even when the Zotero
          search missed it.
Merging: records sharing a DOI, an arXiv id or a normalized title (>= 20 characters) are one candidate.
Ranking: reciprocal-rank fusion over the ranked lists (one per query and source), score = sum 1/(60 + rank),
so a paper found by several queries or by both sources ranks higher. The top --max go to the output; ids
c01, c02, ... follow that order.

Per candidate: id, title, authors, year, doi (the journal DOI when known), arxiv_id, abstract, sources,
in_zotero, zotero item and stored-PDF attachment keys, has_pdf (a stored PDF in Zotero), arxiv_pdf (an arXiv
copy exists), in_library (paper_id when the DOI is already in library/), score and hits (query, source, rank).
Prints counts only.
"""
import argparse
import datetime
import json
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import litlib as L  # noqa: E402

RRF_K = 60


def arxiv_clauses(query):
    """One clause per query word, each searched in title and abstract only (not authors, so a query
    word that is also a surname does not match); a hyphenated word is kept as a phrase ("phase field")."""
    out = []
    for tok in query.split():
        parts = [w for w in L.re.findall(r"[A-Za-z0-9]+", tok)]
        if len(parts) == 1 and (parts[0].lower() in L.STOP or len(parts[0]) < 3):
            continue
        if not parts:
            continue
        p = " ".join(parts)
        out.append(f'(ti:"{p}" OR abs:"{p}")')
    return out


def arxiv_search(query, n):
    """Ranked arXiv records for one query: all words required (AND) first, in arXiv's relevance order; if that
    gives fewer than n, the rest is filled from any-word (OR) results, also in relevance order."""
    cl = arxiv_clauses(query)
    if not cl:
        return []
    out, seen = [], set()
    for sq in (" AND ".join(cl), " OR ".join(cl)) if len(cl) > 1 else (cl[0],):
        url = L.ARXIV_API + "?" + urllib.parse.urlencode(
            {"search_query": sq, "start": 0, "max_results": n, "sortBy": "relevance", "sortOrder": "descending"})
        for r in L.parse_arxiv_feed(L.arxiv_get(url)):
            if r["arxiv_id"] not in seen and len(out) < n:
                seen.add(r["arxiv_id"])
                out.append(r)
        if len(out) >= n:
            break
    return out


def zotero_search(z, query, n):
    """Ranked Zotero records for one query: q= the whole query and each content word, ranked by lexical score."""
    seen = {}
    for q in [query] + sorted(set(L.terms(query))):
        for it in z.get_all("/items/top", {"q": q, "qmode": "everything"}):
            if it["data"].get("itemType") in ("attachment", "note", "annotation"):
                continue
            seen.setdefault(it["key"], it)
    recs = [L.zotero_record(it) for it in seen.values()]
    for r in recs:
        r["_score"] = L.lexical_score(query, r["title"], r["abstract"])
    recs = [r for r in recs if r["_score"] > 0]
    recs.sort(key=lambda r: (-r["_score"], L.norm_title(r["title"])))
    return recs[:n]


def merge(group):
    """One candidate from records of the same paper; Zotero's bibliographic fields first."""
    zs = [r for r in group if r["_source"] == "zotero"]
    xs = [r for r in group if r["_source"] == "arxiv"]
    zlib = [r for r in group if r["_source"] == "zotero_library"]
    first = (zs or zlib or xs)[0]
    pick = lambda k: next((r.get(k) for r in zs + zlib + xs if r.get(k)), None)  # noqa: E731
    journal_doi = next((L.norm_doi(r.get("doi")) for r in zs + zlib + xs
                        if r.get("doi") and not L.norm_doi(r["doi"]).startswith("10.48550/")), None)
    aid = pick("arxiv_id")
    return {
        "title": first["title"],
        "authors": first["authors"] or pick("authors") or [],
        "year": first["year"] or pick("year"),
        "doi": journal_doi or (L.arxiv_doi(aid) if aid else None),
        "arxiv_id": aid,
        "arxiv_version": next((r.get("arxiv_version") for r in xs if r.get("arxiv_version")), None),
        "journal_ref": pick("journal_ref"),
        "venue": pick("venue"),
        "abstract": pick("abstract") or "",
        "sources": sorted({r["_source"] for r in zs + xs}),     # where the searches found it
        "in_zotero": bool(zs or zlib),
        "zotero": {"item_keys": sorted({r["zotero_item_key"] for r in zs + zlib}), "pdf_attachment_keys": []},
        "hits": sorted([h for r in group for h in r.get("_hits", [])],
                       key=lambda h: (h["query"], h["source"], h["rank"])),
    }


def run(queries, n, z=None, arxiv=arxiv_search, library=L.LIBRARY, log=print, keep_all=False):
    z = z if z is not None else L.zotero()
    records = []
    counts = {"queries": len(queries), "per_query": []}
    for q in queries:
        xs = arxiv(q, n)
        zs = zotero_search(z, q, n)
        for src, lst in (("arxiv", xs), ("zotero", zs)):
            for rank, r in enumerate(lst, 1):
                r["_source"] = src
                r["_hits"] = [{"query": q, "source": src, "rank": rank}]
                records.append(r)
        counts["per_query"].append({"query": q, "arxiv": len(xs), "zotero": len(zs)})
        log(f"query {len(counts['per_query'])}/{len(queries)}: arxiv {len(xs)}, zotero {len(zs)}")
    # the whole Zotero library (metadata), to mark in_zotero for arXiv hits the Zotero search missed
    lib_items = [it for it in z.get_all("/items/top") if it["data"].get("itemType") not in ("attachment", "note")]
    hit_keys = set().union(*(L.keys(r) for r in records)) if records else set()
    for it in lib_items:
        r = L.zotero_record(it)
        if L.keys(r) & hit_keys:
            r["_source"] = "zotero_library"
            records.append(r)
    groups = L.dedupe(records)
    cands = []
    for g in groups:
        if all(r["_source"] == "zotero_library" for r in g):
            continue
        c = merge(g)
        c["score"] = round(sum(1.0 / (RRF_K + h["rank"]) for h in c["hits"]), 6)
        cands.append(c)
    cands.sort(key=lambda c: (-c["score"], L.norm_title(c["title"])))
    total = len(cands)
    cands = cands[:n] if not keep_all else cands
    lib = L.library_index(library)
    for i, c in enumerate(cands, 1):
        c["id"] = f"c{i:02d}"
        atts = []
        for key in c["zotero"]["item_keys"]:
            atts += [(k, p) for k, p in L.zotero_pdf_attachments(z, key)]
        c["zotero"]["pdf_attachment_keys"] = [k for k, p in atts if p]
        c["has_pdf"] = any(p for _k, p in atts)
        c["arxiv_pdf"] = bool(c["arxiv_id"])
        c["in_library"] = L.in_library(lib, c["doi"], c["arxiv_id"])
    order = ["id", "title", "authors", "year", "doi", "arxiv_id", "arxiv_version", "journal_ref", "venue",
             "abstract", "sources", "in_zotero", "zotero", "has_pdf", "arxiv_pdf", "in_library", "score", "hits"]
    cands = [{k: c.get(k) for k in order} for c in cands]
    counts.update({"records": len(records), "unique": total, "kept": len(cands),
                   "in_zotero": sum(c["in_zotero"] for c in cands),
                   "arxiv_only": sum(c["sources"] == ["arxiv"] and not c["in_zotero"] for c in cands),
                   "zotero_only": sum(c["sources"] == ["zotero"] for c in cands),
                   "both": sum(set(c["sources"]) == {"arxiv", "zotero"} for c in cands),
                   "has_pdf": sum(c["has_pdf"] for c in cands),
                   "in_library": sum(bool(c["in_library"]) for c in cands)})
    return cands, counts


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    ap.add_argument("--query", action="append", required=True, help="a search query (repeatable)")
    ap.add_argument("--out", required=True, help="candidates.json to write")
    ap.add_argument("--max", type=int, default=25, help="results per query and source, and candidates kept")
    ap.add_argument("--library", default=str(L.LIBRARY))
    ap.add_argument("--zotero-only", action="store_true",
                    help="search only the user's Zotero, not arXiv (user, 2026-11-25)")
    a = ap.parse_args(argv)
    kw = {"arxiv": (lambda q, n: [])} if a.zotero_only else {}
    cands, counts = run(a.query, a.max, library=Path(a.library), **kw)
    out = {"made": datetime.datetime.now().isoformat(timespec="seconds"), "tool": "lit_search.py",
           "queries": a.query, "max": a.max, "zotero_only": a.zotero_only, "ranking": f"reciprocal-rank fusion, k={RRF_K}",
           "counts": counts, "candidates": cands}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({"out": a.out, **{k: v for k, v in counts.items() if k != "per_query"}}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
