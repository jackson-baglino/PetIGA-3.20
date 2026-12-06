#!/usr/bin/env python3
"""Build the literature workflow's corpus: seeds, keyword searches and citation chasing, with abstracts.

    venv_workflows/bin/python scripts/model_development/lit/lit_corpus.py --out <corpus dir> \\
        [--seeds workflows/model-development/literature/seeds.json] [--briefs workflows/model-development/literature/briefs] \\
        [--cap 250] [--per-seed 30] [--per-term 20] [--pilot 40] [--offline]

Stage 0 of the literature workflow (plan of 2026-11-24, after the course's Scenario C, which starts from a given
corpus). Every step is deterministic given the cached responses, so the corpus can be rebuilt exactly:
1. Seeds (seeds.json, approved by the user): each resolved by title, first author and year through Semantic
   Scholar's title match; the DOI it found is recorded. An unresolved seed is flagged, never guessed.
2. Keyword searches: Semantic Scholar paper search, one query per include term of the six briefs, --per-term
   results each. (Semantic Scholar indexes arXiv; the user's Zotero is matched below.)
3. Citation chasing: each resolved seed's references and citing papers (one page of up to 1000 each), scored on
   the include terms; the top --per-seed of each kind are kept, ties by Semantic Scholar id.
4. De-duplication by DOI, arXiv id or normalized title (litlib.dedupe).
5. Selection under --cap: every seed; then up to cap/6 per family (the family whose include terms the record
   matches most), by score then id; then the rest by score then id.
6. Abstracts: Semantic Scholar's, else the user's Zotero item, else Crossref, else the publisher's landing page
   (citation_abstract or description meta tags, through litlib.publisher_get's host list). A paper still without
   one goes to title_only.json: not ranked, offered to the user (critic review 2026-11-24).
7. --pilot N: a deterministic subset (resolved seeds first, then round-robin over the families by score).
Every HTTP response is cached under <out>/cache/ with its URL, parameters and date; --offline uses only the cache.
A Semantic Scholar API key, if any, is read from S2_API_KEY or the macOS keychain item 'semantic-scholar-api';
it is never printed or written. Writes <out>/manifest.csv (paper_id, title, authors, year, doi, arxiv_id,
s2_id, abstract, abstract_source, sources, query_family, score, in_zotero), manifest.json (provenance) and
title_only.json. Prints counts only: abstracts are untrusted text.
"""
import argparse
import csv
import datetime
import hashlib
import html
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import litlib as L  # noqa: E402

ROOT = L.ROOT
S2 = "https://api.semanticscholar.org/graph/v1"
FIELDS = "paperId,externalIds,title,abstract,year,authors,venue"
FAMILIES = ("embedded_boundary", "solid_as_phase", "boundary_condition_pf", "sharp_interface", "immersed_penalized",
            "other_method")
GAP_S = {"api.semanticscholar.org": 1.1, "api.crossref.org": 0.5}
_last = {}


class Offline(Exception):
    pass


def s2_key():
    k = os.environ.get("S2_API_KEY")
    if k:
        return k
    try:
        p = subprocess.run(["security", "find-generic-password", "-s", "semantic-scholar-api", "-w"],
                           capture_output=True, text=True, timeout=10)
        return p.stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def cached_get(cache, url, params=None, headers=None, offline=False, tries=6):
    """JSON (or text) of a GET, from the cache when present; else fetched with pacing and backoff, then cached."""
    full = url + ("?" + urllib.parse.urlencode(params, doseq=True) if params else "")
    key = hashlib.sha256(full.encode()).hexdigest()[:24]
    f = Path(cache) / f"{key}.json"
    if f.exists():
        return json.loads(f.read_text())["response"]
    if offline:
        raise Offline(full)
    host = urllib.parse.urlparse(url).hostname or ""
    for attempt in range(tries):
        wait = GAP_S.get(host, 1.0) - (time.time() - _last.get(host, 0.0))
        if wait > 0:
            time.sleep(wait)
        _last[host] = time.time()
        req = urllib.request.Request(full, headers={"User-Agent": "lit-tools/0.1 (research literature search)",
                                                    **(headers or {})})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                body = r.read().decode("utf-8", "replace")
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = json.dumps({"_status": 404})
                break
            if e.code in (429, 500, 502, 503, 504) and attempt < tries - 1:
                time.sleep(min(60, 2 ** (attempt + 1)))
                continue
            raise
        except urllib.error.URLError:
            if attempt < tries - 1:
                time.sleep(min(60, 2 ** (attempt + 1)))
                continue
            raise
    try:
        resp = json.loads(body)
    except ValueError:
        resp = {"_text": body}
    Path(cache).mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps({"url": full.split("&api_key")[0], "date": datetime.date.today().isoformat(),
                             "response": resp}) + "\n")
    return resp


def record(p, source):
    """A candidate record (litlib shape) from a Semantic Scholar paper."""
    ext = p.get("externalIds") or {}
    return {"title": p.get("title") or "", "authors": [a.get("name", "") for a in p.get("authors") or []][:8],
            "year": p.get("year"), "abstract": p.get("abstract") or "", "doi": L.norm_doi(ext.get("DOI")),
            "arxiv_id": L.norm_arxiv(ext.get("ArXiv")), "s2_id": p.get("paperId"), "venue": p.get("venue") or "",
            "sources": [source]}


def term_hits(rec, briefs):
    text = (rec["title"] + " " + rec["abstract"]).lower()
    return {fam: sum(1 for t in b["include_terms"] if t.lower() in text) for fam, b in briefs.items()}


def score(rec, briefs):
    h = term_hits(rec, briefs)
    fam = max(FAMILIES, key=lambda f: (h[f], -FAMILIES.index(f)))
    return sum(h.values()), fam


def merge(group):
    """One record from a de-duplication group: the first non-empty value of each field; sources united."""
    out = dict(group[0])
    for r in group[1:]:
        for k, v in r.items():
            if k == "sources":
                out["sources"] = sorted(set(out["sources"]) | set(v))
            elif not out.get(k) and v:
                out[k] = v
    return out


def crossref_abstract(cache, doi, offline):
    try:
        r = cached_get(cache, "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/"), offline=offline)
    except (Offline, urllib.error.URLError, urllib.error.HTTPError):
        return ""
    a = ((r or {}).get("message") or {}).get("abstract") or ""
    return html.unescape(re.sub(r"<[^>]+>", " ", a)).strip()


META_ABS = re.compile(r"""<meta[^>]+name=["'](citation_abstract|dc\.description|description)["'][^>]+content=["']([^"']{200,})["']""", re.I)


def landing_abstract(cache, doi, offline):
    key = Path(cache) / ("landing_" + hashlib.sha256(doi.encode()).hexdigest()[:24] + ".json")
    if key.exists():
        return json.loads(key.read_text())["abstract"]
    if offline:
        return ""
    try:
        _final, _ct, body = L.publisher_get("https://doi.org/" + urllib.parse.quote(doi, safe="/"))
    except Exception:  # noqa: BLE001 - a blocked or unlisted publisher just leaves the abstract missing
        body = b""
    m = META_ABS.search(body[:400000].decode("utf-8", "replace"))
    a = html.unescape(m.group(2)).strip() if m else ""
    key.write_text(json.dumps({"doi": doi, "date": datetime.date.today().isoformat(), "abstract": a}) + "\n")
    return a


def build(out, seeds_file, briefs_dir, cap, per_seed, per_term, pilot, offline):
    out = Path(out)
    cache = out / "cache"
    briefs = {json.loads(p.read_text())["family"]: json.loads(p.read_text()) for p in sorted(Path(briefs_dir).glob("*.json"))}
    seeds = json.loads(Path(seeds_file).read_text())["seeds"]
    key = None if offline else s2_key()
    hdr = {"x-api-key": key} if key else {}
    recs, seed_log, query_log = [], [], []
    seed_ids = []
    for s in seeds:                                                   # 1. seeds
        r = cached_get(cache, f"{S2}/paper/search/match", {"query": s["title"], "fields": FIELDS + ",authors"},
                       hdr, offline)
        hit = ((r or {}).get("data") or [None])[0]
        ok = bool(hit) and (not s.get("year") or hit.get("year") in (s["year"], s["year"] - 1, s["year"] + 1)) and \
            any(s["first_author"].split()[-1].lower() in a.get("name", "").lower() for a in hit.get("authors") or [])
        seed_log.append({**s, "resolved": ok, "s2_id": hit.get("paperId") if ok else None,
                         "doi": L.norm_doi((hit.get("externalIds") or {}).get("DOI")) if ok else None,
                         "matched_title": hit.get("title") if hit else None})
        if ok:
            recs.append(record(hit, "seed"))
            seed_ids.append(hit["paperId"])
    for fam, b in briefs.items():                                     # 2. keyword searches
        for t in b["include_terms"]:
            r = cached_get(cache, f"{S2}/paper/search", {"query": t, "limit": per_term, "fields": FIELDS}, hdr, offline)
            data = (r or {}).get("data") or []
            query_log.append({"family": fam, "term": t, "results": len(data)})
            recs += [record(p, f"search:{fam}") for p in data]
    for sid in seed_ids:                                              # 3. citation chasing
        for kind, inner in (("references", "citedPaper"), ("citations", "citingPaper")):
            r = cached_get(cache, f"{S2}/paper/{sid}/{kind}", {"fields": FIELDS, "limit": 1000}, hdr, offline)
            got = [record(x[inner], f"{kind[:-1]}:{sid}") for x in (r or {}).get("data") or [] if x.get(inner, {}).get("paperId")]
            got.sort(key=lambda x: (-score(x, briefs)[0], x["s2_id"]))
            recs += got[:per_seed]
            query_log.append({"seed": sid, "kind": kind, "fetched": len(got), "kept": min(per_seed, len(got))})
    merged = [merge(g) for g in L.dedupe(recs)]                       # 4. de-duplication
    for m in merged:
        m["score"], m["query_family"] = score(m, briefs)
        m["is_seed"] = m.get("s2_id") in seed_ids or "seed" in m["sources"]
    order = sorted(merged, key=lambda m: (-m["score"], m.get("s2_id") or m["title"]))
    chosen = [m for m in order if m["is_seed"]]                       # 5. selection
    quota = max(0, (cap - len(chosen)) // len(FAMILIES))
    for fam in FAMILIES:
        chosen += [m for m in order if m["query_family"] == fam and m not in chosen][:quota]
    chosen += [m for m in order if m not in chosen][:max(0, cap - len(chosen))]
    if pilot:                                                         # 7. pilot subset
        sub = [m for m in chosen if m["is_seed"]][:pilot // 3]
        pools = {f: [m for m in order if m in chosen and m["query_family"] == f and m not in sub] for f in FAMILIES}
        i = 0
        while len(sub) < pilot and any(pools.values()):
            f = FAMILIES[i % len(FAMILIES)]
            if pools[f]:
                sub.append(pools[f].pop(0))
            i += 1
        chosen = sub
    zot = {}                                                          # 6. abstracts
    if not offline:
        try:
            z = L.zotero()
            for it in z.get_all("/items/top"):
                zr = L.zotero_record(it)
                for k in L.keys(zr):
                    zot[k] = zr
        except Exception:  # noqa: BLE001 - Zotero closed: its abstracts and flags are simply not used
            zot = {}
    title_only = []
    for m in chosen:
        zr = next((zot[k] for k in L.keys(m) if k in zot), None)
        m["in_zotero"] = bool(zr)
        m["zotero_item_key"] = (zr or {}).get("zotero_item_key") or ""
        m["abstract_source"] = "semantic_scholar" if m["abstract"] else ""
        if not m["abstract"] and zr and zr.get("abstract"):
            m["abstract"], m["abstract_source"] = zr["abstract"], "zotero"
        if not m["abstract"] and m.get("doi"):
            a = crossref_abstract(cache, m["doi"], offline)
            if a:
                m["abstract"], m["abstract_source"] = a, "crossref"
        if not m["abstract"] and m.get("doi"):
            a = landing_abstract(cache, m["doi"], offline)
            if a:
                m["abstract"], m["abstract_source"] = a, "publisher_page"
    chosen.sort(key=lambda m: (not m["is_seed"], -m["score"], m.get("s2_id") or m["title"]))
    for i, m in enumerate(chosen, 1):
        m["paper_id"] = f"P{i:03d}"
        if not m["abstract"]:
            title_only.append(m["paper_id"])
    out.mkdir(parents=True, exist_ok=True)
    cols = ["paper_id", "title", "authors", "year", "doi", "arxiv_id", "s2_id", "abstract", "abstract_source",
            "sources", "query_family", "score", "in_zotero", "zotero_item_key", "is_seed"]
    with open(out / "manifest.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for m in chosen:
            w.writerow({**m, "authors": "; ".join(m["authors"]), "sources": "; ".join(m["sources"])})
    (out / "title_only.json").write_text(json.dumps(title_only) + "\n")
    by_src = {}
    for m in chosen:
        by_src[m["abstract_source"] or "none"] = by_src.get(m["abstract_source"] or "none", 0) + 1
    prov = {"made": datetime.datetime.now().isoformat(timespec="seconds"), "tool": "lit_corpus.py",
            "seeds_file": str(seeds_file), "seeds_sha256": L.sha256(seeds_file), "briefs_dir": str(briefs_dir),
            "settings": {"cap": cap, "per_seed": per_seed, "per_term": per_term, "pilot": pilot, "offline": offline,
                         "api_key_used": bool(key)},
            "seeds": seed_log, "queries": query_log, "raw_records": len(recs), "after_dedupe": len(merged),
            "selected": len(chosen), "abstract_sources": by_src, "title_only": len(title_only),
            "by_query_family": {f: sum(1 for m in chosen if m["query_family"] == f) for f in FAMILIES},
            "cache_files": len(list(cache.glob("*.json"))) if cache.exists() else 0}
    (out / "manifest.json").write_text(json.dumps(prov, indent=1, ensure_ascii=False) + "\n")
    return prov


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    lit = ROOT / "workflows" / "model-development" / "literature"
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", default=str(lit / "seeds.json"))
    ap.add_argument("--briefs", default=str(lit / "briefs"))
    ap.add_argument("--cap", type=int, default=250)
    ap.add_argument("--per-seed", type=int, default=30)
    ap.add_argument("--per-term", type=int, default=20)
    ap.add_argument("--pilot", type=int, default=0)
    ap.add_argument("--offline", action="store_true", help="use only cached responses (exact rebuild)")
    a = ap.parse_args(argv)
    try:
        prov = build(a.out, Path(a.seeds), Path(a.briefs), a.cap, a.per_seed, a.per_term, a.pilot, a.offline)
    except urllib.error.HTTPError as e:
        print(json.dumps({"stopped": f"HTTP {e.code} from {urllib.parse.urlparse(e.url).hostname} after retries",
                          "hint": "Semantic Scholar rate-limits clients without a key: set S2_API_KEY (or the keychain "
                                  "item 'semantic-scholar-api') and rerun; finished requests are cached and reused"}))
        return 3
    except Offline as e:
        print(json.dumps({"stopped": "--offline and a request is not in the cache", "url_host":
                          urllib.parse.urlparse(str(e)).hostname}))
        return 3
    print(json.dumps({k: prov[k] for k in ("raw_records", "after_dedupe", "selected", "abstract_sources",
                                           "title_only", "by_query_family")} |
                     {"seeds_resolved": sum(s["resolved"] for s in prov["seeds"]), "seeds": len(prov["seeds"])},
                     indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
