# PROTOTYPE for stage D1 (WORKFLOW.md §13), from a one-off run on 2026-11-22 (assignment 5, question 5).
# Not part of the frozen B1 line. Lessons: OpenAlex cursor paging needs an API key (HTTP 401 without);
# the shared free budget ran out after ~23 requests (HTTP 429), so responses are cached by URL and
# keyword search falls back to Crossref (fewer abstracts). Seeds and terms must be user-approved (D2 rule).
#!/usr/bin/env python3
"""One-off discovery for question 5 (retreating ice front in regolith pores), D1-style, outside the frozen B1 line.

    python3 -I discover_q5.py <out_dir>

Seeds and terms below were approved by the user on 2026-11-22. For each seed it collects the referenced works and the
citing works from OpenAlex; for each term the top 50 OpenAlex search hits. Every request URL and raw response is saved
(with sha256) under <out_dir>/raw/. Candidates are scored by a transparent rule (printed): 2 points per seed link,
1 per search term that found it, plus keyword hits in title+abstract. Nothing is read or judged here.
"""
import hashlib, json, os, re, sys, time, urllib.parse, urllib.request

SEEDS = {
    "kachmar_ceres_2026": "10.1029/2025JE009421",
    "schorghofer_aharonson_2014": "10.1088/0004-637X/788/2/169",
    "mellon_2009": "10.1029/2009JE003417",
    "bramson_2025": "10.1029/2024JE008360",
    "gundlach_2018": "10.1093/mnras/sty1839",
    "johnson_2025": "10.1021/acs.jpcc.4c06637",
}
TERMS = ["sublimation lag regolith", "ice table retreat vapor diffusion", "sublimation front porous medium",
         "thermal extraction water ice lunar regolith", "Knudsen diffusion icy regolith"]
KEYWORDS = [r"sublimat", r"\blag\b", r"ice table", r"regolith", r"\bpor(e|ous|osity)", r"vapou?r", r"diffusi",
            r"knudsen", r"retreat", r"\bfront\b", r"desiccat", r"extract", r"lunar|\bmoon\b", r"permanently shadowed",
            r"dust (mantle|layer)", r"ice[- ]cemented", r"ice[- ]rich", r"mining|harvest"]
API = "https://api.openalex.org"
SELECT = "id,doi,title,publication_year,cited_by_count,type,abstract_inverted_index,primary_location"
OUT = sys.argv[1]
RAW = os.path.join(OUT, "raw")
os.makedirs(RAW, exist_ok=True)
n_req = 0


def get(path, params):
    global n_req
    url = (path if path.startswith("http") else API + path) + "?" + urllib.parse.urlencode(params)
    reqs = os.path.join(OUT, "requests.tsv")
    if os.path.exists(reqs):
        for line in open(reqs):
            i, h, u = line.rstrip("\n").split("\t")
            if u == url:
                return json.loads(open(os.path.join(RAW, f"{int(i):04d}_{h[:12]}.json"), "rb").read())
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "lit-discovery-script"}),
                                        timeout=60) as r:
                body = r.read()
            break
        except Exception as e:  # back off on 429/5xx/timeouts
            print("retry", attempt, e, file=sys.stderr)
            time.sleep(2 ** attempt)
    else:
        raise SystemExit("request failed: " + url)
    n_req = sum(1 for _ in open(reqs)) + 1 if os.path.exists(reqs) else 1
    h = hashlib.sha256(body).hexdigest()
    with open(os.path.join(RAW, f"{n_req:04d}_{h[:12]}.json"), "wb") as f:
        f.write(body)
    with open(os.path.join(OUT, "requests.tsv"), "a") as f:
        f.write(f"{n_req}\t{h}\t{url}\n")
    time.sleep(0.15)
    return json.loads(body)


def abstract(w):
    inv = w.get("abstract_inverted_index") or {}
    pos = {p: word for word, ps in inv.items() for p in ps}
    return " ".join(pos[i] for i in sorted(pos))


cands = {}


def add(w, how):
    k = w["id"].rsplit("/", 1)[-1]
    c = cands.setdefault(k, {"id": k, "doi": (w.get("doi") or "").replace("https://doi.org/", ""),
                             "title": w.get("title") or "", "year": w.get("publication_year"),
                             "cited_by": w.get("cited_by_count"), "type": w.get("type"),
                             "venue": ((w.get("primary_location") or {}).get("source") or {}).get("display_name"),
                             "abstract": abstract(w), "found_by": []})
    if how not in c["found_by"]:  # noqa
        c["found_by"].append(how)


seed_ids = {}
for name, doi in SEEDS.items():
    w = get(f"/works/doi:{doi}", {"select": "id,title,referenced_works"})
    sid = w["id"].rsplit("/", 1)[-1]
    seed_ids[sid] = name
    refs = [r.rsplit("/", 1)[-1] for r in w.get("referenced_works", [])]
    print(f"seed {name}: {sid}, {len(refs)} references", file=sys.stderr)
    for i in range(0, len(refs), 50):
        res = get("/works", {"filter": "openalex_id:" + "|".join(refs[i:i + 50]), "per-page": 50, "select": SELECT})
        for x in res["results"]:
            add(x, f"ref_of:{name}")
    page = 1  # page numbers, not cursors: cursor paging returned HTTP 401 without an API key (2026-11-22)
    while True:
        res = get("/works", {"filter": f"cites:{sid}", "per-page": 200, "page": page, "select": SELECT})
        for x in res["results"]:
            add(x, f"cites:{name}")
        if page * 200 >= res["meta"]["count"] or not res["results"]:
            break
        page += 1
for t in TERMS:  # Crossref, because the OpenAlex free daily budget ran out (HTTP 429) on 2026-11-22
    res = get("https://api.crossref.org/works", {"query": t, "rows": 50,
              "select": "DOI,title,issued,is-referenced-by-count,type,container-title,abstract"})["message"]
    print(f"term '{t}' (Crossref): {res['total-results']} hits, kept top {len(res['items'])}", file=sys.stderr)
    for it in res["items"]:
        doi = it["DOI"].lower()
        hit = next((c for c in cands.values() if c["doi"].lower() == doi), None)
        if hit is None:
            hit = cands.setdefault("doi:" + doi, {"id": "doi:" + doi, "doi": doi, "title": (it.get("title") or [""])[0],
                  "year": ((it.get("issued") or {}).get("date-parts") or [[None]])[0][0],
                  "cited_by": it.get("is-referenced-by-count"), "type": it.get("type"),
                  "venue": (it.get("container-title") or [None])[0],
                  "abstract": re.sub(r"<[^>]+>", " ", it.get("abstract") or ""), "found_by": []})
        if f"term:{t}" not in hit["found_by"]:
            hit["found_by"].append(f"term:{t}")

for sid in seed_ids:
    cands.pop(sid, None)
for c in cands.values():
    text = (c["title"] + " " + c["abstract"]).lower()
    c["kw"] = sum(bool(re.search(k, text)) for k in KEYWORDS)
    c["seed_links"] = sum(h.startswith(("ref_of:", "cites:")) for h in c["found_by"])
    c["term_hits"] = sum(h.startswith("term:") for h in c["found_by"])
    c["score"] = 2 * c["seed_links"] + c["term_hits"] + c["kw"]
ranked = sorted(cands.values(), key=lambda c: (-c["score"], -(c["cited_by"] or 0)))
json.dump({"seeds": SEEDS, "terms": TERMS, "keywords": KEYWORDS, "requests": n_req,
           "rule": "score = 2*seed_links + term_hits + keyword_hits(title+abstract)", "candidates": ranked},
          open(os.path.join(OUT, "candidates.json"), "w"), indent=1)
print(f"{len(ranked)} candidates from {n_req} requests; rule: score = 2*seed_links + term_hits + keyword_hits",
      file=sys.stderr)
