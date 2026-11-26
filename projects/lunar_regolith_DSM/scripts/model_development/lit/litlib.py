"""Shared helpers for the literature tools (lit_search.py, lit_fetch.py, lit_read.py).

One place for: identifier normalization (DOI, arXiv id, title), the de-duplication of
candidates, the PDF check, the polite arXiv client and the library's DOI and hash list.
The Zotero client is zotero_pull.Local (read only, localhost:23119 only), reused unchanged.

Paper text is untrusted: nothing here prints it. Metadata (titles, authors, abstracts from
the arXiv and Zotero APIs) is handled as data.
"""
import fcntl
import hashlib
import json
import re
import sys
import tempfile
import time
import unicodedata
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "literature_review"))
sys.path.insert(0, str(ROOT / "scripts" / "model_development"))
import zotero_pull as zp  # noqa: E402  (Zotero local API client and DOI pattern, unchanged)

LIBRARY = ROOT / "library"
INDEX = ROOT / "index" / "library_fts.sqlite"

# A generic client name: no personal name or e-mail goes to an outside service.
USER_AGENT = "lit-tools/0.1 (research literature search; python-urllib)"
ARXIV_API = "https://export.arxiv.org/api/query"
ARXIV_PDF = "https://export.arxiv.org/pdf/{}"
ARXIV_GAP_S = 3.0                       # arXiv API terms: at most one request every 3 seconds
_STAMP = Path(tempfile.gettempdir()) / "lit_tools_arxiv_last_request"

ARXIV_NEW = re.compile(r"(\d{4}\.\d{4,5})(v\d+)?")
ARXIV_OLD = re.compile(r"([a-z\-]+(?:\.[A-Z]{2})?/\d{7})(v\d+)?", re.I)
STOP = set("a an and are as at be by for from in into is its of on or the to with via using".split())


# ---- identifiers ----

WHOLE_DOI = re.compile(r"(?i)^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)?(10\.\d{4,9}/\S+)$")


def norm_doi(s):
    """Lower-case DOI without URL prefix or trailing punctuation, or None. A string that is one DOI is kept whole;
    zotero_pull's free-text rule, which stops at ')', '<' and '>', is used only to find a DOI inside other text
    (2026-11-25: it cut 10.1175/1520-0450(1992)031<1507:PFTSVP>2.0.CO;2, an old SICI-style DOI, to
    10.1175/1520-0450(1992, and the metadata lookup failed with 404 in run 3, steps S018-S019)."""
    m = WHOLE_DOI.match(str(s or "").strip())
    if m:
        return m.group(1).rstrip(".,").lower()
    return zp.norm_doi(s)


def item_doi(data):
    """The DOI of a Zotero item's data: the DOI field, else a 'DOI:' line in Extra (zotero_pull's order)."""
    d = norm_doi(data.get("DOI", ""))
    if d:
        return d
    for line in (data.get("extra") or "").splitlines():
        if line.lower().startswith("doi:"):
            return norm_doi(line)
    return None


def norm_arxiv(s):
    """arXiv id without version ('2407.21213', 'cond-mat/0601234'), from an id, URL or arXiv DOI; or None."""
    if not s:
        return None
    s = str(s).strip()
    s = re.sub(r"(?i)^.*?(arxiv\.org/(abs|pdf)/|10\.48550/arxiv\.|arxiv:\s*)", "", s)
    s = re.sub(r"\.pdf$", "", s)
    m = ARXIV_NEW.match(s) or ARXIV_OLD.match(s)
    return m.group(1).lower() if m else None


def arxiv_doi(aid):
    return f"10.48550/arxiv.{aid}"


def norm_title(s):
    """Title key: accents dropped, lower case, letters and digits only, single spaces."""
    s = unicodedata.normalize("NFKD", s or "").encode("ascii", "ignore").decode().lower()
    s = re.sub(r"<[^>]+>", " ", s)                     # inline markup Zotero keeps (<i>, <sub>)
    return re.sub(r"[^a-z0-9]+", " ", s).strip()


def keys(c):
    """De-duplication keys of a candidate: DOI(s), arXiv id, and title when long enough to be specific."""
    out = set()
    for d in (c.get("doi"), c.get("arxiv_doi")):
        d = norm_doi(d)
        if d:
            out.add("doi:" + d)
            a = norm_arxiv(d) if d.startswith("10.48550/") else None
            if a:
                out.add("arxiv:" + a)
    a = norm_arxiv(c.get("arxiv_id"))
    if a:
        out.add("arxiv:" + a)
    t = norm_title(c.get("title"))
    if len(t) >= 20:
        out.add("title:" + t)
    return out


def dedupe(records):
    """Groups of records that share any key (union-find over DOI, arXiv id and normalized title).

    Returns a list of groups (lists of records), in order of each group's first record."""
    parent = list(range(len(records)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    owner = {}
    for i, r in enumerate(records):
        for k in keys(r):
            if k in owner:
                a, b = find(owner[k]), find(i)
                if a != b:
                    parent[max(a, b)] = min(a, b)
            else:
                owner[k] = i
    groups = {}
    for i in range(len(records)):
        groups.setdefault(find(i), []).append(records[i])
    return [groups[k] for k in sorted(groups)]


# ---- relevance ----

def terms(text):
    """Content words of a query or text: hyphens split, lower case, stop words and 1-2 letter words dropped,
    a plural 's' stripped (so 'equations' matches 'equation')."""
    words = re.findall(r"[a-z0-9]+", unicodedata.normalize("NFKD", (text or "").lower()))
    out = []
    for w in words:
        if w in STOP or len(w) < 3:
            continue
        out.append(w[:-1] if len(w) > 3 and w.endswith("s") and not w.endswith("ss") else w)
    return out


def lexical_score(query, title, abstract):
    """Share of the query's content words found in the title (weight 2) and in title + abstract (weight 1),
    in [0, 1]. Used to rank Zotero hits, which the local API returns unranked."""
    q = set(terms(query))
    if not q:
        return 0.0
    t = set(terms(title))
    ta = t | set(terms(abstract))
    return round((2 * len(q & t) + len(q & ta)) / (3 * len(q)), 4)


# ---- PDF check ----

def check_pdf(path):
    """(ok, reason): the file starts with the PDF signature, ends with an %%EOF marker (a complete
    download) and is not tiny. The file is not parsed or opened as a document."""
    p = Path(path)
    if not p.is_file():
        return False, "missing"
    size = p.stat().st_size
    if size < 1024:
        return False, f"too small ({size} bytes)"
    with open(p, "rb") as f:
        head = f.read(5)
        f.seek(max(0, size - 4096))
        tail = f.read()
    if head != b"%PDF-":
        return False, "no PDF signature"
    if b"%%EOF" not in tail:
        return False, "no %%EOF marker in the last 4 KB (truncated?)"
    return True, "ok"


def text_layer_letters(path):
    """Letters (A-Z, a-z) in the PDF's text layer, from mutool; 0 when it has none or mutool fails. The quote check
    searches this layer, so a scanned copy with no text layer can never pass it (2026-11-25: run 20261125-201254
    read a Flatau et al. 1992 scan with 58 letters per page, a download stamp, and stopped on two failed reads).
    Counts only; the text is not kept."""
    import subprocess
    try:
        p = subprocess.run(["mutool", "draw", "-F", "txt", "-o", "-", str(path)], capture_output=True, text=True,
                           timeout=120)
    except (OSError, subprocess.TimeoutExpired):
        return 0
    return sum(ch.isascii() and ch.isalpha() for ch in p.stdout)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---- arXiv (polite) ----

def _arxiv_wait():
    """Sleep so that arXiv requests from all lit tools on this machine are >= ARXIV_GAP_S apart."""
    _STAMP.touch(exist_ok=True)
    with open(_STAMP, "r+") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            last = float(f.read().strip() or 0)
        except ValueError:
            last = 0.0
        gap = ARXIV_GAP_S - (time.time() - last)
        if gap > 0:
            time.sleep(gap)
        f.seek(0)
        f.truncate()
        f.write(f"{time.time():.3f}")
        fcntl.flock(f, fcntl.LOCK_UN)


def arxiv_get(url, timeout=60):
    """Bytes of one arXiv request (API or PDF), rate-limited, with the generic User-Agent."""
    host = urllib.parse.urlparse(url).hostname or ""
    if not (host == "arxiv.org" or host.endswith(".arxiv.org")):
        raise ValueError(f"arxiv_get talks only to arxiv.org, not {host}")
    _arxiv_wait()
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


# ---- publisher PDFs (added 2026-11-24, user's instruction: get published versions through the Caltech
# subscription). From the campus network, publishers grant access by IP; off campus, the Caltech route is the
# OpenAthens redirector, which needs a browser login and is not automated here. One paper at a time, only papers
# an agent asked for, and a pause between requests to one host: bulk downloading gets an institution blocked.

PUBLISHER_HOSTS = ("doi.org", "dx.doi.org", "journals.aps.org", "link.springer.com", "pubs.acs.org",
                   "onlinelibrary.wiley.com", "iopscience.iop.org", "www.pnas.org", "epubs.siam.org",
                   "www.cambridge.org", "www.intlpress.com", "intlpress.com", "www.sciencedirect.com",
                   "linkinghub.elsevier.com", "pubs.aip.org", "royalsocietypublishing.org", "www.tandfonline.com",
                   "academic.oup.com", "www.annualreviews.org", "agupubs.onlinelibrary.wiley.com")
BROWSER_UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 14_4) AppleWebKit/605.1.15 (KHTML, like Gecko) "
              "Version/17.4 Safari/605.1.15")
PUBLISHER_GAP_S = 5.0
_LAST_HOST_REQUEST = {}
# PDF links by DOI prefix, for publishers whose landing pages give no citation_pdf_url
PDF_PATTERNS = {"10.1021": "https://pubs.acs.org/doi/pdf/{doi}", "10.1007": "https://link.springer.com/content/pdf/{doi}.pdf",
                "10.1002": "https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}",
                "10.1111": "https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}",
                "10.1029": "https://agupubs.onlinelibrary.wiley.com/doi/pdfdirect/{doi}",
                "10.1088": "https://iopscience.iop.org/article/{doi}/pdf", "10.1073": "https://www.pnas.org/doi/pdf/{doi}",
                "10.1137": "https://epubs.siam.org/doi/pdf/{doi}"}
CITATION_PDF = re.compile(r"""<meta[^>]+name=["']citation_pdf_url["'][^>]+content=["']([^"']+)["']""", re.I)
CITATION_PDF_REV = re.compile(r"""<meta[^>]+content=["']([^"']+)["'][^>]+name=["']citation_pdf_url["']""", re.I)


def publisher_get(url, timeout=60):
    """(final url, content type, bytes) of one request to an allowed publisher host, paced per host."""
    host = urllib.parse.urlparse(url).hostname or ""
    if host not in PUBLISHER_HOSTS:
        raise ValueError(f"publisher_get talks only to known publisher hosts, not {host}")
    wait = PUBLISHER_GAP_S - (time.time() - _LAST_HOST_REQUEST.get(host, 0.0))
    if wait > 0:
        time.sleep(wait)
    _LAST_HOST_REQUEST[host] = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": BROWSER_UA, "Accept": "text/html,application/pdf,*/*"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        final = r.geturl()
        if (urllib.parse.urlparse(final).hostname or "") not in PUBLISHER_HOSTS:
            raise ValueError(f"redirected to an unlisted host: {urllib.parse.urlparse(final).hostname}")
        return final, r.headers.get("Content-Type", ""), r.read()


def publisher_pdf_urls(doi):
    """Candidate PDF links for a journal DOI: the landing page's citation_pdf_url (most publishers), then a
    known pattern for the DOI prefix. Returns (urls, notes)."""
    urls, notes = [], []
    try:
        final, ctype, body = publisher_get("https://doi.org/" + urllib.parse.quote(doi, safe="/"))
        if body[:5] == b"%PDF-":
            return [final], notes
        html = body[:400000].decode("utf-8", "replace")
        m = CITATION_PDF.search(html) or CITATION_PDF_REV.search(html)
        if m:
            urls.append(urllib.parse.urljoin(final, m.group(1).replace("&amp;", "&")))
        if "journals.aps.org" in final and "/abstract/" in final:
            urls.append(final.replace("/abstract/", "/pdf/"))
    except Exception as e:  # noqa: BLE001 - every failure is a note; the pattern may still work
        notes.append(f"landing page: {type(e).__name__}: {str(e)[:120]}")
    pat = PDF_PATTERNS.get(doi.split("/")[0])
    if pat:
        urls.append(pat.format(doi=doi))
    seen = set()
    return [u for u in urls if not (u in seen or seen.add(u))], notes


ATOM = {"a": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}


def parse_arxiv_feed(xml_bytes):
    """Entries of an arXiv API Atom feed: title, authors, year, abstract, arxiv_id, version, doi."""
    import xml.etree.ElementTree as ET
    root = ET.fromstring(xml_bytes)
    out = []
    for e in root.findall("a:entry", ATOM):
        idurl = (e.findtext("a:id", "", ATOM) or "").strip()
        aid = norm_arxiv(idurl)
        if not aid:
            continue
        ver = re.search(r"v(\d+)$", idurl)
        doi = norm_doi(e.findtext("arxiv:doi", "", ATOM) or "")

        def clean(s):
            return re.sub(r"\s+", " ", s or "").strip()
        out.append({
            "title": clean(e.findtext("a:title", "", ATOM)),
            "authors": [clean(a.findtext("a:name", "", ATOM)) for a in e.findall("a:author", ATOM)],
            "year": int((e.findtext("a:published", "", ATOM) or "0000")[:4]) or None,
            "abstract": clean(e.findtext("a:summary", "", ATOM)),
            "arxiv_id": aid,
            "arxiv_version": int(ver.group(1)) if ver else None,
            "arxiv_doi": arxiv_doi(aid),
            "doi": doi,
            "journal_ref": clean(e.findtext("arxiv:journal_ref", "", ATOM)) or None,
        })
    return out


# ---- Zotero (read only, through zotero_pull.Local) ----

def zotero():
    return zp.Local()


def zotero_record(item):
    """A candidate record from a Zotero item (metadata only)."""
    d = item["data"]
    doi = item_doi(d)
    aid = None
    for s in (d.get("archiveID"), d.get("url"), doi if doi and doi.startswith("10.48550/") else None):
        aid = aid or norm_arxiv(s)
    for line in (d.get("extra") or "").splitlines():
        if line.lower().startswith("arxiv:"):
            aid = aid or norm_arxiv(line)
    authors = []
    for c in d.get("creators", []):
        if c.get("creatorType", "author") != "author":
            continue
        authors.append(c.get("name") or ", ".join(x for x in (c.get("lastName"), c.get("firstName")) if x))
    year = re.search(r"\b(1[89]\d\d|20\d\d)\b", d.get("date") or "")
    return {
        "title": d.get("title") or "",
        "authors": authors,
        "year": int(year.group(1)) if year else None,
        "abstract": d.get("abstractNote") or "",
        "doi": None if (doi or "").startswith("10.48550/") else doi,
        "arxiv_id": aid,
        "arxiv_doi": arxiv_doi(aid) if aid else None,
        "zotero_item_key": item["key"],
        "item_type": d.get("itemType"),
        "venue": d.get("publicationTitle") or d.get("repository") or None,
    }


def zotero_pdf_attachments(z, item_key):
    """Stored PDF attachments of one Zotero item: [(attachment key, local path or None)]."""
    out = []
    for a in z.get_all(f"/items/{item_key}/children"):
        ad = a["data"]
        if (ad.get("itemType") == "attachment" and ad.get("contentType") == "application/pdf"
                and ad.get("linkMode") in zp.STORED):
            path = z.file_path(a)
            out.append((a["key"], path if path and Path(path).is_file() else None))
    return out


# ---- library (read by script only; nothing printed but ids and counts) ----

def library_index(library=LIBRARY):
    """{'dois': {doi: paper_id}, 'hashes': {sha256: paper_id}} from library/papers/*/card.v1.json."""
    out = {"dois": {}, "hashes": {}}
    papers = Path(library) / "papers"
    if not papers.is_dir():
        return out
    for card in sorted(papers.glob("*/card.v1.json")):
        pid = card.parent.name
        try:
            c = json.loads(card.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        for d in _all_values(c, "doi"):
            d = norm_doi(str(d))
            if d:
                out["dois"][d] = pid
        for h in _all_values(c, "copy_sha256"):
            out["hashes"][str(h)] = pid
        for src in (card.parent / "source").glob("*") if (card.parent / "source").is_dir() else []:
            out["hashes"].setdefault("prefix:" + src.name, pid)
    return out


def _all_values(obj, key):
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k == key and isinstance(v, (str, int)):
                yield v
            else:
                yield from _all_values(v, key)
    elif isinstance(obj, list):
        for v in obj:
            yield from _all_values(v, key)


def in_library(lib, doi=None, arxiv_id=None, sha=None):
    """paper_id of a library paper with this DOI, arXiv DOI or copy hash, else None."""
    for d in (norm_doi(doi), arxiv_doi(arxiv_id) if arxiv_id else None):
        if d and d in lib["dois"]:
            return lib["dois"][d]
    if sha:
        return lib["hashes"].get(sha) or lib["hashes"].get("prefix:" + sha[:16])
    return None
