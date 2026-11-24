#!/usr/bin/env python3
"""Fetch publisher PDFs through the user's Caltech Library session (OpenAthens), in a real browser.

    # once, by the user (a browser window opens; sign in with access.caltech and Duo):
    venv_workflows/bin/python scripts/model_development/lit/browser_session.py login
    # is the saved session still good?
    venv_workflows/bin/python scripts/model_development/lit/browser_session.py check
    # one paper:
    venv_workflows/bin/python scripts/model_development/lit/browser_session.py fetch --doi 10.1021/acs.cgd.4c00539 --out <dir>

Added 2026-11-24 at the user's request: the course permits using the user's Caltech Library access, and some
publishers (ACS, International Press) refuse scripted downloads even from the campus network.

How the credentials are handled:
- The user types the username, password and Duo approval into the browser window. No script, file, log or
  chat ever holds the password.
- The browser keeps its session cookies in a private profile folder outside the repository
  (~/.local/share/lit_browser/caltech, mode 700). Delete that folder to sign out.
- Nothing prints a cookie or a token.

How it is used: one paper at a time, only papers an agent picked, with a pause between papers, through Caltech's
OpenAthens redirector (https://go.openathens.net/redirector/caltech.edu?url=..., Caltech Library FAQ 393661).
Bulk downloading gets an institution's access blocked. Every file must pass the PDF check (litlib.check_pdf).
"""
import argparse
import json
import os
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import litlib as L  # noqa: E402

PROFILE = Path.home() / ".local" / "share" / "lit_browser" / "caltech"
REDIRECTOR = "https://go.openathens.net/redirector/caltech.edu?url="
TEST_URL = "https://pubs.acs.org/doi/10.1021/acs.cgd.4c00539"     # Moure & Fu 2024 (the user's group)
LOGIN_HOSTS = ("openathens.net", "login.caltech.edu", "duosecurity.com", "access.caltech.edu", "idp.caltech.edu")
GAP_S = 10.0
CITATION_PDF_JS = "() => { const m = document.querySelector('meta[name=\"citation_pdf_url\"]'); " \
                  "return m ? m.content : null; }"


def _context(p, headless):
    PROFILE.mkdir(parents=True, exist_ok=True)
    os.chmod(PROFILE, 0o700)
    return p.chromium.launch_persistent_context(str(PROFILE), headless=headless, accept_downloads=True,
                                                viewport={"width": 1200, "height": 900})


def _on_login_page(url):
    host = urllib.parse.urlparse(url).hostname or ""
    return any(host == h or host.endswith("." + h) for h in LOGIN_HOSTS)


def login(timeout_s=300):
    """Open a visible browser at the OpenAthens redirector; wait until the user has signed in (the page reaches
    the publisher), then close and keep the session."""
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        ctx = _context(p, headless=False)
        page = ctx.new_page()
        page.goto(REDIRECTOR + urllib.parse.quote(TEST_URL, safe=""), wait_until="domcontentloaded")
        print("A browser window is open. Sign in with your access.caltech account (and Duo). "
              f"Waiting up to {timeout_s // 60} min for the publisher page...", flush=True)
        t0 = time.time()
        while time.time() - t0 < timeout_s:
            if "pubs.acs.org" in (urllib.parse.urlparse(page.url).hostname or "") and not _on_login_page(page.url):
                print("signed in: the session is saved in the private browser profile", flush=True)
                ctx.close()
                return 0
            time.sleep(2)
        ctx.close()
        print("timed out before reaching the publisher page; run login again", flush=True)
        return 1


def fetch(doi, out, headless=True):
    """(path, None) of the PDF of a journal DOI fetched through the saved session, or (None, reason)."""
    from playwright.sync_api import sync_playwright
    doi = L.norm_doi(doi)
    if not doi:
        return None, "no DOI"
    dest_dir = Path(out) / "untrusted" / "downloads" / doi.replace("/", "_")
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / "publisher_session.pdf"
    with sync_playwright() as p:
        ctx = _context(p, headless=headless)
        try:
            page = ctx.new_page()
            page.goto(REDIRECTOR + urllib.parse.quote("https://doi.org/" + doi, safe=""), wait_until="domcontentloaded",
                      timeout=90000)
            page.wait_for_timeout(3000)
            if _on_login_page(page.url):
                return None, "the Caltech session has expired: NEEDS THE USER (run browser_session.py login)"
            pdf_url = page.evaluate(CITATION_PDF_JS)
            pattern = L.PDF_PATTERNS.get(doi.split("/")[0])
            urls = [u for u in (pdf_url, pattern.format(doi=doi) if pattern else None) if u]
            if not urls:
                return None, f"no PDF link found on the landing page ({urllib.parse.urlparse(page.url).hostname})"
            notes = []
            for u in urls:
                u = urllib.parse.urljoin(page.url, u)
                r = ctx.request.get(u, timeout=120000)          # the browser's cookies go with the request
                body = r.body()
                if body[:5] == b"%PDF-":
                    dest.write_bytes(body)
                else:                                          # some sites serve the PDF only as a download
                    try:
                        with page.expect_download(timeout=60000) as dl:
                            page.goto(u)
                        dl.value.save_as(str(dest))
                    except Exception as e:  # noqa: BLE001
                        notes.append(f"{urllib.parse.urlparse(u).hostname}: HTTP {r.status}, not a PDF "
                                     f"({type(e).__name__})")
                        continue
                ok, why = L.check_pdf(dest)
                if ok:
                    return dest, None
                notes.append(f"{urllib.parse.urlparse(u).hostname}: {why}")
            return None, "; ".join(notes)[:400]
        finally:
            ctx.close()
            time.sleep(GAP_S)


def check():
    """0 when the saved session reaches the publisher without a login page."""
    if not PROFILE.exists():
        print("no saved session: run login")
        return 1
    from playwright.sync_api import sync_playwright
    with sync_playwright() as p:
        ctx = _context(p, headless=True)
        page = ctx.new_page()
        page.goto(REDIRECTOR + urllib.parse.quote(TEST_URL, safe=""), wait_until="domcontentloaded", timeout=90000)
        page.wait_for_timeout(3000)
        ok = not _on_login_page(page.url)
        host = urllib.parse.urlparse(page.url).hostname
        ctx.close()
    print(json.dumps({"session_ok": ok, "landed_on": host}))
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("login")
    sub.add_parser("check")
    f = sub.add_parser("fetch")
    f.add_argument("--doi", required=True)
    f.add_argument("--out", required=True)
    f.add_argument("--show", action="store_true", help="run the browser visibly")
    a = ap.parse_args(argv)
    if a.cmd == "login":
        return login()
    if a.cmd == "check":
        return check()
    path, why = fetch(a.doi, a.out, headless=not a.show)
    print(json.dumps({"doi": a.doi, "pdf": str(path) if path else None, "reason": why,
                      "sha256": L.sha256(path) if path else None}))
    return 0 if path else 1


if __name__ == "__main__":
    sys.exit(main())
