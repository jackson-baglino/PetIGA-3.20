"""Tests for the literature tools in scripts/model_development/lit/ (lit_search, lit_fetch, lit_read).

Offline by default: synthetic records, synthetic PDFs, a fake Zotero client and a recorded arXiv API response
(fixtures/arxiv_smoothed_boundary.xml, metadata only, recorded 2026-11-23 with the query lit_search builds for
"smoothed boundary method", max_results=3). No library, no model call.

The live check (LiveTest) runs only with LIT_LIVE=1: it queries arXiv and the Zotero local API and downloads
one arXiv PDF into a temporary folder; nothing is added to the library.

Run: venv_workflows/bin/python -m unittest scripts.model_development.tests.test_lit
     LIT_LIVE=1 venv_workflows/bin/python -m unittest scripts.model_development.tests.test_lit.LiveTest
"""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path

LIT = Path(__file__).resolve().parents[1] / "lit"
sys.path.insert(0, str(LIT))
import litlib as L  # noqa: E402
import lit_search as S  # noqa: E402
import lit_fetch as F  # noqa: E402
import lit_read as R  # noqa: E402

FIX = Path(__file__).resolve().parent / "fixtures"
GOOD_PDF = b"%PDF-1.4\n" + b"0" * 2000 + b"\ntrailer\n<<>>\n%%EOF\n"


class IdentifierTest(unittest.TestCase):
    def test_norm_arxiv(self):
        for s in ("2407.21213", "2407.21213v3", "arXiv:2407.21213v1", "https://arxiv.org/abs/2407.21213v2",
                  "https://arxiv.org/pdf/2407.21213.pdf", "10.48550/arXiv.2407.21213"):
            self.assertEqual(L.norm_arxiv(s), "2407.21213", s)
        self.assertEqual(L.norm_arxiv("cond-mat/9605142v1"), "cond-mat/9605142")
        self.assertIsNone(L.norm_arxiv("https://pubs.acs.org/doi/10.1021/acs.cgd.4c00539"))
        self.assertIsNone(L.norm_arxiv(None))

    def test_norm_doi_and_title(self):
        self.assertEqual(L.norm_doi("https://doi.org/10.1103/PhysRevE.79.031502."), "10.1103/physreve.79.031502")
        self.assertEqual(L.norm_title("Lervåg: <i>Analysis</i> of the Diffuse-Domain method"),
                         "lervag analysis of the diffuse domain method")


class DedupeTest(unittest.TestCase):
    def test_arxiv_and_journal_versions_merge(self):
        x = {"title": "A phase-field model for wet snow metamorphism", "arxiv_id": "2407.21213",
             "doi": "10.1021/acs.cgd.4c00539", "arxiv_doi": "10.48550/arxiv.2407.21213"}
        z = {"title": "A Phase-Field Model for Wet Snow Metamorphism", "doi": "10.1021/ACS.CGD.4C00539"}
        groups = L.dedupe([x, z])
        self.assertEqual(len(groups), 1)

    def test_merge_through_a_chain(self):
        # a shares the DOI with b, b shares the arXiv id with c: one paper
        a = {"title": "Title one is long enough here", "doi": "10.1000/abc"}
        b = {"title": "Something else entirely different", "doi": "10.1000/ABC", "arxiv_id": "1107.5341v2"}
        c = {"title": "Third wording of the title", "arxiv_id": "arXiv:1107.5341"}
        d = {"title": "An unrelated paper on ice sintering", "doi": "10.1000/zzz"}
        groups = L.dedupe([a, b, c, d])
        self.assertEqual([len(g) for g in groups], [3, 1])

    def test_title_only_merge_needs_a_specific_title(self):
        long1 = {"title": "Smoothed Boundary Method for Diffusion-Related PDEs"}
        long2 = {"title": "smoothed boundary method for diffusion related PDEs"}
        self.assertEqual(len(L.dedupe([long1, long2])), 1)
        short1, short2 = {"title": "Introduction"}, {"title": "Introduction"}
        self.assertEqual(len(L.dedupe([short1, short2])), 2)       # a short title is not a key

    def test_different_papers_stay_apart(self):
        a = {"title": "Phase-field models in materials science", "doi": "10.1088/0965-0393/17/7/073001"}
        b = {"title": "Phase-field modeling of dry snow metamorphism", "doi": "10.1103/physreve.79.031502"}
        self.assertEqual(len(L.dedupe([a, b])), 2)


class PdfCheckTest(unittest.TestCase):
    def check(self, data):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "f.pdf"
            p.write_bytes(data)
            return L.check_pdf(p)

    def test_good(self):
        self.assertEqual(self.check(GOOD_PDF), (True, "ok"))

    def test_html_error_page(self):
        ok, why = self.check(b"<!DOCTYPE html><html>" + b"x" * 3000 + b"</html>")
        self.assertFalse(ok)
        self.assertIn("signature", why)

    def test_truncated(self):
        ok, why = self.check(GOOD_PDF[:-12] + b"0" * 5000)
        self.assertFalse(ok)
        self.assertIn("EOF", why)

    def test_tiny_and_missing(self):
        self.assertFalse(self.check(b"%PDF-1.4\n%%EOF")[0])
        self.assertEqual(L.check_pdf("/nonexistent/x.pdf"), (False, "missing"))


class ArxivFeedTest(unittest.TestCase):
    def test_recorded_feed(self):
        recs = L.parse_arxiv_feed((FIX / "arxiv_smoothed_boundary.xml").read_bytes())
        self.assertEqual(len(recs), 3)
        for r in recs:
            self.assertTrue(r["title"] and r["authors"] and r["year"] and r["abstract"])
            self.assertEqual(r["arxiv_doi"], "10.48550/arxiv." + r["arxiv_id"])
            self.assertIsNotNone(L.norm_arxiv(r["arxiv_id"]))
        self.assertTrue(any(r["doi"] for r in recs))             # a journal DOI given by arXiv is kept

    def test_clauses_search_title_and_abstract_only(self):
        cl = S.arxiv_clauses("phase-field model of the ice")
        self.assertEqual(cl[0], '(ti:"phase field" OR abs:"phase field")')
        self.assertEqual(len(cl), 3)                              # 'of', 'the' dropped
        self.assertFalse(any("all:" in c or "au:" in c for c in cl))


class FakeZotero:
    """Stands in for zotero_pull.Local: items, children and stored-file paths from dicts."""

    def __init__(self, items, children=None, files=None):
        self.items, self.children, self.files = items, children or {}, files or {}

    def get_all(self, path, params=None):
        if path.endswith("/children"):
            return self.children.get(path.split("/")[2], [])
        q = (params or {}).get("q")
        if not q:
            return self.items
        return [i for i in self.items if all(w in json.dumps(i["data"]).lower() for w in q.lower().split())]

    def file_path(self, att):
        return self.files.get(att["key"])


def zitem(key, title, doi=None, abstract="", extra=None, item_type="journalArticle"):
    return {"key": key, "data": {"key": key, "itemType": item_type, "title": title, "DOI": doi or "",
                                 "abstractNote": abstract, "date": "2009", "extra": extra or "",
                                 "creators": [{"creatorType": "author", "lastName": "Doe", "firstName": "J."}]}}


class SearchMergeTest(unittest.TestCase):
    def test_merge_rank_and_zotero_flags(self):
        items = [zitem("K1", "Phase-field modeling of dry snow metamorphism", "10.1103/PhysRevE.79.031502",
                       "sublimation and vapor diffusion in snow"),
                 zitem("K2", "Smoothed boundary method for complex domains", "10.1000/sbm"),
                 zitem("K3", "An arXiv paper the user saved", extra="arXiv: 1812.03613")]
        z = FakeZotero(items, children={"K1": [{"key": "A1", "data": {"itemType": "attachment",
                                                                    "contentType": "application/pdf",
                                                                    "linkMode": "imported_file"}}]})

        def fake_arxiv(q, n):
            return [{"title": "Phase-field modeling of dry snow metamorphism", "authors": ["T. K."], "year": 2008,
                     "abstract": "", "arxiv_id": "0801.0001", "arxiv_version": 1,
                     "arxiv_doi": "10.48550/arxiv.0801.0001", "doi": "10.1103/physreve.79.031502"},
                    {"title": "Higher-order accurate diffuse-domain methods", "authors": ["F. Y."], "year": 2018,
                     "abstract": "", "arxiv_id": "1812.03613", "arxiv_version": 2,
                     "arxiv_doi": "10.48550/arxiv.1812.03613", "doi": None},
                    {"title": "Only on arXiv: a paper about snow vapor", "authors": ["A. B."], "year": 2020,
                     "abstract": "", "arxiv_id": "2001.00001", "arxiv_version": 1,
                     "arxiv_doi": "10.48550/arxiv.2001.00001", "doi": None}][:n]
        with tempfile.TemporaryDirectory() as tmp:
            # a temporary file stands in for Zotero's stored PDF
            pdf = Path(tmp) / "k1.pdf"
            pdf.write_bytes(GOOD_PDF)
            z.files = {"A1": str(pdf)}
            cands, counts = S.run(["snow metamorphism"], 10, z=z, arxiv=fake_arxiv,
                                  library=Path(tmp) / "nolib", log=lambda *a: None)
        by_title = {c["title"]: c for c in cands}
        k = by_title["Phase-field modeling of dry snow metamorphism"]
        self.assertEqual(k["sources"], ["arxiv", "zotero"])
        self.assertEqual(k["doi"], "10.1103/physreve.79.031502")    # the journal DOI, not the arXiv one
        self.assertTrue(k["in_zotero"] and k["has_pdf"])
        self.assertEqual(k["zotero"]["pdf_attachment_keys"], ["A1"])
        self.assertEqual(k["id"], "c01")                              # found by both sources: ranked first
        # found only by arXiv, but the user has it in Zotero (matched by arXiv id from the library listing)
        y = next(c for c in cands if c["arxiv_id"] == "1812.03613")
        self.assertEqual(y["sources"], ["arxiv"])
        self.assertTrue(y["in_zotero"])
        self.assertEqual(counts["arxiv_only"], 1)
        self.assertEqual(len({c["id"] for c in cands}), len(cands))

    def test_zotero_only_search_skips_arxiv(self):
        """--zotero-only (user, 2026-11-25) passes an empty arXiv source: only Zotero records are candidates."""
        items = [zitem("K1", "Phase-field modeling of dry snow metamorphism", "10.1103/PhysRevE.79.031502",
                       "sublimation and vapor diffusion in snow")]
        with tempfile.TemporaryDirectory() as tmp:
            cands, counts = S.run(["snow metamorphism"], 10, z=FakeZotero(items), arxiv=lambda q, n: [],
                                  library=Path(tmp) / "nolib", log=lambda *a: None)
        self.assertTrue(cands and all(c["sources"] == ["zotero"] for c in cands))
        self.assertEqual(counts["per_query"][0]["arxiv"], 0)


class DoiTest(unittest.TestCase):
    def test_whole_doi_kept_with_parentheses_and_angle_brackets(self):
        sici = "10.1175/1520-0450(1992)031<1507:PFTSVP>2.0.CO;2"
        self.assertEqual(L.norm_doi(sici), sici.lower())
        self.assertEqual(L.norm_doi("https://doi.org/" + sici), sici.lower())
        self.assertEqual(L.item_doi({"DOI": sici}), sici.lower())
        self.assertEqual(L.norm_doi("10.1103/PhysRevE.79.031502."), "10.1103/physreve.79.031502")
        # inside other text the free-text rule still finds the DOI
        self.assertEqual(L.norm_doi("see doi 10.1000/abc) for details"), "10.1000/abc")


class FetchTest(unittest.TestCase):
    def test_resolve_by_id_doi_or_arxiv(self):
        cands = [{"id": "c01", "doi": "10.1000/X", "arxiv_id": "1107.5341"}]
        for p in ("c01", "10.1000/x", "https://doi.org/10.1000/X", "arXiv:1107.5341v2"):
            self.assertIs(F.resolve(cands, p), cands[0], p)
        self.assertIsNone(F.resolve(cands, "c02"))

    def test_dry_run_statuses(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            lib = tmp / "library"
            (lib / "papers" / "doe_2009_ab12").mkdir(parents=True)
            (lib / "papers" / "doe_2009_ab12" / "card.v1.json").write_text(json.dumps(
                {"identifiers": {"doi": "10.1000/inlib"}, "copies": [{"copy_sha256": "f" * 64}]}))
            good, bad = tmp / "good.pdf", tmp / "bad.pdf"
            good.write_bytes(GOOD_PDF)
            bad.write_bytes(b"<html>not a pdf</html>" + b"x" * 2000)
            att = lambda k: {"key": k, "data": {"itemType": "attachment", "contentType": "application/pdf",  # noqa: E731
                                                "linkMode": "imported_file"}}
            z = FakeZotero([], children={"I1": [att("A1")], "I2": [att("A2")]},
                           files={"A1": str(good), "A2": str(bad)})
            cands = [{"id": "c01", "title": "t1", "doi": "10.1000/INLIB", "in_zotero": True,
                      "zotero": {"item_keys": ["I1"]}},
                     {"id": "c02", "title": "t2", "doi": "10.1000/new", "in_zotero": True,
                      "zotero": {"item_keys": ["I1"]}},
                     {"id": "c03", "title": "t3", "doi": "10.1000/bad", "in_zotero": True,
                      "zotero": {"item_keys": ["I2"]}},
                     {"id": "c04", "title": "t4", "doi": None, "arxiv_id": "2001.00001", "in_zotero": False,
                      "zotero": {"item_keys": []}}]
            res, idx = F.fetch(cands, ["c01", "c02", "c03", "c04", "c99"], tmp / "out", library=lib,
                               index=tmp / "idx.sqlite", dry_run=True, z=z, log=lambda *a: None)
        st = {r["pick"]: r["status"] for r in res}
        self.assertEqual(st, {"c01": "already_in_library", "c02": "would_add", "c03": "no_pdf",
                              "c04": "would_add", "c99": "not_in_candidates"})
        r2 = next(r for r in res if r["pick"] == "c02")
        self.assertEqual((r2["source"], r2["zotero_attachment_key"]), ("zotero", "A1"))
        self.assertEqual(next(r for r in res if r["pick"] == "c04")["source"], "arxiv")
        self.assertIn("signature", next(r for r in res if r["pick"] == "c03")["message"])
        self.assertIsNone(idx)                                          # nothing added, no index rebuild
        # Zotero only (user, 2026-11-25): the arXiv-only candidate is not taken from arXiv
        with tempfile.TemporaryDirectory() as tmp:
            res, _ = F.fetch([dict(cands[3])], ["c04"], Path(tmp) / "out", library=Path(tmp) / "lib",
                             index=Path(tmp) / "i", dry_run=True, z=z, log=lambda *a: None, zotero_only=True)
        self.assertEqual(res[0]["status"], "no_pdf")
        self.assertNotEqual(res[0].get("source"), "arxiv")

    def test_same_file_already_in_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            good = tmp / "good.pdf"
            good.write_bytes(GOOD_PDF)
            lib = tmp / "library"
            (lib / "papers" / "doe_2009_ab12").mkdir(parents=True)
            (lib / "papers" / "doe_2009_ab12" / "card.v1.json").write_text(json.dumps(
                {"identifiers": {"doi": "10.1000/other"}, "copies": [{"copy_sha256": L.sha256(good)}]}))
            att = {"key": "A1", "data": {"itemType": "attachment", "contentType": "application/pdf",
                                         "linkMode": "imported_file"}}
            z = FakeZotero([], children={"I1": [att]}, files={"A1": str(good)})
            cands = [{"id": "c01", "title": "t", "doi": "10.1000/new", "in_zotero": True, "zotero": {"item_keys": ["I1"]}}]
            res, _ = F.fetch(cands, ["c01"], tmp / "out", library=lib, index=tmp / "i", dry_run=True, z=z,
                             log=lambda *a: None)
        self.assertEqual((res[0]["status"], res[0]["paper_id"]), ("already_in_library", "doe_2009_ab12"))


class TextLayerChoiceTest(unittest.TestCase):
    """2026-11-25: a scanned copy without a text layer can never pass the quote check, so the fetch takes the
    Zotero PDF with the fullest text layer and the reader the library copy with the fullest one."""

    def test_fetch_prefers_the_copy_with_text(self):
        with tempfile.TemporaryDirectory() as tmp:
            scan, text = Path(tmp) / "scan.pdf", Path(tmp) / "text.pdf"
            scan.write_bytes(GOOD_PDF)
            text.write_bytes(GOOD_PDF + b" ")
            att = lambda k: {"key": k, "data": {"itemType": "attachment", "contentType": "application/pdf",  # noqa: E731
                                                "linkMode": "imported_file"}}
            z = FakeZotero([], children={"I1": [att("A1"), att("A2")]}, files={"A1": str(scan), "A2": str(text)})
            letters = {str(scan): 400, str(text): 15000}
            orig = L.text_layer_letters
            L.text_layer_letters = lambda pth: letters[str(pth)]
            try:
                path, key = F.zotero_pdf({"zotero": {"item_keys": ["I1"]}}, z)
            finally:
                L.text_layer_letters = orig
        self.assertEqual(key, "A2")

    def test_reader_prefers_the_library_copy_with_text(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib = Path(tmp)
            pdir = lib / "papers" / "p_1992_ab12"
            for h, made in (("aaaa", "2026-11-25T21:00"), ("bbbb", "2026-11-25T20:00")):
                (pdir / "content" / h / "images").mkdir(parents=True)
                (pdir / "content" / h / "manifest.json").write_text(json.dumps({"made": made}))
                (pdir / "source" / h).mkdir(parents=True)
                (pdir / "source" / h / f"{h}.pdf").write_bytes(GOOD_PDF)
            letters = {"aaaa.pdf": 400, "bbbb.pdf": 15000}
            orig = L.text_layer_letters
            L.text_layer_letters = lambda pth: letters[Path(pth).name]
            try:
                content, pdf = R.library_copy(lib, "p_1992_ab12")
            finally:
                L.text_layer_letters = orig
        self.assertEqual(content.name, "bbbb")       # older, but the only one the quote check can search


class ReadAdapterTest(unittest.TestCase):
    def test_questions_forms(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "q.json"
            p.write_text(json.dumps(["What governs phi?", "How is vapor coupled?"]))
            self.assertEqual([q["id"] for q in R.load_questions(p)], ["Q1", "Q2"])
            p.write_text(json.dumps({"questions": [{"id": "kinetics", "text": "x"}, "y"]}))
            self.assertEqual([q["id"] for q in R.load_questions(p)], ["kinetics", "Q2"])
            p.write_text(json.dumps([]))
            with self.assertRaises(SystemExit):
                R.load_questions(p)

    def test_equations_marked_unchecked(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            (c / "equations.jsonl").write_text(json.dumps({"page_pdf": 3, "number": "12", "latex": "a=b"}) + "\n"
                                               + json.dumps({"page_pdf": 4, "number": None, "latex": "c"}) + "\n")
            eqs = R.mineru_equations(c)
        self.assertEqual(len(eqs), 2)
        self.assertTrue(all(e["source"] == "mineru-extraction" and e["quote_checked"] is False for e in eqs))
        self.assertEqual((eqs[0]["number"], eqs[0]["page_pdf"]), ("12", 3))

    def test_page_offsets(self):
        def c(cited, found):
            return {"page_pdf": cited, "quote_check": {"found_on": found}}
        self.assertEqual(R.page_offsets([c(2, [3]), c(5, [6]), c(4, [4]), c(7, []), c(1, [1, 2])]),
                         {"0": 1, "1": 2})

    def test_library_copy_picks_latest(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib = Path(tmp)
            for h, made in (("aaaa", "2026-01-01T00:00:00"), ("bbbb", "2026-02-01T00:00:00")):
                c = lib / "papers" / "p" / "content" / h
                (c / "images").mkdir(parents=True)
                (c / "manifest.json").write_text(json.dumps({"made": made}))
                (lib / "papers" / "p" / "source" / h).mkdir(parents=True)
                (lib / "papers" / "p" / "source" / h / "x.pdf").write_bytes(GOOD_PDF)
            self.assertEqual(R.library_copy(lib, "p")[0].name, "bbbb")
            self.assertEqual(R.library_copy(lib, "p", "aa")[0].name, "aaaa")
            with self.assertRaises(SystemExit):
                R.library_copy(lib, "missing")


@unittest.skipUnless(os.environ.get("LIT_LIVE") == "1", "live check: set LIT_LIVE=1")
class LiveTest(unittest.TestCase):
    def test_arxiv_query_parses(self):
        recs = S.arxiv_search("smoothed boundary method", 3)
        self.assertEqual(len(recs), 3)
        self.assertTrue(all(r["arxiv_id"] and r["title"] for r in recs))

    def test_zotero_reachable_read_only(self):
        z = L.zotero()
        recs = S.zotero_search(z, "phase-field snow metamorphism", 5)
        self.assertGreater(len(recs), 0)

    def test_arxiv_pdf_download_and_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            path, why = F.arxiv_pdf({"arxiv_id": "1812.03613"}, tmp)
            self.assertIsNotNone(path, why)
            self.assertTrue(L.check_pdf(path)[0])


if __name__ == "__main__":
    unittest.main()


class UniformOffsetTest(unittest.TestCase):
    """A cover page shifts every quote by one page; a scattered set of misplaced quotes is not corrected."""

    @staticmethod
    def claim(cited, found, words=12):
        return {"page_pdf": cited, "quote_check": {"ok": False, "words": words, "on_cited_page": cited in found,
                                                   "found_on": found}}

    def test_cover_page_offset_is_corrected(self):
        claims = [self.claim(p, [p + 1]) for p in (2, 3, 5, 7)]
        k = R.uniform_offset(claims)
        self.assertEqual(k, 1)
        R.apply_offset(claims, k)
        self.assertTrue(all(c["quote_check"]["ok"] for c in claims))
        self.assertTrue(all("correction" in c["quote_check"] for c in claims))

    def test_mixed_offsets_are_not_corrected(self):
        claims = [self.claim(2, [3]), self.claim(4, [6]), self.claim(5, [9]), self.claim(8, [7])]
        self.assertEqual(R.uniform_offset(claims), 0)

    def test_any_quote_on_its_cited_page_blocks_the_correction(self):
        claims = [self.claim(p, [p + 1]) for p in (2, 3, 5, 7)] + [self.claim(9, [9])]
        self.assertEqual(R.uniform_offset(claims), 0)

    def test_short_quote_stays_failed(self):
        claims = [self.claim(p, [p + 1]) for p in (2, 3, 5)] + [self.claim(6, [7], words=5)]
        R.apply_offset(claims, R.uniform_offset(claims))
        self.assertFalse(claims[-1]["quote_check"]["ok"])


class TestPublisherRoute(unittest.TestCase):
    """The publisher-PDF route (2026-11-24), offline: link discovery and the host allowlist."""

    def test_citation_pdf_url_and_pattern(self):
        import litlib as LL
        html = b'<html><meta name="citation_pdf_url" content="https://journals.aps.org/pre/pdf/10.1103/X"></html>'
        orig = LL.publisher_get
        LL.publisher_get = lambda url, timeout=60: ("https://journals.aps.org/pre/abstract/10.1103/X", "text/html", html)
        try:
            urls, notes = LL.publisher_pdf_urls("10.1103/X")
            self.assertEqual(urls, ["https://journals.aps.org/pre/pdf/10.1103/X"])
            urls, _ = LL.publisher_pdf_urls("10.1021/acs.x")
            self.assertEqual(urls[-1], "https://pubs.acs.org/doi/pdf/10.1021/acs.x")
        finally:
            LL.publisher_get = orig

    def test_unlisted_host_refused(self):
        import litlib as LL
        with self.assertRaises(ValueError):
            LL.publisher_get("https://example.com/paper.pdf")
