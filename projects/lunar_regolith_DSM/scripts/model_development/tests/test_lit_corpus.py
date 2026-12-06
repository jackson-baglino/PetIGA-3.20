"""lit_corpus.py: the corpus is the same when rebuilt from the same responses, seeds are resolved only when title,
author and year agree, and papers without an abstract go to the title-only list. No network (fixture responses).

Run: venv_workflows/bin/python -m unittest scripts.model_development.tests.test_lit_corpus
"""
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lit"))
import lit_corpus as C  # noqa: E402


def paper(i, title, abstract="", year=2020, author="Smith", doi=None):
    return {"paperId": f"s2_{i:03d}", "title": title, "abstract": abstract, "year": year,
            "authors": [{"name": f"A. {author}"}], "venue": "", "externalIds": {"DOI": doi} if doi else {}}


def fake_get(cache, url, params=None, headers=None, offline=False, tries=6):
    if url.endswith("/search/match"):
        if "diffuse domain" in params["query"].lower():
            return {"data": [paper(1, params["query"], "a diffuse domain method for complex geometry", 2009, "Li")]}
        return {"data": [paper(2, "Something else entirely", "", 1990, "Nobody")]}       # wrong author and year
    if url.endswith("/paper/search"):
        t = params["query"]
        return {"data": [paper(100 + len(t), f"Paper about {t}", f"we study {t} with a phase field", 2021),
                         paper(300 + len(t), f"Untitled study of {t}", "", 2019)]}
    if url.endswith("/references") or url.endswith("/citations"):
        inner = "citedPaper" if url.endswith("/references") else "citingPaper"
        return {"data": [{inner: paper(500 + k, f"Linked paper {k} smoothed boundary", "smoothed boundary phase field")}
                         for k in range(5)]}
    return {}


class TestCorpus(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        d = Path(self.tmp.name)
        (d / "briefs").mkdir()
        for fam in C.FAMILIES:
            (d / "briefs" / f"{fam}.json").write_text(json.dumps({"family": fam, "include_terms": [f"{fam} term"]}))
        (d / "briefs" / "embedded_boundary.json").write_text(json.dumps(
            {"family": "embedded_boundary", "include_terms": ["diffuse domain", "smoothed boundary"]}))
        (d / "seeds.json").write_text(json.dumps({"seeds": [
            {"family": "embedded_boundary", "first_author": "Li", "year": 2009, "title": "A diffuse domain approach"},
            {"family": "other_method", "first_author": "Karma", "year": 1998, "title": "Quantitative phase field"}]}))
        self.d = d
        self._orig = C.cached_get
        C.cached_get = fake_get
        C.crossref_abstract = lambda cache, doi, offline: ""
        C.landing_abstract = lambda cache, doi, offline: ""

    def tearDown(self):
        C.cached_get = self._orig
        self.tmp.cleanup()

    def build(self, name):
        return C.build(self.d / name, self.d / "seeds.json", self.d / "briefs", 20, 3, 5, 0, True)

    def test_rebuild_is_identical(self):
        self.build("a")
        self.build("b")
        self.assertEqual((self.d / "a" / "manifest.csv").read_text(), (self.d / "b" / "manifest.csv").read_text())

    def test_seed_resolution_requires_author_and_year(self):
        prov = self.build("a")
        self.assertEqual([s["resolved"] for s in prov["seeds"]], [True, False])

    def test_missing_abstracts_go_to_title_only(self):
        prov = self.build("a")
        title_only = json.loads((self.d / "a" / "title_only.json").read_text())
        self.assertEqual(prov["title_only"], len(title_only))
        self.assertGreater(len(title_only), 0)
        manifest = (self.d / "a" / "manifest.csv").read_text()
        self.assertTrue(manifest.splitlines()[1].startswith("P001,A diffuse domain approach"))   # seed first


if __name__ == "__main__":
    unittest.main()
