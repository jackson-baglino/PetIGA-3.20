"""Tests for scripts/writing (run: venv_workflows/bin/python -m unittest discover -s scripts/writing/tests)."""
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[1]))              # scripts/, for agentlib

import check_cites  # noqa: E402
import check_outline  # noqa: E402
import check_pages  # noqa: E402
import facts_to_tex  # noqa: E402
import lint_numbers  # noqa: E402
import lint_style  # noqa: E402
import texlib  # noqa: E402

FACTS = {"run_calls": {"value": "400", "source": "REPORT.md"},
         "run_hours": {"value": "40.9", "source": "REPORT.md"}}
DOC = r"""\documentclass{IEEEtran}
\begin{document}
% para: intro-problem
Our agent line made \Fact{run_calls} calls in \Fact{run_hours} h, as in Fig.~\ref{fig:line}.
The error is $3\times10^{-3}$ and the model follows Kaempfer and Plapp~\cite{kp2009}.

% para: intro-goal
We derive a new model.
\label{endofbody}
\bibliography{refs}
Number after the body 12.
\end{document}
"""


class Texlib(unittest.TestCase):
    def test_body_stops_at_endofbody_and_drops_comments(self):
        b = texlib.body("\\begin{document}\nA 5 % comment 7\n\\label{endofbody}\nB 9\n")
        self.assertIn("A 5", b)
        self.assertNotIn("7", b)
        self.assertNotIn("9", b)

    def test_prose_blanks_math_cite_fact_and_keeps_lines(self):
        t = "x $a_1$ \\cite{k1} \\Fact{f2}\n\\begin{equation}\ny=3\n\\end{equation}\nz"
        p = texlib.prose(t)
        self.assertEqual(p.count("\n"), t.count("\n"))
        self.assertNotRegex(p, r"\d")

    def test_tabular_spec_with_nested_braces(self):
        t = "\\begin{tabular}{p{0.2\\columnwidth}p{0.4\\columnwidth}}\nA & 7 \\\\\n\\end{tabular}"
        p = texlib.prose(t)
        self.assertNotIn("0.2", p)
        self.assertIn("7", p)               # numbers in cells are still prose

    def test_prose_words_excludes_floats_and_math(self):
        t = "One two $x=3$ \\Fact{a}.\n\\begin{table}\nfour five six\n\\end{table}\n% seven\n"
        self.assertEqual(texlib.prose_words(t), 2)

    def test_paragraph_tags(self):
        paras = texlib.paragraphs(DOC)
        self.assertEqual(set(paras), {"intro-problem", "intro-goal"})
        self.assertIn("Kaempfer", paras["intro-problem"])


class Facts(unittest.TestCase):
    def test_render_and_escape(self):
        tex = facts_to_tex.render({"pct": {"value": "5%", "source": "x"}}, "facts.json")
        self.assertIn(r"\csname fact@pct\endcsname{5\%}", tex)

    def test_fact_without_source_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "f.json"
            p.write_text(json.dumps({"a": {"value": "1", "source": ""}}))
            with self.assertRaises(ValueError):
                facts_to_tex.load_facts(p)

    def test_non_fact_keys_skipped(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "f.json"
            p.write_text(json.dumps({"a": {"value": "1", "source": "s"}, "missing": ["x"]}))
            facts, skipped = facts_to_tex.load_facts(p)
            self.assertEqual((list(facts), skipped), (["a"], ["missing"]))


class Numbers(unittest.TestCase):
    def test_clean_document_passes(self):
        r = lint_numbers.check(DOC, FACTS)
        self.assertEqual(r["bare"], [])
        self.assertEqual(r["unknown_facts"], [])

    def test_bare_number_and_unknown_fact_fail(self):
        doc = DOC.replace(r"\Fact{run_hours}", "41").replace(r"\Fact{run_calls}", r"\Fact{run_cals}")
        r = lint_numbers.check(doc, FACTS)
        self.assertEqual([x[1] for x in r["bare"]], ["41"])
        self.assertEqual([x[1] for x in r["unknown_facts"]], ["run_cals"])

    def test_lit_is_listed_not_failed(self):
        r = lint_numbers.check(DOC.replace("We derive", r"In \Lit{2024} we derive"), FACTS)
        self.assertEqual(r["bare"], [])
        self.assertEqual([x[1] for x in r["lit"]], ["2024"])


class Style(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = lint_style.load_profile(lint_style.DEFAULT_PROFILE)

    def kinds(self, text, sev="error"):
        issues, _ = lint_style.check("\\begin{document}\n" + text + "\n\\end{document}", self.p)
        return sorted({i["kind"] for i in issues if i["severity"] == sev})

    def test_clean_sentence(self):
        self.assertEqual(self.kinds("We solve the heat equation on a uniform mesh of square elements."), [])

    def test_banned_spelling_code_question(self):
        self.assertEqual(self.kinds("This novel scheme is modelled after S230. Is it better?"),
                         ["banned", "code", "question", "spelling"])

    def test_comparative_needs_evidence(self):
        self.assertEqual(self.kinds("The agent is significantly faster than the baseline."), ["needs_evidence"])
        self.assertEqual(self.kinds(r"The agent is significantly faster (\Fact{run_hours} h)."), [])
        self.assertEqual(self.kinds(r"The agent is significantly faster~\cite{x}."), [])

    def test_hyphen_and_acronym_warn(self):
        self.assertEqual(self.kinds("We built a fact-checking harness for the LLM.", "warn"),
                         ["acronym", "hyphen"])
        self.assertEqual(self.kinds("We built a phase-field harness for the large language model (LLM).",
                                    "warn"), [])


class Pages(unittest.TestCase):
    def test_label_page(self):
        self.assertEqual(check_pages.body_page(r"\newlabel{endofbody}{{V}{4}{}{section*.3}{}}"), 4)
        self.assertEqual(check_pages.body_page(r"\newlabel{endofbody}{{}{5}}"), 5)
        self.assertIsNone(check_pages.body_page(r"\newlabel{other}{{}{1}}"))


BIB = """@article{kp2009,
  title = {Phase-field modeling of dry snow metamorphism},
  doi = {10.1103/PhysRevE.79.031502},
  year = {2009},
}
@article{unused,
  title = {Unused},
  year = {2000},
}
"""


class Cites(unittest.TestCase):
    def ledger(self, **kw):
        e = {"key": "kp2009", "sentence": "the model follows Kaempfer and Plapp",
             "paper": "kaempfer_plapp_2009", "page": 3, "quote": "dry snow"}
        e.update(kw)
        return [{k: v for k, v in e.items() if v is not None}]

    def run_check(self, ledger, found=True, doc=DOC, crossref=None):
        return check_cites.check({"d.tex": doc}, check_cites.parse_bib(BIB), ledger,
                                 lambda *a: found, crossref)

    def test_good(self):
        r = self.run_check(self.ledger())
        self.assertEqual(r["fail"], [])
        self.assertTrue(any("unused" in w for w in r["warn"]))

    def test_quote_not_on_page_fails(self):
        self.assertTrue(any("quote not found" in f for f in self.run_check(self.ledger(), found=False)["fail"]))

    def test_cite_without_ledger_and_unknown_key(self):
        r = self.run_check([], doc=DOC.replace("kp2009", "kp2010"))
        self.assertTrue(any("not in the .bib" in f for f in r["fail"]))
        self.assertTrue(any("no ledger entry" in f for f in r["fail"]))

    def test_stale_ledger_and_missing_note(self):
        r = self.run_check(self.ledger(sentence="a sentence that is not there", quote=None))
        self.assertTrue(any("stale" in f for f in r["fail"]))
        self.assertTrue(any("no note" in f for f in r["fail"]))

    def test_note_instead_of_quote_is_a_warning(self):
        r = self.run_check(self.ledger(paper=None, page=None, quote=None, note="software"))
        self.assertEqual(r["fail"], [])

    def test_one_line_entry_with_nested_braces(self):
        b = check_cites.parse_bib("@article{x, title={Solving {PDEs} in complex geometries}, DOI={10.4310/a.b}, "
                                  "year={2009} }\n")
        self.assertEqual(b["x"], {"type": "article", "doi": "10.4310/a.b",
                                  "title": "Solving PDEs in complex geometries", "year": "2009"})

    def test_abstract_quote(self):
        led = self.ledger(paper=None, page=None, quote="dry snow metamorphism", abstract="arxiv:0000.00000")
        ok = check_cites.check({"d.tex": DOC}, check_cites.parse_bib(BIB), led, None, None,
                               lambda ref: "A model of Dry  Snow metamorphism.")
        self.assertEqual(ok["fail"], [])
        bad = check_cites.check({"d.tex": DOC}, check_cites.parse_bib(BIB), led, None, None, lambda ref: "other text")
        self.assertTrue(any("not found in the abstract" in f for f in bad["fail"]))

    def test_crossref_mismatch(self):
        fake = {"title": ["Something else entirely"], "issued": {"date-parts": [[2011]]}}
        r = self.run_check(self.ledger(), crossref=lambda doi: fake)
        self.assertTrue(any("Crossref" in f and "year" in f for f in r["fail"]))
        ok = {"title": ["Phase-field modeling of dry snow metamorphism"], "issued": {"date-parts": [[2009]]}}
        self.assertEqual(self.run_check(self.ledger(), crossref=lambda doi: ok)["fail"], [])
        short = {"title": ["Phase-field"], "issued": {"date-parts": [[2009]]}}
        self.assertTrue(self.run_check(self.ledger(), crossref=lambda doi: short)["fail"])   # 2 words: not enough
        sub = {"title": ["Phase-field modeling of dry"], "issued": {"date-parts": [[2009]]}}
        self.assertEqual(self.run_check(self.ledger(), crossref=lambda doi: sub)["fail"], [])


OUTLINE = {"document": "t", "audience": "course", "sections": [{"id": "intro", "title": "Introduction", "paragraphs": [
    {"id": "intro-problem", "claim": "The agent line made many calls and follows Kaempfer and Plapp.",
     "evidence": ["fact:run_calls", "fact:run_hours", "cite:kp2009", "fig:fig:line"], "why": "scale"},
    {"id": "intro-goal", "claim": "We derive a new model.", "evidence": [], "why": "goal"}]}]}


class Outline(unittest.TestCase):
    def test_matching_draft_passes(self):
        r = check_outline.check(OUTLINE, {"d.tex": DOC})
        self.assertEqual(r["fail"], [])

    def test_missing_evidence_and_unapproved_paragraph(self):
        doc = DOC.replace(r"\cite{kp2009}", "").replace("% para: intro-goal", "% para: extra")
        r = check_outline.check(OUTLINE, {"d.tex": doc})
        msgs = " ".join(r["fail"])
        self.assertIn("cite:kp2009", msgs)
        self.assertIn("'extra' is not in the outline", msgs)
        self.assertIn("'intro-goal' has no", msgs)

    def test_reverse_outline_rows_and_unclear(self):
        rev = {"paragraphs": [{"id": "intro-problem", "claim": "The line made calls, following Kaempfer and Plapp."},
                              {"id": "intro-goal", "claim": "?", "unclear": True}]}
        r = check_outline.check(OUTLINE, {"d.tex": DOC}, rev)
        self.assertEqual(len(r["rows"]), 2)
        self.assertTrue(any("could not state" in f for f in r["fail"]))

    def test_bad_schema(self):
        self.assertTrue(check_outline.check({"document": "x"}, {"d.tex": DOC})["fail"])


if __name__ == "__main__":
    unittest.main()
