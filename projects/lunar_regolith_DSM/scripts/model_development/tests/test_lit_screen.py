"""lit_screen.py: every planted error in a screening row is caught; coverage finds orphans; the shortlist is
deterministic with its family floors. Synthetic abstracts only (no paper text).

Run: venv_workflows/bin/python -m unittest scripts.model_development.tests.test_lit_screen
"""
import copy
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lit"))
import lit_screen as S  # noqa: E402

ABS = ("We present a smoothed boundary method in which the complex geometry is embedded by a domain parameter. "
       "A phase-field model tracks the moving corrosion front. The scheme conserves mass exactly. "
       "Surface tension is included through the curvature of the front. The effect of wetting is not considered.")
MANIFEST = {"P001": {"paper_id": "P001", "title": "Smoothed boundary corrosion", "abstract": ABS},
            "P002": {"paper_id": "P002", "title": "Another paper", "abstract": "A level set method for Stefan problems "
                     "with fixed obstacles conserves energy across the moving interface."}}


def row(**over):
    r = {"paper_id": "P001", "family": "embedded_boundary", "also_fits": [], "applications": ["corrosion"],
         "physics": [], "decision": "shortlist_candidate", "reason": "embedded fixed geometry with a moving front",
         "solid_representation": {"value": "embedded_field",
                                  "quote": "the complex geometry is embedded by a domain parameter"},
         "claims": {
             "fixed_solid": {"value": "yes", "quote": "the complex geometry is embedded by a domain parameter"},
             "moving_interface": {"value": "yes", "quote": "A phase-field model tracks the moving corrosion front"},
             "conservation": {"value": "yes", "quote": "The scheme conserves mass exactly"},
             "curvature_gt": {"value": "yes", "quote": "Surface tension is included through the curvature"},
             "contact_angle": {"value": "no", "quote": "The effect of wetting is not considered"}}}
    r.update(over)
    return r


class TestValidate(unittest.TestCase):
    def test_good_row_passes(self):
        self.assertEqual(S.validate_screen_row(row(), MANIFEST), [])

    def test_bad_quote_is_caught(self):
        r = row()
        r["claims"]["conservation"]["quote"] = "The scheme conserves energy and mass exactly"
        self.assertTrue(any("not found verbatim" in e for e in S.validate_screen_row(r, MANIFEST)))

    def test_wrong_family_is_caught(self):
        self.assertTrue(S.validate_screen_row(row(family="diffuse_domain"), MANIFEST))

    def test_missing_decision_is_caught(self):
        r = row()
        del r["decision"]
        self.assertTrue(any("keys must be exactly" in e for e in S.validate_screen_row(r, MANIFEST)))

    def test_self_negating_yes_is_caught(self):
        r = row()
        r["claims"]["contact_angle"] = {"value": "yes", "quote": "The effect of wetting is not considered"}
        self.assertTrue(any("negates" in e for e in S.validate_screen_row(r, MANIFEST)))

    def test_unclear_takes_no_quote_and_yes_needs_one(self):
        r = row()
        r["claims"]["conservation"] = {"value": "unclear", "quote": "The scheme conserves mass exactly"}
        self.assertTrue(S.validate_screen_row(r, MANIFEST))
        r = row()
        r["claims"]["conservation"] = {"value": "yes", "quote": ""}
        self.assertTrue(S.validate_screen_row(r, MANIFEST))

    def test_tolerances_case_dashes_quotes(self):
        r = row()
        r["claims"]["moving_interface"]["quote"] = "a phase‐field model tracks the moving corrosion front"
        self.assertEqual(S.validate_screen_row(r, MANIFEST), [])

    def test_paper_outside_batch(self):
        self.assertTrue(S.validate_screen_row(row(), MANIFEST, batch_ids={"P002"}))


class TestCoverageAndShortlist(unittest.TestCase):
    def test_orphan_found(self):
        cov = S.coverage([row()], MANIFEST)
        self.assertEqual(cov["missing"], ["P002"])

    def test_relevance_by_script(self):
        self.assertEqual(S.relevance(row()), (9, [3, 3, 3, 0]))

    def test_shortlist_floor_tiebreak_and_background(self):
        manifest, rows = {}, []
        for i, fam in enumerate(["embedded_boundary"] * 5 + ["sharp_interface"] * 2):
            pid = f"P{i:03d}"
            manifest[pid] = {"paper_id": pid, "title": "t", "abstract": ABS}
            r = copy.deepcopy(row(paper_id=pid, family=fam))
            if fam == "sharp_interface":
                r["claims"]["curvature_gt"] = {"value": "unclear", "quote": ""}
            rows.append(r)
        res = S.shortlist(rows, manifest, n=4, floor=3, background=["P000"])
        ids = [x["paper_id"] for x in res["shortlist"]]
        self.assertEqual(res["background"], ["P000"])
        self.assertNotIn("P000", ids)
        self.assertIn("P005", ids)                      # the sharp-interface floor beats higher-ranked papers
        self.assertIn("P006", ids)
        self.assertEqual(res["short_of_floor"]["sharp_interface"], 2)
        self.assertIn("solid_as_phase", res["none_found"])
        self.assertEqual(S.shortlist(rows, manifest, n=4, floor=3, background=["P000"]), res)   # deterministic


if __name__ == "__main__":
    unittest.main()


class TestMapAndGate(unittest.TestCase):
    def test_gate_lists_what_needs_a_person(self):
        import json
        import tempfile
        import lit_map as MAP
        rows = [row()]
        short = S.shortlist(rows, MANIFEST, n=5, floor=1)
        table, valid, gate = MAP.build(MANIFEST, rows, short, {}, [])
        self.assertEqual(gate["verdict"], "NEEDS_PERSON")
        self.assertEqual(gate["missing_rows"], ["P002"])                 # the orphan
        self.assertEqual(gate["shortlisted_but_not_read"], ["P001"])      # not read yet
        reads = {"P001": ({"paper_id": "P001", "quote_ok": 4, "claims": 5}, {"claims": []})}
        table, valid, gate = MAP.build(MANIFEST, rows, short, reads, ["P002"])
        self.assertEqual(gate["verdict"], "PASS")
        with tempfile.TemporaryDirectory() as d:
            MAP.write(d, table, valid, reads, MANIFEST, ["P002"], gate)
            self.assertEqual(json.loads((Path(d) / "gate.json").read_text())["verdict"], "PASS")
            self.assertIn("embedded_boundary | 1 | 1", (Path(d) / "matrix.md").read_text())
