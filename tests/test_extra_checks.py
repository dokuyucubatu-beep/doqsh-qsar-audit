import json,tempfile,unittest
from pathlib import Path
from doqsh.extra_checks import fit_trace,intervals,neighborhood
from doqsh.targets import compare

class ThreeChecks(unittest.TestCase):
    def test_stereo_pairs_keep_isotopes_and_separate_exact_matches(self):
        from doqsh.audit_model import stereo_overlap
        parts = dict(train=[(2,"F[C@H](Cl)Br"), (3,"F[C@@H](Cl)Br"), (4,"C")],
                     test=[(5,"F[C@H](Cl)Br"), (6,"[13CH4]"), (7,None)],
                     external=[(8,"FC(Cl)Br")])
        self.assertEqual(stereo_overlap(parts), [
            dict(row=5, split="test", train_rows=[3], test_rows=[]),
            dict(row=8, split="external", train_rows=[2,3], test_rows=[5])])

    def test_external_stereo_variant_of_a_test_record_is_reported(self):
        from doqsh.audit_model import stereo_overlap
        parts = dict(train=[(2,"CCO")], test=[(3,"C[C@H](N)O")], external=[(4,"C[C@@H](N)O")])
        self.assertEqual(stereo_overlap(parts), [dict(row=4, split="external", train_rows=[], test_rows=[3])])
        # Test records are still compared with train only.
        parts = dict(train=[(2,"CCO")], test=[(3,"C[C@H](N)O"), (4,"C[C@@H](N)O")], external=[])
        self.assertEqual(stereo_overlap(parts), [])

    def test_skipped_refit_requires_both_findings(self):
        from doqsh.extra_checks import skipped_refit_note
        failed = dict(status="skipped", reason_code="refit_mismatch")
        unrelated = dict(status="skipped", reason="missing recipe")
        leak = dict(status="leakage", events=[dict(stage="scale", heldout=["x"])])
        self.assertIsNone(skipped_refit_note(dict(status="unverified"),failed,failed))
        self.assertIsNone(skipped_refit_note(leak,unrelated,unrelated))
        note = skipped_refit_note(leak,unrelated,failed)
        self.assertIn("LOO",note)
        self.assertNotIn("Y-scrambling",note)

    def test_trace(self):
        rows=[{"record_id":"a","split":"train"},{"record_id":"b","split":"external"}]
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"events.json"
            for ids,expected in [(["a"],"no_overlap_in_log"),(["z"],"unverified"),(["b"],"leakage")]:
                p.write_text(json.dumps([dict(stage="selection",fit_ids=ids)]),encoding="utf-8")
                self.assertEqual(fit_trace(rows,p)["status"],expected)
        self.assertEqual(fit_trace(rows,None)["status"],"unverified")
    def test_intervals(self):
        rows=[dict(lower="1",upper="2",nominal=".9"),dict(lower="4",upper="1",nominal=".9"),dict(lower="0",upper="1",nominal=".9")]
        rr=[dict(row=i+2,observed=2,split="test") for i in range(3)]
        d=intervals(rows,rr);self.assertEqual(d["groups"][0]["coverage"],.5)
        self.assertEqual(d["unusable_rows"],[3])
    def test_neighbor(self):
        d=neighborhood([dict(smiles="CCO",split="train"),dict(smiles="OCC",split="test")],[dict(row=3,key="CCO",split="test")])
        self.assertEqual(d["records"][0]["nearest_train_row"],2);self.assertEqual(d["median"],1)
    def test_potency(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"source.csv";p.write_text("compound_id,smiles,y,unit,endpoint,assay_id,relation\na,CC,10,uM,IC50,A,>\n",encoding="utf-8")
            row=dict(compound_id="a",smiles="CC",y=5,assay_id="A",split="test",relation="<")
            for kw,s in [({},"bound_match"),({"relation":"="},"relation_mismatch"),({"assay_id":"B"},"assay_unverified")]:
                self.assertEqual(compare([{**row,**kw}],p,"pIC50",1e-6)["records"][0]["status"],s)


class FitIdsAreValidatedTests(unittest.TestCase):
    """fit_ids elements reach set() and sorted(), so their type matters.

    The fit log's validation checked that fit_ids was a non-empty list and never
    what it held: an unhashable element broke set() and a mix of str and int
    broke sorted(), both as raw tracebacks. Separately, record_id is stripped
    when the lookup table is built but fit_ids elements were not, so " a " was
    classed as unknown and the leakage check degraded to "unverified" without
    saying why — the quietest possible failure for a leakage check.
    """

    ROWS = [{"record_id": "a", "split": "train"}, {"record_id": "b", "split": "external"}]

    def _trace(self, ids):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"events.json"
            p.write_text(json.dumps([dict(stage="selection", fit_ids=ids)]), encoding="utf-8")
            return fit_trace(self.ROWS, p)

    def test_a_non_string_element_is_refused(self):
        for ids in ([["a"]], [{"a": 1}], ["a", 2], [None], [True]):
            with self.subTest(ids=ids):
                with self.assertRaises(ValueError):
                    self._trace(ids)

    def test_surrounding_space_does_not_hide_a_leak(self):
        self.assertEqual(self._trace([" b "])["status"], "leakage",
                         "a held-out id with space around it was reported as unknown")
        self.assertEqual(self._trace(["\ta\n"])["status"], "no_overlap_in_log")

    def test_a_genuinely_unknown_id_is_still_unverified(self):
        self.assertEqual(self._trace(["z"])["status"], "unverified")
