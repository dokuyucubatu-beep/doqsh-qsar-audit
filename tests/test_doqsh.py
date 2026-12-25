import csv
import json
import tempfile
import unittest
from pathlib import Path
import doqsh

class ReplayTests(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.addCleanup(self.t.cleanup)
        self.p = Path(self.t.name)
        self.model = self.p/"m.json"
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT,features=doqsh.FEATURES,
                              coefficients=[0,0,0,0],intercept=2)),encoding="utf-8")
    def run_csv(self, data):
        f = self.p/"input.csv"
        f.write_text("smiles,split,y,y_pred\n"+data,encoding="utf-8")
        page = doqsh.audit(f,self.model,output=self.p/"out")
        return json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
    def test_mismatch_and_equivalent_structures(self):
        r = self.run_csv("CCO,train,1,\nOCC,test,2,7\nCCC,test,3,2\n")
        self.assertEqual(r["mismatched_rows"],[3])
        self.assertEqual(r["records"][0]["matching_train_rows"],[2])
        self.assertEqual(r["scores"]["test"]["unseen"]["rmse"],1)
        self.assertEqual(r["scores"]["test"]["replayed"]["n"],2)
    def test_empty_unseen_and_missing_submitted(self):
        r = self.run_csv("C,train,1,\nC,test,1,\n")
        self.assertEqual(r["compared"],0)
        self.assertEqual(r["scores"]["test"]["unseen"]["n"],0)
        self.assertIsNone(r["scores"]["test"]["replayed"]["r2"])
    def test_paired_scores_and_coverage(self):
        r = self.run_csv("C,train,1,\nCC,test,2,2\nCCC,test,10,\nO,test,,3\n")
        s = r["scores"]["test"]
        self.assertEqual(s["submitted"],s["paired_replayed"])
        self.assertEqual(s["replayed"]["n"],2)
        self.assertEqual(s["submitted"]["n"],1)
        self.assertEqual(r["coverage"]["test"],dict(total=3,missing_submission=1,missing_target=1,
                         unreadable_structure=0,not_replayed=0,mismatched=1))

    def test_external_matches_test_even_when_rows_are_unordered(self):
        r = self.run_csv("OCC,external,2,2\nCCC,external,3,2\nCCO,test,2,2\nO,train,1,\n")
        self.assertEqual(r["scores"]["external"]["unseen_train_test"]["n"],1)
        with (self.p/"out"/"records.csv").open(encoding="utf-8-sig",newline="") as f:
            exported = list(csv.DictReader(f))
        self.assertEqual(exported[0]["matching_test_rows"],"4")
        self.assertEqual(exported[0]["comparison"],"within_tolerance")

    def test_source_overlap_and_missing_source(self):
        f = self.p/"sources.csv"
        f.write_text("smiles,split,y,y_pred,source_id\nC,train,1,,A\nCC,test,2,2,A\nCCC,test,2,2,\n",encoding="utf-8")
        page = doqsh.audit(f,self.model,output=self.p/"sources")
        report = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual([r["source_overlap"] for r in report["records"]],[True,None])

    def test_rejects_wrong_features(self):
        self.model.write_text('{"format":"other"}',encoding="utf-8")
        with self.assertRaises(ValueError):
            self.run_csv("C,train,1,\nC,test,1,2\n")
    def test_demo_known_overlap(self):
        path = doqsh.demo(self.p/"demo")
        r = json.loads(path.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual((r["compared"],r["mismatched_rows"]),(45,[]))
        self.assertEqual(r["scores"]["test"]["unseen"]["molecules"],40)

    def test_unreadable_smiles_do_not_stop_the_audit(self):
        r = self.run_csv("C,train,1,\nbad!,train,1,\nCC,test,2,2\nnot_a_smiles,test,3,2\n,test,4,4\nCCC,test,2,9\n")
        self.assertEqual(r["unreadable_train_rows"],[3])
        self.assertEqual([x["replay_status"] for x in r["records"]],
                         ["replayed","unreadable_structure","unreadable_structure","replayed"])
        self.assertEqual([x["comparison"] for x in r["records"]],
                         ["within_tolerance","not_replayed","not_replayed","mismatch"])
        self.assertEqual(r["coverage"]["test"]["unreadable_structure"],2)
        s = r["scores"]["test"]
        self.assertEqual((s["submitted"]["n"],s["paired_replayed"]["n"],s["replayed"]["n"]),(2,2,2))
        self.assertEqual(r["mismatched_rows"],[7])
        with (self.p/"out"/"records.csv").open(encoding="utf-8-sig",newline="") as f:
            self.assertEqual(list(csv.DictReader(f))[1]["key"],"")

    def test_rdkit_version_status(self):
        from rdkit import rdBase
        statuses = {}
        for label,version in [("missing",None),("same",rdBase.rdkitVersion),("different","2019.03.1")]:
            spec = dict(format=doqsh.FORMAT,features=doqsh.FEATURES,coefficients=[0,0,0,0],intercept=2)
            if version:
                spec["rdkit_version"] = version
            self.model.write_text(json.dumps(spec),encoding="utf-8")
            f = self.p/"v.csv"
            f.write_text("smiles,split,y,y_pred\nC,train,1,\nCC,test,2,2\n",encoding="utf-8")
            page = doqsh.audit(f,self.model,output=self.p/label)
            report = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
            statuses[label] = (report["rdkit_check"]["status"], report["findings"][0]["status"])
            self.assertIn("RDKit", page.read_text(encoding="utf-8"))
        self.assertEqual(statuses,{"missing":("missing","No version recorded"),"same":("same","Same version"),
                                   "different":("different","Version mismatch")})
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT,features=doqsh.FEATURES,
                              coefficients=[0,0,0,0],intercept=2,rdkit_version=5)),encoding="utf-8")
        with self.assertRaises(ValueError):
            self.run_csv("C,train,1,\nCC,test,2,2\n")


class WeightMaskTests(unittest.TestCase):
    """Rows with w=0 are excluded from fitting and audit computations in every entry point."""
    def setUp(self):
        from sklearn.linear_model import LinearRegression
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.p = Path(t.name)
        self.smiles = ["C", "CCO", "CCCC", "C1CC1", "C1CCC1", "c1ccccc1"]
        feats = {"descriptors": ["MolWt", "TPSA"]}
        X, _ = doqsh.featurize(self.smiles[:5], feats)
        self.y = X[:, 0] / 10
        est = LinearRegression().fit(X, self.y)
        self.model = doqsh.export_model(est, feats, self.p/"m.json", check_smiles=self.smiles)

    def test_masked_training_row_is_left_out_of_loo(self):
        lines = ["smiles,split,y,y_pred,w"]
        for s, y in zip(self.smiles[:5], self.y, strict=True):
            lines.append(f"{s},train,{y},,1")
        lines.append("CCCCC,train,999,,0")
        lines.append("CCCCCC,test,5,,0")
        f = self.p/"d.csv"
        f.write_text("\n".join(lines)+"\n")
        page = doqsh.audit(f, self.model, output=self.p/"out", training_recipe={"estimator": "LinearRegression"})
        r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["classical_validation"]["loo"]["status"], "computed")
        self.assertEqual(r["classical_validation"]["loo"]["n"], 5)
        self.assertIsNone(r["records"][0]["observed"])


class EarlyValidationTests(unittest.TestCase):
    setUp = ReplayTests.setUp
    def test_fit_manifest_error_comes_before_heavy_work(self):
        from unittest import mock
        f = self.p/"input.csv"
        f.write_text("smiles,split,y,y_pred\nCCO,train,1,\nCCC,test,2,2\n")
        log = self.p/"log.json"
        log.write_text('[{"stage":"fit","fit_ids":["a"]}]')
        with mock.patch.object(doqsh,"evidence",side_effect=AssertionError("ran too early")), \
             mock.patch.object(doqsh.science,"run",side_effect=AssertionError("ran too early")):
            with self.assertRaisesRegex(ValueError,"record_id"):
                doqsh.audit(f,self.model,output=self.p/"o",fit_manifest=log)
    def test_header_only_csv_is_a_clear_error(self):
        f = self.p/"empty.csv"
        f.write_text("smiles,split,y,y_pred\n")
        with self.assertRaisesRegex(ValueError,"no records"):
            doqsh.audit(f,self.model,output=self.p/"o")


class VersionTests(unittest.TestCase):
    """Must be a TestCase method: unittest discovery ignores module-level test_ functions."""
    def test_installed_version_matches_source_constant(self):
        from importlib.metadata import PackageNotFoundError, version
        try:
            installed = version("doqsh")
        except PackageNotFoundError:
            self.skipTest("doqsh is not installed; run from an installed package (CI does)")
        self.assertEqual(installed, doqsh.__version__)
        self.assertNotIn(".dev", doqsh.__version__)

    def test_the_packaging_metadata_reads_the_source_constant(self):
        """Checked without the package installed, which is when the other test skips.

        The test above can only compare an installed version, so on a checkout
        it skipped and nothing about the version was verified at all. This one
        reads pyproject.toml, so the claim in CONTRIBUTING — that the version
        lives in one place — is checked wherever the suite runs.
        """
        text = (Path(__file__).resolve().parent.parent/"pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('dynamic = ["version"]', text,
                      "a literal version in pyproject.toml would be a second source")
        self.assertRegex(text, r'version\s*=\s*\{\s*attr\s*=\s*"doqsh\.__version__"\s*\}')
        self.assertRegex(doqsh.__version__, r"^\d+\.\d+\.\d+")


class MaskedRowsAreNotComparedTests(unittest.TestCase):
    """w = 0 rows feed no metric and no overlap comparison.

    The contract is in doqsh.rows.is_masked: the row is excluded from fitting
    and audit computations. Three entry points did not honour it — the headline
    metrics counted masked rows (masked-1), a masked training row's source id
    reached the overlap comparison (cli-4), and the kNN domain gave masked
    evaluation records a verdict (ad-1).
    """

    setUp = WeightMaskTests.setUp

    def _audit(self, lines):
        f = self.p/"masked.csv"
        f.write_text("\n".join(lines)+"\n")
        page = doqsh.audit(f, self.model, output=self.p/"out")
        return json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))

    def test_masked_rows_are_left_out_of_the_headline_metrics(self):
        lines = ["smiles,split,y,y_pred,w"]
        for s, y in zip(self.smiles[:4], self.y[:4], strict=True):
            lines.append(f"{s},train,{y},{y},1")
        lines.append("C1CCC1,test,1.0,1.0,1")
        # A wildly wrong row, masked: it must not move the metrics.
        lines.append("c1ccccc1,test,999,0,0")
        r = self._audit(lines)["metrics"]["test"]

        self.assertEqual(r["n_total"], 2)
        self.assertEqual(r["n_masked_excluded"], 1)
        self.assertEqual(r["n_scored"], 1)
        # Without the mask the 999 row would dominate: rmse would be ~706.
        self.assertAlmostEqual(r["rmse"], 0.0)
        self.assertAlmostEqual(r["mae"], 0.0)

    def test_masked_training_row_does_not_raise_a_shared_source(self):
        lines = ["smiles,split,y,y_pred,source_id,w"]
        for s, y in zip(self.smiles[:4], self.y[:4], strict=True):
            lines.append(f"{s},train,{y},{y},train-{s},1")
        # Masked training row that shares its source with the test record.
        lines.append("C1CCC1,train,9.0,,shared-source,0")
        lines.append("c1ccccc1,test,1.0,1.0,shared-source,1")
        r = self._audit(lines)

        finding = [f for f in r["findings"] if f["title"].startswith("Source ID overlap")][0]
        self.assertNotEqual(finding["status"], "Shared source observed",
                            "a masked training row was reported as a shared source")
        self.assertIn("0 records matched a known source", finding["detail"])


class CheapChecksComeFirstTests(unittest.TestCase):
    """Arguments are checked before the computation, not inside it.

    target_atol was validated only inside targets.compare, which runs only when
    a reference file is supplied, so a nonsense value was accepted in silence on
    every other run.
    """

    setUp = WeightMaskTests.setUp

    def _data(self):
        f = self.p/"early.csv"
        f.write_text("smiles,split,y,y_pred\nC,train,0.1,0.1\nCCO,train,0.2,0.2\n"
                     "CCCC,train,0.3,0.3\nC1CC1,test,0.4,0.4\n", encoding="utf-8")
        return f

    def test_a_nonsense_target_tolerance_is_refused_without_a_reference(self):
        for bad in (float("nan"), float("inf"), -1.0):
            with self.subTest(value=bad):
                with self.assertRaises(ValueError) as caught:
                    doqsh.audit(self._data(), self.model, output=self.p/f"out{bad}",
                                target_atol=bad)
                self.assertIn("target_atol", str(caught.exception))

    def test_a_short_row_is_refused(self):
        # csv.DictReader fills a missing trailing field with None as a value, so
        # `None in row`, which tests the keys, never saw it. The row left the
        # scored total with no error and no warning.
        f = self.p/"short.csv"
        f.write_text("smiles,split,y,y_pred\nC,train,0.1,0.1\nCCO,train,0.2\n", encoding="utf-8")
        with self.assertRaises(ValueError) as caught:
            doqsh.audit(f, self.model, output=self.p/"out-short")
        self.assertIn("row 3", str(caught.exception))
