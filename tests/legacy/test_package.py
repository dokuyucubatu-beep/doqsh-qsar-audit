import json
import tempfile
import unittest
from pathlib import Path
from sklearn.dummy import DummyRegressor
from qsar_inspector import demo, inspect_model


class PackageTest(unittest.TestCase):
    def test_demo(self):
        with tempfile.TemporaryDirectory() as t:
            self.assertTrue(demo(Path(t)/"report").is_file())

    def test_refit(self):
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p/"model").write_bytes(b"demo")
            (p/"data.csv").write_text("smiles,y,y_pred,split\nC,0,,train\nC1CC1,2,,train\nCC,1,1,test\n",encoding="utf-8")
            page = inspect_model(p/"data.csv", p/"model", estimator=DummyRegressor(),
                                 permutations=3, output=p/"report")
            r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
            self.assertEqual(r["refit"]["folds"], 2)
            self.assertEqual(r["refit"]["rmse"], 2)
            self.assertEqual(r["refit"]["permutation_p"], 1)

    def test_a_masked_training_row_is_not_refitted(self):
        """w = 0 keeps a row out of fitting in this entry point too.

        doqsh.rows.is_masked states the contract and every other entry point
        honours it. This one read only the split, so a masked training row was
        refitted here and changed the reported out-of-fold RMSE.
        """
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p/"model").write_bytes(b"demo")
            # The same file as test_refit plus one masked training row whose
            # target is far outside the rest: including it would move the RMSE.
            (p/"data.csv").write_text(
                "smiles,y,y_pred,split,w\nC,0,,train,1\nC1CC1,2,,train,1\n"
                "CCCCCC,999,,train,0\nCC,1,1,test,1\n", encoding="utf-8")
            page = inspect_model(p/"data.csv", p/"model", estimator=DummyRegressor(),
                                 permutations=3, output=p/"report")
            r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))

            self.assertEqual(r["refit"]["n_train_used"], 2)
            self.assertEqual(r["refit"]["masked_excluded"], 1)
            self.assertEqual(r["refit"]["folds"], 2)
            self.assertEqual(r["refit"]["rmse"], 2, "the masked row moved the out-of-fold RMSE")
            finding = [f for f in r["findings"]
                       if f["title"] == "Revalidation with the supplied training pipeline"][0]
            self.assertIn("1 were left out by w = 0", finding["detail"])

    def test_rows_without_a_point_measurement_are_not_refitted(self):
        """The refit must apply the row conventions the audit path applies.

        _refit called float(r["y"]) for every training row and never read the
        relation column. A blank y raised ValueError on a file the audit
        accepts, and a censored value such as "<0.5" was fitted as if the source
        had reported it exactly, which then fed the refit RMSE and the
        permutation p-value.
        """
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p/"model").write_bytes(b"demo")
            (p/"data.csv").write_text(
                "smiles,y,y_pred,split,relation\n"
                "C,0,,train,=\nC1CC1,2,,train,=\n"
                "CCCCCC,0.5,,train,<\n"      # a bound, not a point measurement
                "CCCCCCC,,,train,=\n"        # no measurement at all
                "CC,1,1,test,=\n", encoding="utf-8")
            page = inspect_model(p/"data.csv", p/"model", estimator=DummyRegressor(),
                                 permutations=3, output=p/"report")
            r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))

            self.assertEqual(r["refit"]["n_train_used"], 2)
            self.assertEqual(r["refit"]["not_a_point_measurement"], 2)
            self.assertEqual(r["refit"]["rmse"], 2)
            finding = [f for f in r["findings"]
                       if f["title"] == "Revalidation with the supplied training pipeline"][0]
            self.assertIn("2 rows carry no point measurement", finding["detail"])

    def test_an_existing_output_directory_is_refused_before_the_refit(self):
        """The refit fits once per fold per permutation; the folder check is free."""
        with tempfile.TemporaryDirectory() as t:
            p = Path(t)
            (p/"model").write_bytes(b"demo")
            (p/"data.csv").write_text("smiles,y,y_pred,split\nC,0,,train\nC1CC1,2,,train\nCC,1,1,test\n",
                                      encoding="utf-8")
            (p/"taken").mkdir()
            calls = []
            class Counting(DummyRegressor):
                def fit(self, X, y, **kw):
                    calls.append(1)
                    return super().fit(X, y, **kw)
            with self.assertRaises(FileExistsError):
                inspect_model(p/"data.csv", p/"model", estimator=Counting(),
                              permutations=3, output=p/"taken")
            self.assertEqual(calls, [], "the pipeline was fitted before the folder was checked")
