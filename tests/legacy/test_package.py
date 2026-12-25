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
