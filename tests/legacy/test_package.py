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
