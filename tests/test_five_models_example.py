import hashlib
import importlib.util
import tempfile
import unittest
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "five-models"


def load_csvio():
    spec = importlib.util.spec_from_file_location("five_models_csvio", EXAMPLE / "csvio.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class PredictionCsvTests(unittest.TestCase):
    def test_written_csv_uses_lf_so_its_sha256_matches_the_committed_files(self):
        csvio = load_csvio()
        rows = [{"smiles": "CCO", "split": "train", "y": "1.0"},
                {"smiles": "CCC", "split": "test", "y": "2.0"}]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.csv"
            csvio.write_prediction_csv(path, rows, [float("nan"), 2.5])
            data = path.read_bytes()
        self.assertNotIn(b"\r", data)
        expected = b"smiles,split,y,y_pred\nCCO,train,1.0,\nCCC,test,2.0,2.5\n"
        self.assertEqual(hashlib.sha256(data).hexdigest(), hashlib.sha256(expected).hexdigest())

    def test_committed_prediction_tables_have_no_carriage_returns(self):
        for path in sorted((EXAMPLE / "models").glob("*.csv")):
            with self.subTest(path.name):
                self.assertNotIn(b"\r", path.read_bytes())


if __name__ == "__main__":
    unittest.main()
