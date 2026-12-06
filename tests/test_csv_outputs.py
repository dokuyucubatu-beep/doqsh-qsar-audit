import csv
import tempfile
import unittest
from pathlib import Path

from doqsh import audit_predictions, refit
from doqsh.rows import csv_safe
from doqsh.targets import write_csv


class CsvOutputTests(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.root = Path(t.name)

    def test_formula_prefixes_are_neutralized(self):
        for text in ("=1+1", "+1", "-1", "@x", "\t=1", "\tplain", "\rplain", " =1"):
            self.assertEqual(csv_safe(text), "'" + text, text)
        for text in ("plain", "", "C-C"):
            self.assertEqual(csv_safe(text), text)

    def test_measurement_csv_neutralizes_tab_and_cr(self):
        dest = self.root/"m.csv"
        write_csv(dest, [dict(row=2, compound_id="\tcmd", status="\rcmd", reference_rows=[1])])
        with dest.open(encoding="utf-8-sig", newline="") as f:
            row = next(csv.DictReader(f))
        self.assertEqual((row["compound_id"], row["status"]), ("'\tcmd", "'\rcmd"))

    def test_every_csv_output_uses_the_same_encoding(self):
        data = self.root/"in.csv"
        data.write_text("smiles,split,y,y_pred\nCCO,train,1,1\nC[C@H](N)O,test,2,2\nC[C@@H](N)O,external,3,3\n")
        out = self.root/"out"
        audit_predictions(data, output=out)
        refit_dir = self.root/"refit"
        refit_dir.mkdir()
        refit.write_predictions(refit_dir, dict(loo=dict(status="computed", rows=[2], predictions=[1.0])))
        files = [out/"records.csv", out/"stereo_pairs.csv", refit_dir/"recipe_loo_predictions.csv"]
        for path in files:
            with self.subTest(path=path.name):
                self.assertTrue(path.read_bytes().startswith(b"\xef\xbb\xbf"))
