import json
import tempfile
import unittest
from pathlib import Path
from doqsh.audit_model import audit, render, save


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.model = self.base/"model"
        self.model.write_bytes(b"opaque")
        self.csv = self.base/"data.csv"

    def setup_csv(self, body):
        self.csv.write_text("smiles,split,y,y_pred\n"+body, encoding="utf-8")

    def test_overlap_metrics_and_external(self):
        self.setup_csv("CCO,train,0,\nOCC,test,1,2\nCCN,test,3,2\nNCC,external,4,4\n")
        r = audit(self.csv, self.model)
        self.assertEqual(r["metrics"]["test"]["rmse"], 1)
        self.assertEqual(r["metrics"]["test"]["r2"], 0)
        self.assertIsNone(r["metrics"]["external"]["r2"])
        self.assertEqual(sum(f["status"]=="Risk detected" for f in r["findings"]), 2)

    def test_incomplete(self):
        self.setup_csv("CC,train,1,\n,test,inf,1\n")
        r = audit(self.csv, self.model)
        self.assertEqual(r["metrics"]["test"]["n_scored"], 0)
        self.assertIsNone(r["metrics"]["test"]["mae"])
        self.assertIn("Partially evaluated", str(r["findings"]))

    def test_invalid_split(self):
        self.setup_csv("CC,train,1,\nCN,other,1,1\n")
        with self.assertRaises(ValueError):
            audit(self.csv, self.model)

    def test_card_and_export(self):
        self.setup_csv("C,train,1,\nCC,test,2,1\n")
        card = self.base/"card.json"
        card.write_text('{"shap":"<script>"}',encoding="utf-8")
        out = self.base/"report"
        page = save(self.csv,self.model,card,out)
        self.assertIn("&lt;script&gt;", page.read_text(encoding="utf-8"))
        r = json.loads((out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual(next(f["status"] for f in r["findings"] if f["title"]=="SHAP analysis"),"Researcher declaration")
        with self.assertRaises(FileExistsError):
            save(self.csv,self.model,card,out)
