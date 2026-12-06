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
                              coefficients=[0,0,0,0],intercept=2)))
    def run_csv(self, data):
        f = self.p/"input.csv"
        f.write_text("smiles,split,y,y_pred\n"+data)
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
        f.write_text("smiles,split,y,y_pred,source_id\nC,train,1,,A\nCC,test,2,2,A\nCCC,test,2,2,\n")
        page = doqsh.audit(f,self.model,output=self.p/"sources")
        report = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual([r["source_overlap"] for r in report["records"]],[True,None])

    def test_rejects_wrong_features(self):
        self.model.write_text('{"format":"other"}')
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
            self.model.write_text(json.dumps(spec))
            f = self.p/"v.csv"
            f.write_text("smiles,split,y,y_pred\nC,train,1,\nCC,test,2,2\n")
            page = doqsh.audit(f,self.model,output=self.p/label)
            report = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
            statuses[label] = (report["rdkit_check"]["status"], report["findings"][0]["status"])
            self.assertIn("RDKit", page.read_text(encoding="utf-8"))
        self.assertEqual(statuses,{"missing":("missing","No version recorded"),"same":("same","Same version"),
                                   "different":("different","Version mismatch")})
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT,features=doqsh.FEATURES,
                              coefficients=[0,0,0,0],intercept=2,rdkit_version=5)))
        with self.assertRaises(ValueError):
            self.run_csv("C,train,1,\nCC,test,2,2\n")


def test_installed_version_matches_source_constant():
    from importlib.metadata import version
    import doqsh
    assert version("doqsh") == doqsh.__version__
    assert ".dev" not in doqsh.__version__
