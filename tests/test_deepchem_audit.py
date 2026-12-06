import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from doqsh import audit_deepchem, audit_predictions


class DeepChemAuditTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.data = self.root/"input.csv"
        self.data.write_text("smiles,split,y,y_pred,w\nCC,train,1,1,1\nCCC,test,2,2,1\nCC,test,99,9,0\n",encoding="utf-8")
        self.out = self.root/"report"

    def test_table_masks_and_overlap(self):
        audit_predictions(self.data, output=self.out)
        r = json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["classical"]["test"]["n"], 1)
        self.assertEqual(r["classical"]["test"]["rmsep"], 0)
        self.assertTrue(any(f["status"]=="Risk detected" for f in r["findings"]))
        self.assertEqual(r["comparison"]["n"],0)
        self.assertEqual(r["adapter"]["mode"],"prediction_table")
        with self.assertRaises(FileExistsError):
            audit_predictions(self.data, output=self.out)

    def test_blank_weight_cell_counts_as_one(self):
        self.data.write_text("smiles,split,y,y_pred,w\nCC,train,1,1,\nCCC,test,2,3, \nCCCC,test,5,5,0\n",encoding="utf-8")
        audit_predictions(self.data, output=self.out)
        r = json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual([x["masked"] for x in r["records"]], [False, False, True])
        self.assertEqual(r["classical"]["test"]["n"], 1)
        self.assertEqual(r["classical"]["test"]["rmsep"], 1)

    def test_external_stereo_variant_of_test_record(self):
        self.data.write_text("smiles,split,y,y_pred\nCCO,train,1,1\nC[C@H](N)O,test,2,2\nC[C@@H](N)O,external,3,3\n",encoding="utf-8")
        audit_predictions(self.data, output=self.out)
        r = json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["stereo_overlap"], [dict(row=4, split="external", train_rows=[], test_rows=[3])])
        self.assertEqual([(x["stereo_only_train_rows"], x["stereo_only_test_rows"]) for x in r["records"]],
                         [([], []), ([], []), ([], [3])])
        with (self.out/"records.csv").open(encoding="utf-8", newline="") as f:
            row = list(csv.DictReader(f))[-1]
        self.assertEqual((row["stereo_only_train_rows"], row["stereo_only_test_rows"]), ("", "3"))
        self.assertEqual(r["stereo_sensitivity"]["pairs"][0]["test_row"], 3)

    def replay(self, preds, **kwargs):
        dc = SimpleNamespace(__version__="fixture", data=SimpleNamespace(NumpyDataset=lambda **kw: kw))
        transform = SimpleNamespace(transform_y=True)
        def predict(ds, transformers):
            self.assertEqual(transformers,[transform])
            self.assertEqual(ds["ids"],[2,3,4])
            return preds
        with patch.dict("sys.modules", deepchem=dc):
            return audit_deepchem(SimpleNamespace(predict=predict),
                                  SimpleNamespace(featurize=lambda ss:np.ones((len(ss),2))),
                                  self.data,output=self.out,transformers=[transform],**kwargs)

    def test_task_and_original_scale_replay(self):
        self.replay(np.array([[8,1],[8,3],[8,9]]), task=1)
        r=json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["comparison"]["mismatches"],1)
        self.assertEqual(r["records"][1]["row"],3)
        self.assertTrue(r["records"][1]["mismatch"])
        self.assertEqual(r["classical"]["test"]["rmsep"],1)

    def test_shape_task_and_row_count_guard(self):
        for shape,task in [((3,1,2),0),((2,),0),((3,2),2)]:
            with self.subTest(shape=shape,task=task), self.assertRaises(ValueError):
                self.replay(np.ones(shape),task=task)
        self.assertFalse(self.out.exists())

    def test_nonfinite_and_invalid_smiles(self):
        with self.assertRaises(ValueError):
            self.replay(np.array([1,np.nan,3]))
        self.data.write_text("smiles,split,y\n??,test,42\n",encoding="utf-8")
        with self.assertRaisesRegex(ValueError,"SMILES"):
            self.replay(np.ones(1))

    def test_classification_and_feature_transform_rejected(self):
        with patch.dict("sys.modules", deepchem=SimpleNamespace()):
            clf = SimpleNamespace(model=SimpleNamespace(_estimator_type="classifier"))
            with self.assertRaisesRegex(ValueError, "regression"):
                audit_deepchem(clf, None, self.data, output=self.out)
            with self.assertRaisesRegex(ValueError, "transformers"):
                audit_deepchem(None, None, self.data, output=self.out,
                              transformers=[SimpleNamespace(transform_y=False,transform_X=True)])

    def test_cross_batch_alignment_without_submitted_predictions(self):
        self.data.write_text("smiles,split,y\n"+"CC,test,\n"*129,encoding="utf-8")
        ds = SimpleNamespace(NumpyDataset=lambda **kw: kw)
        dc = SimpleNamespace(__version__="fixture",data=ds)
        model = SimpleNamespace(predict=lambda ds,transformers: np.asarray(ds["ids"]))
        feat = SimpleNamespace(featurize=lambda ss:np.ones((len(ss),2)))
        with patch.dict("sys.modules", deepchem=dc):
            audit_deepchem(model,feat,self.data,output=self.out)
        r=json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual([row["replayed"] for row in r["records"]], list(range(2,131)))
        self.assertEqual(r["comparison"]["n"],0)
        self.assertEqual(r["classical"]["test"]["n"],0)
