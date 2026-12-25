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
        # Row 4 repeats the training molecule but carries w = 0, so it is not
        # part of the evaluation and cannot leak into it. `doqsh audit` leaves
        # it out, and this entry point used to report it as overlap: one CSV,
        # two different leakage answers.
        self.assertFalse(any(f["status"]=="Risk detected" for f in r["findings"]))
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

    def replay(self, preds, ids=(2, 3), **kwargs):
        dc = SimpleNamespace(__version__="fixture", data=SimpleNamespace(NumpyDataset=lambda **kw: kw))
        transform = SimpleNamespace(transform_y=True)
        def predict(ds, transformers):
            self.assertEqual(transformers,[transform])
            # Row 4 is masked in the fixture: w = 0 keeps it out of fitting and
            # audit computations, so the model is not asked to predict it.
            self.assertEqual(ds["ids"], list(ids))
            return preds
        with patch.dict("sys.modules", deepchem=dc):
            return audit_deepchem(SimpleNamespace(predict=predict),
                                  SimpleNamespace(featurize=lambda ss:np.ones((len(ss),2))),
                                  self.data,output=self.out,transformers=[transform],**kwargs)

    def test_task_and_original_scale_replay(self):
        self.replay(np.array([[8,1],[8,3]]), task=1)
        r=json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["comparison"]["mismatches"],1)
        self.assertEqual(r["records"][1]["row"],3)
        self.assertTrue(r["records"][1]["mismatch"])
        self.assertEqual(r["classical"]["test"]["rmsep"],1)

    def test_shape_task_and_row_count_guard(self):
        for shape,task in [((2,1,2),0),((3,),0),((2,2),2)]:
            with self.subTest(shape=shape,task=task), self.assertRaises(ValueError):
                self.replay(np.ones(shape),task=task)
        self.assertFalse(self.out.exists())

    def test_nonfinite_and_invalid_smiles(self):
        with self.assertRaises(ValueError):
            self.replay(np.array([1,np.nan]))
        self.data.write_text("smiles,split,y\n??,test,42\n",encoding="utf-8")
        with self.assertRaisesRegex(ValueError,"SMILES"):
            self.replay(np.ones(1), ids=[2])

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

    def test_a_masked_row_cannot_leak_through_this_entry_point(self):
        """One CSV must give one leakage answer, whichever entry point reads it.

        _save wrote every row's smiles and split into the temporary pairs file
        with no `w` column, and the audit function it hands that file to cannot
        infer the mask. A w = 0 training row matching a test molecule was
        therefore reported as overlap here while `doqsh audit` left it out.
        """
        self.data.write_text("smiles,split,y,y_pred,w\n"
                             "CC,train,1,1,0\n"          # masked, repeats the test molecule
                             "CCC,train,2,2,1\n"
                             "CCCC,train,3,3,1\n"
                             "CC,test,4,4,1\n", encoding="utf-8")
        audit_predictions(self.data, output=self.out)
        r = json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        overlap = [f for f in r["findings"] if "overlap" in f["title"].lower()]
        self.assertTrue(overlap, "the overlap finding should still be reported")
        self.assertNotEqual(overlap[0]["status"], "Risk detected",
                            "a row excluded by w = 0 was reported as leaking")

    def test_a_masked_row_with_an_unreadable_structure_does_not_stop_the_replay(self):
        """A structure the audit never reads cannot make the audit refuse the file."""
        self.data.write_text("smiles,split,y,y_pred,w\n"
                             "CC,train,1,1,1\nCCC,test,2,2,1\n??,test,9,9,0\n", encoding="utf-8")
        self.replay(np.array([[8, 1], [8, 3]]), ids=[2, 3], task=1)
        r = json.loads((self.out/"audit.json").read_text(encoding="utf-8"))
        masked = [x for x in r["records"] if x["masked"]][0]
        self.assertIsNone(masked["replayed"], "a masked row was replayed")
        self.assertIsNone(masked["mismatch"])
