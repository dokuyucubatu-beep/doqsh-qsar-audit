import json
import tempfile
import unittest
from pathlib import Path
import doqsh


class EvidenceBase(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.addCleanup(self.t.cleanup)
        self.p = Path(self.t.name)
        self.model = self.p/"m.json"
        # Constant model: every prediction is 2.
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT, features=doqsh.FEATURES,
                                              coefficients=[0, 0, 0, 0], intercept=2)))
        self.n = 0

    def run_csv(self, data, header="smiles,split,y,y_pred\n", **kw):
        f = self.p/f"input{self.n}.csv"
        f.write_text(header+data)
        out = self.p/f"out{self.n}"
        self.n += 1
        page = doqsh.audit(f, self.model, output=out, **kw)
        return json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))


class ReplicateTests(EvidenceBase):
    DATA = "CCO,train,1.0,\nOCC,train,2.0,\nCCC,train,3.0,\nCCC,train,3.1,\nC,test,1,2\nC,test,1,2\nCCCC,external,4,2\n"

    def test_within_set_groups_and_flags(self):
        r = self.run_csv(self.DATA)["replicate_measurements"]
        tr = r["within_set"]["train"]
        self.assertEqual(tr["n_groups"], 2)
        self.assertEqual(tr["n_exceeding_tolerance"], 1)
        flagged = [g for g in tr["groups"] if g["exceeds_tolerance"]][0]
        self.assertEqual(flagged["rows"], [2, 3])
        self.assertEqual(flagged["values"], [1.0, 2.0])
        self.assertAlmostEqual(flagged["spread"], 1.0)
        near = [g for g in tr["groups"] if not g["exceeds_tolerance"]][0]
        self.assertAlmostEqual(near["spread"], 0.1)
        self.assertEqual(r["within_set"]["test"]["n_exceeding_tolerance"], 0)
        self.assertEqual(r["within_set"]["external"]["n_groups"], 0)
        self.assertEqual(r["tolerance"], 0.5)

    def test_tolerance_is_a_parameter(self):
        r = self.run_csv(self.DATA, replicate_tol=0.05)["replicate_measurements"]
        self.assertEqual(r["within_set"]["train"]["n_exceeding_tolerance"], 2)
        with self.assertRaises(ValueError):
            self.run_csv(self.DATA, replicate_tol=-1)

    def test_row_order_does_not_change_the_result(self):
        lines = self.DATA.splitlines(keepends=True)
        a = self.run_csv("".join(lines))["replicate_measurements"]["within_set"]
        b = self.run_csv("".join(reversed(lines)))["replicate_measurements"]["within_set"]
        sig = lambda w: {s: (v["n_groups"], v["n_exceeding_tolerance"], v["max_spread"]) for s, v in w.items()}
        self.assertEqual(sig(a), sig(b))

    def test_cross_set_values_and_inequalities(self):
        csv = "smiles,split,y,y_pred,relation,record_id\nCCO,train,1.0,,=,a\nOCC,test,3.0,2,=,b\nCC,train,5,,>,c\nCC,train,6,,=,d\n"
        r = self.run_csv(csv, header="")["replicate_measurements"]
        self.assertEqual(r["cross_set_summary"]["n_groups"], 1)
        g = r["cross_set"][0]
        self.assertEqual((g["rows"], g["values"], g["record_ids"]), ([2, 3], [1.0, 3.0], ["a", "b"]))
        self.assertTrue(g["exceeds_tolerance"])
        tr = r["within_set"]["train"]
        self.assertEqual(tr["groups"][0]["n_values"], 1)
        self.assertIsNone(tr["groups"][0]["spread"])
        self.assertEqual(tr["n_groups_compared"], 0)

    def test_existing_keys_unchanged_and_report_mentions_section(self):
        r = self.run_csv(self.DATA)
        for k in ("scores", "records", "coverage", "mismatched_rows"):
            self.assertIn(k, r)
        html = (self.p/"out0"/"report.html").read_text(encoding="utf-8")
        self.assertIn("Replicate and conflicting measurements", html)


if __name__ == "__main__":
    unittest.main()


class TrainingFitTests(EvidenceBase):
    def test_fit_statistics_and_gap(self):
        # Constant prediction 2: train residuals -1, 0, 1 -> RMSE sqrt(2/3); test residual 8.
        r = self.run_csv("C,train,1,2\nCC,train,2,2\nCCC,train,3,\nCCCC,test,10,2\n")
        fit = r["training_fit"]
        self.assertEqual(fit["status"], "computed")
        self.assertEqual(fit["replayed"]["n"], 3)
        self.assertAlmostEqual(fit["replayed"]["rmse"], (2/3)**.5)
        self.assertAlmostEqual(fit["replayed"]["mae"], 2/3)
        self.assertAlmostEqual(fit["replayed"]["r2"], 1-2/2)  # SST = 2, SSE = 2
        self.assertEqual(fit["submitted"]["n"], 2)
        gap = fit["train_vs_evaluation"]["test"]
        self.assertAlmostEqual(gap["evaluation_rmse"], 8)
        self.assertAlmostEqual(gap["rmse_gap"], 8-(2/3)**.5)
        self.assertIn("not evidence of predictivity", fit["note"])
        # existing score unchanged by the new section
        self.assertEqual(r["scores"]["test"]["replayed"]["rmse"], 8)

    def test_skipped_without_training_measurements(self):
        r = self.run_csv("C,train,,\nCC,test,1,2\n")
        self.assertEqual(r["training_fit"]["status"], "skipped")
        self.assertIn("point measurement", r["training_fit"]["reason"])

    def test_skipped_in_replay_only_mode(self):
        r = self.run_csv("C,train,1,\nCC,test,1,2\n", scientific=False)
        self.assertEqual(r["training_fit"]["status"], "skipped")
        self.assertIn("Replay-only", r["training_fit"]["reason"])
