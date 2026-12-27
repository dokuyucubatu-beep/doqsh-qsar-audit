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


class ReproducibilityTests(EvidenceBase):
    def test_record_contents_and_privacy(self):
        import socket
        r = self.run_csv("C,train,1,\nCC,train,2,\nCCC,train,4,\nCCCC,test,1,2\n",
                         training_recipe={"estimator": "LinearRegression", "params": {}, "scaler": None})
        rep = r["reproducibility"]
        for k in ("python", "numpy", "scikit_learn", "joblib", "threadpoolctl", "rdkit", "doqsh"):
            self.assertTrue(rep["versions"][k])
        self.assertEqual(rep["versions"]["doqsh"], doqsh.__version__)
        self.assertEqual(rep["inputs"]["data"]["sha256"], r["inputs"]["data"]["sha256"])
        self.assertEqual(rep["inputs"]["model"]["name"], "m.json")
        self.assertEqual(len(rep["inputs"]["model"]["sha256"]), 64)
        self.assertEqual(rep["inputs"]["data"]["sha256"], __import__("hashlib").sha256(
            (self.p/"input0.csv").read_bytes()).hexdigest())
        uses = [s["use"] for s in rep["seeds"]]
        self.assertTrue(any("bootstrap" in u for u in uses))
        self.assertTrue(all(s["seed"] == 42 for s in rep["seeds"]))
        # Compare against the values the record actually holds, not against the
        # whole report: a short hostname such as "mac" matches somewhere in any
        # long JSON document by chance, so the assertion passed for a reason
        # that had nothing to do with privacy. Leaves are checked instead.
        leaves = []
        def walk(node):
            if isinstance(node, dict):
                for v in node.values():
                    walk(v)
            elif isinstance(node, (list, tuple)):
                for v in node:
                    walk(v)
            elif isinstance(node, str):
                leaves.append(node)
        walk(rep)
        for secret, what in ((str(Path.home()), "the home directory"),
                             (str(self.p), "the working directory"),
                             (socket.gethostname(), "the host name")):
            for leaf in leaves:
                self.assertNotIn(secret, leaf, f"{what} appears in the record: {leaf!r}")
        self.assertEqual(rep["settings"]["replicate_tol"], 0.5)

    def test_unused_seeds_are_not_listed_in_replay_only_mode(self):
        r = self.run_csv("C,train,1,\nCC,test,1,2\n", scientific=False)
        uses = [s["use"] for s in r["reproducibility"]["seeds"]]
        self.assertEqual(len(uses), 1)


class BaselineResidualTests(EvidenceBase):
    def test_baselines_and_residuals_by_hand(self):
        # train mean (1+2+3)/3 = 2; constant model predicts 2.
        r = self.run_csv("C,train,1,\nCC,train,2,\nCCC,train,3,\nCCCC,test,4,2\nCCCCC,test,0,2\n")
        d = r["baseline_residual_diagnostics"]
        self.assertEqual(d["status"], "computed")
        t = d["baselines"]["test"]["all"]
        self.assertEqual(d["training_mean"], 2)
        self.assertAlmostEqual(t["model_rmse"], 2.0)
        self.assertAlmostEqual(t["training_mean"]["rmse"], 2.0)
        self.assertIn("equal to", t["training_mean"]["statement"])
        self.assertEqual(t["nearest_neighbour"]["n"], 2)
        res = d["residuals"]["test"]
        self.assertEqual(res["n"], 2)
        self.assertAlmostEqual(res["mean"], 0.0)  # residuals -2 and +2
        self.assertIsNone(res["corr_residual_prediction"])  # constant prediction, undefined
        self.assertEqual(res["n_outliers"], 0)
        self.assertIn("not a validation", d["baseline_note"])

    def test_three_sd_outlier_listed_with_ids(self):
        # 12 test records: one with a large error. Constant prediction 2, observations 2 except one.
        lines = "".join(f"{'C'*(k+1)},test,2,2,=,t{k}\n" for k in range(11))
        lines += "CCO,test,30,2,=,odd\nCCCO,train,2,,=,tr\n"
        r = self.run_csv(lines, header="smiles,split,y,y_pred,relation,record_id\n")
        out = r["baseline_residual_diagnostics"]["residuals"]["test"]
        self.assertEqual(out["n_outliers"], 1)
        self.assertEqual(out["outliers"][0]["record_id"], "odd")
        self.assertAlmostEqual(out["outliers"][0]["residual"], -28)

    def test_model_beats_mean_statement_and_skip(self):
        r = self.run_csv("C,train,1,\nCC,train,1,\nCCC,test,2,2\n")
        t = r["baseline_residual_diagnostics"]["baselines"]["test"]["all"]
        self.assertEqual(t["model_rmse"], 0)
        self.assertIn("lower than", t["training_mean"]["statement"])
        r = self.run_csv("C,train,1,\nCC,test,,2\n")
        self.assertEqual(r["baseline_residual_diagnostics"]["status"], "skipped")


class NumericStackTests(unittest.TestCase):
    """The report must name the BLAS build under numpy.

    A declared range such as `numpy>=1.23` does not pin that layer: a wheel built
    against Accelerate and one built against OpenBLAS report the same version and
    sum floating point in a different order. Installing an unrelated package can
    swap the wheel, and a stored prediction then stops matching its replay while
    every declared version reads as it did before. Recording the build makes such
    a difference attributable instead of mysterious.
    """

    def test_the_blas_build_is_recorded(self):
        from doqsh import audit_evidence
        n = audit_evidence.numeric_stack()
        self.assertIn("blas", n)
        self.assertIn("thread_limits", n)
        if n["blas"] is None:
            self.assertIn("note", n)
        else:
            self.assertIsInstance(n["blas"], str)
            self.assertTrue(n["blas"])

    def test_thread_limits_are_read_from_the_environment(self):
        import os
        from doqsh import audit_evidence
        before = os.environ.get("OMP_NUM_THREADS")
        os.environ["OMP_NUM_THREADS"] = "3"
        try:
            self.assertEqual(audit_evidence.numeric_stack()["thread_limits"]["OMP_NUM_THREADS"], "3")
        finally:
            if before is None:
                del os.environ["OMP_NUM_THREADS"]
            else:
                os.environ["OMP_NUM_THREADS"] = before

    def test_the_section_names_the_build_or_says_it_is_unavailable(self):
        from doqsh import audit_evidence
        said = audit_evidence._numeric_sentence(
            dict(blas="openblas", lapack="openblas", blas_version="0.3.27",
                 lapack_version="0.3.27", thread_limits={"OMP_NUM_THREADS": "1"}))
        self.assertIn("openblas 0.3.27", said)
        self.assertIn("OMP_NUM_THREADS=1", said)

        quiet = audit_evidence._numeric_sentence(
            dict(blas="accelerate", lapack="accelerate", blas_version=None,
                 lapack_version=None, thread_limits={}))
        self.assertIn("accelerate", quiet)
        self.assertIn("No thread limits", quiet)

        split = audit_evidence._numeric_sentence(
            dict(blas="openblas", lapack="netlib", blas_version=None,
                 lapack_version=None, thread_limits={}))
        self.assertIn("LAPACK netlib", split)

        self.assertEqual(audit_evidence._numeric_sentence(None), "")
        self.assertIn("not reported", audit_evidence._numeric_sentence(dict(blas=None)))

        parallel = audit_evidence._numeric_sentence(
            dict(blas="accelerate", lapack="accelerate", blas_version=None,
                 lapack_version=None, thread_limits={}, n_jobs=-1, worker_thread_limits=1))
        self.assertIn("No thread limits are set in the environment.", parallel)
        self.assertIn("n_jobs=-1", parallel)
        self.assertIn("pinned to 1", parallel)


# At the end, not the middle: a mid-file block runs unittest.main() before the
# classes below it exist, so a direct run of this file collected a third of its
# tests and printed OK.
if __name__ == "__main__":
    unittest.main()
