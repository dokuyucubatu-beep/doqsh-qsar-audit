"""Leverage, Mahalanobis distance, Williams data, local error and inside/outside scores.

Reference values are computed here from the textbook definitions with RDKit, numpy and scipy,
without using doqsh.ad_diagnostics.
"""
import csv
import json
import unittest
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from scipy.spatial.distance import mahalanobis
from scipy.stats import spearmanr

import doqsh
from test_evidence import EvidenceBase

NAMES = ("MolWt", "MolLogP", "TPSA", "NumRotatableBonds")
TRAIN = [("CCO", 1.1), ("CCCCO", 1.9), ("CCCCCCN", 2.4), ("c1ccccc1", 2.2), ("c1ccccc1O", 1.4),
         ("CC(=O)O", 0.7), ("CCOCC", 2.1), ("CCCCCCCC", 3.8), ("NCC(=O)O", 0.2), ("c1ccc(cc1)C(=O)O", 1.8),
         ("CC(C)CC(C)C", 2.9), ("OCCO", 0.4)]
TEST = [("CCCO", 1.5), ("CCCCCO", 2.3), ("c1ccccc1C", 2.0), ("CCCCCCO", 2.6), ("CCOC(=O)C", 1.0),
        ("CCCCCCCCCCCCCCCCCCCCCCCC", 9.0), ("OCC(O)C(O)C(O)C(O)CO", -2.0), ("CCN", 0.9), ("CCCC", 2.7),
        ("c1ccc2ccccc2c1", 3.1), ("CC(C)O", 0.8)]


def table(train=TRAIN, test=TEST, extra=""):
    return ("".join(f"{s},train,{y},\n" for s, y in train) + "".join(f"{s},test,{y},2\n" for s, y in test) + extra)


def descriptors(smiles):
    return np.array([[getattr(Descriptors, n)(Chem.MolFromSmiles(s)) for n in NAMES] for s in smiles])


def reference_hat(train, query):
    """x'(X'X)^-1 x with an intercept column, straight from the definition."""
    X = np.column_stack([np.ones(len(train)), train])
    Q = np.column_stack([np.ones(len(query)), query])
    return np.einsum("ij,jk,ik->i", Q, np.linalg.inv(X.T @ X), Q)


class DescriptorDomainTests(EvidenceBase):
    def setUp(self):
        super().setUp()
        # Linear model on MolLogP only, so residuals are not constant.
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT, features=doqsh.FEATURES,
                                              coefficients=[0, 1, 0, 0], intercept=1)))
        self.Xtr, self.Xte = descriptors([s for s, _ in TRAIN]), descriptors([s for s, _ in TEST])

    def test_leverage_and_threshold_match_the_definition(self):
        d = self.run_csv(table())["applicability_domain_descriptor"]
        self.assertEqual(d["status"], "computed")
        self.assertEqual(d["descriptors"], list(NAMES))
        self.assertAlmostEqual(d["leverage"]["h_star"], 3*5/12)
        self.assertTrue(d["leverage"]["threshold_above_1"])
        np.testing.assert_allclose([x["leverage"] for x in d["leverage"]["training"]],
                                   reference_hat(self.Xtr, self.Xtr), rtol=1e-8)
        ref = reference_hat(self.Xtr, self.Xte)
        np.testing.assert_allclose([x["leverage"] for x in d["records"]], ref, rtol=1e-8)
        self.assertEqual([x["inside_leverage"] for x in d["records"]], list(ref <= 15/12))
        self.assertAlmostEqual(sum(x["leverage"] for x in d["leverage"]["training"]), 5)  # trace = p + 1

    def test_mahalanobis_matches_scipy(self):
        d = self.run_csv(table(), ad_percentile=80)["applicability_domain_descriptor"]
        mean, inv = self.Xtr.mean(axis=0), np.linalg.inv(np.cov(self.Xtr, rowvar=False))
        ref_train = [mahalanobis(x, mean, inv) for x in self.Xtr]
        ref_test = [mahalanobis(x, mean, inv) for x in self.Xte]
        np.testing.assert_allclose([x["mahalanobis"] for x in d["records"]], ref_test, rtol=1e-8)
        self.assertAlmostEqual(d["mahalanobis"]["threshold"], np.percentile(ref_train, 80), places=8)
        self.assertEqual([x["inside_mahalanobis"] for x in d["records"]],
                         list(np.array(ref_test) <= np.percentile(ref_train, 80)))

    def test_williams_standardized_residuals(self):
        r = self.run_csv(table())
        w = r["applicability_domain_descriptor"]["williams"]
        y = np.array([v for _, v in TRAIN])
        s = np.sqrt(np.sum((self.Xtr[:, 1]+1-y)**2)/(len(TRAIN)-4-1))
        self.assertAlmostEqual(w["residual_sd"], s)
        self.assertEqual(w["degrees_of_freedom"], 7)
        ref = np.concatenate([self.Xtr[:, 1]+1-y, self.Xte[:, 1]+1-np.array([v for _, v in TEST])])/s
        np.testing.assert_allclose([p["standardized_residual"] for p in w["points"]], ref, rtol=1e-8)
        self.assertEqual([p["residual_outlier"] for p in w["points"]], list(np.abs(ref) > 3))
        self.assertEqual(w["splits"]["test"]["n"], len(TEST))
        html = (self.p/"out0"/"report.html").read_text(encoding="utf-8")
        self.assertIn("<svg", html)
        self.assertIn("Williams plot", html)
        self.assertEqual(html.count("<title>test row"), len(TEST))

    def test_fitted_on_training_rows_only(self):
        a = self.run_csv(table())["applicability_domain_descriptor"]
        b = self.run_csv(table(test=TEST[:2]+[("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC", 1)]))["applicability_domain_descriptor"]
        self.assertEqual(a["leverage"]["training"], b["leverage"]["training"])
        self.assertEqual(a["mahalanobis"]["threshold"], b["mahalanobis"]["threshold"])
        self.assertEqual(a["williams"]["residual_sd"], b["williams"]["residual_sd"])
        self.assertEqual(a["records"][0]["leverage"], b["records"][0]["leverage"])

    def test_w_mask_removes_rows_from_every_new_check(self):
        header = "smiles,split,y,y_pred,w\n"
        base = "".join(line+",1\n" for line in table().splitlines())
        extra = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCO,train,50,,0\nClC(Cl)(Cl)Cl,test,80,2,0\n"
        a, b = self.run_csv(base, header=header), self.run_csv(base+extra, header=header)
        for key in ("leverage", "mahalanobis", "williams"):
            self.assertEqual(a["applicability_domain_descriptor"][key], b["applicability_domain_descriptor"][key])
        self.assertEqual(b["applicability_domain_descriptor"]["n_evaluation_masked_excluded"], 1)
        self.assertEqual(a["applicability_domain_descriptor"]["records"], b["applicability_domain_descriptor"]["records"])
        self.assertEqual(a["local_error"]["records"], b["local_error"]["records"])
        for name, c in a["applicability_performance"]["criteria"].items():
            self.assertEqual(c["splits"], b["applicability_performance"]["criteria"][name]["splits"], name)

    def test_too_few_rows_and_singular_matrices_are_skipped(self):
        d = self.run_csv(table(train=TRAIN[:5]))["applicability_domain_descriptor"]
        self.assertEqual(d["status"], "skipped")
        self.assertIn("n = 5, p = 4", d["reason"])
        alcohols = [("C"*i+"O", i) for i in range(1, 11)]
        d = self.run_csv(table(train=alcohols))["applicability_domain_descriptor"]
        self.assertIn("constant in the training rows: TPSA", d["reason"])
        self.assertEqual(d["leverage"]["status"], "skipped")
        self.model.write_text(json.dumps(dict(format=doqsh.FORMAT_V2,
            features=dict(descriptors=["HeavyAtomCount", "NumRotatableBonds"]),
            estimator=dict(type="linear", coefficients=[1, 0], intercept=0))))
        r = self.run_csv(table(train=[("C"*i, i) for i in range(3, 13)]))
        self.assertIn("rank 1", r["applicability_domain_descriptor"]["reason"])
        for name in ("leverage", "mahalanobis"):
            self.assertEqual(r["applicability_performance"]["criteria"][name]["status"], "skipped")
        self.assertEqual(r["applicability_performance"]["criteria"]["knn_tanimoto"]["status"], "computed")

    def test_fingerprint_model_is_skipped(self):
        for names in ([], ["MolLogP"]):
            self.model.write_text(json.dumps(dict(format=doqsh.FORMAT_V2,
                features=dict(descriptors=names, morgan=dict(radius=2, n_bits=8)),
                estimator=dict(type="linear", coefficients=[0]*(8+len(names)), intercept=2))))
            r = self.run_csv(table())
            self.assertIn("Morgan fingerprint", r["applicability_domain_descriptor"]["reason"])
            self.assertEqual(r["local_error"]["status"], "computed")

    def test_replay_only(self):
        r = self.run_csv(table(), scientific=False)
        self.assertEqual(r["applicability_domain_descriptor"]["status"], "skipped")
        self.assertIn("train_skip_reason", r["local_error"])
        self.assertIsNone(r["local_error"]["records"][0]["train_neighbour_mae"])
        self.assertIsNotNone(r["local_error"]["records"][0]["evaluation_neighbour_mae"])
        self.assertEqual(r["applicability_performance"]["criteria"]["feature_range"]["status"], "skipped")

    def test_local_error_matches_brute_force(self):
        r = self.run_csv(table(), ad_k=3)["local_error"]
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
        fp = lambda s: gen.GetFingerprint(Chem.MolFromSmiles(s))
        error = lambda s, y: abs(Descriptors.MolLogP(Chem.MolFromSmiles(s))+1-y)

        def brute(smiles, pool):
            sims = [(DataStructs.TanimotoSimilarity(fp(smiles), fp(s)), error(s, y)) for s, y in pool]
            kth = sorted((a for a, _ in sims), reverse=True)[2]
            chosen = [(a, e) for a, e in sims if a >= kth]
            return np.mean([e for _, e in chosen]), len(chosen), np.mean([a for a, _ in chosen])

        for rec, (s, y) in zip(r["records"], TEST, strict=True):
            self.assertAlmostEqual(rec["abs_residual"], error(s, y))
            for prefix, pool in (("train", TRAIN), ("evaluation", [t for t in TEST if t[0] != s])):
                mae, n, sim = brute(s, pool)
                self.assertAlmostEqual(rec[prefix+"_neighbour_mae"], mae)
                self.assertEqual(rec[f"n_{prefix}_neighbours"], n)
                self.assertAlmostEqual(rec[prefix+"_neighbour_similarity"], sim)
        got = r["splits"]["test"]["train_neighbours"]["spearman_with_abs_residual"]
        ref = spearmanr([x["train_neighbour_mae"] for x in r["records"]], [x["abs_residual"] for x in r["records"]])
        self.assertAlmostEqual(got["rho"], ref.statistic)
        self.assertEqual(got["n"], len(TEST))

    def test_local_error_is_row_order_independent_and_needs_ten_records(self):
        a = self.run_csv(table(), ad_k=3)["local_error"]["records"]
        b = self.run_csv(table(train=TRAIN[::-1]), ad_k=3)["local_error"]["records"]
        self.assertEqual([x["train_neighbour_mae"] for x in a], [x["train_neighbour_mae"] for x in b])
        small = self.run_csv(table(test=TEST[:4]))["local_error"]["splits"]["test"]
        self.assertIsNone(small["train_neighbours"]["spearman_with_abs_residual"]["rho"])

    def test_performance_inside_and_outside(self):
        test = TEST + [("CCO", 1.1)]  # also in training
        r = self.run_csv(table(test=test))
        flags = {x["row"]: x["inside_mahalanobis"] for x in r["applicability_domain_descriptor"]["records"]}
        c = r["applicability_performance"]["criteria"]
        got = c["mahalanobis"]["splits"]["test"]["all"]
        first = len(TRAIN)+2
        d = {first+i: Descriptors.MolLogP(Chem.MolFromSmiles(s))+1-y for i, (s, y) in enumerate(test)}
        for side, flag in (("inside", True), ("outside", False)):
            values = np.array([d[row] for row in d if flags[row] is flag])
            self.assertEqual(got[side]["n"], len(values))
            self.assertAlmostEqual(got[side]["rmse"], np.sqrt(np.mean(values**2)))
            self.assertAlmostEqual(got[side]["mae"], np.mean(np.abs(values)))
            self.assertAlmostEqual(got[side]["bias"], np.mean(values))
        self.assertEqual(got["comparable"], got["inside"]["n"] >= 5 and got["outside"]["n"] >= 5)
        for side in ("inside", "outside"):
            if got[side]["n"] < 5:
                self.assertIsNone(got[side]["r2"])
                self.assertIsNone(got[side]["rmse_ci95"])
        unseen = c["mahalanobis"]["splits"]["test"]["not_seen_in_training"]
        self.assertEqual(unseen["inside"]["n"]+unseen["outside"]["n"], len(TEST))
        self.assertEqual(set(c), {"knn_tanimoto", "feature_range", "leverage", "mahalanobis"})
        knn = c["knn_tanimoto"]["splits"]["test"]["all"]
        old = r["applicability_domain_knn"]["splits"]["test"]["error"]
        self.assertAlmostEqual(knn["inside"]["rmse"], old["inside"]["rmse"])


class DemoAndPredictionTableTests(EvidenceBase):
    def test_demo_values_against_the_example_files(self):
        page = doqsh.demo(self.p/"demo")
        r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        with (Path(doqsh.__file__).parent/"example"/"data.csv").open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        Xtr = descriptors([x["smiles"] for x in rows if x["split"] == "train"])
        Xte = descriptors([x["smiles"] for x in rows if x["split"] == "test"])
        d = r["applicability_domain_descriptor"]
        self.assertAlmostEqual(d["leverage"]["h_star"], 15/len(Xtr))
        np.testing.assert_allclose([x["leverage"] for x in d["records"]], reference_hat(Xtr, Xte), rtol=1e-8)

    def test_prediction_table_reports_skips(self):
        f = self.p/"pred.csv"
        f.write_text("smiles,split,y,y_pred\n"+table().replace(",\n", ",1\n"))
        page = doqsh.audit_predictions(f, output=self.p/"pred")
        r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        for key in ("applicability_domain_descriptor", "local_error", "applicability_performance"):
            self.assertEqual(r[key]["status"], "skipped")
            self.assertTrue(r[key]["reason"])
        self.assertIn("Prediction-only audit", page.read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
