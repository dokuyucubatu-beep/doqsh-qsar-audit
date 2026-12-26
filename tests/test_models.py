"""Round-trip tests: sklearn model -> doqsh-model-v2 JSON -> local replay."""
import csv
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from rdkit import rdBase
from sklearn.ensemble import ExtraTreesRegressor, GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge, SGDRegressor
from sklearn.neighbors import KNeighborsRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from sklearn.tree import DecisionTreeRegressor

import doqsh
from doqsh.models import Model

# Synthetic targets on real structures; only replay fidelity is tested.
SMILES = ["CCO", "CCCO", "CCCCO", "CC(C)O", "c1ccccc1", "Cc1ccccc1", "Oc1ccccc1", "Nc1ccccc1",
          "CC(=O)O", "CCC(=O)O", "c1ccncc1", "C1CCCCC1", "C1CCOC1", "CCN(CC)CC", "CC(C)CC(=O)O",
          "COc1ccccc1", "Clc1ccccc1", "CCOC(=O)C", "CC#N", "O=C(O)c1ccccc1", "CCCCCC", "CCCCCCCC",
          "OCC(O)CO", "NCCN", "c1ccc2ccccc2c1", "CC(C)(C)O", "C=CC=C", "CSC", "ClCCl", "OC1CCCCC1",
          "CC(N)C(=O)O", "c1ccc(cc1)C(=O)N", "CCCCN", "FC(F)(F)c1ccccc1", "CCOCC", "O=Cc1ccccc1"]
TEST = ["CCCCCO", "Brc1ccccc1", "CC(=O)Nc1ccccc1", "OCCO", "c1ccoc1", "CCCC(=O)O", "C[C@H](N)C(=O)O"]
DESC = {"descriptors": ["MolWt", "MolLogP", "TPSA", "NumHDonors", "AromaticAtomFraction"]}
MORGAN = {"morgan": {"radius": 2, "n_bits": 256, "counts": True}}
BOTH = {"descriptors": ["MolLogP", "TPSA"], "morgan": {"radius": 1, "n_bits": 128, "chirality": True}}


class ExportReplayTests(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.p = Path(t.name)
        self.y = np.random.default_rng(0).normal(size=len(SMILES))

    def roundtrip(self, name, estimator, features):
        X, ok = doqsh.featurize(SMILES, features)
        self.assertTrue(ok.all())
        estimator.fit(X, self.y)
        path = doqsh.export_model(estimator, features, self.p/f"{name}.json", check_smiles=SMILES + TEST)
        spec = json.loads(path.read_text(encoding="utf-8"))
        self.assertEqual((spec["format"], spec["rdkit_version"]), ("doqsh-model-v2", rdBase.rdkitVersion))
        Xt, _ = doqsh.featurize(TEST, features)
        data = self.p/f"{name}.csv"
        with data.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["smiles", "split", "y", "y_pred"])
            w.writerows([s, "train", y, ""] for s, y in zip(SMILES, self.y, strict=True))
            w.writerows([s, "test", 0.5*i, p] for i, (s, p) in enumerate(zip(TEST, estimator.predict(Xt), strict=True)))
            w.writerow(["xyz(", "test", 1, 1])
        page = doqsh.audit(data, path, output=self.p/f"{name}-report")
        r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual((r["compared"], r["mismatched_rows"]), (len(TEST), []))
        self.assertEqual(r["rdkit_check"]["status"], "same")
        self.assertEqual(r["coverage"]["test"]["unreadable_structure"], 1)
        return spec, r

    def test_linear_models(self):
        self.roundtrip("ridge", make_pipeline(StandardScaler(), Ridge(alpha=0.5)), DESC)
        self.roundtrip("sgd", SGDRegressor(random_state=0, max_iter=50, tol=None), {"descriptors": ["MolLogP"]})

    def test_svr_with_fitted_gamma(self):
        spec, r = self.roundtrip("svr", make_pipeline(StandardScaler(), SVR(C=3, gamma="scale")), BOTH)
        self.assertEqual(r["estimator"], "rbf_svr")
        self.assertEqual(r["n_features"], 130)

    def test_tree_models(self):
        self.roundtrip("tree", DecisionTreeRegressor(random_state=0), DESC)
        self.roundtrip("rf", RandomForestRegressor(n_estimators=25, random_state=0), MORGAN)
        self.roundtrip("et", make_pipeline(StandardScaler(), ExtraTreesRegressor(n_estimators=10, random_state=0)), BOTH)
        spec, _ = self.roundtrip("gbr", GradientBoostingRegressor(n_estimators=30, random_state=0), BOTH)
        self.assertEqual(spec["estimator"]["combine"], "sum")

    def test_altered_tree_is_detected(self):
        spec, _ = self.roundtrip("rf2", RandomForestRegressor(n_estimators=5, random_state=0), DESC)
        tree = spec["estimator"]["trees"][0]
        tree["value"] = [v + 1 for v in tree["value"]]
        altered = self.p/"altered.json"
        altered.write_text(json.dumps(spec),encoding="utf-8")
        page = doqsh.audit(self.p/"rf2.csv", altered, output=self.p/"altered-report")
        r = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        self.assertEqual(len(r["mismatched_rows"]), len(TEST))

    def test_export_guards(self):
        X, _ = doqsh.featurize(SMILES, DESC)
        with self.assertRaisesRegex(ValueError, "Unsupported estimator"):
            doqsh.export_model(KNeighborsRegressor(3).fit(X, self.y), DESC, self.p/"knn.json")
        with self.assertRaisesRegex(ValueError, "features"):
            doqsh.export_model(Ridge().fit(X, self.y), MORGAN, self.p/"wrong.json")
        doqsh.export_model(Ridge().fit(X, self.y), DESC, self.p/"once.json")
        with self.assertRaises(FileExistsError):
            doqsh.export_model(Ridge().fit(X, self.y), DESC, self.p/"once.json")


class SpecValidationTests(unittest.TestCase):
    def base(self, **estimator):
        return dict(format="doqsh-model-v2", features={"descriptors": ["MolLogP"]},
                    estimator=dict(type="linear", coefficients=[1.0], intercept=0.0) if not estimator else estimator)

    def test_rejects_bad_specs(self):
        bad = [
            dict(self.base(), features={"descriptors": ["NoSuchDescriptor"]}),
            dict(self.base(), features={"descriptors": ["MolLogP", "MolLogP"]}),
            dict(self.base(), features={"morgan": {"radius": 2}}),
            dict(self.base(), preprocess={"mean": [0.0], "scale": [0.0]}),
            dict(self.base(), extra=1),
            self.base(type="linear", coefficients=[1.0, 2.0], intercept=0.0),
            self.base(type="linear", coefficients=[True], intercept=0.0),
            self.base(type="rbf_svr", support_vectors=[[1.0]], dual_coef=[1.0], gamma=0, intercept=0.0),
            # A child pointing back to its parent would loop forever.
            self.base(type="tree_ensemble", combine="mean", base=0.0, learning_rate=1.0,
                      trees=[dict(left=[1, 0], right=[1, -1], feature=[0, -2], threshold=[0.0, 0.0], value=[0.0, 1.0])]),
            self.base(type="tree_ensemble", combine="mean", base=0.0, learning_rate=1.0,
                      trees=[dict(left=[1, -1, -1], right=[2, -1, -1], feature=[3, -2, -2],
                                  threshold=[0.0, 0.0, 0.0], value=[0.0, 1.0, 2.0])]),
        ]
        for spec in bad:
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                Model(spec)

    def test_hand_written_tree(self):
        m = Model(self.base(type="tree_ensemble", combine="sum", base=1.0, learning_rate=0.5,
                            trees=[dict(left=[1, -1, -1], right=[2, -1, -1], feature=[0, -2, -2],
                                        threshold=[1.5, -2.0, -2.0], value=[0.0, 10.0, 20.0])]))
        self.assertEqual(m.predict([[1.5], [1.6]]).tolist(), [6.0, 11.0])

    def test_default_left_and_float32_sum(self):
        tree = dict(left=[1, -1, -1], right=[2, -1, -1], feature=[0, -2, -2],
                    threshold=[1.5, -2.0, -2.0], value=[0.0, 10.0, 20.0])
        for default, expected in ((1, 10.0), (0, 20.0)):
            m = Model(self.base(type="tree_ensemble", combine="sum", base=0.0, learning_rate=1.0,
                                trees=[dict(tree, default_left=[default, 0, 0])]))
            self.assertEqual(m.predict([[float("nan")], [1.0], [2.0]]).tolist(), [expected, 10.0, 20.0])
        # Without default_left a missing value goes right, as before.
        m = Model(self.base(type="tree_ensemble", combine="sum", base=0.0, learning_rate=1.0, trees=[tree]))
        self.assertEqual(m.predict([[float("nan")]]).tolist(), [20.0])
        small = dict(tree, value=[0.0, 1e-8, 1e-8])
        m = Model(self.base(type="tree_ensemble", combine="sum", base=1.0, learning_rate=1.0, accumulate="float32",
                            trees=[small] * 3))
        self.assertEqual(m.predict([[0.0]]).tolist(), [1.0])  # 1 + 1e-8 rounds to 1 in float32
        for bad in (dict(accumulate="float16"), dict(accumulate="float32", combine="mean"),
                    dict(accumulate="float32", learning_rate=0.1), dict(trees=[dict(tree, default_left=[2, 0, 0])]),
                    dict(trees=[dict(tree, default_left=[1, 0])])):
            spec = dict(type="tree_ensemble", combine="sum", base=0.0, learning_rate=1.0, trees=[tree])
            spec.update(bad)
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                Model(self.base(**spec))




class MalformedFieldsRaiseValueErrorTests(unittest.TestCase):
    """A malformed model file gets the one-line error, never a raw traceback.

    Every other malformed field produces a ValueError the CLI turns into one
    line. Two did not: a non-string `estimator.type` reached a dict lookup and
    raised `TypeError: unhashable type`, and an unbounded integer literal
    reached math.isfinite and raised OverflowError. The CLI catches neither.
    """

    def _base(self):
        import doqsh
        from sklearn.linear_model import LinearRegression
        with tempfile.TemporaryDirectory() as t:
            feats = {"descriptors": ["MolWt", "TPSA"]}
            X, _ = doqsh.featurize(["C", "CCO", "CCCC", "C1CC1"], feats)
            est = LinearRegression().fit(X, X[:, 0]/10)
            path = doqsh.export_model(est, feats, Path(t)/"m.json")
            return json.loads(Path(path).read_text(encoding="utf-8"))

    def _refuse(self, mutate):
        spec = self._base()
        mutate(spec)
        with self.assertRaises(ValueError):
            Model(spec)

    def test_a_non_string_estimator_type_is_refused(self):
        for value in (["linear"], {"a": 1}, 7, None, True):
            with self.subTest(value=value):
                self._refuse(lambda s, v=value: s["estimator"].__setitem__("type", v))

    def test_an_unbounded_integer_is_refused(self):
        self._refuse(lambda s: s["estimator"].__setitem__("intercept", 10**400))
        self._refuse(lambda s: s["estimator"].__setitem__("coefficients", [10**400, 1.0]))

    def test_a_valid_file_still_loads(self):
        self.assertIsNotNone(Model(self._base()))


if __name__ == "__main__":
    unittest.main()
