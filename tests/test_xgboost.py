"""XGBRegressor -> doqsh-model-v2 JSON -> numpy-only replay.

Skipped when the optional xgboost extra is not installed (pip install .[xgboost]).
"""
import csv
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from importlib.resources import files
from pathlib import Path

import numpy as np

import doqsh
from doqsh.models import Model

import test_models
from test_models import BOTH, DESC, MORGAN

HAS_XGBOOST = importlib.util.find_spec("xgboost") is not None
EXAMPLE_FEATURES = {"descriptors": ["MolWt", "MolLogP", "TPSA", "NumRotatableBonds"]}
SIX = {"descriptors": ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "RingCount"]}


def spec_for(estimator, features):
    from doqsh.models import _estimator
    return dict(format="doqsh-model-v2", features=features, estimator=json.loads(json.dumps(_estimator(estimator))))


@unittest.skipUnless(HAS_XGBOOST, "xgboost is not installed (optional extra: pip install .[xgboost])")
class XGBoostExportTests(unittest.TestCase):
    setUp = test_models.ExportReplayTests.setUp
    roundtrip = test_models.ExportReplayTests.roundtrip

    def test_random_data_depths_and_sizes(self):
        from xgboost import XGBRegressor
        rng = np.random.default_rng(1)
        for depth in (1, 3, 6):
            for n in (1, 10, 150):
                with self.subTest(depth=depth, n_estimators=n):
                    # Mixed scales and an offset target make float32 effects visible.
                    X = rng.normal(size=(250, 6)) * [1, 100, 1e-3, 5, 1, 20]
                    y = 3 * X[:, 0] + np.sin(X[:, 1]) + rng.normal(size=250) + 50
                    m = XGBRegressor(n_estimators=n, max_depth=depth, learning_rate=0.3,
                                     gamma=0.5 if depth == 6 else 0.0).fit(X, y)
                    Xt = np.vstack([X, rng.normal(size=(400, 6)) * X.std(axis=0)])
                    diff = np.abs(Model(spec_for(m, SIX)).predict(Xt) - m.predict(Xt))
                    self.assertLessEqual(diff.max(), 1e-5)

    def test_missing_values_follow_default_direction(self):
        # DoQSh features are always finite; NaN routing is checked on synthetic data.
        from xgboost import XGBRegressor
        rng = np.random.default_rng(2)
        X = rng.normal(size=(300, 6))
        y = X[:, 0] - 2 * X[:, 1] + rng.normal(size=300) * 0.1
        X[rng.random(X.shape) < 0.25] = np.nan
        m = XGBRegressor(n_estimators=40, max_depth=4).fit(X, y)
        spec = spec_for(m, SIX)
        self.assertTrue(any(any(t["default_left"]) for t in spec["estimator"]["trees"]))
        self.assertTrue(any(not d for t in spec["estimator"]["trees"] for d in t["default_left"]))
        Xt = rng.normal(size=(400, 6))
        Xt[rng.random(Xt.shape) < 0.3] = np.nan
        self.assertLessEqual(np.abs(Model(spec).predict(Xt) - m.predict(Xt)).max(), 1e-5)

    def test_early_stopping_uses_best_iteration(self):
        from xgboost import XGBRegressor
        rng = np.random.default_rng(3)
        X = rng.normal(size=(300, 6))
        y = X[:, 0] + rng.normal(size=300)
        m = XGBRegressor(n_estimators=300, early_stopping_rounds=5).fit(
            X[:200], y[:200], eval_set=[(X[200:], y[200:])], verbose=False)
        spec = spec_for(m, SIX)
        self.assertEqual(len(spec["estimator"]["trees"]), m.best_iteration + 1)
        self.assertLessEqual(np.abs(Model(spec).predict(X) - m.predict(X)).max(), 1e-5)

    def test_export_and_audit_on_molecules(self):
        from xgboost import XGBRegressor
        for name, est, feats in [("xgb-desc", XGBRegressor(n_estimators=30, max_depth=3), DESC),
                                 ("xgb-morgan", XGBRegressor(n_estimators=60, max_depth=6), MORGAN),
                                 ("xgb-scaled", test_models.make_pipeline(test_models.StandardScaler(),
                                                                          XGBRegressor(n_estimators=20)), BOTH)]:
            with self.subTest(name):
                spec, r = self.roundtrip(name, est, feats)
                self.assertEqual(r["estimator"], "tree_ensemble")
                self.assertEqual(spec["estimator"]["accumulate"], "float32")
                self.assertNotIn("training_recipe", spec)

    def test_rejects_unsupported_settings(self):
        from xgboost import XGBRegressor
        X, _ = doqsh.featurize(test_models.SMILES, DESC)
        y = np.abs(self.y) + 0.1
        for kwargs, message in [(dict(objective="reg:absoluteerror"), "objective='reg:squarederror'"),
                                (dict(objective="reg:squaredlogerror"), "objective='reg:squarederror'"),
                                (dict(objective="reg:pseudohubererror"), "objective='reg:squarederror'"),
                                (dict(booster="dart"), "booster='gbtree'"),
                                (dict(booster="gblinear"), "booster='gbtree'"),
                                (dict(missing=0.0), "missing=numpy.nan")]:
            with self.subTest(kwargs=kwargs):
                m = XGBRegressor(n_estimators=3, **kwargs).fit(X, y)
                with self.assertRaisesRegex(ValueError, message):
                    doqsh.export_model(m, DESC, self.p / "rejected.json")
        self.assertFalse((self.p / "rejected.json").exists())

    def test_dropout_is_never_exported_with_wrong_predictions(self):
        # xgboost >= 3.3 trains dart (and rate_drop on gbtree) inside gbtree with per-tree
        # weights. Whatever the installed version does, the export must either be refused
        # or reproduce xgboost's own predictions; it must never write a silently wrong model.
        from xgboost import XGBRegressor
        X, _ = doqsh.featurize(test_models.SMILES, DESC)
        for i, kwargs in enumerate([dict(booster="dart", rate_drop=0.5, skip_drop=0.0),
                                    dict(rate_drop=0.5, skip_drop=0.0)]):
            with self.subTest(kwargs=kwargs):
                m = XGBRegressor(n_estimators=20, **kwargs).fit(X, self.y)
                path = self.p / f"dropout{i}.json"
                try:
                    doqsh.export_model(m, DESC, path)
                except ValueError as e:
                    self.assertIn("booster='gbtree'", str(e))
                    self.assertFalse(path.exists())
                    continue
                pred = Model(json.loads(path.read_text(encoding="utf-8"))).predict(X)
                np.testing.assert_allclose(pred, m.predict(X), atol=1e-5)

    def test_cli_audit_of_package_example_without_xgboost(self):
        from xgboost import XGBRegressor
        with files("doqsh").joinpath("example/data.csv").open(encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        X, ok = doqsh.featurize([r["smiles"] for r in rows], EXAMPLE_FEATURES)
        train = np.array([r["split"] == "train" for r in rows]) & ok
        y = np.array([float(r["y"]) for r in rows])
        m = XGBRegressor(n_estimators=80, max_depth=4).fit(X[train], y[train])
        model = doqsh.export_model(m, EXAMPLE_FEATURES, self.p / "example-xgb.json",
                                   check_smiles=[r["smiles"] for r in rows], atol=1e-5)
        pred = np.full(len(rows), np.nan)
        pred[ok] = m.predict(X[ok])
        self.assertLessEqual(np.abs(Model(json.loads(model.read_text(encoding="utf-8"))).predict(X[ok]) - pred[ok]).max(), 1e-5)
        data = self.p / "example-xgb.csv"
        with data.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["smiles", "split", "y", "y_pred"])
            w.writerows([r["smiles"], r["split"], r["y"], "" if r["split"] == "train" or not np.isfinite(p) else repr(float(p))]
                        for r, p in zip(rows, pred))
        out = self.p / "example-xgb-report"
        # Block the xgboost import in the child process: replay and audit must work with numpy only.
        code = "import sys; sys.modules['xgboost'] = None; sys.argv[0] = 'doqsh'; import doqsh; doqsh.cli()"
        done = subprocess.run([sys.executable, "-c", code, "audit", str(data), "--model", str(model), "--output", str(out)],
                              capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertTrue((out / "report.html").stat().st_size > 0)
        r = json.loads((out / "audit.json").read_text(encoding="utf-8"))
        self.assertEqual(r["estimator"], "tree_ensemble")
        self.assertGreater(r["compared"], 0)
        self.assertEqual(r["mismatched_rows"], [])


if __name__ == "__main__":
    unittest.main()
