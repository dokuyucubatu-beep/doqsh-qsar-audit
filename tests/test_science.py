import json,tempfile,unittest
from html import escape as html_escape
from pathlib import Path
import numpy as np
from sklearn.linear_model import LinearRegression,Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.tree import DecisionTreeRegressor
import doqsh
from doqsh.science import shap_values

class ScienceTests(unittest.TestCase):
    def setUp(self):
        t=tempfile.TemporaryDirectory();self.addCleanup(t.cleanup);self.p=Path(t.name)
        self.s=["C","CCO","CCCC","C1CC1","C1CCC1","c1ccccc1"]
        self.f={"descriptors":["MolWt","TPSA"]}
        self.X,_=doqsh.featurize(self.s,self.f)
        self.y=np.arange(len(self.s),dtype=float)
    def test_no_center_and_column_target(self):
        for i,est in enumerate([make_pipeline(StandardScaler(with_mean=False),Ridge()).fit(self.X,self.y),
                                 LinearRegression().fit(self.X,self.y[:,None])]):
            p=doqsh.export_model(est,self.f,self.p/f"m{i}",check_smiles=self.s)
            m=doqsh.load_model(json.loads(p.read_text(encoding="utf-8")))
            np.testing.assert_allclose(m.predict(self.X),est.predict(self.X).ravel(),atol=1e-9)
    def test_shap_tree_ground_truth_two_features(self):
        est=DecisionTreeRegressor(random_state=0).fit(self.X,self.y)
        p=doqsh.export_model(est,self.f,self.p/"tree")
        m=doqsh.load_model(json.loads(p.read_text(encoding="utf-8")))
        x=self.X[-1]; bg=self.X[:3]
        sh=shap_values(m,bg,x[None,:],[10])
        v0=est.predict(bg).mean(); vx=est.predict([x])[0]
        h0=bg.copy();h0[:,0]=x[0];h1=bg.copy();h1[:,1]=x[1]
        expected=.5*(est.predict(h0).mean()-v0+vx-est.predict(h1).mean())
        self.assertAlmostEqual(sh["values"][0][0],expected)
        self.assertLess(sh["additivity_error"],1e-9)
    def test_demo_and_missing_recipe(self):
        page=doqsh.demo(self.p/"demo")
        read=lambda p:json.loads(p.with_name("audit.json").read_text(encoding="utf8"))
        results=read(page)["scientific_checks"]
        self.assertEqual(doqsh.DEFAULT_PERMUTATIONS,199)
        self.assertEqual(results["robustness"]["permutations"],199)
        self.assertEqual(len(results["robustness"]["shuffled_rmse"]),199)
        self.assertGreaterEqual(results["robustness"]["p_value"],1/200)
        self.assertLess(results["shap"]["additivity_error"],1e-8)
        base=Path(doqsh.__file__).parent/"example"
        p=doqsh.audit(base/"data.csv",base/"model.json",output=self.p/"no")
        self.assertEqual(read(p)["scientific_checks"]["robustness"]["status"],"skipped")
    def test_wrong_recipe(self):
        base=Path(doqsh.__file__).parent/"example"
        p=doqsh.audit(base/"data.csv",base/"model.json",output=self.p/"wrong",
                      training_recipe={"estimator":"Ridge","params":{"alpha":1000}})
        r=json.loads(p.with_name("audit.json").read_text(encoding="utf8"))
        self.assertGreater(r["scientific_checks"]["robustness"]["refit_max_error"],1e-6)
    def _skip_texts(self,name,recipe):
        base=Path(doqsh.__file__).parent/"example"
        p=doqsh.audit(base/"data.csv",base/"model.json",output=self.p/name,training_recipe=recipe)
        r=json.loads(p.with_name("audit.json").read_text(encoding="utf8"))
        return r["scientific_checks"]["robustness"],r["classical_validation"]["loo"],p.read_text(encoding="utf8")
    def test_skip_reason_missing_recipe(self):
        rob,loo,html=self._skip_texts("norecipe",None)
        for text in (rob["detail"],loo["reason"]):
            self.assertIn("No training recipe was provided",text)
            self.assertNotIn("not supported",text)
        self.assertEqual(rob["reason_code"],"recipe_missing")
        self.assertEqual(loo["reason_code"],"recipe_missing")
    def test_skip_reason_unsupported_model_class(self):
        rob,loo,html=self._skip_texts("xgb",{"estimator":"XGBRegressor","params":{}})
        for text in (rob["detail"],loo["reason"]):
            self.assertIn("XGBRegressor",text)
            self.assertIn("not supported",text)
            self.assertIn("RandomForestRegressor",text)
            self.assertNotIn("recipe was provided",text)
            self.assertNotIn("Unsupported training recipe.",text)
        self.assertEqual(rob["reason_code"],"unsupported_model_class")
        self.assertEqual(loo["reason_code"],"unsupported_model_class")
        self.assertIn(html_escape(loo["reason"]),html)
    def test_missing_recipe_for_xgboost_like_model_says_unsupported(self):
        from doqsh import science,validation
        spec={"format":"doqsh-model-v2","features":self.f,"preprocess":None,
              "estimator":{"type":"tree_ensemble","combine":"sum","base":0.0,"learning_rate":1.0,"accumulate":"float32",
                           "trees":[{"left":[-1],"right":[-1],"feature":[-1],"threshold":[0.0],"value":[1.0]}]}}
        m=doqsh.load_model(spec)
        rows=[(self.X[i],float(i),"g%d"%(i%3),i) for i in range(len(self.y))]
        for text in (science.robustness(m,rows,None,3)["detail"],validation.loo(m,rows,None,False,list("abcdef"))["reason"]):
            self.assertIn("XGBoost",text)
            self.assertIn("not supported",text)


class RefitVerdictTests(unittest.TestCase):
    """A refit must not be called a mismatch because of solver noise.

    The error-injection benchmark shuffled the row order, a change that alters
    no chemistry, and all six SVR runs reported `refit_mismatch`. Leave-one-out,
    Y-randomization and scaffold cross-validation were then skipped, so a
    harmless edit silently disabled three checks.
    """

    @staticmethod
    def _data(n=60):
        rng = np.random.default_rng(0)
        # Descriptor scales as they arrive unscaled: MolWt in the hundreds,
        # TPSA in the tens, LogP around one. libsvm's SMO is order-dependent here.
        X = np.column_stack([rng.uniform(100, 500, n), rng.uniform(0, 140, n),
                             rng.uniform(-2, 6, n), rng.integers(0, 8, n)]).astype(float)
        y = -0.01*X[:, 0] + 0.02*X[:, 2] + rng.normal(scale=.3, size=n)
        return X, y

    def test_svr_is_order_sensitive_and_ridge_is_not(self):
        from doqsh import science
        from sklearn.svm import SVR
        X, y = self._data()
        svr = science.order_sensitivity(SVR(), X, y)
        ridge = science.order_sensitivity(Ridge(), X, y)
        self.assertGreater(svr, science.REFIT_TOL,
                           "SVR used to look reproducible; the benchmark says otherwise")
        self.assertLess(ridge, science.REFIT_TOL)

    def test_row_order_alone_is_not_reported_as_a_mismatch(self):
        from doqsh import science
        from sklearn.svm import SVR
        from sklearn.base import clone
        X, y = self._data()
        model = clone(SVR()).fit(X, y)
        for seed in range(12):
            p = np.random.default_rng(seed).permutation(len(y))
            with self.subTest(seed=seed):
                ok, maxerr, _ = science.refit_verdict(clone(SVR()), X[p], y[p], model)
                self.assertTrue(ok, f"row order alone was called a mismatch (error {maxerr:.3e})")

    def test_a_wrong_estimator_is_still_a_mismatch(self):
        from doqsh import science
        from sklearn.svm import SVR
        from sklearn.base import clone
        X, y = self._data()
        ok, maxerr, noise = science.refit_verdict(clone(Ridge()), X, y, clone(SVR()).fit(X, y))
        self.assertFalse(ok)
        self.assertGreater(maxerr, 1e-3)
        self.assertLess(noise, maxerr)

    def test_a_wrong_hyperparameter_is_still_a_mismatch(self):
        from doqsh import science
        from sklearn.base import clone
        X, y = self._data()
        ok, maxerr, _ = science.refit_verdict(clone(Ridge(alpha=100)), X, y, clone(Ridge()).fit(X, y))
        self.assertFalse(ok)
        self.assertGreater(maxerr, 1e-3)
