import json,tempfile,unittest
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
