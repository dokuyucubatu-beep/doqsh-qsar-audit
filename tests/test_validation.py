import unittest
import numpy as np
from doqsh.validation import metrics,loo,roy
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import cross_val_predict,LeaveOneOut

class ClassicalTests(unittest.TestCase):
    def test_identity(self):
        m=metrics([1,2,3],[1,2,3],[0,2,4],.8)
        for field in ["ccc","pearson_r2","q2_f1","q2_f2","q2_f3","k","k_prime","r0_sq","r0_prime_sq"]:
            self.assertAlmostEqual(m[field],1)
        self.assertEqual(m["gt"]["status"],"pass")
        self.assertAlmostEqual(m["roy_scaled"]["mean_rm2"],1)
        self.assertEqual(m["rmsep"],0)
    def test_offset_and_scale(self):
        m=metrics([1,2,3],[2,3,4],[0,2,4])
        self.assertAlmostEqual(m["ccc"],4/7)
        self.assertAlmostEqual(m["rmsep"],1)
        self.assertAlmostEqual(m["q2_f2"],-.5)
        self.assertAlmostEqual(m["k"],20/29)
        self.assertAlmostEqual(m["k_prime"],20/14)
        self.assertAlmostEqual(m["r0_sq"],1-(14-400/29)/2)
        self.assertAlmostEqual(m["roy_raw"]["rm2"],1-np.sqrt((14-400/29)/2))
        self.assertEqual(m["gt"]["status"],"fail")
    def test_roy_uses_absolute_difference(self):
        # r0^2 = 1 exceeds the supplied r^2 = 0.8: rm2 = r^2 (1 - sqrt(|r^2 - r0^2|)), not clamped to 0.
        v=roy(np.array([1.,2.,3.]),np.array([1.,2.,3.]),.8)
        self.assertAlmostEqual(v["rm2"],.8*(1-np.sqrt(.2)))
        self.assertAlmostEqual(v["rm2_prime"],.8*(1-np.sqrt(.2)))
    def test_degenerate_and_missing(self):
        m=metrics([1,1],[1,1])
        self.assertIsNone(m["ccc"]);self.assertIsNone(m["q2_f2"])
        self.assertIsNone(m["roy_scaled"]);self.assertEqual(m["gt"]["status"],"incomplete")
        self.assertEqual(metrics([],[])["n"],0)
        self.assertEqual(metrics([1,2,3],[1,2,3])["gt"]["status"],"incomplete")
    def test_true_loo_and_duplicate(self):
        x=np.array([[1.],[1.],[2.],[4.],[5.]])
        y=np.array([1.,2.,5.,6.,10.])
        rows=[(v,t,"same",i+2) for i,(v,t) in enumerate(zip(x,y, strict=True))]
        m=LinearRegression().fit(x,y)
        r=loo(m,rows,{"estimator":"LinearRegression"},False,["a","a","b","c","d"])
        oof=cross_val_predict(LinearRegression(),x,y,cv=LeaveOneOut())
        np.testing.assert_allclose(r["predictions"],oof)
        self.assertAlmostEqual(r["press"],sum((oof-y)**2))
        self.assertNotEqual(r["q2"],r["leave_one_molecule_out"]["q2"])
    def test_roy_trim_and_train_range(self):
        m=metrics(range(20),list(range(19))+[200],range(20))
        self.assertEqual(m["roy_mae_trimmed"]["n"],19)
        self.assertEqual(m["roy_mae_trimmed"]["grade"],"good")
        self.assertEqual(m["roy_mae_all"]["grade"],"bad")
        m=metrics([1,2,3],[2,2,4],[0,1,2])
        self.assertAlmostEqual(m["q2_f1"],1-2/5)
        self.assertAlmostEqual(m["q2_f3"],0)


class LooFailureTests(unittest.TestCase):
    def test_runtime_error_in_a_fit_is_reported_as_skipped(self):
        from unittest import mock
        rows=[(np.array([float(i)]),float(i)**2,"s",i+2) for i in range(5)]
        with mock.patch("doqsh.validation.clone",side_effect=RuntimeError("solver crashed")):
            r=loo(None,rows,{"estimator":"LinearRegression"},False,list("abcde"))
        self.assertEqual(r["status"],"skipped")
        self.assertIn("solver crashed",r["reason"])

    def test_broken_process_pool_and_terminated_worker_return_skipped(self):
        from concurrent.futures.process import BrokenProcessPool
        from unittest import mock
        from joblib.externals.loky.process_executor import TerminatedWorkerError
        rows=[(np.array([float(i)]),float(i)**2,"s",i+2) for i in range(6)]
        for exc_cls,msg in ((BrokenProcessPool,"worker pool died"),(TerminatedWorkerError,"worker oom")):
            with self.subTest(exc=exc_cls.__name__):
                with mock.patch("joblib.Parallel",side_effect=exc_cls(msg)):
                    r=loo(None,rows,{"estimator":"LinearRegression"},False,list("abcdef"),n_jobs=2)
                self.assertEqual(r["status"],"skipped")
                self.assertIn(msg,r["reason"])


class ParallelLooTests(unittest.TestCase):
    @staticmethod
    def _dataset():
        rng=np.random.default_rng(7)
        X=rng.normal(size=(18,4))
        y=1.5*X[:,0]-0.7*X[:,1]+0.4*X[:,2]**2+rng.normal(scale=0.1,size=18)
        rows=[(X[i],float(y[i]),f"g{i%4}",i+2) for i in range(len(y))]
        # Include repeated molecule keys so both LOO and LOMO execute.
        keys=[f"m{i//2}" if i<6 else f"m{i}" for i in range(len(y))]
        return X,y,rows,keys

    def test_loo_bit_exact_rf_and_svr(self):
        _, _, rows, keys = self._dataset()
        recipes=[
            {"estimator":"RandomForestRegressor","params":{"n_estimators":15,"random_state":42},"scaler":None},
            {"estimator":"RandomForestRegressor","params":{"n_estimators":50,"n_jobs":4,"random_state":42},"scaler":None},
            {"estimator":"SVR","params":{"C":2.0,"epsilon":0.1},"scaler":{"with_mean":True,"with_std":True}},
        ]
        for recipe in recipes:
            with self.subTest(estimator=recipe["estimator"],params=recipe["params"]):
                r1=loo(None,rows,recipe,False,keys,n_jobs=1)
                r2=loo(None,rows,recipe,False,keys,n_jobs=2)
                self.assertEqual(r1["status"],"computed")
                self.assertEqual(r2["status"],"computed")
                np.testing.assert_allclose(r2["predictions"],r1["predictions"],atol=0,rtol=0)
                self.assertEqual(r2["q2"],r1["q2"])
                self.assertEqual(r2["press"],r1["press"])
                self.assertEqual(r2["rmsecv"],r1["rmsecv"])
                np.testing.assert_allclose(
                    r2["leave_one_molecule_out"]["predictions"],
                    r1["leave_one_molecule_out"]["predictions"],
                    atol=0,rtol=0,
                )

    def test_invalid_n_jobs_raises_value_error(self):
        _, _, rows, keys = self._dataset()
        for bad in (0,-2,True,False,1.5,"2"):
            with self.subTest(n_jobs=bad):
                with self.assertRaises(ValueError):
                    loo(None,rows,{"estimator":"LinearRegression"},False,keys,n_jobs=bad)

    def test_refit_result_none_populates_refit_fields_on_mismatch(self):
        X, y, rows, keys = self._dataset()
        model=LinearRegression().fit(X,y)
        r=loo(model,rows,{"estimator":"Ridge","params":{"alpha":1e5}},False,keys,refit_result=None)
        self.assertEqual(r["status"],"skipped")
        self.assertEqual(r["reason_code"],"refit_mismatch")
        self.assertIsNotNone(r["refit_max_error"])
        self.assertIsNotNone(r["refit_order_noise"])
        self.assertGreater(r["refit_max_error"],1e-3)
