import unittest
import numpy as np
from doqsh.refit import diagnose


class RecipeRefitTests(unittest.TestCase):
    def setUp(self):
        self.rows=[(np.array([float(i)]),float(i),"g"+str(i%2),i+2) for i in range(6)]
        self.keys={r[3]:str(i) for i,r in enumerate(self.rows)}
        self.recipe={"estimator":"LinearRegression"}

    def test_exclude_all_copies_and_score_recipe(self):
        self.keys[2]=self.keys[3]="hold"
        result=diagnose(self.rows,self.keys,["hold"],self.recipe,3,False)
        self.assertEqual(result["excluded_train_rows"],[2,3])
        self.assertEqual(result["loo"]["rows"],[4,5,6,7])
        self.assertAlmostEqual(result["loo"]["q2"],1.)
        self.assertEqual(result["robustness"]["status"],"computed")
        self.assertIsNone(result["robustness"]["refit_max_error"])

    def test_incomplete_or_too_few(self):
        for keys,inc in [([None],False),(["outside"],True)]:
            self.assertEqual(diagnose(self.rows,self.keys,keys,self.recipe,3,inc)["status"],"skipped")
        result=diagnose(self.rows,self.keys,list(self.keys.values()),self.recipe,3,False)
        self.assertEqual(result["status"],"skipped")
        self.assertEqual(result["n_train_used"],0)

    def test_scaffold_only_unavailable(self):
        rows=[(x,y,"single",i) for x,y,_,i in self.rows]
        result=diagnose(rows,self.keys,["absent"],self.recipe,3,False)
        self.assertEqual(result["status"],"partial")
        self.assertEqual(result["loo"]["status"],"computed")
        self.assertEqual(result["robustness"]["status"],"skipped")
