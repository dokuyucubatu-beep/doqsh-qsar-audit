import unittest
from types import SimpleNamespace

import numpy as np
from rdkit import Chem
from doqsh.models import Featurizer
from doqsh.stereo import analyze


def compare(a, b, **kwargs):
    r = {"stereo_overlap":[dict(row=3,split="test",train_rows=[2])], "findings":[]}
    analyze(r,[a,b],**kwargs)
    return r["stereo_sensitivity"]["pairs"][0]


class StereoSensitivityTests(unittest.TestCase):
    def test_explicit_and_missing_stereo_are_distinct(self):
        for a,b,label in [
            ("F[C@H](Cl)Br","F[C@@H](Cl)Br","tetrahedral"),
            ("F/C=C/F","F/C=C\\F","double_bond"),
            ("F/C=C/F","FC=CF","incomplete"),
            ("F[C@H](Cl)Br","FC(Cl)Br","incomplete"),
            ("C[C@H](F)[C@H](Cl)Br","C[C@@H](F)[C@H](Cl)Br","multiple"),
        ]:
            with self.subTest(a=a,b=b):
                p = compare(a,b,atol=None)
                self.assertEqual(p["stereo_class"],label)
                self.assertIsNone(p["same_features"])
                self.assertIsNone(p["within_atol"])

    def test_chirality_setting_and_actual_prediction(self):
        a,b = "F[C@H](Cl)Br","F[C@@H](Cl)Br"
        for chiral in (False,True):
            feat = Featurizer({"morgan":{"radius":2,"n_bits":2048,"chirality":chiral}})
            x,z = (feat(Chem.MolFromSmiles(s))[0] for s in (a,b))
            # x and z are bound as defaults: a lambda that closed over the loop
            # variables would see the last iteration's values if it were ever called later.
            model = SimpleNamespace(featurizer=feat, predict=lambda X, x=x, z=z: X@(x-z))
            p = compare(a,b,model=model)
            self.assertEqual(p["same_features"],not chiral)
            self.assertEqual(p["within_atol"],not chiral)
            # Distinct vectors do not guarantee the fitted model distinguishes them.
            model.predict=lambda X: np.zeros(len(X))
            self.assertTrue(compare(a,b,model=model)["within_atol"])

    def test_replayed_predictions_with_unknown_features(self):
        p = compare("F/C=C/F","F/C=C\\F",predictions=[0.3,0.7],atol=.01)
        self.assertFalse(p["within_atol"])
        self.assertIsNone(p["same_features"])

    def test_external_pair_with_test_partner(self):
        r = {"stereo_overlap":[dict(row=4,split="external",train_rows=[],test_rows=[3])], "findings":[]}
        analyze(r,["CCO","C[C@H](N)O","C[C@@H](N)O"],predictions=[0.0,0.2,0.5],atol=.01)
        p = r["stereo_sensitivity"]["pairs"][0]
        self.assertEqual((p["row"],p["train_row"],p["test_row"],p["split"]),(4,None,3,"external"))
        self.assertEqual(p["stereo_class"],"tetrahedral")
        self.assertFalse(p["within_atol"])


class RobustInputTests(unittest.TestCase):
    def test_unreadable_or_padded_smiles_do_not_crash(self):
        p = compare("not-a-smiles", "F[C@H](Cl)Br", atol=None)
        self.assertEqual(p["stereo_class"], "unresolved")
        p = compare("  F[C@H](Cl)Br  ", "F[C@@H](Cl)Br", atol=None)
        self.assertEqual(p["stereo_class"], "tetrahedral")
