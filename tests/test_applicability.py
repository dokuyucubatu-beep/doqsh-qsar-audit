import unittest
import numpy as np
from test_evidence import EvidenceBase
from doqsh import applicability

TRAIN = ["CCO", "CCCO", "CCCCO", "CCCCCO", "CCCCCCO", "CCCCCCCO", "CCCCCCCCO", "CC(C)O", "CC(C)CO", "CCC(C)O"]


def csv(train, test="", external=""):
    rows = [f"{s},train,1.0," for s in train]
    rows += [f"{s},test,{y},2" for s, y in test]
    rows += [f"{s},external,{y},2" for s, y in external]
    return "\n".join(rows)+"\n"


class KnnDomainTests(EvidenceBase):
    def test_additive_keys_and_flags(self):
        test = [("CCCCCCCCCO", 1.0), ("c1ccc2ccccc2c1C(=O)Nc1ccccc1", 5.0)]
        r = self.run_csv(csv(TRAIN, test))["applicability_domain_knn"]
        self.assertEqual(r["status"], "computed")
        self.assertEqual(r["k_used"], 5)
        self.assertEqual(r["percentile"], 95.0)
        recs = {x["row"]: x for x in r["records"]}
        self.assertTrue(recs[12]["inside"])
        self.assertFalse(recs[13]["inside"])
        self.assertAlmostEqual(recs[13]["abs_residual"], 3.0)
        s = r["splits"]["test"]
        self.assertEqual((s["n_inside"], s["n_outside"]), (1, 1))
        self.assertAlmostEqual(s["share_inside"], .5)
        self.assertFalse(s["error"]["comparable"])
        self.assertIn("Too few", s["error"]["statement"])
        self.assertNotIn("external", r["splits"])

    def test_threshold_is_training_loo_percentile(self):
        r = self.run_csv(csv(TRAIN, [("CCO", 1)]), ad_percentile=100)["applicability_domain_knn"]
        self.assertEqual(r["threshold"], r["training_loo_distance"]["max"])
        r50 = self.run_csv(csv(TRAIN, [("CCO", 1)]), ad_percentile=50)["applicability_domain_knn"]
        self.assertAlmostEqual(r50["threshold"], r50["training_loo_distance"]["median"])

    def test_error_groups_comparable_with_enough_records(self):
        inside = [("CCCCCCCCCO", 1.0)]*5
        outside = [("c1ccc2ccccc2c1C(=O)Nc1ccccc1", 6.0)]*5
        r = self.run_csv(csv(TRAIN, inside+outside))["applicability_domain_knn"]["splits"]["test"]["error"]
        self.assertTrue(r["comparable"])
        self.assertAlmostEqual(r["inside"]["rmse"], 1.0)
        self.assertAlmostEqual(r["outside"]["rmse"], 4.0)
        self.assertIn("higher", r["statement"])

    def test_tiny_training_set_reduces_k(self):
        r = self.run_csv("CCO,train,1,\nCCCO,train,1,\nCCCCO,train,1,\nCCCCCO,test,1,2\n")["applicability_domain_knn"]
        self.assertEqual(r["k_used"], 2)
        self.assertEqual(r["k_requested"], 5)
        self.assertTrue(r["small_training_set"])

    def test_single_training_molecule_is_skipped(self):
        r = self.run_csv("CCO,train,1,\nCCCO,test,1,2\n")["applicability_domain_knn"]
        self.assertEqual(r["status"], "skipped")
        self.assertIn("two", r["reason"])

    def test_empty_external_and_both_sets(self):
        r = self.run_csv(csv(TRAIN, [("CCO", 1)]))["applicability_domain_knn"]
        self.assertEqual(list(r["splits"]), ["test"])
        r = self.run_csv(csv(TRAIN, [("CCO", 1)], [("CCCCCCCCCO", 1)]))["applicability_domain_knn"]
        self.assertEqual(sorted(r["splits"]), ["external", "test"])

    def test_unreadable_structure_counted_and_record_id(self):
        data = "".join(f"a{i},{s},train,1,\n" for i, s in enumerate(TRAIN))+"t1,not_a_smiles,test,1,2\nt2,CCO,test,1,2\n"
        r = self.run_csv(data, header="record_id,smiles,split,y,y_pred\n")["applicability_domain_knn"]
        self.assertEqual(r["splits"]["test"]["n_unreadable"], 1)
        self.assertEqual(r["records"][0]["record_id"], "t2")

    def test_existing_domain_unchanged_and_parameters_validated(self):
        out = self.run_csv(csv(TRAIN, [("CCO", 1)]))
        self.assertIn("domain", str(out["findings"]))
        for kw in (dict(ad_k=0), dict(ad_k=2.5), dict(ad_percentile=0), dict(ad_percentile=101)):
            with self.assertRaises(ValueError):
                self.run_csv(csv(TRAIN, [("CCO", 1)]), **kw)

    def test_k_larger_than_training(self):
        r = self.run_csv(csv(TRAIN[:4], [("CCO", 1)]), ad_k=50)["applicability_domain_knn"]
        self.assertEqual(r["k_used"], 3)


class UnitTests(unittest.TestCase):
    def test_knn_distance(self):
        self.assertAlmostEqual(applicability._knn_distance(np.array([.9, .1, .5, .7]), 2), 1-.8)




class ThresholdOverDistinctStructuresTests(EvidenceBase):
    """Replicate measurements must not collapse the threshold (ad-2).

    The leave-one-out distance used to remove only the row's own index, so with
    any structure present twice every distance was 0, the percentile threshold
    was 0, and every test structure that was not an exact training duplicate was
    reported outside the domain.
    """

    TEST = [("CCCCCCCCCO", 1.0)]

    def test_duplicating_every_training_row_leaves_the_threshold_alone(self):
        once = self.run_csv(csv(TRAIN, self.TEST))["applicability_domain_knn"]
        twice = self.run_csv(csv(TRAIN+TRAIN, self.TEST))["applicability_domain_knn"]

        self.assertGreater(once["threshold"], 0.0)
        self.assertAlmostEqual(twice["threshold"], once["threshold"])
        self.assertGreater(twice["training_loo_distance"]["min"], 0.0)

        self.assertEqual(once["n_distinct_training_structures"], len(TRAIN))
        self.assertEqual(twice["n_distinct_training_structures"], len(TRAIN))
        self.assertEqual(twice["n_training_used"], 2*len(TRAIN))

        # The same record keeps the same verdict either way.
        self.assertTrue(once["records"][0]["inside"])
        self.assertTrue(twice["records"][0]["inside"])


class MaskedRecordsGetNoVerdictTests(EvidenceBase):
    """w = 0 evaluation records get no inside or outside verdict (ad-1).

    The descriptor domain already dropped them, so a kNN verdict for the same
    record made the two sections of one report contradict each other.
    """

    def test_masked_evaluation_record_is_reported_as_excluded(self):
        rows = [f"{s},train,1.0,,1" for s in TRAIN]
        rows.append("CCCCCCCCCO,test,1.0,2,1")
        rows.append("c1ccc2ccccc2c1C(=O)Nc1ccccc1,test,5.0,2,0")
        r = self.run_csv("\n".join(rows)+"\n", header="smiles,split,y,y_pred,w\n")
        knn = r["applicability_domain_knn"]

        self.assertEqual(knn["splits"]["test"]["n_records"], 2)
        self.assertEqual(knn["splits"]["test"]["n_masked_excluded"], 1)
        self.assertEqual(knn["splits"]["test"]["n_evaluated"], 1)
        self.assertEqual([x["row"] for x in knn["records"]], [12])


if __name__ == "__main__":
    unittest.main()
