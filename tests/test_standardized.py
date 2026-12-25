import unittest
from unittest import mock
from test_evidence import EvidenceBase
from doqsh import standardized

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
ASPIRIN_NA = "CC(=O)Oc1ccccc1C(=O)[O-].[Na+]"
PYRIDONE = "O=c1cccc[nH]1"
HYDROXYPYRIDINE = "Oc1ccccn1"
H = "record_id,smiles,split,y,y_pred\n"


class StandardizedMatchTests(EvidenceBase):
    def test_salt_and_tautomer_cross_set(self):
        data = (f"a,{ASPIRIN},train,5.0,\nb,{PYRIDONE},train,2.0,\nc,CCCC,train,1.0,\n"
                f"d,{ASPIRIN_NA},test,5.4,2\ne,{HYDROXYPYRIDINE},external,2.9,2\n")
        r = self.run_csv(data, header=H)
        sm = r["standardized_matches"]
        self.assertEqual(sm["n_groups"], 2)
        self.assertEqual(sm["n_groups_cross_set"], 2)
        g = {tuple(x["record_ids"]): x for x in sm["groups"]}
        salt = g[("a", "d")]
        self.assertTrue(salt["match_after_standardization_only"])
        self.assertEqual(salt["splits"], ["test", "train"])
        self.assertAlmostEqual(salt["spread"], .4)
        self.assertFalse(salt["exceeds_tolerance"])
        self.assertEqual([m["changed_by_standardization"] for m in salt["members"]], [False, True])
        taut = g[("b", "e")]
        self.assertAlmostEqual(taut["spread"], .9)
        self.assertTrue(taut["exceeds_tolerance"])
        self.assertEqual(sm["n_exceeding_tolerance"], 1)
        # Records stay separate: no existing overlap is created, nothing removed.
        self.assertEqual(r["counts"]["train"], 3)
        self.assertEqual(r["replicate_measurements"]["cross_set"], [])

    def test_within_set_group(self):
        data = f"{ASPIRIN},train,5.0,\n{ASPIRIN_NA},train,6.0,\nCCCC,train,1,\nCC,test,1,2\n"
        sm = self.run_csv(data)["standardized_matches"]
        self.assertEqual((sm["n_groups_within_set"], sm["n_groups_cross_set"]), (1, 0))
        self.assertEqual(sm["groups"][0]["rows"], [2, 3])
        self.assertIsNone(sm["groups"][0]["record_ids"])
        self.assertEqual(sm["groups_by_split"], {"train": 1})

    def test_exact_duplicates_are_not_flagged(self):
        data = f"{ASPIRIN},train,5.0,\n{ASPIRIN},train,5.1,\n{ASPIRIN},test,5,2\n"
        self.assertEqual(self.run_csv(data)["standardized_matches"]["n_groups"], 0)

    def test_mixed_group_includes_exact_duplicates(self):
        data = f"{ASPIRIN},train,5.0,\n{ASPIRIN},train,5.1,\n{ASPIRIN_NA},test,5,2\n"
        sm = self.run_csv(data)["standardized_matches"]
        self.assertEqual(sm["n_groups"], 1)
        self.assertEqual(sm["groups"][0]["rows"], [2, 3, 4])

    def test_empty_external_and_no_matches(self):
        sm = self.run_csv("CCO,train,1,\nCCC,train,1,\nCCCC,test,1,2\n")["standardized_matches"]
        self.assertEqual(sm["n_groups"], 0)
        self.assertEqual(sm["n_records"], 3)
        self.assertEqual(sm["settings"]["max_tautomers"], standardized.MAX_TAUTOMERS)

    def test_inequality_has_no_value(self):
        data = f"{ASPIRIN},train,5.0,,=\n{ASPIRIN_NA},test,5.0,2,>\n"
        sm = self.run_csv(data, header="smiles,split,y,y_pred,relation\n")["standardized_matches"]
        g = sm["groups"][0]
        self.assertEqual(g["values"], [5.0, None])
        self.assertIsNone(g["spread"])
        self.assertEqual(sm["n_groups_compared"], 0)

    def test_unreadable_and_failed_records_are_skipped_and_counted(self):
        real = standardized.standardize_key

        def flaky(smiles, *a):
            if smiles == "CCCC":
                raise RuntimeError("boom")
            return real(smiles, *a)
        data = f"bad_smiles,train,1,\nCCCC,train,1,\n{ASPIRIN},train,1,\n{ASPIRIN_NA},test,1,2\n"
        with mock.patch.object(standardized, "standardize_key", flaky):
            sm = self.run_csv(data)["standardized_matches"]
        self.assertEqual(sm["n_unreadable_structures"], 1)
        self.assertEqual(sm["n_standardization_failed"], 1)
        self.assertEqual(sm["standardization_failed"][0]["row"], 3)
        self.assertEqual(sm["n_groups"], 1)

    def test_tautomer_cap_is_reported(self):
        with mock.patch.object(standardized, "MAX_TAUTOMERS", 1):
            sm = self.run_csv(f"{PYRIDONE},train,1,\n{HYDROXYPYRIDINE},test,1,2\n")["standardized_matches"]
        self.assertGreaterEqual(sm["n_tautomer_cap_reached"], 1)


class UnitTests(unittest.TestCase):
    def test_standardize_key_pairs(self):
        args = (standardized.rdMolStandardize.LargestFragmentChooser(), standardized.rdMolStandardize.Uncharger(),
                standardized._enumerator())
        self.assertEqual(standardized.standardize_key(ASPIRIN_NA, *args)[0], standardized.standardize_key(ASPIRIN, *args)[0])
        self.assertEqual(standardized.standardize_key(PYRIDONE, *args)[0], standardized.standardize_key(HYDROXYPYRIDINE, *args)[0])
        with self.assertRaises(ValueError):
            standardized.standardize_key("nonsense", *args)




# L- and D-alanine, and the E and Z isomers of pent-3-en-2-one. These differ
# only in configuration, so standardization must not collapse them.
L_ALA, D_ALA = "C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O"
E_ENONE, Z_ENONE = "C/C=C/C(=O)C", "C/C=C\\C(=O)C"


class StereoIsNotCollapsedTests(EvidenceBase):
    """RDKit's tautomer enumerator strips stereo by default (chem-1).

    With the default settings, PickCanonical returned the same key for two
    enantiomers, so they were flagged as one compound measured twice and their
    activity difference was reported as `spread`.
    """

    def test_enantiomers_keep_separate_keys(self):
        data = (f"a,{L_ALA},train,5.0,\nb,CCCC,train,1.0,\n"
                f"c,{D_ALA},test,9.0,2\nd,CCCCC,test,1.0,2\n")
        r = self.run_csv(data, header=H)["standardized_matches"]
        self.assertEqual(r["n_groups"], 0,
                         "L- and D-alanine were grouped as the same compound")

    def test_double_bond_isomers_keep_separate_keys(self):
        data = (f"a,{E_ENONE},train,5.0,\nb,CCCC,train,1.0,\n"
                f"c,{Z_ENONE},test,9.0,2\nd,CCCCC,test,1.0,2\n")
        r = self.run_csv(data, header=H)["standardized_matches"]
        self.assertEqual(r["n_groups"], 0,
                         "the E and Z isomers were grouped as the same compound")

    def test_tautomers_are_still_grouped(self):
        """Keeping stereo must not switch tautomer canonicalization off."""
        data = (f"a,{PYRIDONE},train,2.0,\nb,CCCC,train,1.0,\n"
                f"c,{HYDROXYPYRIDINE},test,2.9,2\nd,CCCCC,test,1.0,2\n")
        r = self.run_csv(data, header=H)["standardized_matches"]
        self.assertEqual(r["n_groups"], 1)


if __name__ == "__main__":
    unittest.main()
