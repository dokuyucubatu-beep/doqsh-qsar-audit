import unittest
from test_evidence import EvidenceBase
from doqsh import cliffs

A = "c1ccc2ccccc2c1C(=O)Nc1ccccc1"
B = "c1ccc2ccccc2c1C(=O)Nc1ccccc1C"      # Tanimoto to A is 0.611
C = "c1ccc2ccccc2c1C(=O)Nc1ccccc1C(C)C"  # Tanimoto to A is 0.564
SIM = dict(cliff_similarity=0.6)
META = "smiles,split,y,y_pred,relation,target_id,measurement_type,unit,record_id\n"


def meta_rows(rows):
    """rows: (smiles, split, y, relation, unit, target)"""
    return "".join(f"{s},{sp},{y},2,{rel},{t},IC50,{u},r{i}\n" for i, (s, sp, y, rel, u, t) in enumerate(rows))


class CliffTests(EvidenceBase):
    def run_csv(self, data, header="smiles,split,y,y_pred\n", **kw):
        # The audit needs at least one evaluation record; add a far-away one when the test data has none.
        if ",test," not in data and ",external," not in data:
            cells = ["CCCCCCCCCCCCCCCCCCCC", "test", "1", "2"]+[""]*(len(header.strip().split(","))-4)
            data += ",".join(cells)+"\n"
        return super().run_csv(data, header, **kw)

    def cl(self, data, header="smiles,split,y,y_pred\n", **kw):
        return self.run_csv(data, header, **{**SIM, **kw})["activity_cliffs"]

    def test_known_cliff_pair_within_train(self):
        r = self.cl(f"{A},train,5.0,\n{B},train,7.0,\nCCO,train,1.0,\n")
        self.assertEqual(r["status"], "computed")
        self.assertEqual(r["scopes"]["within_train"]["status"], "assumed_consistent_unverified")
        self.assertEqual(r["n_cliff_pairs"], 1)
        p = r["pairs"][0]
        self.assertEqual((p["scope"], p["row_a"], p["row_b"]), ("within_train", 3, 2))
        self.assertAlmostEqual(p["delta"], 2.0)
        self.assertAlmostEqual(p["similarity"], 0.6111, places=3)
        self.assertEqual(r["n_pairs_examined"], 3)
        self.assertFalse(r["pairs_truncated"])

    def test_below_similarity_threshold(self):
        r = self.cl(f"{A},train,5.0,\n{C},train,8.0,\n")
        self.assertEqual(r["n_cliff_pairs"], 0)
        self.assertEqual(r["n_pairs_examined"], 1)

    def test_below_delta_threshold_and_parameter(self):
        data = f"{A},train,5.0,\n{B},train,5.5,\n"
        self.assertEqual(self.cl(data)["n_cliff_pairs"], 0)
        self.assertEqual(self.cl(data, cliff_delta=0.5)["n_cliff_pairs"], 1)

    def test_delta_threshold_is_not_lost_to_float_rounding(self):
        for lo, hi in ((7.2, 8.2), (7.3, 8.3), (7.0, 8.0)):
            within = self.cl(f"{A},train,{lo},\n{B},train,{hi},\n", cliff_delta=1.0)
            self.assertEqual(within["n_cliff_pairs"], 1, (lo, hi))
            cross = self.cl(meta_rows([(A, "train", lo, "=", "nM", "T1"), (B, "test", hi, "=", "nM", "T1")]),
                            header=META, cliff_delta=1.0)
            self.assertEqual(cross["scopes"]["train_vs_test"]["n_cliff_pairs"], 1, (lo, hi))

    def test_default_threshold_is_not_reached_by_these_pairs(self):
        r = self.run_csv(f"{A},train,5.0,\n{B},train,8.0,\n")["activity_cliffs"]
        self.assertEqual((r["cliff_similarity"], r["cliff_delta"]), (0.85, 1.0))
        self.assertEqual(r["n_cliff_pairs"], 0)

    def test_censored_values_counted_never_compared(self):
        h = "smiles,split,y,y_pred,relation\n"
        r = self.cl(f"{A},train,5.0,,=\n{B},train,9.0,,>\n{C},train,2.0,,<\n", header=h)
        self.assertEqual(r["records"]["train"]["censored_not_compared"], 2)
        self.assertEqual(r["records"]["train"]["comparable_records"], 1)
        self.assertEqual(r["scopes"]["within_train"]["status"], "skipped")
        self.assertEqual(r["n_cliff_pairs"], 0)

    def test_masked_rows_are_never_compared(self):
        h = "smiles,split,y,y_pred,w\n"
        r = self.cl(f"{A},train,5.0,,1\n{B},train,9.0,,0\n{A},test,5.0,2,1\n{B},test,9.0,2,0\n", header=h)
        self.assertEqual(r["n_cliff_pairs"], 0)
        # Masked training rows leave the audit; masked evaluation rows have no point observation.
        self.assertEqual(r["records"]["train"]["comparable_records"], 1)
        self.assertEqual(r["records"]["test"]["comparable_records"], 1)
        self.assertEqual(r["records"]["test"]["without_point_value"], 1)

    def test_exact_structure_matches_are_excluded_and_counted(self):
        r = self.cl(f"{A},train,5.0,\n{A},train,9.0,\n{B},train,5.0,\n")
        self.assertEqual(r["n_exact_structure_pairs_excluded"], 1)
        self.assertEqual(r["n_pairs_examined"], 2)
        self.assertEqual(r["n_cliff_pairs"], 1)   # the 9.0 copy of A against B; A against its own copy is not a pair
        self.assertEqual((r["pairs"][0]["row_a"], r["pairs"][0]["row_b"]), (3, 4))

    def test_identical_fingerprint_with_different_smiles_is_flagged(self):
        r = self.cl("CCCCCCCCCO,train,1.0,\nCCCCCCCCCCO,train,4.0,\n", cliff_similarity=0.85)
        self.assertEqual(r["n_cliff_pairs"], 1)
        self.assertTrue(r["pairs"][0]["identical_fingerprint_different_smiles"])
        self.assertEqual(r["n_pairs_identical_fingerprint_different_smiles"], 1)

    def test_cross_set_skipped_without_metadata(self):
        r = self.cl(f"{A},train,5.0,\n{B},test,8.0,\n")
        for s in ("train_vs_test", "train_vs_external"):
            self.assertEqual(r["scopes"][s]["status"], "skipped")
        self.assertIn("target", r["scopes"]["train_vs_test"]["reason"])
        self.assertEqual(r["n_cliff_pairs"], 0)

    def test_cross_set_compared_with_matching_metadata_and_predictions(self):
        d = meta_rows([(A, "train", 5.0, "=", "nM", "T1"), (B, "test", 8.0, "=", "nM", "T1")])
        r = self.cl(d, header=META)
        s = r["scopes"]["train_vs_test"]
        self.assertEqual((s["status"], s["metadata_verified"], s["n_cliff_pairs"]), ("computed", True, 1))
        p = r["pairs"][0]
        self.assertEqual(p["scope"], "train_vs_test")
        self.assertEqual((p["record_id_a"], p["record_id_b"]), ("r1", "r0"))
        self.assertEqual(p["predicted_delta"], 0.0)   # constant model
        self.assertFalse(p["ordering_correct"])
        self.assertEqual(r["model_check"]["ordering_all_pairs_with_predictions"]["n"], 1)
        self.assertIn("Too few", r["model_check"]["ordering_all_pairs_with_predictions"]["statement"])

    def test_mismatching_unit_or_target_is_never_compared(self):
        for rows in ([(A, "train", 5.0, "=", "nM", "T1"), (B, "test", 8.0, "=", "uM", "T1")],
                     [(A, "train", 5.0, "=", "nM", "T1"), (B, "test", 8.0, "=", "nM", "T2")]):
            r = self.cl(meta_rows(rows), header=META)
            self.assertEqual(r["n_cliff_pairs"], 0)
            self.assertEqual(r["scopes"]["train_vs_test"]["n_pairs_examined"], 0)

    def test_blank_metadata_excludes_the_record(self):
        d = meta_rows([(A, "train", 5.0, "=", "", "T1"), (B, "train", 8.0, "=", "nM", "T1")])
        r = self.cl(d, header=META)
        self.assertEqual(r["records"]["train"]["missing_metadata_not_compared"], 1)
        self.assertEqual(r["n_cliff_pairs"], 0)

    def test_declared_unit_alone_does_not_allow_cross_set(self):
        recs = [dict(smiles=A, split="train", y="5"), dict(smiles=B, split="test", y="8")]
        r = cliffs.analyze(recs, [(2, "train", A), (3, "test", B)], lambda x, i: float(x["y"]), [], None, 0.6, 1.0,
                           declared_unit="pIC50")
        self.assertEqual(r["metadata"]["unit_source"], "declared_for_whole_y_column")
        self.assertEqual(r["scopes"]["train_vs_test"]["status"], "skipped")

    def test_empty_external_set(self):
        r = self.cl(f"{A},train,5.0,\n{B},train,7.0,\n")
        self.assertEqual(r["records"]["external"]["comparable_records"], 0)
        self.assertEqual(r["scopes"]["within_external"]["status"], "skipped")
        self.assertEqual(r["scopes"]["train_vs_external"]["status"], "skipped")

    def test_model_check_with_enough_pairs(self):
        rows = []
        for i in range(6):   # six independent cliff pairs inside the test set (distinct structures per pair)
            a, b = f"{'C'*(i+1)}c1ccc2ccccc2c1C(=O)Nc1ccccc1", f"{'C'*(i+1)}c1ccc2ccccc2c1C(=O)Nc1ccccc1C"
            rows += [f"{a},test,5.0,5.0\n", f"{b},test,8.0,8.0\n"]
        r = self.cl("CCO,train,1.0,\nCCC,train,1.0,\n"+"".join(rows), cliff_similarity=0.5)
        self.assertGreaterEqual(r["n_cliff_pairs"], 6)
        o = r["model_check"]["ordering_all_pairs_with_predictions"]
        self.assertEqual((o["n"], o["share_correct"]), (r["n_cliff_pairs"], 0.0))   # constant model: predicted delta 0, ties are not correct
        self.assertEqual(r["model_check"]["error_on_evaluation_records"]["comparable"], False)
        self.assertIn("Too few", r["model_check"]["error_on_evaluation_records"]["statement"])

    def test_truncation_flag(self):
        orig = cliffs.MAX_PAIRS_LISTED
        cliffs.MAX_PAIRS_LISTED = 1
        self.addCleanup(setattr, cliffs, "MAX_PAIRS_LISTED", orig)
        r = self.cl(f"{A},train,5.0,\n{B},train,7.0,\n{C},train,9.0,\n", cliff_similarity=0.5)
        self.assertGreater(r["n_cliff_pairs"], 1)
        self.assertTrue(r["pairs_truncated"])
        self.assertEqual(len(r["pairs"]), 1)
        self.assertEqual(r["pairs"][0]["delta"], max(p["delta"] for p in r["pairs"]))

    def test_size_cap_skips_instead_of_running(self):
        recs = [dict(smiles=A, split="train", y="5"), dict(smiles=B, split="train", y="8")]
        r = cliffs.analyze(recs, [(2, "train", A), (3, "train", B)], lambda x, i: float(x["y"]), [], None, 0.6, 1.0,
                           max_records=1)
        self.assertEqual(r["scopes"]["within_train"]["status"], "skipped")
        self.assertIn("more than 1 comparable", r["scopes"]["within_train"]["reason"])
        self.assertEqual(r["status"], "skipped")

    def test_parameter_validation(self):
        data = f"{A},train,5.0,\n{B},train,7.0,\n"
        for kw in (dict(cliff_similarity=0), dict(cliff_similarity=1.5), dict(cliff_similarity=float("nan")),
                   dict(cliff_similarity="0.8"), dict(cliff_delta=0), dict(cliff_delta=-1),
                   dict(cliff_delta=float("inf")), dict(cliff_delta=True)):
            with self.assertRaises(ValueError, msg=str(kw)):
                self.run_csv(data, **{"cliff_similarity": 0.85, **kw})

    def test_other_keys_are_untouched(self):
        a = self.run_csv(f"{A},train,5.0,\n{B},train,7.0,\n")
        a.pop("activity_cliffs")
        self.assertIn("replicate_measurements", a)


if __name__ == "__main__":
    unittest.main()
