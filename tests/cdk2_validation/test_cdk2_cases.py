import csv
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from doqsh import audit


ROOT = Path(__file__).resolve().parent
CASES = ROOT / "cases"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


class CDK2Validation(unittest.TestCase):
    def test_archived_report_inputs(self):
        source = ROOT / "source" / "cdk2_ic50.csv"
        self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(),
                         "1c3ed81e93bda325eab7a2e1ba94985eed09267298234f205ebec3c9744d0b62")
        for case in sorted(CASES.glob("[ABC]_*")):
            with self.subTest(case=case.name):
                report = read(case / "rapor/audit.json")
                for f in report["inputs"].values():
                    self.assertEqual(hashlib.sha256((case / f["name"]).read_bytes()).hexdigest(), f["sha256"])
                self.assertEqual(hashlib.sha256((case / "fit_manifest.json").read_bytes()).hexdigest(),
                                 report["fit_trace"]["sha256"])

    def test_current_audit_matches_independent_leakage_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            for case, count in [("A_temiz_iskelet_ridge", 0), ("B_temiz_rastgele_svr", 0), ("C_sizinti_svr", 25)]:
                with self.subTest(case=case):
                    d = CASES / case
                    recipe = dict(estimator="SVR", params=dict(C=5., gamma=.1, epsilon=.1),
                                  scaler=dict(with_mean=True, with_std=True)) if count else None
                    page = audit(d/"data.csv", d/"model.json", metadata=d/"card.json",
                                 fit_manifest=d/"fit_manifest.json", scientific=bool(count),
                                 training_recipe=recipe, output=Path(tmp)/case,
                                 # Matches the frozen independent validation (19 permutations).
                                 permutations=19)
                    result = read(page.with_name("audit.json"))
                    independent = read(d/"bagimsiz_dogrulama.json")
                    # The independent script uses zero-based data indices. CSV header is row 1.
                    rows = sorted(r["row"]-2 for r in result["records"]
                                  if r["split"] == "test" and r["matching_train_rows"])
                    self.assertEqual(rows, independent["overlap_inchikey"])
                    self.assertEqual(len(rows), count)
                    self.assertEqual(result["mismatched_rows"], [])
                    trace = result["fit_trace"]
                    self.assertEqual(trace["status"], "leakage" if count else "no_overlap_in_log")
                    scaler = next(e for e in trace["events"] if e["stage"] == "StandardScaler")
                    self.assertEqual(len(scaler["heldout"]), 403 if count else 0)
                    if case.startswith("B"):
                        expected = [i+2 for i in independent["overlap_connectivity"]]
                        self.assertEqual(len(expected), 28)
                        self.assertEqual([r["row"] for r in result["stereo_overlap"]], expected)
                        sensitivity = result["stereo_sensitivity"]
                        self.assertEqual(sensitivity["n_pairs"],31)
                        self.assertEqual(sensitivity["predicted_pairs"],31)
                        self.assertEqual(sensitivity["equal_within_atol"],31)
                        self.assertGreater(sensitivity["classes"]["incomplete"],0)
                        with page.with_name("stereo_pairs.csv").open(encoding="utf-8",newline="") as f:
                            self.assertEqual(len(list(csv.DictReader(f))),31)
                        with page.with_name("records.csv").open(encoding="utf-8-sig", newline="") as f:
                            self.assertEqual([int(r["row"]) for r in csv.DictReader(f)
                                              if r["stereo_only_train_rows"]], expected)
                    if count:
                        note = trace["skipped_checks_note"]
                        refit = result["recipe_refit"]
                        self.assertEqual(refit["scope"],"recipe_only")
                        self.assertEqual(refit["status"],"computed")
                        self.assertEqual(refit["n_train_used"],1609)
                        self.assertEqual(len(refit["excluded_train_rows"]),25)
                        self.assertTrue(set(refit["loo"]["rows"]).isdisjoint(refit["excluded_train_rows"]))
                        self.assertEqual(refit["robustness"]["permutations"],19)
                        self.assertEqual(refit["loo"]["n"],1609)
                        self.assertTrue(page.with_name("recipe_loo_predictions.csv").is_file())
                        self.assertFalse(page.with_name("loo_predictions.csv").exists())
                        self.assertIsNone(result["classical_validation"]["loo"].get("q2"))
                        self.assertTrue(all(m["gt"]["q2_loo"] is None for m in
                            result["classical_validation"]["panels"].values() if m["n"]))
                        for term in ("LOO", "Y-scrambling", "scaffold", "StandardScaler", "403"):
                            self.assertIn(term, note)
                        self.assertIn(note, page.read_text(encoding="utf-8"))
                    else:
                        self.assertNotIn("skipped_checks_note", trace)
                        self.assertNotIn("recipe_refit",result)
