import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from sklearn.ensemble import RandomForestRegressor

# split_gap.py is a research script; it stays in pilot/ next to its results.
# It needs pandas, which is not a package dependency, and the source checkout.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "pilot"))
try:
    import pandas as pd
    import split_gap as pilot
except ImportError as exc:
    pd = pilot = None
    MISSING = f"pilot script unavailable: {exc}"


@unittest.skipIf(pilot is None, MISSING if pilot is None else "")
class PilotTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "input.csv"
        self.out = Path(temp.name) / "nested" / "summary.csv"

    def run_data(self, rows, group="source"):
        pd.DataFrame(rows, columns=["smiles", "y", "source"]).to_csv(self.path, index=False)
        # Use the same estimator with fewer trees to keep regression tests fast.
        with patch.object(pilot, "RandomForestRegressor",
                          side_effect=lambda **kw: RandomForestRegressor(n_estimators=3, random_state=0)):
            pilot.main(self.path, "smiles", "y", group, "demo", self.out)
        return pd.read_csv(self.out).set_index("scheme")

    def test_equivalent_smiles_overlap_and_small_scaffold_set(self):
        result = self.run_data([("CCO" if i % 2 else "OCC", i, str(i)) for i in range(5)])
        self.assertEqual(result.loc["random", "seen_test_fraction"], 1)
        self.assertEqual(result.loc["random", "max_shared_molecules"], 1)
        self.assertEqual(result.loc["scaffold", "status"], "skipped")
        self.assertEqual(result.loc["group", "status"], "ok")

    def test_missing_sources_do_not_create_a_fifth_group(self):
        result = self.run_data([("CC", i, g) for i, g in enumerate(["01", "1", "NA", "B", " ", ""])])
        row = result.loc["group"]
        self.assertEqual((row.n, row.n_groups, row.n_missing_group), (4, 4, 2))
        self.assertEqual(row.status, "skipped")
        self.assertEqual(result.loc["random", "n"], 6)

    def test_group_excludes_only_unknown_sources_and_scaffold_succeeds(self):
        rings = ["C1CC1", "C1CCC1", "C1CCCC1", "C1CCCCC1", "c1ccccc1", "CC"]
        result = self.run_data([(s, i, str(i) if i < 5 else "") for i, s in enumerate(rings)])
        self.assertEqual(list(result.status), ["ok"] * 3)
        self.assertEqual(result.loc["group", "n"], 5)
        self.assertEqual(result.loc["scaffold", "max_shared_molecules"], 0)

    def test_invalid_inputs_are_counted(self):
        result = self.run_data([("CC", "inf", ""), ("CC", "abc", ""), ("", 1, ""), ("bad!", 1, "")], "-")
        self.assertTrue((result.status == "skipped").all())
        self.assertEqual(tuple(result.iloc[0][["n", "n_invalid_target", "n_invalid_smiles"]]), (0, 2, 2))
        self.assertIn("no source", result.loc["group", "reason"])

    def test_constant_target_has_no_r2_or_rho(self):
        result = self.run_data([("CC", 3, "")] * 5, "-")
        self.assertTrue(np.isnan(result.loc["random", "r2"]))
        self.assertTrue(np.isnan(result.loc["random", "rho"]))
        self.assertEqual(result.loc["random", "rmse"], 0)

    def test_missing_column(self):
        self.path.write_text("smiles,y\nC,1\n",encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Missing columns: source"):
            pilot.main(self.path, "smiles", "y", "source", "demo", self.out)


if __name__ == "__main__":
    unittest.main()
