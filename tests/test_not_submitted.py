"""A reference record with no submitted row was invisible to the measurement audit.

targets.compare walks the submitted rows and looks each one up in the reference, so
records that were declared and then left out of the file were never examined: nothing
in the report said they were missing. Rows removed from a submission are exactly the
case the injection benchmark records as undetected, so the omission is now counted.
"""
import csv
import tempfile
import unittest
from pathlib import Path

from doqsh import targets

UNIT = "kcal/mol"
TOL = 1e-6


def row(ident, smiles, y, split="test"):
    return {"compound_id": ident, "smiles": smiles, "y": repr(float(y)), "split": split}


class NotSubmittedTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.rows = [row("a", "C", 0.1, "train"), row("b", "CCO", 0.2),
                     row("c", "CCCC", 0.3), row("d", "C1CC1", 0.4)]

    def reference(self, idents):
        path = self.dir / "reference.csv"
        by_id = {r["compound_id"]: r for r in self.rows}
        with path.open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound_id", "smiles", "y", "unit"])
            for ident in idents:
                src = by_id[ident]
                w.writerow([ident, src["smiles"], src["y"], UNIT])
        return path

    def test_a_reference_matching_the_submission_counts_nothing_as_missing(self):
        out = targets.compare(self.rows, self.reference("abcd"), UNIT, TOL)
        self.assertEqual(out["not_submitted"]["n"], 0)
        self.assertEqual(out["not_submitted"]["compound_ids"], [])

    def test_a_row_dropped_from_the_submission_is_named(self):
        kept = [r for r in self.rows if r["compound_id"] != "c"]
        out = targets.compare(kept, self.reference("abcd"), UNIT, TOL)
        self.assertEqual(out["not_submitted"]["n"], 1)
        self.assertEqual(out["not_submitted"]["compound_ids"], ["c"])
        # Reference rows are numbered from 2, as the CSV header is row 1.
        self.assertEqual(out["not_submitted"]["reference_rows"], [4])
        # The dropped record raises no per-record finding, which is why it was missed.
        self.assertNotIn("c", [r["compound_id"] for r in out["records"]])

    def test_every_dropped_row_is_named_not_only_the_first(self):
        kept = [r for r in self.rows if r["compound_id"] in ("a", "b")]
        out = targets.compare(kept, self.reference("abcd"), UNIT, TOL)
        self.assertEqual(out["not_submitted"]["n"], 2)
        self.assertEqual(out["not_submitted"]["compound_ids"], ["c", "d"])

    def test_a_reference_wider_than_the_dataset_is_reported_the_same_way(self):
        # A reference may legitimately cover more records than one dataset. The count
        # is informational, so it rises here too and the note says so.
        path = self.dir / "wide.csv"
        with path.open("w", encoding="utf8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound_id", "smiles", "y", "unit"])
            for r in self.rows:
                w.writerow([r["compound_id"], r["smiles"], r["y"], UNIT])
            w.writerow(["e", "CCCCC", "0.5", UNIT])
        out = targets.compare(self.rows, path, UNIT, TOL)
        self.assertEqual(out["not_submitted"]["compound_ids"], ["e"])
        self.assertIn("expected", out["not_submitted"]["note"])

    def test_surrounding_space_in_a_submitted_id_still_counts_as_submitted(self):
        spaced = [dict(r, compound_id=" " + r["compound_id"] + " ") for r in self.rows]
        out = targets.compare(spaced, self.reference("abcd"), UNIT, TOL)
        self.assertEqual(out["not_submitted"]["n"], 0)


if __name__ == "__main__":
    unittest.main()
