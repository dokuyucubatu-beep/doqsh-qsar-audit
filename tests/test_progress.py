import contextlib
import io
import sys
import unittest
from unittest.mock import patch

import doqsh
from test_cli_robustness import GOOD, CliBase


class BrokenStream(io.StringIO):
    def write(self, text):
        raise OSError("closed")


class ProgressTests(CliBase):
    def run_cli(self, out, *extra, stderr=None):
        stdout, stderr = io.StringIO(), stderr if stderr is not None else io.StringIO()
        argv = ["doqsh", "audit", str(self.csv(GOOD)), "--model", str(self.model), "--output", str(self.p/out), *extra]
        with patch.object(sys, "argv", argv), contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            doqsh.cli()
        return stdout.getvalue(), stderr.getvalue()

    def files(self, out):
        return {f.name: f.read_bytes() for f in (self.p/out).iterdir()}

    def test_small_training_set_prints_nothing(self):
        self.assertEqual(self.run_cli("o")[1], "")

    def test_large_training_set_reports_stages_on_stderr_only(self):
        with patch.object(doqsh, "PROGRESS_MIN_TRAIN", 2):
            stdout, stderr = self.run_cli("o")
        self.assertEqual(stdout, f"{(self.p/'o'/'report.html').resolve()}\n")
        lines = stderr.splitlines()
        self.assertTrue(all(line.startswith("doqsh: ") for line in lines), stderr)
        self.assertIn("2 training records", lines[0])
        for stage in ("recomputing predictions", "Y-scrambling", "leave-one-out validation",
                      "applicability domain", "writing the report"):
            self.assertIn(stage, stderr)
        # No recipe was given, so the notice must not announce retraining.
        self.assertNotIn("retrained", stderr)

    def test_retraining_is_announced_only_with_a_usable_recipe(self):
        recipe = self.p/"recipe.json"
        recipe.write_text('{"estimator": "LinearRegression", "params": {}, "scaler": null}')
        with patch.object(doqsh, "PROGRESS_MIN_TRAIN", 2):
            stderr = self.run_cli("o", "--training-recipe", str(recipe), "--permutations", "7")[1]
            replay_only = self.run_cli("r", "--training-recipe", str(recipe), "--replay-only")[1]
        self.assertIn("retrained", stderr.splitlines()[0])
        self.assertIn("(7 permutations", stderr.splitlines()[0])
        for text in ("retrained", "Y-scrambling", "leave-one-out"):
            self.assertNotIn(text, replay_only)

    def test_report_files_are_identical_with_and_without_progress(self):
        self.run_cli("quiet")
        with patch.object(doqsh, "PROGRESS_MIN_TRAIN", 2):
            self.run_cli("loud")
        self.assertEqual(self.files("quiet"), self.files("loud"))

    def test_broken_stderr_does_not_fail_the_audit(self):
        with patch.object(doqsh, "PROGRESS_MIN_TRAIN", 2):
            self.run_cli("o", stderr=BrokenStream())
        self.assertTrue((self.p/"o"/"report.html").exists())

    def test_library_call_is_silent_by_default(self):
        err = io.StringIO()
        with patch.object(doqsh, "PROGRESS_MIN_TRAIN", 2), contextlib.redirect_stderr(err):
            doqsh.audit(self.csv(GOOD), self.model, output=self.p/"o")
        self.assertEqual(err.getvalue(), "")


if __name__ == "__main__":
    unittest.main()
