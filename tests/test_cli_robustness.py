import contextlib
import io
import subprocess
import sys
import unittest
from unittest.mock import patch

import doqsh
from test_evidence import EvidenceBase

GOOD = "CCO,train,1.0,\nCCC,train,2.0,\nCCCC,test,3.0,2\n"
HEADER = "smiles,split,y,y_pred\n"


class CliBase(EvidenceBase):
    def cli(self, *args):
        err = io.StringIO()
        with patch.object(sys, "argv", ["doqsh", *map(str, args)]), contextlib.redirect_stderr(err), \
                contextlib.redirect_stdout(io.StringIO()):
            try:
                doqsh.cli()
                code = 0
            except SystemExit as e:
                code = e.code
        return code, err.getvalue()

    def csv(self, text, header=HEADER, name="in.csv", encoding="utf-8"):
        f = self.p/name
        f.write_bytes((header+text).encode(encoding))
        return f


class CliErrorTests(CliBase):
    def assert_clean(self, args, fragment):
        code, err = self.cli(*args)
        self.assertEqual(code, 1, err)
        self.assertTrue(err.startswith("doqsh: error: "), err)
        self.assertNotIn("Traceback", err)
        self.assertIn(fragment, err)

    def test_missing_data_file(self):
        self.assert_clean(["audit", self.p/"nope.csv", "--model", self.model, "--output", self.p/"o"], "nope.csv")

    def test_missing_model_file(self):
        self.assert_clean(["audit", self.csv(GOOD), "--model", self.p/"nomodel.json", "--output", self.p/"o"], "nomodel.json")

    def test_model_not_json(self):
        bad = self.p/"bad.json"; bad.write_text("{not json")
        self.assert_clean(["audit", self.csv(GOOD), "--model", bad, "--output", self.p/"o"], "bad.json")

    def test_model_not_an_object(self):
        bad = self.p/"list.json"; bad.write_text("[1, 2]")
        self.assert_clean(["audit", self.csv(GOOD), "--model", bad, "--output", self.p/"o"], "JSON object")

    def test_existing_output_directory(self):
        (self.p/"o").mkdir()
        self.assert_clean(["audit", self.csv(GOOD), "--model", self.model, "--output", self.p/"o"], "already exists")

    def test_value_error_is_clean(self):
        self.assert_clean(["audit", self.csv(GOOD), "--model", self.model, "--output", self.p/"o", "--permutations", "0"],
                          "permutations")

    def test_n_jobs_cli_validation_and_passthrough(self):
        self.assert_clean(["audit", self.csv(GOOD), "--model", self.model, "--output", self.p/"o0", "--n-jobs", "0"],
                          "n_jobs")
        code, err = self.cli("audit", self.csv(GOOD), "--model", self.model, "--output", self.p/"o2",
                             "--replay-only", "--n-jobs", "2")
        self.assertEqual((code, err), (0, ""))

    def test_debug_shows_traceback(self):
        with self.assertRaises(FileNotFoundError):
            self.cli("audit", self.p/"nope.csv", "--model", self.model, "--output", self.p/"o", "--debug")

    def test_success_exit_zero(self):
        code, err = self.cli("audit", self.csv(GOOD), "--model", self.model, "--output", self.p/"o", "--replay-only")
        self.assertEqual((code, err), (0, ""))

    def test_output_checked_before_computation(self):
        (self.p/"o").mkdir()
        with patch.object(doqsh, "evidence", side_effect=AssertionError("computation started")):
            with self.assertRaises(FileExistsError):
                doqsh.audit(self.csv(GOOD), self.model, output=self.p/"o")

    def test_intervals_and_predictions_commands_clean(self):
        self.assert_clean(["intervals", self.p/"nope.csv", "--output", self.p/"o"], "nope.csv")
        self.assert_clean(["predictions", self.p/"nope.csv", "--output", self.p/"o"], "nope.csv")


class EncodingTests(CliBase):
    def audit(self, f):
        return doqsh.audit(f, self.model, output=self.p/"o", scientific=False)

    def test_cp1252_gives_clear_message(self):
        f = self.csv("CCO,train,1.0,\nCCC,train,2.0,\nCCCC,test,3.0,2\nCCCCN,test,3.0,2\n", name="latin.csv")
        # The header, not a data cell: cp1252 in the header is what makes the
        # file unreadable before any row is parsed, which is the message under
        # test. The dead `if False` branch here named a case this never covered.
        f.write_bytes(f.read_bytes().replace(b"smiles", b"smil\xe9s", 1))
        with self.assertRaises(ValueError) as c:
            self.audit(f)
        msg = str(c.exception)
        self.assertIn("latin.csv", msg)
        self.assertIn("UTF-8", msg)

    def test_utf16_gives_clear_message(self):
        f = self.csv(GOOD, name="wide.csv", encoding="utf-16")
        with self.assertRaises(ValueError) as c:
            self.audit(f)
        self.assertIn("wide.csv", str(c.exception))
        self.assertIn("UTF-8", str(c.exception))

    def test_utf8_bom_reads(self):
        f = self.csv(GOOD, name="bom.csv", encoding="utf-8-sig")
        self.assertTrue(self.audit(f).is_file())


class HeaderTests(CliBase):
    def audit(self, text, header):
        return doqsh.audit(self.csv(text, header=header), self.model, output=self.p/"o", scientific=False)

    def test_wrong_case_names_missing_and_found(self):
        with self.assertRaises(ValueError) as c:
            self.audit(GOOD, "SMILES,Split,y,y_pred\n")
        msg = str(c.exception)
        for part in ("smiles", "split", "SMILES", "Split", "y_pred"):
            self.assertIn(part, msg)

    def test_semicolon_hint(self):
        with self.assertRaises(ValueError) as c:
            self.audit(GOOD.replace(",", ";"), "smiles;split;y;y_pred\n")
        self.assertIn("semicolon", str(c.exception).lower())

    def test_nbsp_and_space_are_reported(self):
        with self.assertRaises(ValueError) as c:
            self.audit(GOOD, "smiles,split,y,y_pred \n")
        self.assertIn("y_pred", str(c.exception))
        self.assertIn("space", str(c.exception).lower())

    def test_audit_model_headers_message(self):
        from doqsh import audit_model
        f = self.csv(GOOD, header="Smiles,split,y,y_pred\n")
        with self.assertRaises(ValueError) as c:
            audit_model.audit(f, None, require_train=False)
        self.assertIn("Smiles", str(c.exception))


class OverflowTests(CliBase):
    def test_huge_finite_y_is_controlled(self):
        f = self.csv("CCO,train,1e200,\nCCC,train,1.0,\nCCCC,test,-1e200,2\n")
        with self.assertRaises(ValueError) as c:
            doqsh.audit(f, self.model, output=self.p/"o")
        self.assertIn("too large", str(c.exception))


class GuiTests(unittest.TestCase):
    def test_help_does_not_open_gui(self):
        code = "import sys; sys.modules['tkinter'] = None; sys.argv = ['doqsh-gui', '--help']; import doqsh.gui as g; g.main()"
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("usage", r.stdout.lower())

    def test_missing_tk_gives_clear_error(self):
        code = "import sys; sys.modules['tkinter'] = None; sys.argv = ['doqsh-gui']; import doqsh.gui as g; g.main()"
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
        self.assertEqual(r.returncode, 1)
        self.assertIn("doqsh-gui: error:", r.stderr)
        self.assertNotIn("Traceback", r.stderr)


if __name__ == "__main__":
    unittest.main()
