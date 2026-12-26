"""Guards for the layout faults that silently disabled tests.

A document saying "do not put modules at the root" did not exist when this went
wrong, and would not have caught it anyway. These assertions do.

See CONTRIBUTING.md rule 2 for the incident: an empty ``doqsh/`` directory at the
repository root shadowed ``src/doqsh``. Four test files then stopped being
collected. They did not fail. Nothing reported anything.
"""

import shutil
import subprocess
import unittest
from pathlib import Path

import doqsh

ROOT = Path(__file__).resolve().parent.parent


class RepoLayoutTests(unittest.TestCase):

    def test_package_is_imported_from_src(self):
        """The installed package must be the one under src/, not a root shadow."""
        self.assertIsNotNone(doqsh.__file__, "doqsh has no __file__")
        location = Path(doqsh.__file__).resolve()
        self.assertEqual(location.parent.name, "doqsh")
        self.assertTrue(
            "src" in location.parts or "site-packages" in location.parts,
            f"doqsh resolved to {location}, which is neither the src layout nor "
            "an installed copy. Something at the repository root is shadowing it.")

    def test_no_shadowing_package_directory_at_the_root(self):
        shadow = ROOT / "doqsh"
        self.assertFalse(
            shadow.exists(),
            f"{shadow} exists and shadows src/doqsh on sys.path. Tests that "
            "import doqsh submodules stop being collected, silently. Delete it.")

    def test_modules_the_package_imports_are_inside_the_package(self):
        """Anything doqsh imports lives under src/doqsh/, so imports do not
        depend on the working directory."""
        for name in ("audit_model.py",):
            with self.subTest(name=name):
                self.assertFalse(
                    (ROOT / name).exists(),
                    f"{name} is at the repository root but the package imports "
                    "it. Move it to src/doqsh/ and import it relatively.")
                self.assertTrue(
                    (ROOT / "src" / "doqsh" / name).exists(),
                    f"src/doqsh/{name} is missing.")

    def test_pyproject_declares_no_top_level_modules(self):
        text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
        self.assertNotIn(
            "py-modules", text,
            "pyproject.toml declares a top-level module. Everything the package "
            "imports belongs inside the package (CONTRIBUTING.md rule 2).")

    def test_definitions_layer_is_importable_and_guards_mixing(self):
        """Rule 1 is only real while the guard it relies on exists."""
        from doqsh.definitions import (
            POOL_ALL, POOL_MODELLING, Definition, DefinitionMismatch, Record,
            require_same_definition, summarize,
        )

        records = [Record(key="AAAAAAAAAAAAAA-UHFFFAOYSA-N",
                          split="train", value=1.0)]
        a = summarize(records, Definition(pool=POOL_MODELLING))
        b = summarize(records, Definition(pool=POOL_ALL))
        with self.assertRaises(DefinitionMismatch):
            require_same_definition(a, b)

    def test_the_documented_interfaces_are_all_inside_the_package(self):
        """A documented command must survive installation.

        audit_gui.py sat at the repository root, in no `packages` entry, so it
        was absent after `pip install` while docs/BILIMSEL-KILAVUZ.md told users
        to run it. It is src/doqsh/table_gui.py now, with its own console
        script. This asserts the layout, not the file: a module at the root is
        how the problem comes back.
        """
        root = Path(__file__).resolve().parent.parent
        stray = [p.name for p in root.glob("*.py")
                 if p.name not in ("setup.py", "conftest.py")]
        self.assertEqual(stray, [], "a Python module at the repository root is not installed")
        self.assertTrue((root/"src"/"doqsh"/"table_gui.py").is_file())

        text = (root/"pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('doqsh-table-gui = "doqsh.table_gui:main"', text)

    def test_the_report_schema_is_not_confused_with_the_package_version(self):
        """audit_model wrote its schema number into a field named `version`.

        CONTRIBUTING states the version lives in one place. That field read as
        the package version and held 0.1, a third number beside doqsh's and
        qsar_inspector's. The schema has its own name now, and callers that know
        their package version still set `version` on top.
        """
        from doqsh.audit_model import REPORT_SCHEMA, render
        report = dict(findings=[], metrics={}, counts={}, inputs={}, rdkit="x",
                      report_schema=REPORT_SCHEMA, version=None, scope="",
                      stereo_overlap=[], masked_excluded={})
        self.assertIn(f"Report schema {REPORT_SCHEMA}", render(report))
        self.assertNotIn(f"Version {REPORT_SCHEMA}", render(report))

        report["version"] = "9.9.9"
        page = render(report)
        self.assertIn("Version 9.9.9", page)
        self.assertIn(f"Report schema {REPORT_SCHEMA}", page)

    def test_every_extra_a_document_tells_people_to_install_exists(self):
        """A documented install command must be runnable from this metadata.

        CONTRIBUTING's first setup step was `pip install -e ".[pilot]"` while no
        `pilot` extra existed, so the command failed and installed nothing; the
        next two documented commands then needed pytest and ruff, neither of
        which appeared anywhere in pyproject.toml or in any workflow. A
        contributor following the guide could not reach a working setup.
        """
        import re
        root = Path(__file__).resolve().parent.parent
        text = (root/"pyproject.toml").read_text(encoding="utf-8")
        block = text.split("[project.optional-dependencies]", 1)[1].split("\n[", 1)[0]
        declared = set(re.findall(r"^([A-Za-z0-9._-]+)\s*=", block, re.M))

        asked = set()
        for name in ("CONTRIBUTING.md", "README.md"):
            for group in re.findall(r"install[^\n]*?\.\[([^\]]+)\]",
                                    (root/name).read_text(encoding="utf-8")):
                asked |= {part.strip() for part in group.split(",") if part.strip()}
        self.assertTrue(asked, "no documented extra was found to check")
        self.assertEqual(sorted(asked - declared), [],
                         f"a document asks for an extra this project does not declare; declared: {sorted(declared)}")

    def test_the_documents_and_the_template_name_the_same_test_command(self):
        """Two gates added in one push required two different runners.

        The pull-request template required `unittest discover`; the contributing
        guide's checklist required `python -m pytest` plus a collected count.
        One of the two always failed, so a contributor could not satisfy both.
        """
        root = Path(__file__).resolve().parent.parent
        template = (root/".github"/"pull_request_template.md").read_text(encoding="utf-8")
        contributing = (root/"CONTRIBUTING.md").read_text(encoding="utf-8")
        gate = "unittest discover -s tests"
        self.assertIn(gate, template)
        checklist = contributing.split("## Before you open a pull request", 1)[1]
        self.assertIn(gate, checklist)
        self.assertNotIn("`python -m pytest` passes", checklist,
                         "the checklist names a runner the template and CI do not use")

    def test_no_test_module_ends_its_own_collection_early(self):
        """`if __name__ == "__main__"` before the end hides everything after it.

        tests/test_evidence.py carried that block at line 79, with three test
        classes below it: a direct run executed unittest.main() while those
        classes did not exist and printed OK over a third of the file. The same
        mistake was then made in this very file while fixing that one — four
        methods appended after the block were nested in it, so nine tests
        collected as five.

        The two cases differ in how far they reach, and both are checked.
        Classes after the guard are still collected by `unittest discover`,
        which imports the module, but a direct `python <module>.py` run drops
        them: four modules were in that state and dropped 2, 10, 3 and 3 tests
        respectively, printing OK each time. Anything defined inside the guard
        is never collected by any runner. Reading the file shows neither; this
        does.
        """
        import ast
        root = Path(__file__).resolve().parent
        checked = 0
        for path in sorted(root.rglob("test_*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            guards = [node for node in tree.body if isinstance(node, ast.If)
                      and ast.dump(node.test).find("__name__") != -1]
            checked += 1
            for guard in guards:
                trailing = [node for node in tree.body
                            if getattr(node, "lineno", 0) > guard.end_lineno]
                with self.subTest(module=path.name):
                    self.assertEqual(
                        [type(node).__name__ for node in trailing], [],
                        f"{path.name}: the __main__ guard at line {guard.lineno} "
                        "runs unittest.main() before these are defined, so a direct "
                        "`python <module>.py` run collects fewer tests than discover "
                        "and still prints OK")
                    nested = [node.name for node in guard.body
                              if isinstance(node, (ast.FunctionDef, ast.ClassDef))]
                    self.assertEqual(nested, [],
                                     f"{path.name}: defined inside the __main__ guard, "
                                     "so no runner collects these at all")
        self.assertGreater(checked, 20, "the sweep found almost no test modules")

    def test_no_test_module_defines_the_same_class_twice(self):
        """A second class of the same name replaces the first, tests and all.

        tests/test_doqsh.py defined EarlyValidationTests twice in one session.
        The one at line 227 replaced the one at line 132, so two regression
        tests written that day — the --fit-manifest ordering check and the
        header-only CSV check — were never collected by any runner, while the
        suite reported OK. Both pass; nothing had told anyone they were absent.
        """
        import ast
        from collections import Counter
        root = Path(__file__).resolve().parent
        for path in sorted(root.rglob("test_*.py")):
            tree = ast.parse(path.read_text(encoding="utf-8"))
            names = Counter(node.name for node in tree.body if isinstance(node, ast.ClassDef))
            repeated = sorted(name for name, count in names.items() if count > 1)
            with self.subTest(module=path.name):
                self.assertEqual(repeated, [],
                                 f"{path.name}: defined twice, so the first copy's tests never run")

    @unittest.skipIf(shutil.which("ruff") is None, "ruff is not installed; `pip install -e .[dev]` provides it")
    def test_the_documented_lint_gate_passes(self):
        """CONTRIBUTING and the pull-request template both require `ruff check .`.

        With no [tool.ruff] section the command ran ruff's defaults over the
        whole working tree and reported 541 problems on the project's own files,
        so the gate asked for something that could not be met and was presumably
        never run. The configuration now names the rules the project enforces —
        the ones that find defects — and this runs the gate the documents cite,
        so it cannot drift back without a failure here.
        """
        root = Path(__file__).resolve().parent.parent
        done = subprocess.run(["ruff", "check", "."], cwd=root, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)

    def test_zip_over_audited_rows_is_strict(self):
        """`zip` truncates to the shorter sequence without a word.

        Every zip in the package paired audited rows with computed values, so a
        length that ever diverged would drop records from the report in silence
        — the failure this tool exists to catch in other people's work. All 20
        were made strict; this keeps new ones honest.
        """
        import ast
        src = Path(__file__).resolve().parent.parent/"src"/"doqsh"
        loose = []
        for path in sorted(src.rglob("*.py")):
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
                if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                        and node.func.id == "zip" and len(node.args) > 1
                        and not any(kw.arg == "strict" for kw in node.keywords)):
                    loose.append(f"{path.name}:{node.lineno}")
        self.assertEqual(loose, [], "zip without strict= can drop audited rows silently")


if __name__ == "__main__":
    unittest.main()
