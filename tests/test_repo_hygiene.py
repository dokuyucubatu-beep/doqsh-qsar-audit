"""Guards for the layout faults that silently disabled tests.

A document saying "do not put modules at the root" did not exist when this went
wrong, and would not have caught it anyway. These assertions do.

See CONTRIBUTING.md rule 2 for the incident: an empty ``doqsh/`` directory at the
repository root shadowed ``src/doqsh``. Four test files then stopped being
collected. They did not fail. Nothing reported anything.
"""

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


if __name__ == "__main__":
    unittest.main()
