# RDKit PyPI wheels: what breaks and where

Decision informed: the `rdkit` constraint in `pyproject.toml` and the CI matrix.

## Findings
- On macOS arm64, the PyPI wheels of RDKit 2026.9.2 and 2026.9.3 raise `RuntimeError: bad any cast` in `Chem.MurckoDecompose` (also `MurckoScaffold.GetScaffoldForMol`). RDKit 2026.9.1 works.
  - Public record: rdkit/rdkit issue #9836 (open); a duplicate (#9840) was closed.
  - Reported cause: build flags in the wheel builder (hidden symbol visibility), not RDKit itself. Linux wheels and conda-forge are reported unaffected. Wheel repository: kuelumbus/rdkit-pypi; fix PR #176 was open and unmerged on 2026-12-05.
- RDKit 2026.9.3 ships no Python 3.10 wheel (3.11-3.14 only). Excluding that version in pip therefore also moves 3.10 users to an older release.
- Wheels exist for Python 3.10-3.14 on Linux x86_64/aarch64, macOS arm64 and Windows in every release since 2025.3.4; macOS x86_64 wheels stop after 2025.9.3.
- Google Colab's default Python is 3.13 (per googlecolab/backend-info); Linux wheels exist for it.

## Verified locally
- macOS arm64, Python 3.15: `doqsh demo` crashes with RDKit 2026.9.3 and works with 2026.9.1.
- Test suite passes on Python 3.10 and 3.12 with RDKit 2026.03.6 (run on a restructured working copy: 48 tests; 47 on `main`).

## Not verified
- Behavior of 2026.9.3 on Linux, Windows and macOS x86_64 (reported only).
- A real `pip install rdkit` on Colab.
- Whether numpy 2.x and scikit-learn have RDKit-specific limits (none found; not searched exhaustively).

## Follow-up
Revisit the exclusion `!=2026.9.2,!=2026.9.3` when the wheel fix is released.
