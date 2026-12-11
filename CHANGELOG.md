# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). The project is
alpha; versions follow PEP 440 and nothing is guaranteed stable yet.

## [Unreleased]

### Added
- `doqsh audit` prints a notice and one line per stage to stderr when the
  training set has 200 or more records, so a long run does not look hung.
  Results, report files, stdout and exit codes are unchanged. From Python,
  `audit(..., progress=callback)` receives the same lines; the default is silent.
- Evidence checks in the audit: within-set replicate and conflicting
  measurements, training-fit statistics, a reproducibility record in
  `audit.json`, baseline comparison and residual diagnostics (#21).
- kNN applicability domain, flagging of records that match only after salt and
  tautomer standardization (nothing is removed or averaged), and activity-cliff
  analysis with target, unit and measurement-type consistency checks (#21).
- Leverage with Williams plot, Mahalanobis distance, local prediction error and
  a performance comparison inside and outside the applicability domain.
- `examples/five-models/`: five exported regression models (Ridge, RandomForest,
  GradientBoosting, SVR, XGBoost) on the bundled ESOL and CDK2 data, a script that
  rebuilds and audits them, their `audit.json` files and the full per-model outputs (reports, records, LOO predictions).
  `run_all.py` writes prediction tables with LF line endings so the SHA-256 recorded in
  `audit.json` matches the committed CSV; a test checks the bytes (the stored audits were
  recorded before that and were not regenerated).
- CI: the `pip install` workflow now builds the sdist and wheel, runs
  `twine check --strict`, installs the wheel into a clean virtual environment
  (Ubuntu and Windows) and runs `doqsh --help` and the demo audit from it. A
  separate job runs the pilot tests with pandas and scipy and fails if they skip.
- `.github/workflows/release.yml`: PyPI Trusted Publishing workflow (release
  published or manual start; `pypi` environment, `id-token: write`). It is
  prepared only and must not be run until the Trusted Publisher and the `pypi`
  environment are defined.

### Changed
- The default number of Y-scrambling permutations is now 199 instead of 19, so
  the smallest possible p-value is 0.005 instead of 0.05 (#20).
- README links and images are absolute GitHub URLs, so they also work on PyPI.
- `docs/DEVIR.md` reflects that within-set duplicates are in the main package (#21).

### Fixed
- The `doqsh` command prints `doqsh: error: <message>` and exits with code 1 for bad input (missing files, invalid
  JSON, a model file that is not a JSON object, an existing output folder) instead of a traceback; `--debug` shows the
  traceback. The exit code 2 for blocked `intervals` reports is unchanged.
- The output folder is checked before the audit runs, not after it has finished.
- CSV files that are not UTF-8 (Windows-1252, UTF-16) are refused with a message naming the file and the fix; UTF-8
  with BOM is still read. Nothing is guessed.
- Missing or misspelled CSV headers now name the missing columns and the headers found, and hint at a semicolon
  separator, letter case, or surrounding or non-breaking spaces. Matching is as strict as before.
- Y values so large that squared errors overflow raise a clear error instead of `OverflowError`.
- Activity-cliff delta threshold: pairs exactly at the threshold (for example 7.2 and 8.2 with delta 1.0) are no longer
  dropped by floating-point rounding, within a set and across sets.
- `doqsh-gui --help` prints help instead of opening the window; without Tk or a display it exits with a clear message.
- The audit no longer says the training recipe "was not provided" when the real cause is an unsupported model class
  such as XGBoost. LOO and Y-scrambling skips now carry `reason_code` (`recipe_missing` or `unsupported_model_class`)
  and name the supported classes.
- The installed-version consistency test is now a `unittest` test case; before, test
  discovery never ran it.
- `docs/BILIMSEL-KILAVUZ.md` names the working command for the legacy tests
  (`python -m unittest -v tests.legacy.test_audit`).

## [0.3.0a10] - 2026-12-06

The release date is a placeholder and must be set to the actual release day.
Summary of changes since the repository was made public (PRs #1 to #19).

### Added
- Export of `XGBRegressor` models to a JSON specification that is replayed with
  numpy only; `dart` and dropout models are refused (#15, #16). The optional
  dependency is `doqsh[xgboost]`.
- Audit of external regression predictions and replay of live DeepChem
  regression models, with an optional `doqsh[deepchem]` extra (#5).
- 90% prediction intervals (conformal), and a check of their coverage across
  similarity groups (#8).
- Reporting of stereochemistry matches, the reason a test was skipped, and a
  measurement of model sensitivity on observed stereochemical pairs (#7).
- Separate validation of the submitted training recipe when a model cannot be
  replayed (#9).
- Independent CDK2 validation cases and replay checks under `tests/` (#6).
- Workflow and audit guide with reproducible CDK2 figures in the README
  (#10, #11).
- Dated research notes under `docs/research/` (#2).
- MIT licence for the source code (#4); CITATION.cff and package
  licence/author metadata (#13); SECURITY.md.
- CI runs the full test suite from the installed package, and the XGBoost
  tests (#12, #15).
- CI also installs and tests the package on macOS and Windows (#19).

### Changed
- Source moved to a `src/` layout, with tests in `tests/` and benchmarks in
  `benchmarks/` (#3).
- README, report text, CLI, GUI messages and documentation translated to
  English (#14).
- A blank `w` cell in a prediction table is treated as weight 1; the stereo-only
  check compares external records with test rows; reports record library
  versions (#12).
- The package version is read from `doqsh.__version__` (single source).
- Rows with `w = 0` are excluded from fitting and audit computations in every
  entry point (#18).
- All user-facing CSV outputs are written as UTF-8 with a byte-order mark (#18).

### Removed
- Committed wheels and CC BY-NC data (PIM-1, DLS-100 and tables derived from
  them) under `outputs/`; some historical experiment scripts no longer run
  unchanged. See "Historical records" in the README (#17).

### Fixed
- `pip install`: RDKit 2026.9.2 and 2026.9.3 are excluded because
  `Chem.MurckoDecompose` fails with "bad any cast" on macOS arm64; the install
  is tested in CI (#1).
- Evaluation-only tables are handled (#5); README paths corrected after the
  move to `src/` (#14).
- Roy rm2 uses the absolute difference, as published (#18).
- A blank `w` cell no longer makes `doqsh intervals` fail (#18).
- The fit manifest and an empty input are validated before heavy computation;
  unreadable or padded SMILES no longer break the stereo analysis (#18).
- The energy-unit source check honors `relation`; the endpoint name is matched
  regardless of case and surrounding spaces (#18).
- Cells starting with a tab or carriage return are neutralized in CSV outputs,
  a `RuntimeError` during LOO is reported as a skipped check, and the test
  commands in the documentation run the tests again (#18).

### Notes
- Not published on PyPI; install from the repository.
- The legacy `qsar_inspector` package keeps its own version (0.2.0).

[0.3.0a10]: https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/releases/tag/v0.3.0a10
