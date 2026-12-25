# DoQSh — scientific audit of QSAR models

![How a QSAR model audit works. DoQSh checks structures across data splits, compares predictions with measurements, and exports findings in HTML, JSON and CSV.](https://raw.githubusercontent.com/dokuyucubatu-beep/doqsh-qsar-audit/main/docs/figures/workflow-en.png)

DoQSh produces a local audit report from the molecules, measurements and predictions supplied by the researcher. For supported model files it recomputes the predictions, shows structure duplicates between the training and evaluation sets, and makes the recomputed performance inspectable at the record level.

**DeepChem and other regression models.** For an external CSV, `doqsh predictions predictions.csv --output report` is sufficient. To re-run a trained DeepChem model, use the Python call in the [DeepChem guide](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/DEEPCHEM.md).

**XGBoost models.** With `python -m pip install ".[xgboost]"`, `doqsh.export_model` also writes a fitted `XGBRegressor` (`objective="reg:squarederror"`) as a JSON model file. The audit replays it with numpy only, so xgboost is not needed to run `doqsh audit`. LOO and Y-scrambling retrain the model and do not support XGBoost; a training recipe does not enable them. Details are in the [scientific guide](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/BILIMSEL-KILAVUZ.md).

**Current version 0.3.0a10, alpha.** If you are taking over development, read the [handover note](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/DEVIR.md) first, then the [three-model comparison](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-cok-modelli/rapor.md). The automated report does not constitute OECD certification.

## Generating a first report

Python 3.11 and a separate virtual environment are recommended. Run from the repository root.

```bash
python -m pip install -e .
doqsh demo --output report-demo
```

Open `report-demo/report.html` in a browser. `audit.json` contains the machine-readable results. Choose a new output folder to avoid overwriting an existing report. In Jupyter or Colab, `%pip install .` can be used from the root of the cloned repository. DoQSh is not yet on PyPI: install it from this repository (`pip install .` or `pip install -e .`). A PyPI release is planned.

Example with your own inputs:

```bash
doqsh audit src/doqsh/example/data.csv --model src/doqsh/example/model.json --metadata src/doqsh/example/card.json --output report-model
```

Two flags decide how the replay is judged and how a failure is reported:

- `--atol` sets the absolute tolerance for comparing a submitted prediction with the recomputed one (default `1e-6`). A record whose absolute difference exceeds it is listed as out of tolerance. `--target-atol` does the same for the source-measurement audit.
- `--debug` keeps the full traceback instead of the one-line error. Use it when reporting a problem; without it the command prints one line and exits with status 1.

For the graphical interface, run `doqsh-gui`; `doqsh-table-gui` is the table-only interface. The minimum CSV columns are `smiles`, `split`, `y` and `y_pred`. Input types and optional columns are described in the [scientific guide](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/BILIMSEL-KILAVUZ.md).

## What can be audited?

![Which checks can I run? Measured and predicted values support error and agreement metrics. A supported training recipe enables leave-one-out validation and Y-scrambling. Separate calibration and test data allow interval coverage to be assessed.](https://raw.githubusercontent.com/dokuyucubatu-beep/doqsh-qsar-audit/main/docs/figures/audit-checks-en.png)

[Worked example with CDK2](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/tests/cdk2_validation/README.md) · [Figure archive](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/figures/README.md)

**If the training recipe does not reproduce the stored predictions,** DoQSh tests the recipe separately for supported JSON regression models. Training rows whose structures exactly match structures in the test and external sets are removed. LOO, scaffold cross-validation and Y-randomization are computed on the remaining training records. If the recipe or the required data are missing, the reason is stated in the report. Results appear under `recipe_refit` in `audit.json` and under “Independent validation of the training recipe” in the HTML. The recipe's Q²LOO is not carried over into the Golbraikh–Tropsha decision for the stored model. Preprocessing in the recipe is re-fitted in every training fold. This route cannot verify that earlier model selection or the provenance of the full dataset was independent.

**90% prediction intervals.** `doqsh intervals predictions.csv --output interval-report` calibrates fixed regression predictions with a separate calibration set. The report gives overall coverage and coverage for groups near to / far from the training molecules. See [data layout, leakage checks and the CDK2 comparison](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/TAHMIN-ARALIKLARI.md).

**Stereochemistry.** For pairs across the training and evaluation sets that only match once stereochemistry is removed, the tool checks whether stereo information is specified in each of the two records. For supported JSON models, the original model's feature vectors and recomputed predictions are compared. This separates the case where the model sees identical input from the case where it gives the same prediction for different inputs. When matches exist, the pairs' row numbers, types, and feature and prediction differences are written to `stereo_pairs.csv`. Test records are compared with training; external records are compared with training and test, as for exact structure overlap. Matching test rows are additionally shown in the `test_row` and `stereo_only_test_rows` fields. For DeepChem re-runs only the prediction difference is measured. For a plain prediction table the structure class is shown but model sensitivity is not measured.

The audit uses the recorded stereochemistry; it does not infer unknown configurations and does not enumerate new isomers. Isotope labels are preserved. No enantiomer/diastereomer assignment is made for pairs with multiple stereocentres. A prediction difference does not prove a difference in biological activity.

- For supported JSON models: prediction reproduction, out-of-tolerance differences, missing predictions and the row number of every difference.
- Cross-set overlap by canonical structure, shared scaffolds and the nearest training neighbour.
- Applicability domain: kNN Tanimoto distance, leverage with a Williams plot and Mahalanobis distance (descriptor models), local neighbour error and scores inside against outside the domain.
- For observed–predicted pairs: RMSEP, MAE, CCC, Pearson r², external Q², Roy metrics and Golbraikh–Tropsha criteria.
- When suitable data and a training recipe are provided: LOO, scaffold-based validation and Y-randomization, which require refitting. Explanation, reference-measurement, prediction-interval and training-record checks have their own input requirements. Evidence that is not provided should be stated in the report.

## Where to continue

| Content | Location |
|---|---|
| Main Python package, CLI, GUI and example data | [src/doqsh](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/tree/main/src/doqsh) |
| First table audit and legacy interface | [audit_model.py](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/audit_model.py), [qsar_inspector](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/tree/main/qsar_inspector) |
| Data-splitting pilot | [pilot](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/pilot/README.md) |
| Three tools, three models, 18 controlled tasks | [Report](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-cok-modelli/rapor.md), [reproduction instructions](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-cok-modelli/TEKRAR.md), [per-row scores](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-cok-modelli/sonuclar/vaka-puanlari.csv) |
| PI3Kγ publication audit and uncertainty comparison | [Equation experiment](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/PI3Kg-Sadeghi-2022/deney-01/rapor.md), [comparison with two competing tools](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/PI3Kg-Sadeghi-2022/deney-03-rakipler/rapor.md) |
| IC50, training leakage and interval coverage | [Three controlled experiments](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-234/README.md) |
| Literature and earlier trials | [499-record review](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-499-literatur-ozeti.md), [record index](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/outputs/DoQSh-499-kayit-dizini.csv), [outputs](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/tree/main/outputs) |
| Data sources and terms of use | [Third-party notices](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/KAYNAKLAR.md) |

Documents under `outputs/` are historical experiment records and remain in Turkish.

### Historical records: what cannot be reproduced from this tree

Before the permanent archive, committed wheels (`*.whl`) and data under CC BY-NC (PIM-1 and DLS-100, see [docs/KAYNAKLAR.md](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/KAYNAKLAR.md)) were removed from `outputs/`. Reports, scripts and small results stay, so the records can still be read and their numbers checked, but these scripts no longer run unchanged:

- `outputs/DoQSh-cok-modelli/karsilastir.py`, `outputs/PI3Kg-Sadeghi-2022/deney-01/deney.py` and `deney-03-rakipler/karsilastir.py` load a pinned `doqsh-0.3.0a9` wheel from the parent directory. `FreeSolv-denetimi`, `DoQSh-olcum`, `DoQSh-234` and `DoQSh-benchmark` scripts expect the wheels `0.3.0a4`, `0.3.0a5`, `0.3.0a9` and `0.3.0a3`.
- The PIM-1 inputs, the DLS-100 external set (and everything derived from it: `DoQSh-benchmark` inputs and audit tables, `ESOL-a9-tekrar`, the ESOL and PIM-1 rows of `DoQSh-cok-modelli`) are not in the tree. The PI3Kγ publication files stay, because that article is CC BY 4.0. `hazirla.py` rebuilds the PIM-1 input from the public sources; the pinned Walters repository (commit `d1536c58`) must be downloaded again from the sources named in `docs/KAYNAKLAR.md`.

To get a pinned version, check out the source of that release (the `__version__` string identifies it) and run `python -m build --wheel`, then place the wheel where the script expects it. The removed wheels are not deleted from git history: before this cleanup they can be read with `git show <commit-before-cleanup>:outputs/<wheel-name> > <wheel-name>`. No PyPI release exists, so none of these versions can be installed from PyPI. Rebuilt wheels may differ byte for byte from the originals, so SHA-256 checks recorded in old `summary.json` or `ozet.json` files can fail even when the code is identical.

## Tests

```bash
python -m pytest -v
python -m pytest tests/pilot -v
```

Install pytest first (`python -m pip install pytest`). The pilot tests additionally require `pandas` and `scipy`. Install the pinned dependencies of the competitor comparison into a separate Python 3.11 environment.

## License

DoQSh source code is released under the [MIT license](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/LICENSE). Datasets, tables derived from publications and third-party software remain under their own terms; see the [third-party notices](https://github.com/dokuyucubatu-beep/doqsh-qsar-audit/blob/main/docs/KAYNAKLAR.md).
