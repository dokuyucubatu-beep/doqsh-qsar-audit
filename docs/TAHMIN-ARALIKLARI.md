# 90% intervals for regression predictions

Provide measurements and predictions in the original unit for a single regression model whose training and model selection are finished. In this command DoQSh does not train or run the model. After installing the package in the repository root you can run the first example. The numbers in the example CSV are made up for trying out the software.

```sh
python -m pip install .
doqsh intervals examples/intervals-demo.csv --output first-intervals
```

### Your own data

In one CSV, label distinct records as `train`, `calibration` and `test`. `smiles,split,y,y_pred` are required headers. The structures of the training molecules are the similarity reference. Measurement and prediction may be blank in training rows. All calibration and test predictions must come from the same model and be finite. Rows with a blank measurement, `w=0` or a `relation` other than equality are excluded from the point-error calculation. `w` accepts only 0 and 1. An interval can be produced for a test molecule without a measurement.

```sh
doqsh intervals predictions.csv --fit-manifest fit_manifest.json --output shared-intervals
doqsh intervals predictions.csv --method similarity --fit-manifest fit_manifest.json --output grouped-intervals
```

The Python equivalent is `from doqsh import conformal_intervals` and the call `conformal_intervals("predictions.csv", output="report")`. The output directory must be new.

* **Shared interval** sorts the absolute errors of the calibration set. If the set size is n, the error at 1-based rank ⌈0.90(n+1)⌉ is the half-width. This value is added to and subtracted from the prediction. Measurable test targets are used only to compute the final coverage.
* **Similarity groups** use Tanimoto similarity to the nearest training molecule with a chirality-aware Morgan fingerprint (radius 2, 2048 bits). Those at or above the 0.70 threshold, fixed before the experiment, are in the near group. `global` gives both groups the same half-width. `similarity` uses each group's own calibration errors. If a group has fewer than nine measurements, no finite 90% interval is issued. Nine measurements is only the mathematical lower bound.
* **Leakage check** uses canonical isomeric SMILES. Interval generation stops if there is a structure duplicated across splits or repeated within calibration/test. This check does not filter analogues that differ in stereochemistry, or salt or tautomer equivalence. If a training log is supplied, the CSV needs a unique `record_id`. Interval generation stops if any fit step contains a calibration/test ID or an unknown ID. If no log is given, the report states this gap. The user must separately verify that calibration/test data were not used for model, hyperparameter or method selection.
* **Results** are written to `report.html`, `audit.json` and, if the calculation could be done, `intervals.csv`. In the JSON, `blocked` means leakage or an untraceable fit log, `insufficient_calibration` means no test record had enough data, and `partial` means intervals could be issued for only some records. In the first two cases the CLI writes the report and exits with code 2. Row numbers count the CSV header as 1.

### CDK2 result

Below are the results on the same rows used earlier for the ProQSAR and puqsar comparison, with the stored A and B models. Width is the mean width of the full interval (pIC50).

| Case | Method | Covered / measured | Width |
|---|---|---:|---:|
| A | DoQSh shared | 191/202 | 3.926 |
| A | DoQSh similarity groups | 188/202 | 3.818 |
| A | ProQSAR / puqsar | 191/202 / 189/202 | 3.926 / 3.893 |
| B | DoQSh shared | 169/189 | 3.454 |
| B | DoQSh similarity groups | 172/189 | 3.659 |
| B | ProQSAR / puqsar | 169/189 / 169/189 | 3.454 / 3.405 |

In B's far group, the shared interval covered 47/55 observations and the group-specific interval 50/55. The second method gave the far group a wider interval. In case C no intervals were produced by either method, because there were 25 duplicated structures and 403 held-out records in the StandardScaler log. This table comes from a dataset already examined for method selection. It does not provide independent evidence of superiority.

To rerun the experiment, use `python tests/cdk2_validation/benchmark_intervals.py new-cdk2-results` in the repository root. Fix the method and similarity threshold before testing on another dataset. If the distribution shifts, the target coverage may not hold. For the method and its assumptions, see [Angelopoulos and Bates' guide to conformal prediction](https://arxiv.org/abs/2107.07511).
