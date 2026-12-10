# Five models, audited end to end

Five scikit-learn / XGBoost regressors, each exported to a DoQSh model file and
audited with the `main` version of DoQSh (commit 937156c). This folder holds the
model files, the prediction tables, one script that rebuilds everything, the
resulting `audit.json` files and two sample HTML reports.

## Models

| Model | Data, features | Audit time | Notable result |
|---|---|---|---|
| m1 Ridge + StandardScaler | ESOL, 7 descriptors | 0.7 s | All checks computed; permutation p = 0.005 |
| m2 RandomForest (100 trees) | ESOL, Morgan counts (512) | 138 s | SHAP skipped (more than 8 features) |
| m3 GradientBoosting | CDK2, 3 descriptors + Morgan (256 bits) | 243 s | SHAP skipped (more than 8 features) |
| m4 SVR (RBF) + StandardScaler | CDK2, 7 descriptors | 11.9 s | All checks computed |
| m5 XGBoost | CDK2, Morgan counts (512) | 5.9 s | LOO and Y-scrambling skipped (see limits) |

Times were measured once on macOS arm64 (Python 3.12, scikit-learn 1.10.0,
xgboost 3.4.1, RDKit 2026.09.1) and will differ on other machines. Splits: ESOL
140 train / 30 test / 15 external; CDK2 450 / 130 / 120.

## Data

Only files from this repository are used, nothing is downloaded:

- ESOL example: `src/doqsh/example/data.csv` (185 rows).
- CDK2 pIC50 table: `tests/cdk2_validation/source/cdk2_ic50.csv`; 700 random
  records (fixed seed) are used.

## Contents

- `models/` model JSON files and the matching prediction CSV for each model.
- `run_all.py` rebuilds the models and runs the audits.
- `audits/<model>/`: the full audit output for each of the five models: `audit.json`, `report.html`, `records.csv`, `stereo_pairs.csv`, and `loo_predictions.csv` (absent for m5, where LOO is skipped).

## Re-running

From an environment with DoQSh (`pip install -e .` from the repository root),
RDKit, scikit-learn and xgboost:

```
python examples/five-models/run_all.py /path/to/new-output-dir
```

The output directory gets `models/` and `audits/`. Optionally pass model names
(for example `m1_ridge_desc_esol`) after the directory to run only those. The
whole run takes several minutes, mostly m2 and m3.

## Known limits

- XGBoost: leave-one-out and Y-scrambling are not supported at the moment and
  are skipped. The report message says the training recipe was not provided, but
  supplying a recipe does not help, because XGBoost is not among the supported
  recipe classes.
- RandomForest and GradientBoosting audits take roughly 2 to 4 minutes at these
  sizes. Larger data or models were not tried.
- SHAP is skipped when a model has more than 8 features.
