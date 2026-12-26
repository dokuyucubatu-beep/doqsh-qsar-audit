# Five models, audited end to end

Five scikit-learn / XGBoost regressors, each exported to a DoQSh model file and
audited with the `main` version of DoQSh (commit 631d9b0). This folder holds the
model files, the prediction tables, one script that rebuilds everything and the
resulting audit outputs, including one HTML report per model.

## Models

| Model | Data, features | Audit time | Notable result |
|---|---|---|---|
| m1 Ridge + StandardScaler | ESOL, 7 descriptors | 0.7 s | LOO, Y-scrambling and SHAP computed; permutation p = 0.005 |
| m2 RandomForest (100 trees) | ESOL, Morgan counts (512) | 138 s | SHAP skipped (more than 8 features) |
| m3 GradientBoosting | CDK2, 3 descriptors + Morgan (256 bits) | 243 s | SHAP skipped (more than 8 features) |
| m4 SVR (RBF) + StandardScaler | CDK2, 7 descriptors | 11.9 s | LOO, Y-scrambling and SHAP computed |
| m5 XGBoost | CDK2, Morgan counts (512) | 5.9 s | LOO and Y-scrambling skipped (see limits) |

Times were measured once on macOS arm64 (Python 3.12, scikit-learn 1.10.0,
xgboost 3.4.1, RDKit 2026.09.1) and will differ on other machines and with
machine load (a later run on the same machine took about 1.5 times as long).
Splits: ESOL 140 train / 30 test / 15 external; CDK2 450 / 130 / 120.

Leverage, Mahalanobis distance and the Williams plot are computed for the two
descriptor-only models (m1, m4) and skipped for the models with Morgan features.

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

- XGBoost is not supported for retraining checks (leave-one-out and
  Y-scrambling), so they are skipped for `m5_xgb_morgan_cdk2`. Supplying a
  training recipe does not enable them.
- Stored audits: `audits/` was produced with `main` at 631d9b0 and is not
  regenerated automatically, so a run with a later version may differ in wording
  and in newly added keys. The `inputs.*.sha256` values in the stored
  `audit.json` files match the files in `models/`.
- RandomForest and GradientBoosting audits take roughly 2 to 6 minutes at these
  sizes. Larger data or models were not tried.
- SHAP is skipped when a model has more than 8 features.
