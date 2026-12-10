# DoQSh · QSAR model audit

## Leverage, local error and performance inside the domain (unreleased)

These sections only add new keys to audit.json and new paragraphs to the report. No existing number, key or default changes. Everything that is fitted (mean, covariance, thresholds, residual SD) uses training rows only, and rows with `w = 0` take no part. Positive `w` values other than 1 are not used as weights.

**Descriptor space, leverage and Mahalanobis distance (`applicability_domain_descriptor`).** The space is the model's own RDKit descriptors (`descriptors` in audit.json), one column each; the model's centring and scaling do not change either distance. Leverage is h = x'(X'X)⁻¹x, where X is the training matrix with an intercept column, with the warning value h* = 3(p+1)/n for p descriptors and n training rows. The Mahalanobis distance d uses the training mean and sample covariance (n−1). For the same data h = 1/n + d²/(n−1): the two rank records identically and are **not independent evidence**. Only the cut-off differs: for d it is the `ad_percentile`-th percentile (default 95, `--ad-percentile`) of the training rows' own distances, which are in-sample and therefore optimistic. h* and the percentile are conventions, not regulatory thresholds. When n ≤ 3(p+1), h* is at least 1, no training row can exceed it and the report says so.

Both are skipped, with the reason, when: the model has Morgan fingerprint features (also together with descriptors, because the descriptor part alone is not the model's input space); n ≤ p+1; a descriptor is constant in the training rows; the descriptors are linearly dependent (no pseudo-inverse is used, since it would ignore deviations in the missing directions); in `--replay-only` mode; and in the prediction-only audit (`doqsh predictions` and the DeepChem replay), which has no descriptor definitions. A condition number above 1000 of the standardized training matrix is flagged as nearly collinear (a reporting cut-off). Neither distance sees holes inside the training cloud, and neither assumes that the descriptors relate to the error.

**Williams plot (`applicability_domain_descriptor.williams`).** Standardized residual against leverage, drawn as inline SVG in the report, with the points in audit.json (hover shows the row number). The residual is prediction − observation divided by s = √(training SSE/(n−p−1)), from the saved model's recomputed predictions; no (1−h) correction (it is not the studentized residual). Reference lines are h* and ±3. Points far outside the axes are drawn on the edge and counted. The convention comes from ordinary least squares. For regularized, SVR or tree models h is not the model's hat value, and an overfitted model has a small s, which inflates the standardized residuals of evaluation records. Not drawn when s is zero or there are no more than p+1 training rows with a measurement.

**Local prediction error (`local_error`).** For every test/external record with a measurement and a recomputed prediction, the mean absolute error of the model on its nearest neighbours by Morgan–Tanimoto similarity (k = `ad_k`; every molecule tied with the k-th is included, so row order does not matter). Two neighbour sets are reported separately: *training* neighbours (in-sample errors, optimistic; usable without the record's own measurement) and *evaluation* neighbours (other records of the same set, the same canonical structure excluded; uses held-out measurements, so it only describes where errors cluster). Per set: median neighbour error, median similarity and the Spearman correlation with the record's own absolute error (at least 10 records, no p-value). In `--replay-only` mode only the evaluation neighbours are used. Check the similarity: the nearest neighbour can still be far away.

**Performance inside and outside (`applicability_performance`).** For each criterion (kNN Tanimoto distance, training feature range, leverage, Mahalanobis) and each of the test and external sets: n, RMSE with a molecule-level bootstrap interval, MAE, mean error and R², inside and outside, for all records and for records not seen in training. A group with fewer than 5 records is marked as too small and gets no R² or interval. This is a description, not a test: no significance is computed, R² depends on the spread of y within a group, several criteria on the same records are not independent, and an outside group with a lower error is possible and does not mean extrapolation is safe.

## Applicability domain and standardized matches (unreleased)

Like the evidence additions below, these sections only add new keys to audit.json and new paragraphs to the report. No existing number, key or default changes.

**kNN applicability domain (`applicability_domain_knn`).** One model-agnostic, distance-based criterion next to the existing min-max feature range check (which is unchanged). For each test and external molecule: the mean Tanimoto distance (1 - similarity) to its `ad_k` nearest training molecules (default 5, or fewer when the training set is smaller; `k_used` shows the value applied), on the Morgan fingerprint of `structural_neighbors` (radius 2, 2048 bits, chirality on). The threshold comes from the training set itself: the `ad_percentile`-th percentile (default 95) of the training molecules' own leave-one-out kNN distances. It is a data-derived default and not a regulatory threshold; by construction about 5% of training molecules lie outside it. Command line: `--ad-k`, `--ad-percentile`. The output has the threshold, the per-set number and share inside/outside, a per-record list (`row`, `record_id` if present, `knn_distance`, `inside`, `abs_residual`) and, where recomputed predictions and measurements exist, the RMSE of the absolute residuals inside and outside with counts. When either group has fewer than 5 records the report says the groups are too small to compare. Limits: the result depends on the fingerprint, k and percentile and not on the model's own features; a molecule also present in training has distance 0; inside is not a proof of reliability and outside is not a proof of error; fewer than 10 usable training structures make the threshold very uncertain (`small_training_set`). With fewer than two readable training structures the section is skipped. Cost is O(n_train^2) similarity evaluations.
**Matches after standardization only (`standardized_matches`).** By default records stay separate: the overlap check, the replicate check and every score still use the canonical isomeric SMILES. In addition, each record is standardized (largest fragment kept, i.e. salts and solvents stripped; charges neutralized; RDKit canonical tautomer) and records that become identical although their original canonical SMILES differ are listed as groups flagged `match_after_standardization_only`. Groups can lie across training, test and external sets (`scope: cross_set`) or inside one set (`within_set`). Each group has the rows, `record_id` values (if the CSV has them), measured values, spread (max - min, same tolerance as `replicate_tol`) and, per member, whether standardization changed it. Exact duplicates alone are not listed (the existing checks cover them); stereo-only differences are not merged because the standardized key keeps stereo marks. Nothing is deleted, merged or averaged. Records with an unreadable structure or a failed standardization are skipped and counted (`n_unreadable_structures`, `n_standardization_failed` with rows). Cost: one standardization per distinct structure; tautomer canonicalization is the slow step, so enumeration is capped per molecule at 200 tautomers and 500 transforms (`settings`; RDKit defaults are 1000). Records whose cap was reached are counted in `n_tautomer_cap_reached`: their canonical tautomer is the best found so far and may differ from that of the same compound drawn differently. Limits: the largest-fragment rule can choose the wrong component of an unusual mixture; canonical tautomers are an RDKit heuristic and can alter stereo marks; a large spread may come from different salt forms, assays or conditions.

## Activity cliffs (unreleased)

**Activity cliffs (`activity_cliffs`).** Pairs of structurally similar molecules whose measured values differ a lot. A pair is a cliff when the Tanimoto similarity (the same Morgan radius 2, 2048-bit, chirality-aware fingerprint as the neighbour and kNN checks) is at least `cliff_similarity` and the absolute difference of the measured values is at least `cliff_delta`. Defaults: 0.85 and 1.0; set them with `cliff_similarity` / `cliff_delta` in `doqsh.audit` or `--cliff-similarity` / `--cliff-delta` on the command line (validated before anything runs). 1.0 is a 10-fold difference only for log-scale targets such as pIC50 or logS; both defaults are adjustable and not scientific thresholds. Pairs are formed inside the training, test and external sets and between training and test, and training and external (not test against external). Only records with a point value are compared; inequality records (`relation` other than `=`) are counted and never compared. Rows with `w = 0` are not compared either: masked training rows are left out, masked test and external rows count as `without_point_value`. Pairs with the same canonical SMILES are the replicates of `replicate_measurements`; they are excluded here and counted (`n_exact_structure_pairs_excluded`). Pairs with identical fingerprints but different SMILES stay and carry `identical_fingerprint_different_smiles`.

*Consistency of target, measurement type and unit.* Two values are compared only when these are known to agree. Optional per-record columns are used when present: `target_id` (or `target`, `target_chembl_id`), `measurement_type` (or `standard_type`, `endpoint`) and `unit` (or `units`, `standard_units`); records are only paired when every available column is equal, and a record with a blank value in an available column is not compared. Inside one set, if the three dimensions are not all available, the single `y` column is assumed to be consistent and the scope is reported as `assumed_consistent_unverified`. Across sets this assumption is not made: without all three dimensions per record (a declared `--target-unit` counts for the unit only) the scopes `train_vs_test` and `train_vs_external` are `skipped` with the reason. The model card endpoint is free text and is not used for this check.

*What is reported.* Per scope the pairs examined and the cliff pairs; the pairs themselves (rows, `record_id`, similarity, both values, delta, predictions, scope), at most 200 sorted by delta, with `pairs_truncated`; and, where model predictions exist (recomputed predictions for test/external records; in-sample fitted values for training records, so those pairs are reported separately as `ordering_pairs_without_training_members`), the share of cliff pairs whose predicted order matches the measured order (ties count as not correct) and the RMSE on evaluation records inside cliff pairs against the others. Below 5 pairs or records the report says "too few" instead of a number. Cliffs are a limit on what a model can be expected to learn; they are not proof of model failure, and a correct ordering can be luck.

*Cost.* One pairwise pass with RDKit `BulkTanimotoSimilarity` per scope, O(n^2) in time and O(n) in memory. A scope is skipped, with the reason in audit.json, when a set has more than 20000 comparable records. The predictions-only audit (`doqsh predictions`) does not run this check.

## Audit evidence additions (unreleased)

These sections only add new keys to audit.json and new paragraphs to the report. No existing number, key or default changes. None of them is a compliance decision.

**Replicate and conflicting measurements (`replicate_measurements`).** Records with the same canonical isomeric SMILES (the key used by the overlap check) are grouped inside the training, test and external sets separately. For each group the rows, record IDs (if the CSV has `record_id`), measured values and the spread (max - min) are listed. Groups above the tolerance are flagged. The tolerance is `replicate_tol` in `doqsh.audit` or `--replicate-tol` on the command line; the default 0.5 is in the unit of `y` (log units for pIC50, logS and similar). It is a conservative default and not a scientific threshold: the right value depends on the assay. Inequality records (`relation` other than `=`) have no point value and are counted but not compared. Nothing is removed. The overlap check already lists matching row numbers across sets; `cross_set` adds the measured values of those matching records and their spread. Salt, tautomer and stereo-only differences are not merged, and a large spread may come from different assays or conditions rather than an error.
**Training fit (`training_fit`).** R², RMSE, MAE and mean error (prediction minus observation) on the training records, from the saved model's recomputed predictions and, separately, from any `y_pred` values the CSV has for training rows. The test/external RMSE and the difference to the training RMSE are shown beside them. This is goodness of fit (OECD principle 4): it shows how well the model reproduces the data it was fitted to and is not evidence of predictivity. If no training record has a readable structure and a point measurement, or in `--replay-only` mode, the section is skipped and says why. Training rows were not scored before this section (Q²LOO and the Roy scaling only used the training measurements).

**Reproducibility record (`reproducibility`).** Versions of Python, numpy, scikit-learn, RDKit, xgboost (null if not installed; it is only needed to export XGBoost models) and doqsh; the random seeds this run actually used (RMSE bootstrap always; SHAP and Y-scrambling only when they ran; estimators in the recipe with `random_state=None` are fitted with 42); the audit settings that change numbers; the SHA-256 of the data, model and model card (the digests the base audit already computes, reused); and the OS name, release and machine type. File names are base names only; no paths or host names are recorded. It helps repeat the run. It does not show that the numbers reproduce on another platform or library version.

**Baselines and residuals (`baseline_residual_diagnostics`).** On test and external records that have a measurement and a recomputed prediction: the RMSE of a training-mean baseline and of a nearest-training-neighbour baseline (the neighbour already listed in `structural_neighbors`), each next to the model RMSE on the same records with a plain "lower than / higher than / equal to" statement; the same for records not seen in training. Residuals are prediction minus observation: mean, SD, the correlation of the residual with the prediction (a trend), the correlation of the absolute residual with the prediction (a simple heteroscedasticity indicator), and the records with |residual| above 3 SD, with row numbers and `record_id`. Outliers are listed, not removed. These are reference points and descriptive diagnostics, not a validation. The word "baseline" in the SHAP check means something else: the mean prediction of the SHAP background.


## 0.3.0a9 · Three new checks

For IC₅₀, the reference CSV must contain endpoint=IC50, assay_id, unit (M, mM, uM/µM, nM, pM), relation and a positive measurement. In the input, y is given in pIC₅₀ units with the same assay_id and a suitable relation. Use `--reference source.csv --target-unit pIC50`. Each ID must map to a single measurement (ChEMBL activity_id in the example). Inequalities are reversed by the log transform. Targets marked as bounds are excluded from point metrics. The data integrity check does not verify the biological equivalence of protocols.

If every input record has a unique record_id, use `--fit-manifest events.json` to check which records entered the scaler or feature selection. JSON example: `[{"stage":"SelectKBest","fit_ids":["train-1","train-2"]}]`. Only the reported fit events and the held-out split are examined. Without a log, the absence of leakage is not verified.

For every test/external molecule, the nearest training neighbour and its Morgan–Tanimoto similarity are in audit.json. If the CSV has lower, upper and nominal columns, coverage and width are computed per split, for example for nominal=0.9. No universal threshold for the applicability domain and no guarantee of interval calibration is given. The repeat experiments are in [benchmarks/benchmark_three.py](../benchmarks/benchmark_three.py).

## 0.3.0a8 · Classical validation panel

The **Run all analyses** button in `doqsh-gui` and `doqsh audit` produce the same panel. Test and external sets are evaluated separately for the model and for the submitted predictions. The number of usable pairs can differ. A separate group of rows is also given for structures not seen in the training/test references. An external-set label is not evidence of independence.

- RMSEP = √(SSE/n), MAE, mean error in the prediction-minus-observation direction, and Lin's CCC are reported. CCC uses variance and covariance with an n denominator. Pearson r² need not equal 1−SSE/SST.
- For Q²F1 the denominator is the sum of squared deviations of the test observations from the training mean. Q²F2 uses the test mean, and Q²F3 uses the number of test records × the training variance (n denominator).
- Golbraikh–Tropsha version used: Q²LOO > 0.5; external Pearson r² > 0.6; in at least one direction (r²−r₀²)/r² < 0.1 together with 0.85 ≤ k ≤ 1.15 in the same direction; and |r₀²−r′₀²| < 0.3. k is in the observation = k × prediction direction. k′ is used in the reverse direction. r₀² is computed as the ratio of the residual squares of the line through the origin to the centred sum of squares of the relevant dependent variable. Passing a threshold alone is not scientific approval.
- For Roy, rₘ² = r²(1−√(r²−r₀²)) in both directions, plus the mean and absolute difference, are given raw and scaled. In the scaled version both prediction and observation are transformed with the minimum and range of the training observations. The Roy MAE class is given for all errors and also with the largest floor(n/20) absolute errors removed. The sample SD of the absolute errors is used. For a training response range R: good if MAE ≤ 0.1R and MAE+3SD ≤ 0.2R; bad if MAE > 0.15R or MAE+3SD > 0.25R; otherwise moderate. The trimmed result does not replace the main result.
- LOO uses training data only. The preprocessing and regression steps of the verified recipe are refit in each round. PRESS = sum of squared out-of-fold residuals, RMSECV = √(PRESS/n), Q²LOO = 1−PRESS/SST(training). At least three complete training rows and a non-constant target are required. If there are repeated molecules and at least two unique structures, an extra check leaves out all copies of the same molecule together. For large models this calculation needs as many refits as there are training rows. Earlier feature/hyperparameter searches are not repeated. Undefined metrics are not converted to zero.

References: [Golbraikh and Tropsha](https://pubmed.ncbi.nlm.nih.gov/11858635/), [Tropsha](https://doi.org/10.1002/minf.201000061), [Roy et al.](https://doi.org/10.1002/jcc.23231), [Lin](https://pubmed.ncbi.nlm.nih.gov/2720055/), [Consonni et al.](https://doi.org/10.1002/cem.1290).

## 0.3.0a7 · One-button scientific audit

Notebook installation: `%pip install .` from the root of the cloned repository. On the desktop, run `doqsh-gui` from a terminal. Choose the DoQSh JSON model and the CSV and press **Run all analyses**. If the fields are empty, the bundled ESOL example runs. The interface needs Tk. The same audit runs in the terminal with `doqsh demo`, with your own data via `doqsh audit data.csv --model model.json`, or in Python with `doqsh.audit("data.csv","model.json")`.

Scaffold cross-validation and Y-scrambling need the original training data and a supported training recipe. For suitable sklearn regressors, export_model adds this recipe to the model. The known recipe of an older model can be passed with `--training-recipe recipe.json`. Example linear regression recipe:

```json
{"estimator":"LinearRegression","params":{},"scaler":null}
```

If the same predictions cannot be reproduced on the original training records, this test is skipped. At most five scaffold folds, training-data permutations and out-of-fold RMSE are used. The default is 199 permutations (smallest p=0.005); it can be changed with `--permutations N` (smallest p = 1/(N+1)). The result does not cover past hyperparameter selection; row-wise permutation may be unsuitable for dependent observations from the same series or experiment.

SHAP is computed analytically for linear models, and over all feature subsets for other models with at most eight features. The background contains at most 16 training records and the explanation at most 32 evaluation records (seed 42). Feature ranges are only a rough indicator of the chemical domain. SHAP is not mechanistic evidence. The relation to the [OECD QAF](https://doi.org/10.1787/bbdac345-en) is reported; no formal compliance approval is given. Computed values and the reasons for skipped tests are in audit.json. Use `--replay-only` for the old prediction audit only.

## Source measurement audit

The command doqsh audit data.csv --model model.json --reference reference.csv --target-unit kcal/mol compares target values with a separate reference CSV. compound_id is required in the input. The reference columns must be compound_id, smiles, y, unit. Only kcal/mol and kJ/mol are supported. The declared unit belongs to the y column. For scoring, measurements and predictions must also be in the same unit. No automatic data correction is made. No decision is made if an ID has more than one reference. The measurement tolerance is set in the target unit with --target-atol. Checking against the same source does not prove the accuracy or independence of the original experiment.

## 0.3.0a6 · Extended replay

**Model format `doqsh-model-v2`.** Features can be chosen freely: the `descriptors` field accepts the `Descriptors.descList` names of the installed RDKit and `AromaticAtomFraction`; the `morgan` field adds a Morgan fingerprint with `radius`, `n_bits`, `counts` and `chirality`. The vector order is descriptors first, then bits. The optional `preprocess` (mean, scale) applies standardization. Supported estimators are defined as linear models (LinearRegression, Ridge, Lasso, ElasticNet, SGDRegressor, LinearSVR, etc.), SVR/NuSVR with an RBF kernel, and decision-tree ensembles (DecisionTree, RandomForest, ExtraTrees, GradientBoosting, and XGBoost `XGBRegressor` with the optional `xgboost` extra). Trees split on float32 input, as in sklearn. The model file is never opened as code; only numbers are read. The three earlier formats (`doqsh-linear-v1`, `doqsh-walters-esol-v1`, `doqsh-scaled-rbf-svr-v1`) are still supported unchanged.

```python
import doqsh
features = {"descriptors": ["MolLogP", "TPSA"], "morgan": {"radius": 2, "n_bits": 2048, "counts": True}}
X, valid = doqsh.featurize(train_smiles, features)          # train on the same features
model.fit(X[valid], y[valid])                              # single regressor or StandardScaler + regressor
doqsh.export_model(model, features, "model.json", check_smiles=test_smiles)
```

Before writing, `export_model` compares the sklearn predictions with the DoQSh calculation; if the difference exceeds 1e-6 the file is not written. It never overwrites an existing file. Other sklearn models (KNN, GP, HistGradientBoosting, neural networks) and target transformations are not supported in this version.

**XGBoost.** Install the extra with `python -m pip install ".[xgboost]"`; it is needed only to export. `export_model` accepts an `XGBRegressor` (alone or after a `StandardScaler`) trained with `objective="reg:squarederror"`, `booster="gbtree"` and the default `missing=numpy.nan`; other objectives, dart/gblinear, categorical splits and multi-output models are rejected. The trees are read from the booster's JSON model and written as a `tree_ensemble`: XGBoost's `x < threshold` split on float32 values is stored as the equivalent `x <= threshold` with the next lower float32 threshold, the direction for missing values is kept in `default_left`, `base_score` becomes `base`, and the tree outputs are added in float32 (`"accumulate": "float32"`) as XGBoost does. If early stopping was used, only the trees up to `best_iteration` are exported, matching `XGBRegressor.predict`. The written file is replayed and audited without xgboost. No training recipe is recorded, and XGBoost is not among the model classes doqsh can retrain (LinearRegression, Ridge, Lasso, ElasticNet, SVR, NuSVR, RandomForestRegressor, ExtraTreesRegressor, GradientBoostingRegressor, DecisionTreeRegressor). LOO and Y-randomization are therefore not run for XGBoost models, and passing `--training-recipe` does not change that: the audit reports the skip as an unsupported model class, not as a missing recipe.

**RDKit version.** `export_model` and the bundled build scripts write `rdkit_version` into the model. The report compares this value with the installed version: same version, version mismatch or no version recorded. On a mismatch or a missing record, the report notes that out-of-tolerance predictions may stem from a version change in descriptor calculation. The bundled ESOL example model has no version record; the report shows this as "No version recorded".

**Unreadable structures.** Unreadable or empty SMILES no longer stop the audit. A training record is left out of the overlap comparison and its row number is reported. An evaluation record is marked in `records.csv` with `replay_status=unreadable_structure` and `comparison=not_replayed`. Records whose descriptors cannot be computed or are not finite are set apart as `feature_error`. These records are excluded from scores; the CSV and model scores still cover the same record pairs. The coverage line shows the counts of unreadable and non-recomputed records.

## Earlier alpha version (0.3.0a5)

In a notebook, run `%pip install .` from the root of the cloned repository. The new version compares CSV and model scores on the same scorable records. Counts of missing/invalid predictions and targets are shown separately. For each evaluation record, the prediction differences and the matching training/test records are in `records.csv`. The optional `source_id` column lets you compare publication or experiment IDs. Empty IDs do not count as a shared source. For the external set, the score on structures seen in neither training nor test is reported separately.

```python
from doqsh import demo, audit
report = demo()
# With your own data: report = audit("data.csv", "model.json")
```

Terminal use: `doqsh demo` or `doqsh audit data.csv --model model.json`. This version was not published to PyPI. The earlier QSAR-Inspector interface is kept separately.

**Non-linear models.** The new doqsh-scaled-rbf-svr-v1 format replays using four RDKit features, training means and scales, standardized support vectors, dual coefficients, gamma and the intercept. The doqsh-walters-esol-v1 format for Walters–ESOL is also supported. [benchmarks/benchmark_freesolv.py](../benchmarks/benchmark_freesolv.py) is the experiment script.

**Linear model.** DoQSh alpha reruns a linear regression in the `doqsh-linear-v1` JSON format. The fields are `format`, `features`, `coefficients`, `intercept`. The raw RDKit feature order must be exactly MolWt, MolLogP, TPSA, NumRotatableBonds. The prediction is the intercept plus the sum of the four features multiplied by their coefficients. No scaling or other preprocessing is added automatically. ONNX and pickle are not supported. The earlier API for general declaration/prediction audits is described below.

**Example.** The [ESOL source](https://github.com/deepchem/deepchem/blob/master/datasets/delaney-processed.csv) contains experimental solubility measurements. Of 180 unique molecules selected with a fixed seed, 140 are for training and 40 for testing. For the audit test, five training records were also copied into the test set. The training script writes independent scikit-learn predictions to the CSV. The model and data are in the package. This is not a performance ranking or external validation. To regenerate the files, run `python benchmarks/build_esol_demo.py delaney-processed.csv src/doqsh/example` with the source CSV. The SHA-256 digest of the DeepChem source file is in the example model card.

**Output.** The score from the CSV predictions, the score reproduced from the model and the score on structures not seen in training are shown separately. Rows without a finite target or prediction are excluded from the relevant score. The default absolute tolerance for the prediction comparison is 1e-6. The report gives the training row number for every overlapping record. The inputs are the declared splits; hidden training data, salt/tautomer equivalence, source independence and the model's actual training history are not verified.

## Earlier QSAR-Inspector version

## Notebook and pip installation

In a notebook, run `%pip install .` from the root of the cloned repository; in a terminal, `python -m pip install .`. A single call then produces an HTML report with a JSON file next to it.

```python
from qsar_inspector import inspect_model, demo
demo()  # Synthetic example bundled with the package
report = inspect_model("data.csv", "model.bin", metadata="model_card.json")
```

The model card is optional. The terminal equivalents are `qsar-inspector demo` and `qsar-inspector audit data.csv model.bin`. The model file is only fingerprinted (SHA-256) and is never loaded or run, so ONNX, pickle and other formats are not supported for replay. The predictions come from the CSV `y_pred` column. To refit, add `estimator=training_pipeline` to the same call (optionally `permutations=N`; default 199). This object must be a cloneable scikit-learn regression pipeline that accepts a one-dimensional array of raw SMILES and contains all preprocessing. Fix the seeds of random steps. The software refits the model only on training records in at most five scaffold folds, and compares the RMSE in the same folds against permuted targets. Hyperparameter selection is not repeated automatically. If there are dependent observations, a row-wise permutation test may be unsuitable.

It produces a local, traceable audit report for an existing regression model. No training is done. To choose the CSV, model and optional model card, run the command below in the project folder. Python, RDKit and Tk (for the graphical interface) are required.

```powershell
python audit_gui.py
```

Example command-line use (the output folder must be new)

```powershell
python audit_model.py examples/demo.csv examples/demo_model.json demo-report --metadata examples/demo_card.json
python -m unittest -v tests.legacy.test_audit
```

The UTF-8 CSV columns must be `smiles,split,y,y_pred`. Split labels take the values `train`, `test` and optionally `external`. Training predictions may be blank. At least one training row and one evaluation row are required. Performance is not computed with a missing target or prediction; the denominator is shown in the report. The external set is compared with both training and test records.

The model file can be in any format and only its SHA-256 digest is taken. The software does not produce predictions from this file or verify that the predictions in the CSV came from it. In the bundled example, measurements and predictions are synthetic. The model card is a JSON object. Optional text fields: endpoint, algorithm, standardization, y_randomization, applicability_domain, shap, mechanism, uncertainty, external_origin.

The HTML report and machine-readable JSON are written to the same folder. Structure and scaffold overlap are the first step of a leakage review. Leakage during preprocessing, use of the test set in hyperparameter selection and the independence of experimental sources cannot be determined from these inputs. In the first version, SHAP, Y-randomization and calibration are recorded only as declarations. SHAP is not a validation of a mechanistic interpretation.

## Scientific framework and scope

The [second edition of the OECD QAF](https://doi.org/10.1787/bbdac345-en) covers the assessment of models, predictions and results based on multiple predictions. This tool provides a preliminary review. It does not give formal approval. Reference points for comparison are [ProQSAR](https://doi.org/10.1186/s13321-026-01175-9) for model development and validation workflows and [puqsar](https://github.com/Merck/puqsar) for uncertainty methods.

The tool in the pilot folder trains its own random forest model. Its results are not used as validation evidence for the uploaded model.

## Suggested work order for the next version

Week 1: Agree the data contract, endpoint, unit, measurement source and model training history with the researcher.
Week 2: Source/publication overlap, salt and tautomer policy, per-ID record listing.
Week 3: Reproduce predictions for a supported model format; check feature order and the preprocessing chain.
Week 4: If a training protocol is available, Y-randomization and scaffold-based revalidation. Data domain and domain coverage of test samples.
Weeks 5–6: Calibration and external-set evidence, comparison with expert assessment, false-alarm analysis and a versioned report.
