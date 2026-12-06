# DeepChem regression audit

## If you have a prediction table

Install from the repository root with `python -m pip install .`. DeepChem, PyTorch and a model file are not needed.

```csv
smiles,split,y,y_pred
CC,train,-1.0,-1.1
CCO,test,0.4,0.3
```

```bash
doqsh predictions predictions.csv --output report
```

The `split` field can be `train`, `test` or `external`. Do not label a validation set used during training and model selection as an independent external test. Each CSV represents a single continuous endpoint and a single unit of measure. The measurement and the submitted prediction must be in the same, original unit. A blank measurement or prediction is not scored. A zero in the optional `w` field masks the measurement. If there is no `w` column or the cell is blank, the weight counts as 1. Records with positive weight are scored with equal weight. Structural overlap is examined for records without a measurement too.

## If a trained DeepChem model is open

Install in a Python 3.11 environment with `python -m pip install ".[deepchem]"`. Any extra computational libraries the model uses must be installed in the same environment.

```python
from doqsh import audit_deepchem

page = audit_deepchem(
    model, featurizer, "predictions.csv", output="replay-report",
    task=0, transformers=target_transformers, atol=1e-4,
)
```

Pass the featurizer you used in training and the fitted target transformers, in the same order. If there is no target transformation, leave out `transformers`. `y` in the CSV is the measurement for the selected task in its original unit. If `y_pred` is given, it is compared record by record with the recomputed values. If not, the model's computed predictions are scored against the measurements. This path calls a model the user trusts that is already loaded in memory. It does not verify the identity of checkpoint files or the training history. Workflows that transform features separately, classification and uncertainty outputs are outside the scope of this version.

`report.html` contains the main findings, `audit.json` the classical metrics, and `records.csv` the measurement, submitted prediction, recomputed prediction and difference for each input record. Row numbers count the header as 1. LOO, Y-scrambling, SHAP, scaffold-based cross-validation and uncertainty calibration are not run in these two input paths.

## Reproducible ESOL example

```bash
python examples/deepchem_esol.py --output esol-rf
python -m pip install torch torch-geometric
python examples/deepchem_esol.py --graph --output esol-graph
```

The script uses 80 distinct structures selected from the [Delaney solubility measurements in the repository](../outputs/DoQSh-benchmark/source/delaney.csv). Training and target normalization are done on 64 structures split off with the same fixed seed. The remaining 16 structures are for testing. The first command uses a DeepChem random forest wrapper, the second a directed message-passing graph neural network (D-MPNN). The script first compares all predictions, then shifts the first test prediction by one logS unit and checks that only that record is flagged. The two-epoch graph training is an integration test. It must not be used for model selection or for claims of generalization to new molecules.

The [saved results of the example audit](deepchem-esol-results.json) show that for both models 80 of 80 predictions agreed with the reference within an absolute tolerance of 0.0001 logS. In the modified table only record 66 was flagged for both models. On the sixteen test molecules, RMSEP was 1.826 logS for the random forest and 2.328 logS for the D-MPNN.

The script writes the same fields, plus the Python, NumPy, scikit-learn, RDKit and DeepChem versions used, to `results.json` in the output folder. With different library versions the RMSEP and the `esol.csv` digest (SHA-256) can change slightly; for example, with scikit-learn 1.9.1 and RDKit 2026.09.1 the random forest RMSEP was 1.794. The record-matching result, that is, all 80 predictions agreeing within tolerance and only record 66 being flagged, should stay the same regardless of version. The values above are from the author's own run.

References include the [DeepChem 2.8 model API](https://deepchem.readthedocs.io/en/2.8.0/api_reference/models.html), the [terms of the data sources](KAYNAKLAR.md) and, for the DeepChem workflow used, [Kassis et al., Scientific Agent Skills (2026)](https://arxiv.org/abs/2609.00065).
