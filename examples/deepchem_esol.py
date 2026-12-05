"""Train and replay a small ESOL regression model. Run from a source checkout."""
import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import platform

import deepchem as dc
import numpy as np
import rdkit
import sklearn
from rdkit import Chem
from sklearn.ensemble import RandomForestRegressor

from doqsh import audit_deepchem


def environment(graph):
    """Library versions; RMSEP can shift slightly between them, record matching should not."""
    versions = {"python": platform.python_version(), "numpy": np.__version__,
                "scikit-learn": sklearn.__version__, "rdkit": rdkit.__version__,
                "deepchem": dc.__version__}
    if graph:
        import torch
        versions["torch"] = torch.__version__
    return versions


def run(output, graph=False):
    source = Path(__file__).resolve().parents[1]/"outputs/DoQSh-benchmark/source/delaney.csv"
    unique = {}
    with source.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            mol = Chem.MolFromSmiles(row["SMILES"])
            if mol is not None and mol.GetNumBonds():
                key = Chem.MolToSmiles(mol)
                unique.setdefault(key, float(row["measured log(solubility:mol/L)"]))
    keys = sorted(unique)
    smiles = [keys[i] for i in np.random.default_rng(17).permutation(len(keys))[:80]]
    y = np.array([unique[key] for key in smiles]).reshape(-1,1)
    with TemporaryDirectory() as tmp:
        if graph:
            import torch
            from deepchem.models.torch_models.dmpnn import DMPNNModel
            torch.manual_seed(17)
            torch.set_num_threads(1)
            feat = dc.feat.DMPNNFeaturizer()
            model = DMPNNModel(mode="regression", n_tasks=1, batch_size=8, enc_hidden=32,
                               ffn_hidden=32, model_dir=tmp, device=torch.device("cpu"))
        else:
            feat = dc.feat.CircularFingerprint(size=128)
            model = dc.models.SklearnModel(RandomForestRegressor(n_estimators=24, random_state=17), model_dir=tmp)
        X = feat.featurize(smiles)
        ds = dc.data.NumpyDataset(X, y, ids=smiles)
        train = ds.select(np.arange(64))
        norm = dc.trans.NormalizationTransformer(transform_y=True, dataset=train)
        model.fit(norm.transform(train), **({"nb_epoch":2} if graph else {}))
        submitted = np.asarray(model.predict(ds, transformers=[norm])).reshape(80)
        output = Path(output)
        output.mkdir(parents=True, exist_ok=False)
        data = output/"esol.csv"
        with data.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["smiles","split","y","y_pred"])
            for i, smi in enumerate(smiles):
                w.writerow([smi, "train" if i < 64 else "test", y[i,0], submitted[i]])
        page = audit_deepchem(model, feat, data, transformers=[norm], output=output/"audit", atol=1e-4)
        result = json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        if result["comparison"]["mismatches"] or result["comparison"]["n"] != len(smiles):
            raise RuntimeError("Replay disagrees with DeepChem's reference predictions.")
        print(page, result["comparison"], "test RMSEP", result["classical"]["test"]["rmsep"])
        with data.open(encoding="utf-8", newline="") as f:
            control = list(csv.reader(f))
        control[65][3] = float(control[65][3]) + 1  # first test row, CSV record 66
        altered = output/"altered.csv"
        with altered.open("w", encoding="utf-8", newline="") as f:
            csv.writer(f).writerows(control)
        control_page = audit_deepchem(model, feat, altered, transformers=[norm],
                                      output=output/"control", atol=1e-4)
        check = json.loads(control_page.with_name("audit.json").read_text(encoding="utf-8"))
        flagged = [r["row"] for r in check["records"] if r["mismatch"]]
        if flagged != [66]:
            raise RuntimeError("DoQSh did not identify exactly the altered prediction.")
        # Same fields as docs/deepchem-esol-results.json, plus the library versions used.
        label = "DeepChem " + type(model).__name__
        summary = {label: dict(adapter=result["adapter"], data_sha256=result["inputs"]["data"]["sha256"],
                               counts=result["counts"], clean=result["comparison"], altered=check["comparison"],
                               flagged_records=flagged, test_rmsep_logS=result["classical"]["test"]["rmsep"],
                               environment=environment(graph))}
        (output/"results.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("--graph", action="store_true")
    args = parser.parse_args()
    run(args.output, args.graph)
