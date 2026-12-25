"""Independent validation of the three test cases. Does NOT import doqsh or audit_model.

Reads only data.csv, model.json, fit_manifest.json of each case. Descriptors are recomputed directly
with RDKit, models are refitted with scikit-learn, metrics are written out from their definitions.
Usage: python independent_validation.py CASES_DIR
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, inchi, rdFingerprintGenerator
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.svm import SVR

NAMES = ["MolWt", "MolLogP", "TPSA", "NumRotatableBonds", "NumHDonors", "NumHAcceptors"]
RECIPES = {"A": lambda: make_pipeline(StandardScaler(), Ridge(alpha=1.0)),
           "B": lambda: make_pipeline(StandardScaler(), SVR(C=5.0, gamma=.1, epsilon=.1)),
           "C": lambda: make_pipeline(StandardScaler(), SVR(C=5.0, gamma=.1, epsilon=.1))}


def r2(y, p):
    return float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2))


def metrics(y, p, ytrain):
    y, p = np.asarray(y, float), np.asarray(p, float)
    sse = np.sum((y - p) ** 2)
    ccc = 2 * np.cov(y, p, bias=True)[0, 1] / (y.var() + p.var() + (y.mean() - p.mean()) ** 2)
    return dict(n=len(y), rmse=float(np.sqrt(sse / len(y))), mae=float(np.mean(abs(y - p))),
                pearson_r2=float(np.corrcoef(y, p)[0, 1] ** 2), r2_testmean=r2(y, p),
                q2_f1=float(1 - sse / np.sum((y - ytrain.mean()) ** 2)),
                q2_f3=float(1 - (sse / len(y)) / ytrain.var()), ccc=float(ccc))


def run_case(d):
    rows = list(csv.DictReader((d / "data.csv").open(encoding="utf-8")))
    spec = json.loads((d / "model.json").read_text(encoding="utf-8"))
    manifest = json.loads((d / "fit_manifest.json").read_text(encoding="utf-8"))
    mols = [Chem.MolFromSmiles(r["smiles"]) for r in rows]
    X = np.array([[getattr(Descriptors, n)(m) for n in NAMES] for m in mols])
    y = np.array([float(r["y"]) for r in rows])
    split = np.array([r["split"] for r in rows])
    ids = [r["record_id"] for r in rows]
    tr, te = np.flatnonzero(split == "train"), np.flatnonzero(split == "test")
    pred = np.array([float(rows[i]["y_pred"]) for i in te])
    out = dict(case=d.name, n_train=len(tr), n_test=len(te))
    # 1. structure overlap, by InChIKey (different identity than SMILES strings)
    key = [inchi.MolToInchiKey(m) for m in mols]
    skeleton = [k.split("-")[0] for k in key]  # connectivity layer: ignores stereo/isotopes
    trk, trs = set(key[i] for i in tr), set(skeleton[i] for i in tr)
    out["overlap_inchikey"] = sorted(int(i) for i in te if key[i] in trk)
    out["overlap_connectivity"] = sorted(int(i) for i in te if skeleton[i] in trs)
    out["overlap_n"] = len(out["overlap_inchikey"])
    out["overlap_n_connectivity"] = len(out["overlap_connectivity"])
    scaf = np.array([MurckoScaffoldSmiles(mol=m) or "acyclic" for m in mols])
    out["scaffold_overlap_test_records"] = int(sum(scaf[i] in set(scaf[tr]) for i in te))
    # 2. submitted-prediction metrics, with and without the overlapping records
    out["submitted_all"] = metrics(y[te], pred, y[tr])
    keep = [j for j, i in enumerate(te) if i not in set(out["overlap_inchikey"])]
    out["submitted_no_overlap"] = metrics(y[te][keep], pred[keep], y[tr])
    # 3. does model.json reproduce the submitted predictions? (own replay of the preprocess + estimator)
    mean, scale = np.array(spec["preprocess"]["mean"]), np.array(spec["preprocess"]["scale"])
    Z = (X - mean) / scale
    est = spec["estimator"]
    if est["type"] == "linear":
        rep = Z @ np.array(est["coefficients"]) + est["intercept"]
    else:
        sv, dc = np.array(est["support_vectors"]), np.array(est["dual_coef"])
        rep = np.array([np.exp(-est["gamma"] * ((sv - z) ** 2).sum(1)) @ dc + est["intercept"] for z in Z])
    out["replay_max_abs_diff"] = float(np.max(abs(rep[te] - pred)))
    # 4. preprocessing leakage: where do the stored scaler statistics come from?
    for name, ix in [("train_only", tr), ("train_plus_test", np.r_[tr, te]), ("unique_all_rows", np.arange(len(y)))]:
        out[f"scaler_dev_{name}"] = float(max(np.max(abs(mean - X[ix].mean(0))),
                                              np.max(abs(scale - X[ix].std(0)))))
    # 5. fit manifest vs split labels
    lab = dict(zip(ids, split, strict=True))
    out["manifest"] = [dict(stage=e["stage"], n=len(e["fit_ids"]),
                            test_ids_in_fit=sum(lab[i] == "test" for i in e["fit_ids"])) for e in manifest]
    # 6. honest refit: same recipe, training rows only, duplicates of test structures removed
    ok = [i for i in tr if key[i] not in set(key[j] for j in te)]
    model = RECIPES[d.name[0]]().fit(X[ok], y[ok])
    out["honest_refit_no_overlap"] = metrics(y[te], model.predict(X[te]), y[ok])
    out["honest_refit_n_train"] = len(ok)
    # 7. scaffold-grouped 5-fold CV and y-scrambling on the (honest) training rows
    g = scaf[ok]
    folds = list(GroupKFold(5).split(X[ok], y[ok], g))
    def cv_rmse(resp):
        p = np.empty(len(ok))
        for a, b in folds:
            p[b] = RECIPES[d.name[0]]().fit(X[ok][a], resp[a]).predict(X[ok][b])
        return float(np.sqrt(np.mean((resp - p) ** 2)))
    yy = y[ok]
    obs = cv_rmse(yy)
    rng = np.random.default_rng(7)
    null = [cv_rmse(rng.permutation(yy)) for _ in range(19)]
    out["scaffold_cv_rmse"], out["scramble_median_rmse"] = obs, float(np.median(null))
    out["scramble_p"] = (1 + sum(v <= obs for v in null)) / 20
    # 8. nearest-neighbour Tanimoto (Morgan r2, 2048 bits, no chirality) and descriptor range
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [gen.GetFingerprint(m) for m in mols]
    sims = [max(DataStructs.BulkTanimotoSimilarity(fps[i], [fps[j] for j in tr])) for i in te]
    out["median_nn_tanimoto"] = float(np.median(sims))
    out["share_nn_ge_0.99"] = float(np.mean(np.array(sims) >= .99))
    lo, hi = X[tr].min(0), X[tr].max(0)
    out["outside_train_range"] = int(((X[te] < lo) | (X[te] > hi)).any(1).sum())
    return out


if __name__ == "__main__":
    root = Path(sys.argv[1])
    res = {}
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        res[d.name] = run_case(d)
        (d / "bagimsiz_dogrulama.json").write_text(json.dumps(res[d.name], indent=2), encoding="utf-8")
        print(d.name, "bitti", flush=True)
    (root / "bagimsiz_ozet.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
