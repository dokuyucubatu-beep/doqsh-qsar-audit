"""Rebuild the five example models, then audit each one with DoQSh.

Usage (from anywhere, inside an environment with doqsh, xgboost installed):

    python run_all.py [OUTPUT_DIR] [model_name ...]

OUTPUT_DIR defaults to ./rebuilt next to this script. Model and data files
are rewritten into OUTPUT_DIR/models, audits into OUTPUT_DIR/audits/<name>.
Data come only from files in this repository (ESOL example, CDK2 pIC50 table).
"""
import csv, json, shutil, sys, time
from pathlib import Path

import numpy as np
import doqsh
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from xgboost import XGBRegressor

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
args = sys.argv[1:]
OUT = Path(args[0]).resolve() if args else HERE / "rebuilt"
only = set(args[1:])
(OUT / "models").mkdir(parents=True, exist_ok=True)


def read(p):
    with open(p, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


# --- data -----------------------------------------------------------------
esol = read(REPO / "src/doqsh/example/data.csv")
rng = np.random.default_rng(7)
# ESOL: 140 train / 30 test / 15 external (15 of the 45 test rows moved to external)
test_idx = [i for i, r in enumerate(esol) if r["split"] == "test"]
ext = set(rng.choice(test_idx, 15, replace=False).tolist())
dsA = [dict(smiles=r["smiles"], split="external" if i in ext else r["split"], y=r["y"])
       for i, r in enumerate(esol)]
# CDK2: 700 random records, 450 train / 130 test / 120 external
cdk = read(REPO / "tests/cdk2_validation/source/cdk2_ic50.csv")
sel = rng.choice(len(cdk), 700, replace=False)
dsB = []
for k, i in enumerate(sel):
    sp = "train" if k < 450 else "test" if k < 580 else "external"
    dsB.append(dict(smiles=cdk[i]["SMILES"], split=sp, y=cdk[i]["pIC50"]))

DESC = {"descriptors": ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors",
                        "NumRotatableBonds", "AromaticAtomFraction"]}
MORGAN = {"morgan": {"radius": 2, "n_bits": 512, "counts": True}}
MIX = {"descriptors": ["MolLogP", "TPSA", "MolWt"], "morgan": {"radius": 2, "n_bits": 256}}
CASES = [
    ("m1_ridge_desc_esol", dsA, DESC, make_pipeline(StandardScaler(), Ridge(alpha=1.0))),
    ("m2_rf_morgan_esol", dsA, MORGAN, RandomForestRegressor(n_estimators=100, random_state=0)),
    ("m3_gbr_mix_cdk2", dsB, MIX, GradientBoostingRegressor(n_estimators=150, max_depth=3, random_state=0)),
    ("m4_svr_desc_cdk2", dsB, DESC, make_pipeline(StandardScaler(), SVR(C=3.0, gamma="scale"))),
    ("m5_xgb_morgan_cdk2", dsB, MORGAN, XGBRegressor(n_estimators=120, max_depth=4, learning_rate=0.1,
                                                     objective="reg:squarederror", random_state=0)),
]

# --- fit, export, audit -----------------------------------------------------
for name, ds, feats, est in CASES:
    if only and name not in only:
        continue
    tr = [r for r in ds if r["split"] == "train"]
    X, ok = doqsh.featurize([r["smiles"] for r in tr], feats)
    est.fit(X[ok], np.array([float(r["y"]) for r, o in zip(tr, ok) if o]))
    mp = OUT / "models" / f"{name}.json"
    doqsh.export_model(est, feats, mp, check_smiles=[r["smiles"] for r in ds])
    Xa, oka = doqsh.featurize([r["smiles"] for r in ds], feats)
    pred = np.full(len(ds), np.nan)
    pred[oka] = est.predict(Xa[oka])
    dp = OUT / "models" / f"{name}.csv"
    with dp.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["smiles", "split", "y", "y_pred"])
        for r, p in zip(ds, pred):
            w.writerow([r["smiles"], r["split"], r["y"],
                        "" if r["split"] == "train" or np.isnan(p) else repr(float(p))])
    od = OUT / "audits" / name
    if od.exists():
        shutil.rmtree(od)
    t = time.time()
    doqsh.audit(dp, mp, output=od)
    print(json.dumps({"name": name, "seconds": round(time.time() - t, 1)}), flush=True)
