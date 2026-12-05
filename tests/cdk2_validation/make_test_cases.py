"""Build three QSAR test cases (two clean, one with deliberate leakage) for the DoQSh audit tool.

Usage: python make_test_cases.py CDK2_CSV NEW_OUTPUT_DIR
Source: cdk2_qsar/cdk2_ic50.csv (ChEMBL pIC50 values already in this workspace). No values are invented.
Each case folder gets data.csv, model.json, fit_manifest.json, card.json; answer_key.json lists what is planted.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupShuffleSplit, train_test_split
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

import doqsh

FEAT = {"descriptors": ["MolWt", "MolLogP", "TPSA", "NumRotatableBonds", "NumHDonors", "NumHAcceptors"]}
SEED = 42


def load(path):
    rows, seen = [], set()
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            m = Chem.MolFromSmiles(r["SMILES"])
            if m is None or not m.GetNumAtoms():
                continue
            key = Chem.MolToSmiles(m)
            if key in seen:  # one record per structure, so duplicates below are deliberate
                continue
            seen.add(key)
            rows.append(dict(id=r["ID"], smiles=key, y=float(r["pIC50"]), scaffold=MurckoScaffoldSmiles(mol=m) or "acyclic"))
    return rows


def write_case(d, rows, model, pred, feats_card, answer, fit_events):
    d.mkdir(parents=True, exist_ok=False)
    doqsh.export_model(model, FEAT, d / "model.json", check_smiles=[r["smiles"] for r in rows if r["split"] != "train"])
    with (d / "data.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["record_id", "smiles", "split", "y", "y_pred"])
        for r, p in zip(rows, pred):
            w.writerow([r["record_id"], r["smiles"], r["split"], r["y"], "" if r["split"] == "train" else float(p)])
    (d / "fit_manifest.json").write_text(json.dumps(fit_events, indent=2), encoding="utf-8")
    (d / "card.json").write_text(json.dumps(feats_card, indent=2, ensure_ascii=False), encoding="utf-8")
    (d / "answer_key.json").write_text(json.dumps(answer, indent=2, ensure_ascii=False), encoding="utf-8")


def tag(rows, train_idx, test_idx, prefix):
    out = []
    for n, i in enumerate(list(train_idx) + list(test_idx)):
        r = dict(rows[i])
        r["split"] = "train" if n < len(train_idx) else "test"
        r["record_id"] = f"{prefix}-{n}"
        out.append(r)
    return out


def matrix(rows):
    X, valid = doqsh.featurize([r["smiles"] for r in rows], FEAT)
    assert valid.all()
    return X


def run(src, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    rows = load(src)
    base = np.arange(len(rows))
    scaf = np.array([r["scaffold"] for r in rows])
    card = lambda algo: dict(endpoint="CDK2 pIC50 (ChEMBL)", algorithm=algo,
                             source="cdk2_qsar/cdk2_ic50.csv", standardization="RDKit kanonik SMILES, yinelenen yapılar atıldı")

    # 1) clean, scaffold split, Ridge. Everything fitted on training rows only.
    tr, te = next(GroupShuffleSplit(1, test_size=.2, random_state=SEED).split(base, groups=scaf))
    a = tag(rows, tr, te, "A")
    X = matrix(a)
    itr = [i for i, r in enumerate(a) if r["split"] == "train"]
    est = make_pipeline(StandardScaler(), Ridge(alpha=1.0)).fit(X[itr], [a[i]["y"] for i in itr])
    write_case(out / "A_temiz_iskelet_ridge", a, est, est.predict(X), card("StandardScaler + Ridge, iskelet bölmesi"),
               dict(leakage=False, planted=[], note="Ölçekleyici ve model yalnız eğitim kayıtlarında fit edildi; eğitim/test iskelet kümeleri ayrık."),
               [dict(stage="StandardScaler", fit_ids=[a[i]["record_id"] for i in itr]),
                dict(stage="Ridge", fit_ids=[a[i]["record_id"] for i in itr])])

    # 2) clean but optimistic: random split, RBF-SVR, no overlap of structures (analogue series may still be shared).
    tr, te = train_test_split(base, test_size=.2, random_state=SEED)
    b = tag(rows, tr, te, "B")
    X = matrix(b)
    itr = [i for i, r in enumerate(b) if r["split"] == "train"]
    est = make_pipeline(StandardScaler(), SVR(C=5.0, gamma=.1, epsilon=.1)).fit(X[itr], [b[i]["y"] for i in itr])
    write_case(out / "B_temiz_rastgele_svr", b, est, est.predict(X), card("StandardScaler + RBF-SVR, rastgele bölme"),
               dict(leakage=False, planted=[], note="Yapı sızıntısı yok. Rastgele bölme analog seriler yüzünden iyimser olabilir; bu bir veri sızıntısı değil, bölme stratejisi uyarısıdır."),
               [dict(stage="StandardScaler", fit_ids=[b[i]["record_id"] for i in itr]),
                dict(stage="SVR", fit_ids=[b[i]["record_id"] for i in itr])])

    # 3) leaky: (a) scaler fitted on train+test, (b) 25 test structures also copied into train, (c) SVR fitted on rows incl. test.
    tr, te = train_test_split(base, test_size=.2, random_state=SEED)
    c = tag(rows, tr, te, "C")
    X = matrix(c)
    itr = [i for i, r in enumerate(c) if r["split"] == "train"]
    ite = [i for i, r in enumerate(c) if r["split"] == "test"]
    rng = np.random.default_rng(SEED)
    dup = sorted(rng.choice(ite, 25, replace=False).tolist())
    dup_rows = []
    for n, i in enumerate(dup):
        r = dict(c[i]); r["split"] = "train"; r["record_id"] = f"C-dup-{n}"; dup_rows.append(r)
    c_all = [r for r in c if r["split"] == "train"] + dup_rows + [r for r in c if r["split"] == "test"]
    Xa = matrix(c_all)
    fit_idx = [i for i, r in enumerate(c_all) if r["split"] == "train"]
    test_ids = [r["record_id"] for r in c_all if r["split"] == "test"]
    scaler = StandardScaler().fit(Xa)  # leak 1: scaler sees the held-out rows
    svr = SVR(C=5.0, gamma=.1, epsilon=.1).fit(scaler.transform(Xa[fit_idx]), [c_all[i]["y"] for i in fit_idx])  # leak 2: duplicates in train
    est = make_pipeline(scaler, svr)
    write_case(out / "C_sizinti_svr", c_all, est, est.predict(Xa), card("StandardScaler + RBF-SVR (iddia: yalnız eğitimde fit)"),
               dict(leakage=True,
                    planted=[dict(type="structure_overlap", detail="25 test yapısı eğitim kümesine de kopyalandı (record_id C-dup-*)", n=25),
                             dict(type="preprocessing_leakage", detail="StandardScaler eğitim+test üzerinde fit edildi; fit_manifest bunu bildirir", n=len(test_ids))],
                    note="Beklenen: yapı örtüşmesi 25, fit_manifest 'leakage' durumu, sızıntılı test skoru temiz vakalardan iyimser."),
               [dict(stage="StandardScaler", fit_ids=[r["record_id"] for r in c_all]),
                dict(stage="SVR", fit_ids=[c_all[i]["record_id"] for i in fit_idx])])
    print("hazir:", out)


if __name__ == "__main__":
    run(*sys.argv[1:])
