"""Reproduce the FreeSolv controls with the installed DoQSh wheel."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors
import sklearn
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupShuffleSplit
from doqsh import audit

SHA = "2d13f095713bc39b85f85dd7b4e5483fbb12fc694bf253bb1d92a4c4d484f260"
NAMES = ["MolWt","MolLogP","TPSA","NumRotatableBonds"]

def run(src, dst):
    if hashlib.sha256(src.read_bytes()).hexdigest()!=SHA:
        raise ValueError("FreeSolv snapshot mismatch")
    raw = [[v.strip() for v in l.split(";")] for l in src.read_text(encoding="utf8").splitlines() if l.strip() and not l.startswith("#")]
    mols=[Chem.MolFromSmiles(row[1]) for row in raw]
    keys=[Chem.MolToSmiles(m) for m in mols]
    X=np.array([[getattr(Descriptors,n)(m) for n in NAMES] for m in mols])
    y=np.array([float(row[3]) for row in raw])
    tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(X,y,keys))
    assert set(keys[i] for i in tr).isdisjoint(keys[i] for i in te)
    pipe=make_pipeline(StandardScaler(),SVR(kernel="rbf",gamma=0.25,C=10,epsilon=0.1))
    pipe.fit(X[tr],y[tr])
    preds=pipe.predict(X[te])
    scale,svr=pipe.steps[0][1],pipe.steps[1][1]
    spec=dict(format="doqsh-scaled-rbf-svr-v1",features=NAMES,mean=scale.mean_.tolist(),
              scale=scale.scale_.tolist(),support_vectors=svr.support_vectors_.tolist(),
              dual_coef=svr.dual_coef_[0].tolist(),gamma=.25,intercept=float(svr.intercept_[0]),
              rdkit_version=rdBase.rdkitVersion)
    dst.mkdir(parents=True,exist_ok=False)
    def dump(file,obj):
        file.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf8")
    card=dst/"card.json"
    dump(card,dict(endpoint="Deneysel hidratasyon serbest enerjisi (kcal/mol).",algorithm="StandardScaler + RBF-SVR. Yalnızca eğitim kayıtlarında fit."))
    train=[[raw[i][1],"train",y[i],"",raw[i][0],raw[i][7]] for i in tr]
    test=[[raw[i][1],"test",y[i],float(v),raw[i][0],raw[i][7]] for i,v in zip(te,preds)]
    summary={}
    for case in ("clean","swapped_predictions","missing_prediction","train_duplicate","removed_scaling","wrong_feature_order","target_unit_only"):
        d=dst/case
        d.mkdir()
        rows=[row.copy() for row in test]
        model=spec.copy()
        if case=="swapped_predictions":
            rows[0][3],rows[1][3]=rows[1][3],rows[0][3]
        elif case=="missing_prediction":
            rows[0][3]=""
        elif case=="train_duplicate":
            rows.append([train[0][0],"test",train[0][2],float(pipe.predict(X[tr[:1]])[0]),train[0][4],train[0][5]])
        elif case=="removed_scaling":
            model.update(mean=[0]*4,scale=[1]*4)
        elif case=="wrong_feature_order":
            model["features"]=NAMES[::-1]
        elif case=="target_unit_only":
            for row in rows:
                row[2] *= 4.184
        dump(d/"model.json",model)
        with (d/"data.csv").open("w",encoding="utf8",newline="") as f:
            w=csv.writer(f)
            w.writerow(["smiles","split","y","y_pred","compound_id","source_id"])
            w.writerows(train+rows)
        try:
            page=audit(d/"data.csv",d/"model.json",output=d/"report",metadata=card,atol=1e-6)
        except ValueError as e:
            if case!="wrong_feature_order" or "özellik sırası" not in str(e):
                raise
            summary[case]=dict(rejected=str(e))
            continue
        report=json.loads(page.with_name("audit.json").read_text(encoding="utf8"))
        results=report["records"]
        summary[case]=dict(mismatch=report["mismatched_rows"],
             missing=[r["row"] for r in results if r["comparison"]=="missing_submission"],
             overlap=[r["row"] for r in results if r["matching_train_rows"]],
             max_diff=max(r["absolute_error"] for r in results if r["absolute_error"] is not None),
             scores=report["scores"]["test"]["replayed"])
    first=len(tr)+2
    assert not any(summary["clean"][k] for k in ("missing","overlap","mismatch"))
    assert summary["swapped_predictions"]["mismatch"]==[first,first+1]
    assert summary["missing_prediction"]["missing"]==[first]
    assert summary["train_duplicate"]["overlap"]==[first+len(te)]
    assert len(summary["removed_scaling"]["mismatch"])==len(te)
    assert "rejected" in summary["wrong_feature_order"]
    assert not summary["target_unit_only"]["mismatch"]
    dump(dst/"results.json",dict(train=len(tr),test=len(te),versions=dict(python=platform.python_version(),
         rdkit=rdBase.rdkitVersion,numpy=np.__version__,sklearn=sklearn.__version__),sha256=SHA,cases=summary))
    print(len(tr),len(te),summary["clean"],summary["target_unit_only"]["scores"])

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    run(args.source,args.output)
