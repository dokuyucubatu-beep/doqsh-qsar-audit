"""Run with python compare_models.py SOURCE_DIRECTORY NEW_OUTPUT_DIRECTORY."""
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import sklearn
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors
from doqsh import audit, FEATURES, FORMAT

COMMIT = "d1536c58afe5e0e7ac4c96e2ffef496d5b98664b"
BASE = "https://github.com/PatWalters/solubility/blob/"+COMMIT+"/"
HASHES = {"delaney.csv":"c12da8daa5b6867794c925b7df64d4c883f3f9bc1799a5ae9113bc3f586b3899",
          "solubility_comparison.csv":"b5418daf2e750664827c53e3e8a2c8e745fb9911a5478d242e5fc67c660f9942"}

def run(src,dest):
    data=[]
    for name,h in HASHES.items():
        file=src/name
        if hashlib.sha256(file.read_bytes()).hexdigest()!=h:
            raise ValueError("Unexpected source SHA-256: "+name)
        with file.open(encoding="utf-8-sig",newline="") as f:
            data.append(list(csv.DictReader(f)))
    tr,te=data
    def X(rows):
        return np.array([[getattr(Descriptors,n)(mol) for n in FEATURES]
                         for mol in [Chem.MolFromSmiles(r["SMILES"]) for r in rows]])
    train_y="measured log(solubility:mol/L)"
    test_y="LogS exp (mol/L)"
    pipe=make_pipeline(StandardScaler(), Ridge(alpha=1.0))
    pipe.fit(X(tr),np.array([float(r[train_y]) for r in tr]))
    scaler,ridge=pipe.steps[0][1],pipe.steps[1][1]
    w=ridge.coef_/scaler.scale_
    local=dict(format=FORMAT,features=list(FEATURES),coefficients=w.tolist(),
               intercept=float(ridge.intercept_-w@scaler.mean_),rdkit_version=rdBase.rdkitVersion)
    pub=dict(format="doqsh-walters-esol-v1",features=["MolWt","MolLogP","NumRotatableBonds","AromaticAtomFraction"],
        coefficients=[-0.0066138847738667125,-0.7416739523408995,0.003451545565957996,-0.42624840441316975],
        intercept=0.26121066137801696)
    summary={}
    dest.mkdir(parents=True,exist_ok=False)
    for label,spec,preds,tol,desc in [
       ("Walters-ESOL",pub,[float(r["ESOL"]) for r in te],.005,"Walters ESOL, RDKit için yeniden uyarlanmış yayımlanmış katsayılar."),
       ("DoQSh-Ridge",local,pipe.predict(X(te)),1e-6,"StandardScaler ve Ridge (alpha=1). Eğitimde 1144 kayıt, hiperparametre araması yapılmadı.")]:
        folder=dest/label
        folder.mkdir()
        def write_json(file,obj):
            file.write_text(json.dumps(obj,indent=2,ensure_ascii=False),encoding="utf-8")
        write_json(folder/"model.json",spec)
        write_json(folder/"card.json",dict(endpoint="Suda çözünürlük, log10(mol/L)",algorithm=desc,external_origin=BASE+"solubility_comparison.csv"))
        trainrows=[(r["SMILES"],"train",r[train_y],"",r["Compound ID"]) for r in tr]
        testrows=[(r["SMILES"],"external",r[test_y],float(p),r["Chemical name"]) for r,p in zip(te,preds)]
        def check(rows,tag):
            infile=folder/(tag+".csv")
            with infile.open("w",newline="",encoding="utf-8") as f:
                writer=csv.writer(f)
                writer.writerow(["smiles","split","y","y_pred","name"])
                writer.writerows(trainrows+rows)
            page=audit(infile,folder/"model.json",metadata=folder/"card.json",output=folder/tag,atol=tol)
            return json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        clean=check(testrows,"clean")
        # Controlled copy keeps measured data and all original outputs untouched.
        altered=list(testrows)
        def set_pred(row,v):
            return (*row[:3],v,row[4])
        altered[0]=set_pred(altered[0],altered[0][3]+2.)
        altered[1]=set_pred(altered[1],"")
        altered.append((tr[0]["SMILES"],"external",tr[0][train_y],"","injected train duplicate"))
        control=check(altered,"control")
        start=len(tr)+2
        assert start in control["mismatched_rows"]
        assert control["records"][1]["comparison"]=="missing_submission"
        assert 2 in control["records"][-1]["matching_train_rows"]
        summary[label]=dict(scores=clean["scores"]["external"],compared=clean["compared"],
            mismatches=clean["mismatched_rows"],max_abs_error=max(r["absolute_error"] for r in clean["records"]),
            mismatch_details=[dict(name=te[i]["Chemical name"],reference=r["submitted"],replayed=r["replayed"]) for i,r in enumerate(clean["records"]) if r["comparison"]=="mismatch"],
            overlap=sum(bool(r["matching_train_rows"]) for r in clean["records"]),atol=tol,
            controls_passed=True)
    # Each external compound occurs once. Pair bootstrap draws by compound.
    observed=np.array([float(r[test_y]) for r in te])
    def errors(label):
        rows=json.loads((dest/label/"clean"/"audit.json").read_text(encoding="utf-8"))["records"]
        assert len({r["key"] for r in rows})==len(rows)
        return (observed-np.array([r["replayed"] for r in rows]))**2
    a,b=errors("DoQSh-Ridge"),errors("Walters-ESOL")
    ids=np.random.default_rng(42).integers(len(te),size=(10000,len(te)))
    diff=np.sqrt(a[ids].mean(axis=1))-np.sqrt(b[ids].mean(axis=1))
    paired=dict(ridge_minus_esol_rmse=float(np.sqrt(a.mean())-np.sqrt(b.mean())),
                ci95=np.quantile(diff,[.025,.975]).tolist(),repeats=10000,seed=42)
    print("Paired difference",paired)
    write_json(dest/"summary.json",dict(paired=paired,source=BASE,sha256=HASHES,sklearn=sklearn.__version__,
            numpy=np.__version__,rdkit=rdBase.rdkitVersion,results=summary))
    for label,v in summary.items():
        print(label,v)

if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
