"""Run three controlled checks. Usage: python benchmark_three.py INPUT_DIR NEW_OUTPUT_DIR."""
import csv,json,sys,math,hashlib
from pathlib import Path
import numpy as np
import sklearn
from rdkit import Chem,rdBase
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.feature_selection import SelectKBest,f_regression
from sklearn.model_selection import GroupShuffleSplit
from sklearn.svm import SVR
from sklearn.metrics import r2_score
import doqsh
from doqsh.extra_checks import fit_trace
from doqsh.targets import compare

def dump(path,value):path.write_text(json.dumps(value,indent=2,ensure_ascii=False,allow_nan=False),encoding="utf8")
def write(path,rows):
    with path.open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def report(d,rows,model,recipe=None,**kw):
    write(d/"submitted.csv",rows)
    page=doqsh.audit(d/"submitted.csv",model,output=d/"report",scientific=False,**kw)
    return json.loads(page.with_name("audit.json").read_text(encoding="utf8"))
def run(src,out):
    out.mkdir(parents=True,exist_ok=False)
    d=out/"IC50";d.mkdir()
    a=json.loads((src/"activity.json").read_text(encoding="utf8"))["activities"]
    assert all(r["standard_type"]=="IC50" and r["standard_units"]=="nM" and r["assay_chembl_id"]=="CHEMBL656569" for r in a)
    refs=[dict(compound_id=str(r["activity_id"]),smiles=r["canonical_smiles"],endpoint="IC50",
               assay_id=r["assay_chembl_id"],relation=r["standard_relation"],unit="nM",y=float(r["standard_value"])) for r in a]
    feat={"descriptors":["MolWt","MolLogP","TPSA","NumRotatableBonds"]}
    def matrix(sm):
        X,valid=doqsh.featurize(sm,feat);assert valid.all();return X
    smiles=[r["smiles"] for r in refs]; keys=[Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles]
    X=matrix(smiles); y=np.array([float(r["pchembl_value"]) for r in a])
    tr,te=next(GroupShuffleSplit(n_splits=1,test_size=.25,random_state=42).split(X,groups=keys))
    est=make_pipeline(StandardScaler(),Ridge(alpha=1)).fit(X[tr],y[tr])
    doqsh.export_model(est,feat,d/"model.json",check_smiles=smiles)
    pred=est.predict(X)
    rows=[dict(compound_id=r["compound_id"],smiles=r["smiles"],assay_id=r["assay_id"],relation="=",split="train" if i in tr else "test",
               y=y[i],y_pred=pred[i]) for i,r in enumerate(refs)]
    write(d/"reference.csv",refs)
    opts=dict(target_unit="pIC50",target_atol=.00500001)
    bio=report(d,rows,d/"model.json",reference=d/"reference.csv",**opts)
    counts=bio["target_check"]["counts"]
    expected_flags=[str(r["activity_id"]) for r in a if abs(-math.log10(float(r["value"]))-float(r["pchembl_value"]))>.00500001]
    flagged=[r["compound_id"] for r in bio["target_check"]["records"] if r["status"]=="value_mismatch"]
    assert flagged==expected_flags
    # Controls: six manipulated rows, four faults; two valid unit/bound examples.
    rr=[r.copy() for r in refs]; xx=[r.copy() for r in rows]
    j,k,l,m,n,o=te[:6]
    rr[j].update(unit="uM",y=rr[j]["y"]/1000)
    rr[k]["unit"]="uM"
    rr[l]["relation"]=">";xx[l]["relation"]="<"
    rr[m]["relation"]=">";xx[m]["relation"]=">"
    xx[n]["assay_id"]="control-other"
    rr[o]["endpoint"]="Ki"
    c=d/"control";c.mkdir();write(c/"reference.csv",rr)
    bad=report(c,xx,d/"model.json",reference=c/"reference.csv",**opts)
    st=bad["target_check"]["records"]
    assert [st[i]["status"] for i in (j,k,l,m,n,o)]==["match","value_mismatch","bound_match","relation_mismatch","assay_unverified","endpoint_unverified"]
    assert bad["scores"]["test"]["replayed"]["n"]==len(te)-2
    result=dict(bio=dict(train=len(tr),test=len(te),original=counts,original_flags=flagged,controls=bad["target_check"]["counts"],
                         test_scores=bio["scores"]["test"]["replayed"]))
    d=out/"Fit-kaydi";d.mkdir()
    rng=np.random.default_rng(42); X=rng.normal(size=(240,1500));y=rng.normal(size=240)
    tr=np.arange(160);te=np.arange(160,240);rr=[dict(record_id=str(i),split="train" if i<160 else "test") for i in range(240)]
    result["leakage"]={}
    for tag,selection in [("clean",tr),("leaky",np.arange(240))]:
        log=[]
        def fit_step(step,obj,ids,A,yy):
            obj.fit(A[ids],yy[ids]);log.append(dict(stage=step,fit_ids=[str(i) for i in ids]));return obj
        selector=fit_step("SelectKBest",SelectKBest(f_regression,k=32),selection,X,y)
        Z=selector.transform(X)
        model=fit_step("Ridge",Ridge(alpha=1),tr,Z,y)
        p=d/(tag+".json");dump(p,log)
        finding=fit_trace(rr,p)
        assert finding["status"]==("leakage" if tag=="leaky" else "no_overlap_in_log")
        assert len(finding["events"][0]["heldout"])==(80 if tag=="leaky" else 0)
        result["leakage"][tag]=dict(test_r2=r2_score(y[te],model.predict(Z[te])),finding=finding)
    result["leakage"]["absent"]=fit_trace(rr,None)
    d=out/"FreeSolv";d.mkdir()
    raw=[line.split(";") for line in (src/"freesolv.txt").read_text(encoding="utf8").splitlines() if line.strip() and not line.startswith("#")]
    smiles=[r[1].strip() for r in raw]; keys=np.array([Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles])
    X=matrix(smiles);y=np.array([float(r[3]) for r in raw])
    dev,te=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=42).split(X,groups=keys))
    tr,cal=next(GroupShuffleSplit(n_splits=1,test_size=.2,random_state=123).split(X[dev],groups=keys[dev]))
    tr,cal=dev[tr],dev[cal]
    assert not (set(keys[tr])&set(keys[cal]) or set(keys[tr])&set(keys[te]) or set(keys[cal])&set(keys[te]))
    est=make_pipeline(StandardScaler(),SVR(gamma=.25,C=10,epsilon=.1)).fit(X[tr],y[tr])
    p=est.predict(X); level=.9; rank=math.ceil((len(cal)+1)*level)
    q=float(np.sort(abs(y[cal]-p[cal]))[rank-1])
    doqsh.export_model(est,feat,d/"model.json",check_smiles=[smiles[i] for i in te])
    write(d/"calibration.csv",[dict(compound_id=raw[i][0],y=y[i],prediction=p[i],absolute_residual=abs(y[i]-p[i])) for i in cal])
    result["uncertainty"]=dict(train=len(tr),calibration=len(cal),test=len(te),rank=rank,q=q)
    for tag,width in [("nominal90",q),("narrow_control",q/4)]:
        folder=d/tag;folder.mkdir()
        rows=[dict(smiles=smiles[i],compound_id=raw[i][0],split="train" if i in tr else "test",
             y=y[i],y_pred=p[i],lower=p[i]-width,upper=p[i]+width,nominal=level) for i in np.r_[tr,te]]
        rpt=report(folder,rows,d/"model.json")
        z=rpt["prediction_intervals"]["groups"][0]
        assert z["covered"]==int((abs(y[te]-p[te])<=width).sum())
        nn=rpt["structural_neighbors"]["records"]
        assert len(nn)==len(te)
        groups={}
        for name,fn in [("below_0.5",lambda x:x<.5),("at_least_0.5",lambda x:x>=.5)]:
            ix=[v["row"]-2 for v in nn if fn(v["tanimoto"])]
            errors=[abs(rows[i]["y"]-rows[i]["y_pred"]) for i in ix]
            groups[name]=dict(n=len(ix),mae=float(np.mean(errors)) if ix else None,covered=sum(float(e)<=width for e in errors))
        result["uncertainty"][tag]=dict(interval=z,similarity_subgroups=groups,median_similarity=rpt["structural_neighbors"]["median"])
    result["versions"]=dict(doqsh=doqsh.__version__,rdkit=rdBase.rdkitVersion,numpy=np.__version__,sklearn=sklearn.__version__)
    result["input_hashes"]={f:hashlib.sha256((src/f).read_bytes()).hexdigest() for f in ["activity.json","freesolv.txt"]}
    dump(out/"summary.json",result)
    print(json.dumps({k:v for k,v in result.items() if k not in ("leakage",)},ensure_ascii=True))
    print({k:v["test_r2"] for k,v in result["leakage"].items() if k!="absent"})
if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
