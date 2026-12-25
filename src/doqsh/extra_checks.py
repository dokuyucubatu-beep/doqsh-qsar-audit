"""Evidence from fit membership, training neighbours and held-out interval coverage."""
import json
from pathlib import Path
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from .audit_model import number,digest

def fit_trace(rows,path):
    if path is None:return dict(status="unverified",detail="No fit log was provided.")
    by_id={}
    for r in rows:
        k=(r.get("record_id") or "").strip()
        if not k or k in by_id:raise ValueError("The fit audit requires a unique record_id.")
        by_id[k]=r["split"].strip().lower()
    events=json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if not isinstance(events,list) or not events:raise ValueError("The fit log must be a non-empty list of events.")
    out=[]
    for e in events:
        if not isinstance(e,dict) or not isinstance(e.get("stage"),str) or not e["stage"].strip() or not isinstance(e.get("fit_ids"),list) or not e["fit_ids"]:
            raise ValueError("Each fit event requires a stage and non-empty fit_ids.")
        if not all(isinstance(x,str) for x in e["fit_ids"]):
            # The elements were never checked: an unhashable one breaks set(),
            # and a mix of str and int breaks sorted(), both as raw tracebacks.
            raise ValueError("Each fit event's fit_ids must all be strings.")
        # record_id is stripped when the lookup table is built, so an id with
        # surrounding space was classed as unknown and the leakage check
        # degraded to "unverified" without saying why.
        ids={x.strip() for x in e["fit_ids"]}; unknown=ids-set(by_id)
        bad={k for k in ids-unknown if by_id[k]!="train"}
        out.append(dict(stage=e["stage"],n=len(ids),heldout=sorted(bad),unknown=sorted(unknown)))
    status="leakage" if any(e["heldout"] for e in out) else ("unverified" if any(e["unknown"] for e in out) else "no_overlap_in_log")
    return dict(status=status,events=out,sha256=digest(path),detail="Only the declared fit events and held-out split membership were audited.")

def skipped_refit_note(trace, robustness, loo):
    if trace["status"] != "leakage":
        return None
    skipped = [name for name, check in (("Y-scrambling and scaffold cross-validation", robustness),
                                         ("LOO", loo))
               if check.get("status") == "skipped" and check.get("reason_code") == "refit_mismatch"]
    if not skipped:
        return None
    events = ", ".join(f"{e['stage']} ({len(e['heldout'])} held-out records)"
                       for e in trace["events"] if e["heldout"])
    return (f"Checks that cannot be attributed to the saved model: {', '.join(skipped)}. The training recipe could not "
            f"reproduce the training predictions of the saved model. Fit log stages that used held-out records: {events}. "
            "This may explain the prediction difference. The cause of the difference was not independently verified.")


def neighborhood(rows,results):
    gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    def fp(key):return gen.GetFingerprint(Chem.MolFromSmiles(key))
    train=[]; ids=[]
    for i,r in enumerate(rows,2):
        if r["split"].strip().lower()!="train":continue
        m=Chem.MolFromSmiles((r["smiles"] or "").strip())
        if m is not None and m.GetNumAtoms():
            train.append(gen.GetFingerprint(m));ids.append(i)
    pairs=[]
    for r in results:
        if not train or not r["key"]:continue
        sims=DataStructs.BulkTanimotoSimilarity(fp(r["key"]),train)
        ix=int(np.argmax(sims))
        pairs.append(dict(row=r["row"],split=r["split"],nearest_train_row=ids[ix],tanimoto=sims[ix]))
    return dict(method="Morgan r=2, 2048 bits, chirality on, nearest training structure",records=pairs,
                n_evaluated=len(pairs),median=float(np.median([p["tanimoto"] for p in pairs])) if pairs else None)

def intervals(rows,results):
    if not rows or not {"lower","upper","nominal"}<=rows[0].keys():return dict(status="unverified",detail="The lower, upper and nominal columns are required.")
    groups={}; invalid=[]
    for r in results:
        raw=rows[r["row"]-2];lo,hi,level=[number(raw.get(k)) for k in ("lower","upper","nominal")]
        if None in (lo,hi,level,r["observed"]) or lo>hi or not 0<level<1:
            invalid.append(r["row"]);continue
        groups.setdefault((r["split"],level),[]).append((lo<=r["observed"]<=hi,hi-lo))
    scores=[dict(split=k[0],nominal=k[1],n=len(g),covered=sum(a for a,b in g),
                 coverage=float(np.mean([a for a,b in g])),mean_width=float(np.mean([b for a,b in g]))) for k,g in groups.items()]
    return dict(status="computed" if scores else "unverified",groups=scores,unusable_rows=invalid,
                detail="Empirical coverage of the submitted intervals. The origin of the calibration set must be reviewed separately.")
