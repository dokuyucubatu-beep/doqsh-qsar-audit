"""Evidence from fit membership, training neighbours and held-out interval coverage."""
import json
from pathlib import Path
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from audit_model import number,digest

def fit_trace(rows,path):
    if path is None:return dict(status="unverified",detail="Fit kaydı sunulmadı.")
    by_id={}
    for r in rows:
        k=(r.get("record_id") or "").strip()
        if not k or k in by_id:raise ValueError("Fit denetimi benzersiz record_id gerektirir.")
        by_id[k]=r["split"].strip().lower()
    events=json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if not isinstance(events,list) or not events:raise ValueError("Fit kaydı boş olmayan olay listesi olmalı.")
    out=[]
    for e in events:
        if not isinstance(e,dict) or not isinstance(e.get("stage"),str) or not e["stage"].strip() or not isinstance(e.get("fit_ids"),list) or not e["fit_ids"]:
            raise ValueError("Her fit olayı stage ve boş olmayan fit_ids gerektirir.")
        ids=set(e["fit_ids"]); unknown=ids-set(by_id)
        bad={k for k in ids-unknown if by_id[k]!="train"}
        out.append(dict(stage=e["stage"],n=len(ids),heldout=sorted(bad),unknown=sorted(unknown)))
    status="leakage" if any(e["heldout"] for e in out) else ("unverified" if any(e["unknown"] for e in out) else "no_overlap_in_log")
    return dict(status=status,events=out,sha256=digest(path),detail="Yalnızca beyan edilen fit olayları ve dış bölme üyeliği denetlendi.")

def skipped_refit_note(trace, robustness, loo):
    if trace["status"] != "leakage":
        return None
    skipped = [name for name, check in (("Y-karıştırma ve iskelet çapraz doğrulaması", robustness),
                                         ("LOO", loo))
               if check.get("status") == "skipped" and check.get("reason_code") == "refit_mismatch"]
    if not skipped:
        return None
    events = ", ".join(f"{e['stage']} ({len(e['heldout'])} ayrılmış kayıt)"
                       for e in trace["events"] if e["heldout"])
    return (f"Kayıtlı modele atfedilemeyen kontroller: {', '.join(skipped)}. Eğitim tarifi kayıtlı modelin eğitim "
            f"tahminlerini yeniden üretemedi. Fit kaydında ayrılmış kayıt kullanan aşamalar: {events}. "
            "Bu durum tahmin farkını açıklayabilir. Farkın nedeni bağımsız olarak doğrulanmadı.")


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
    return dict(method="Morgan r=2, 2048 bit, kiralite açık, en yakın eğitim yapısı",records=pairs,
                n_evaluated=len(pairs),median=float(np.median([p["tanimoto"] for p in pairs])) if pairs else None)

def intervals(rows,results):
    if not {"lower","upper","nominal"}<=rows[0].keys():return dict(status="unverified",detail="lower, upper, nominal sütunları gerekli.")
    groups={}; invalid=[]
    for r in results:
        raw=rows[r["row"]-2];lo,hi,level=[number(raw.get(k)) for k in ("lower","upper","nominal")]
        if None in (lo,hi,level,r["observed"]) or lo>hi or not 0<level<1:
            invalid.append(r["row"]);continue
        groups.setdefault((r["split"],level),[]).append((lo<=r["observed"]<=hi,hi-lo))
    scores=[dict(split=k[0],nominal=k[1],n=len(g),covered=sum(a for a,b in g),
                 coverage=float(np.mean([a for a,b in g])),mean_width=float(np.mean([b for a,b in g]))) for k,g in groups.items()]
    return dict(status="computed" if scores else "unverified",groups=scores,unusable_rows=invalid,
                detail="Sunulan aralıkların ampirik kapsaması. Kalibrasyon kümesinin kökeni ayrıca incelenmeli.")
