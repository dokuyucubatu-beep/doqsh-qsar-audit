"""Classical regression validation. y = observed; p = prediction."""
import numpy as np
from html import escape
from sklearn.base import clone
from sklearn.model_selection import LeaveOneOut, LeaveOneGroupOut
from .science import (WORKER_ERRORS, _disable_rdkit_logs, _single_thread_estimator,
                      build, effective_n_jobs, recipe_problem, refit_verdict,
                      split_chunks, validate_n_jobs)

_LOO_ERRORS = (ValueError, TypeError, ArithmeticError, RuntimeError) + WORKER_ERRORS


def _loo_chunk(est, X, y, splits):
    _disable_rdkit_logs()
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        worker_est = _single_thread_estimator(est)
        out = []
        for tr, te in splits:
            pred = np.asarray(clone(worker_est).fit(X[tr], y[tr]).predict(X[te])).reshape(-1)
            out.append((te, pred))
        return out

def ratio(a,b):
    return float(a/b) if b>0 else None

def origin(y,p):
    k=ratio(y@p,p@p)
    r=ratio(np.sum((y-k*p)**2),np.sum((y-y.mean())**2)) if k is not None else None
    return k,1-r if r is not None else None

def roy(y,p,r2):
    _,a=origin(y,p);_,b=origin(p,y)
    def rm(z):
        if r2 is None or z is None:return None
        return float(r2*(1-np.sqrt(abs(r2-z))))
    m,n=rm(a),rm(b)
    return dict(rm2=m,rm2_prime=n,mean_rm2=(m+n)/2 if None not in (m,n) else None,
                delta_rm2=abs(m-n) if None not in (m,n) else None)

def metrics(y,p,train=(),qloo=None):
    y,p,tr=(np.asarray(v,dtype=float) for v in (y,p,train))
    if y.ndim!=1 or p.shape!=y.shape or not np.isfinite(y).all() or not np.isfinite(p).all():
        raise ValueError("Finite, matching observation/prediction pairs are required.")
    if not len(y):return dict(n=0,status="no_pairs")
    tr=tr[np.isfinite(tr)]
    n=len(y); d=p-y; sy=y-y.mean(); sp=p-p.mean()
    sse=float(d@d); yy=float(sy@sy); pp=float(sp@sp); cov=float(sy@sp)
    r=ratio(cov,np.sqrt(yy)*np.sqrt(pp))
    r2=None if r is None else min(1.,r*r)
    k,a=origin(y,p); kp,b=origin(p,y)
    ccc=ratio(2*cov,yy+pp+n*(y.mean()-p.mean())**2) if n>=2 else None
    def q(den):
        z=ratio(sse,den)
        return None if z is None else 1-z
    def branch(s,z):
        if s is None or z is None or not r2:return None
        return bool((r2-z)/r2<.1 and .85<=s<=1.15)
    fwd,rev=branch(k,a),branch(kp,b)
    either=True if True in (fwd,rev) else (None if None in (fwd,rev) else False)
    checks=dict(q2_loo_gt_05=None if qloo is None else bool(qloo>.5),
                pearson_r2_gt_06=None if r2 is None else bool(r2>.6),
                slope_and_gap_either=either,origin_delta_lt_03=None if None in (a,b) else abs(a-b)<.3)
    overall="fail" if False in checks.values() else ("incomplete" if None in checks.values() else "pass")
    scaled=None
    if len(tr) and np.ptp(tr)>0:
        scaled=roy((y-tr.min())/np.ptp(tr),(p-tr.min())/np.ptp(tr),r2)
    def mae_grade(errors):
        if len(errors)<2 or not len(tr) or np.ptp(tr)==0:return None
        mae=float(np.mean(errors)); sd=float(np.std(errors,ddof=1)); span=np.ptp(tr)
        bound=mae+3*sd
        grade="good" if mae<=.1*span and bound<=.2*span else ("bad" if mae>.15*span or bound>.25*span else "moderate")
        return dict(n=len(errors),mae=mae,sd=sd,mae_plus_3sd=bound,grade=grade)
    return dict(n=n,status="computed",rmsep=float(np.sqrt(sse/n)),mae=float(np.mean(abs(d))),
        roy_mae_all=mae_grade(abs(d)),roy_mae_trimmed=mae_grade(np.sort(abs(d))[:n-n//20]),
        bias=float(d.mean()),sse=sse,ccc=ccc,pearson_r=r,pearson_r2=r2,q2_f2=q(yy),
        q2_f1=q(np.sum((y-tr.mean())**2)) if len(tr) else None,
        q2_f3=q(n*np.var(tr)) if len(tr) else None,k=k,k_prime=kp,r0_sq=a,r0_prime_sq=b,
        relative_gap=ratio(r2-a,r2) if None not in (r2,a) else None,
        relative_gap_prime=ratio(r2-b,r2) if None not in (r2,b) else None,
        roy_raw=roy(y,p,r2),roy_scaled=scaled,gt=dict(status=overall,criteria=checks,
        forward=fwd,reverse=rev,q2_loo=qloo))

def loo(model,rows,recipe,incomplete,keys,n_jobs=1,refit_result=None):
    validate_n_jobs(n_jobs)
    skip=lambda reason:dict(status="skipped",reason=reason)
    problem=recipe_problem(recipe,model)
    if problem:return dict(status="skipped",reason_code=problem[0],reason=problem[1])
    if incomplete or len(rows)<3 or any(r[1] is None for r in rows):
        return skip("At least three complete training records are required.")
    X=np.vstack([r[0] for r in rows]); y=np.array([r[1] for r in rows])
    if np.ptp(y)==0:return skip("Q² is undefined for a constant training target.")
    try:
        est=build(recipe)
        if model is not None:
            # A refit that misses by no more than the estimator's own row-order
            # noise says nothing about the recipe: see science.refit_verdict.
            ok,maxerr,noise=refit_verdict(est,X,y,model) if refit_result is None else refit_result
            if not ok:
                return dict(status="skipped", reason_code="refit_mismatch",
                            reason="The recipe did not reproduce the saved model's training predictions.",
                            refit_max_error=maxerr, refit_order_noise=noise)
        effective=effective_n_jobs(n_jobs)
        def evaluate(splits):
            oof=np.full(len(y),np.nan)
            if effective==1:
                from threadpoolctl import threadpool_limits
                with threadpool_limits(limits=1):
                    serial_est=_single_thread_estimator(est)
                    for tr,te in splits:
                        oof[te]=np.asarray(clone(serial_est).fit(X[tr],y[tr]).predict(X[te])).reshape(-1)
            else:
                split_list=list(splits)
                if split_list:
                    chunks=split_chunks(split_list,min(len(split_list),effective*4))
                    from joblib import Parallel, delayed
                    parts=Parallel(n_jobs=min(effective,len(chunks)),prefer="processes")(
                        delayed(_loo_chunk)(est,X,y,chunk) for chunk in chunks
                    )
                    for part in parts:
                        for te,pred in part:
                            oof[te]=pred
            if not np.isfinite(oof).all():raise ValueError("Could not produce finite LOO predictions.")
            m=metrics(y,oof,y)
            return dict(q2=m["q2_f2"],press=m["sse"],rmsecv=m["rmsep"],mae=m["mae"],ccc=m["ccc"],
                        roy_raw=m["roy_raw"],roy_scaled=m["roy_scaled"],predictions=oof.tolist())
        result=evaluate(LeaveOneOut().split(X))
        result.update(status="computed",n=len(y),rows=[r[3] for r in rows],unique_molecules=len(set(keys)))
        if 1<len(set(keys))<len(keys):
            try:result["leave_one_molecule_out"]=evaluate(LeaveOneGroupOut().split(X,y,keys))
            except _LOO_ERRORS as e: result["grouped_skip_reason"]=str(e)
        return result
    except _LOO_ERRORS as e:return skip(str(e))

# Panel keys in audit.json keep their original names; these are the English display labels.
PANEL_LABELS={"Bildirilen CSV":"Reported CSV","Referans kümelerde görülmeyen yapılar":"Structures not seen in reference sets"}

def section(panels,l):
    def fmt(x):return "—" if x is None else f"{x:.5g}"
    out=["<h2>Classical QSAR validation</h2>"]
    if l.get("status")=="computed":
        out.append(f"<p>LOO: {l['n']} separate fits. Q² = {fmt(l['q2'])}, PRESS = {fmt(l['press'])}, RMSECV = {fmt(l['rmsecv'])}. "
                   f"Unique molecules = {l['unique_molecules']}. Feature selection and settings are fixed.</p>")
        if "leave_one_molecule_out" in l:
            out.append(f"<p>Q² with all repeats of the same molecule left out together = {fmt(l['leave_one_molecule_out']['q2'])}.</p>")
        out.append(f"<p>LOO MAE = {fmt(l['mae'])}, CCC = {fmt(l['ccc'])}, scaled mean rₘ² = "
                   f"{fmt(l['roy_scaled']['mean_rm2'])}, Δrₘ² = {fmt(l['roy_scaled']['delta_rm2'])}. "
                   "<a href='loo_predictions.csv'>Download out-of-fold predictions</a></p>")
    else:out.append("<p>LOO not computed. "+escape(l["reason"])+"</p>")
    for label,m in panels.items():
        split,_,name=label.partition(" · ")
        out.append("<h3>"+escape(f"{split} · {PANEL_LABELS.get(name,name)}" if name else label)+"</h3>")
        if not m["n"]:
            out.append("<p>No scorable pairs.</p>");continue
        out.append(f"<p>{m['n']} scored pairs. Golbraikh–Tropsha decision: "
                   +{"fail":"thresholds not met","pass":"thresholds met","incomplete":"incomplete evidence"}[m["gt"]["status"]]+".</p>")
        out.append("<table><tr><th>Metric</th><th>Value</th></tr>")
        items=[(k,m[k]) for k in ("rmsep","mae","bias","ccc","pearson_r2","q2_f1","q2_f2","q2_f3","k","k_prime","r0_sq","r0_prime_sq","relative_gap","relative_gap_prime")]
        for scale in ("roy_raw","roy_scaled"):
            items.extend((scale+" · "+k,(m[scale] or {}).get(k)) for k in ("rm2","rm2_prime","mean_rm2","delta_rm2"))
        out.extend(f"<tr><td>{k}</td><td>{fmt(v)}</td></tr>" for k,v in items)
        out.append("</table><p>GT · "+", ".join(k+" = "+{True:"yes",False:"no",None:"undefined"}[v] for k,v in m["gt"]["criteria"].items())+"</p>")
        for key,label in (("roy_mae_all","all"),("roy_mae_trimmed","largest 5% of errors removed")):
            g=m[key]
            if g:out.append(f"<p>Roy MAE ({label}, n={g['n']}): {g['grade']}, MAE + 3 SD = {fmt(g['mae_plus_3sd'])}.</p>")
    out.append("<p>CCC is Lin's concordance correlation coefficient. RMSEP is the prediction RMSE of the given set. r² is the square of the Pearson correlation. "
               "Q²F2 is 1 − SSE/SST. Roy scaled uses the min–max range of the training measurements. "
               "A dash means undefined or missing evidence. The thresholds are not an OECD approval. LOO predictions are in audit.json.</p>")
    return "".join(out)
