"""Training-only robustness checks and empirical interventional Shapley attributions."""
from math import comb
import math

import numpy as np
from sklearn.base import clone
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, GradientBoostingRegressor
from sklearn.linear_model import LinearRegression, Ridge, Lasso, ElasticNet
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR, NuSVR
# Re-exported on purpose: doqsh/__init__.py reaches it as
# science.MurckoScaffoldSmiles, an attribute access that ruff's F401 cannot
# see. Removing it as "unused" broke the audit outright.
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles  # noqa: F401
from sklearn.tree import DecisionTreeRegressor

CLASSES={c.__name__:c for c in (LinearRegression,Ridge,Lasso,ElasticNet,SVR,NuSVR,
                                RandomForestRegressor,ExtraTreesRegressor,GradientBoostingRegressor,DecisionTreeRegressor)}

#: Upper bounds for the recipe parameters that decide how much work or memory one
#: fit costs. The recipe may be read from inside the model file, which the audit
#: does not trust, and leave-one-out fits the estimator once per training row: a
#: recipe asking for n_estimators of 10**9, or an SVR kernel cache of 10**9 MB,
#: turns an audit into an out-of-memory kill or a run with no end. The numbers
#: are generous for a model anyone would publish, and a recipe above them is
#: refused with the limit named rather than attempted.
PARAM_LIMITS = {"n_estimators": 5000, "max_depth": 200, "max_leaf_nodes": 100000,
                "max_iter": 10**7, "cache_size": 2048, "n_jobs": 64, "degree": 10,
                "n_iter_no_change": 10**6}


def _supported():
    return ", ".join(CLASSES)


def param_problem(params):
    """The first recipe parameter that is out of range, as a message, else None."""
    for name, value in params.items():
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            continue
        try:
            finite = math.isfinite(value)
        except OverflowError:
            return f"{name} is too large to be a number."
        if not finite:
            return f"{name} must be a finite number."
        limit = PARAM_LIMITS.get(name)
        if limit is not None and value > limit:
            return f"{name} must not exceed {limit}; the recipe asks for {value}."
        if limit is not None and value < 0:
            return f"{name} must not be negative; the recipe asks for {value}."
    return None

def recipe_problem(recipe,model=None):
    """Return (reason_code, message) when the retraining checks cannot run for lack of a usable recipe, else None."""
    if recipe is None:
        if getattr(model,"accumulate",None)=="float32":
            return ("unsupported_model_class","The saved model looks like an exported XGBoost ensemble. LOO and Y-scrambling retrain the model, "
                    "and XGBoost is not supported for retraining checks, so supplying a training recipe will not enable them. "
                    f"Supported model classes: {_supported()}.")
        return ("recipe_missing","No training recipe was provided, and none is inferred from the saved model. "
                f"Pass one with --training-recipe (supported model classes: {_supported()}).")
    if isinstance(recipe,dict) and recipe.get("estimator") not in CLASSES:
        name=recipe.get("estimator")
        note=" Supplying a recipe does not enable these checks for XGBoost." if "xgb" in str(name).lower() else ""
        return ("unsupported_model_class",f"The training recipe names model class {name!r}, which is not supported for retraining checks "
                f"(LOO, Y-scrambling).{note} Supported model classes: {_supported()}.")
    return None

def make_recipe(est, scaler):
    params=est.get_params(deep=False)
    if type(est) not in CLASSES.values() or not all(isinstance(v,(bool,int,float,str,type(None))) for v in params.values()):
        return None
    return dict(estimator=type(est).__name__,params=params,scaler=None if scaler is None else
                dict(with_mean=scaler.with_mean,with_std=scaler.with_std))

def build(recipe):
    if not isinstance(recipe,dict) or recipe.get("estimator") not in CLASSES:
        raise ValueError("Unsupported training recipe.")
    params=recipe.get("params",{})
    if not isinstance(params,dict) or not all(isinstance(v,(bool,int,float,str,type(None))) for v in params.values()):
        raise ValueError("Only simple parameters may be used in a recipe.")
    cls=CLASSES[recipe["estimator"]]
    if set(params)-set(cls().get_params()):
        raise ValueError("Unknown training parameter.")
    problem=param_problem(params)
    if problem:
        raise ValueError(f"Training parameter out of range: {problem}")
    est=cls(**params)
    if "random_state" in est.get_params() and est.get_params()["random_state"] is None:
        est.set_params(random_state=42)
    scale=recipe.get("scaler")
    if scale is None:return est
    if not isinstance(scale,dict) or set(scale)!={"with_mean","with_std"} or not all(type(v) is bool for v in scale.values()):
        raise ValueError("Invalid scaling recipe.")
    return make_pipeline(StandardScaler(**scale),est)

def shap_values(model,X,T,ids):
    seed=np.random.default_rng(42)
    pick=lambda n,k: np.sort(seed.choice(n,min(n,k),replace=False))
    bg_ids=pick(len(X),16); bg=X[bg_ids]
    idx=pick(len(T),32); queries=T[idx]; d=X.shape[1]
    names=list(model.featurizer.names)+[f"Morgan[{j}]" for j in range(d-len(model.featurizer.names))]
    base=float(np.mean(model.predict(bg)))
    if model.kind=="linear":
        coef=model.coefficients if model.preprocess is None else model.coefficients/model.preprocess[1]
        vals=(queries-bg.mean(axis=0))*coef
    elif d<=8:
        masks=np.arange(1<<d)
        use=(masks[:,None] & (1<<np.arange(d)))!=0
        vals=[]
        for q in queries:
            v=np.array([np.mean(model.predict(np.where(mask,q,bg))) for mask in use])
            phi=[]
            for j in range(d):
                subset=masks[~use[:,j]]
                phi.append(sum((v[a | (1<<j)]-v[a])/(d*comb(d-1,int(a).bit_count())) for a in subset))
            vals.append(phi)
        vals=np.array(vals)
    else:
        return dict(status="skipped",detail="For non-linear models, exact SHAP is supported for at most 8 features.")
    importance=np.abs(vals).mean(axis=0)
    top=np.argsort(-importance,kind="stable")[:10]
    return dict(status="computed",detail="Interventional SHAP with a background sampled from training. Varying correlated features independently can produce unrealistic combinations. Not evidence of mechanism.",
                baseline=base,features=names,values=vals.tolist(),rows=np.asarray(ids)[idx].tolist(),
                background_indices=bg_ids.tolist(),seed=42,top={names[i]:float(importance[i]) for i in top},
                additivity_error=float(np.max(np.abs(vals.sum(axis=1)+base-model.predict(queries)))))

REFIT_TOL = 1e-6
ORDER_NOISE_MARGIN = 2.0


def validate_n_jobs(n_jobs):
    """Validate requested parallelism: 1 (serial), any positive int, or -1 (all CPUs)."""
    if type(n_jobs) is not int or n_jobs == 0 or n_jobs < -1:
        raise ValueError(f"n_jobs must be a positive integer or -1, got {n_jobs!r}.")
    return n_jobs


def effective_n_jobs(n_jobs):
    """Resolve validated n_jobs to the number of worker processes (>= 1)."""
    validate_n_jobs(n_jobs)
    if n_jobs == 1:
        return 1
    from joblib import effective_n_jobs as _joblib_effective_n_jobs
    return max(1, int(_joblib_effective_n_jobs(n_jobs)))


def split_chunks(items, n_chunks):
    """Split a sequence into at most n_chunks contiguous non-empty slices, preserving order."""
    if not items:
        return []
    k = max(1, min(len(items), n_chunks))
    q, r = divmod(len(items), k)
    out, start = [], 0
    for i in range(k):
        end = start + q + (1 if i < r else 0)
        out.append(items[start:end])
        start = end
    return out


def _worker_errors():
    errors = []
    try:
        from concurrent.futures.process import BrokenProcessPool
        errors.append(BrokenProcessPool)
    except ImportError:
        pass
    try:
        from joblib.externals.loky.process_executor import TerminatedWorkerError
        errors.append(TerminatedWorkerError)
    except ImportError:
        pass
    return tuple(errors)


WORKER_ERRORS = _worker_errors()


def _disable_rdkit_logs():
    try:
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        pass


def _single_thread_estimator(estimator):
    """Return a clone of estimator with every n_jobs / *__n_jobs parameter pinned to 1."""
    est = clone(estimator)
    updates = {k: 1 for k in est.get_params(deep=True)
               if k == "n_jobs" or k.endswith("__n_jobs")}
    if updates:
        est.set_params(**updates)
    return est


def _robustness_chunk(estimator, X, folds, responses):
    _disable_rdkit_logs()
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        worker_est = _single_thread_estimator(estimator)
        out = []
        for response in responses:
            pred = np.empty(len(response))
            for tr, te in folds:
                pred[te] = clone(worker_est).fit(X[tr], response[tr]).predict(X[te])
            out.append(float(np.sqrt(np.mean((response - pred) ** 2))))
        return out


def order_sensitivity(estimator, X, y, n=5, seed=20261225, base=None):
    """Largest prediction change this estimator shows when the rows are permuted.

    Iterative solvers depend on the order the rows arrive in: libsvm's SMO, used
    by SVR, moves by about 1e-3 on unscaled descriptors, while a closed-form
    solver such as Ridge stays near 1e-15. A refit that misses the saved model by
    less than this number therefore says nothing about the recipe, so it must be
    measured before a mismatch is reported.
    """
    if base is None:
        base = np.asarray(clone(estimator).fit(X, y).predict(X)).reshape(-1)
    else:
        base = np.asarray(base).reshape(-1)
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n):
        p = rng.permutation(len(y))
        shuffled = np.asarray(clone(estimator).fit(X[p], y[p]).predict(X)).reshape(-1)
        worst = max(worst, float(np.max(np.abs(shuffled - base))))
    return worst


def refit_verdict(estimator, X, y, model):
    """Compare a recipe refit with the saved model, allowing for solver noise.

    Returns (reproduced, max_error, order_noise). `reproduced` is True when the
    refit matches the saved model to REFIT_TOL, or when it misses by no more
    than ORDER_NOISE_MARGIN times the estimator's own row-order noise.

    The margin is there because the noise is sampled from a few permutations and
    so underestimates the worst case: without it a mismatch sitting exactly on
    the sampled maximum is still reported. A wrong recipe misses by the scale of
    the signal, which is orders of magnitude above this noise, so the margin does
    not hide one.
    """
    refit = np.asarray(clone(estimator).fit(X, y).predict(X)).reshape(-1)
    maxerr = float(np.max(np.abs(refit - np.asarray(model.predict(X)).reshape(-1))))
    if not np.isfinite(maxerr):
        return False, maxerr, None
    if maxerr <= REFIT_TOL:
        return True, maxerr, None
    noise = order_sensitivity(estimator, X, y, base=refit)
    return maxerr <= ORDER_NOISE_MARGIN * noise, maxerr, noise


def robustness(model,rows,recipe,n,n_jobs=1):
    validate_n_jobs(n_jobs)
    problem=recipe_problem(recipe,model)
    if problem:return dict(status="skipped",reason_code=problem[0],detail=problem[1])
    if not rows or any(r[1] is None for r in rows):return dict(status="skipped",detail="Training targets are missing.")
    X=np.vstack([r[0] for r in rows]); y=np.array([r[1] for r in rows])
    g=np.array([r[2] for r in rows])
    k=min(5,len(set(g)))
    if k<2 or np.ptp(y)==0:return dict(status="skipped",detail="At least two scaffold groups and a non-constant target are required.")
    estimator=build(recipe)
    maxerr=noise=None
    if model is not None:
        ok,maxerr,noise=refit_verdict(estimator,X,y,model)
        if not ok:
            return dict(status="skipped",reason_code="refit_mismatch",detail="The model refit from the recipe did not reproduce the training predictions.",refit_max_error=maxerr,refit_order_noise=noise)
    folds=list(GroupKFold(k).split(X,y,g))
    from threadpoolctl import threadpool_limits
    def rmse(est_single,response):
        pred=np.empty(len(y))
        for tr,te in folds:
            pred[te]=clone(est_single).fit(X[tr],response[tr]).predict(X[te])
        return float(np.sqrt(np.mean((response-pred)**2)))
    serial_est=_single_thread_estimator(estimator)
    with threadpool_limits(limits=1):
        obs=rmse(serial_est,y)
    rng=np.random.default_rng(42)
    effective=effective_n_jobs(n_jobs)
    if effective==1:
        with threadpool_limits(limits=1):
            null=[rmse(serial_est,rng.permutation(y)) for _ in range(n)]
    else:
        perms=[rng.permutation(y) for _ in range(n)]
        if perms:
            chunks=split_chunks(perms,min(len(perms),effective*4))
            from joblib import Parallel, delayed
            parts=Parallel(n_jobs=min(effective,len(chunks)),prefer="processes")(
                delayed(_robustness_chunk)(estimator,X,folds,chunk) for chunk in chunks
            )
            null=[v for part in parts for v in part]
        else:
            null=[]
    return dict(status="computed",detail="Fixed training recipe, training data only. Row permutation assumes exchangeable observations. Earlier model/hyperparameter searches are not repeated.",
                scaffold_folds=k,fold_sizes=[len(te) for _,te in folds],n_train=len(y),refit_max_error=maxerr,
                refit_order_noise=noise,
                observed_rmse=obs,shuffled_rmse=null,p_value=(1+sum(v<=obs for v in null))/(n+1),permutations=n,seed=42)

def run(model,train,pending,recipe,n,incomplete,n_jobs=1):
    validate_n_jobs(n_jobs)
    skip=lambda s:dict(status="skipped",detail=s)
    if not train or not pending:
        return {k:skip("Valid training and evaluation structures are required.") for k in ("shap","robustness","domain")}
    X=np.vstack([r[0] for r in train]);T=np.vstack([x for _,x in pending])
    ids=[r["row"] for r,_ in pending]
    outside=((T<X.min(axis=0))|(T>X.max(axis=0))).any(axis=1)
    domain=dict(status="computed",detail="Range scan against the training minimum/maximum of each feature. On its own it is not a validated applicability domain.",
                evaluated=len(ids),outside_rows=np.asarray(ids)[outside].tolist())
    shap=shap_values(model,X,T,ids)
    if shap["status"]=="computed":
        shap["background_rows"]=[train[i][3] for i in shap.pop("background_indices")]
    try:
        robustness_result=skip("Some training records are missing a structure/features.") if incomplete else robustness(model,train,recipe,n,n_jobs=n_jobs)
    except (ValueError,TypeError,ArithmeticError)+WORKER_ERRORS as e:
        robustness_result=skip("The training check could not be completed: "+str(e))
    return dict(shap=shap,domain=domain,robustness=robustness_result)
