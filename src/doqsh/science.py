"""Training-only robustness checks and empirical interventional Shapley attributions."""
from math import comb
import numpy as np
from sklearn.base import clone
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor, GradientBoostingRegressor
from sklearn.linear_model import LinearRegression, Ridge, Lasso, ElasticNet
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR, NuSVR
from sklearn.tree import DecisionTreeRegressor
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

CLASSES={c.__name__:c for c in (LinearRegression,Ridge,Lasso,ElasticNet,SVR,NuSVR,
                                RandomForestRegressor,ExtraTreesRegressor,GradientBoostingRegressor,DecisionTreeRegressor)}

def make_recipe(est, scaler):
    params=est.get_params(deep=False)
    if type(est) not in CLASSES.values() or not all(isinstance(v,(bool,int,float,str,type(None))) for v in params.values()):
        return None
    return dict(estimator=type(est).__name__,params=params,scaler=None if scaler is None else
                dict(with_mean=scaler.with_mean,with_std=scaler.with_std))

def build(recipe):
    if not isinstance(recipe,dict) or recipe.get("estimator") not in CLASSES:
        raise ValueError("Desteklenmeyen eğitim tarifi.")
    params=recipe.get("params",{})
    if not isinstance(params,dict) or not all(isinstance(v,(bool,int,float,str,type(None))) for v in params.values()):
        raise ValueError("Tarifte yalnızca basit parametreler kullanılabilir.")
    cls=CLASSES[recipe["estimator"]]
    if set(params)-set(cls().get_params()):
        raise ValueError("Bilinmeyen eğitim parametresi.")
    est=cls(**params)
    if "random_state" in est.get_params() and est.get_params()["random_state"] is None:
        est.set_params(random_state=42)
    scale=recipe.get("scaler")
    if scale is None:return est
    if not isinstance(scale,dict) or set(scale)!={"with_mean","with_std"} or not all(type(v) is bool for v in scale.values()):
        raise ValueError("Ölçekleme tarifi geçersiz.")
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
        return dict(status="skipped",detail="Doğrusal olmayan modellerde tam SHAP en çok 8 özellik için desteklenir.")
    importance=np.abs(vals).mean(axis=0)
    top=np.argsort(-importance,kind="stable")[:10]
    return dict(status="computed",detail="Eğitimden örneklenen arka planla girişimsel SHAP. İlişkili özellikleri bağımsız değiştirmek gerçekçi olmayan bileşimler üretebilir. Mekanizma kanıtı değildir.",
                baseline=base,features=names,values=vals.tolist(),rows=np.asarray(ids)[idx].tolist(),
                background_indices=bg_ids.tolist(),seed=42,top={names[i]:float(importance[i]) for i in top},
                additivity_error=float(np.max(np.abs(vals.sum(axis=1)+base-model.predict(queries)))))

def robustness(model,rows,recipe,n):
    if recipe is None:return dict(status="skipped",detail="Orijinal eğitim tarifi sunulmadı. Katsayılardan eğitim yöntemi varsayılmadı.")
    if not rows or any(r[1] is None for r in rows):return dict(status="skipped",detail="Eğitim hedefleri eksik.")
    X=np.vstack([r[0] for r in rows]); y=np.array([r[1] for r in rows])
    g=np.array([r[2] for r in rows])
    k=min(5,len(set(g)))
    if k<2 or np.ptp(y)==0:return dict(status="skipped",detail="En az iki iskelet grubu ve değişken hedef gerekiyor.")
    estimator=build(recipe)
    maxerr=None
    if model is not None:
        same=clone(estimator).fit(X,y).predict(X)
        maxerr=float(np.max(np.abs(same-model.predict(X))))
        if not np.isfinite(maxerr) or maxerr>1e-6:
            return dict(status="skipped",reason_code="refit_mismatch",detail="Tarifle yeniden eğitilen model eğitim tahminlerini üretmedi.",refit_max_error=maxerr)
    folds=list(GroupKFold(k).split(X,y,g))
    def rmse(response):
        pred=np.empty(len(y))
        for tr,te in folds:
            pred[te]=clone(estimator).fit(X[tr],response[tr]).predict(X[te])
        return float(np.sqrt(np.mean((response-pred)**2)))
    obs=rmse(y)
    rng=np.random.default_rng(42)
    null=[rmse(rng.permutation(y)) for _ in range(n)]
    return dict(status="computed",detail="Sabit eğitim tarifi, yalnızca eğitim verisi. Satır permütasyonu değiştirilebilir gözlemler varsayar. Önceki model/hiperparametre araması tekrarlanmaz.",
                scaffold_folds=k,fold_sizes=[len(te) for _,te in folds],n_train=len(y),refit_max_error=maxerr,
                observed_rmse=obs,shuffled_rmse=null,p_value=(1+sum(v<=obs for v in null))/(n+1),permutations=n,seed=42)

def run(model,train,pending,recipe,n,incomplete):
    skip=lambda s:dict(status="skipped",detail=s)
    if not train or not pending:
        return {k:skip("Geçerli eğitim ve değerlendirme yapıları gerekli.") for k in ("shap","robustness","domain")}
    X=np.vstack([r[0] for r in train]);T=np.vstack([x for _,x in pending])
    ids=[r["row"] for r,_ in pending]
    outside=((T<X.min(axis=0))|(T>X.max(axis=0))).any(axis=1)
    domain=dict(status="computed",detail="Eğitimdeki her özelliğin en küçük/en büyük değerine göre aralık taraması. Tek başına doğrulanmış uygulanabilirlik alanı değildir.",
                evaluated=len(ids),outside_rows=np.asarray(ids)[outside].tolist())
    shap=shap_values(model,X,T,ids)
    if shap["status"]=="computed":
        shap["background_rows"]=[train[i][3] for i in shap.pop("background_indices")]
    try:
        robustness_result=skip("Bazı eğitim kayıtlarında yapı/özellik eksik.") if incomplete else robustness(model,train,recipe,n)
    except (ValueError,TypeError,ArithmeticError) as e:
        robustness_result=skip("Eğitim kontrolü tamamlanamadı: "+str(e))
    return dict(shap=shap,domain=domain,robustness=robustness_result)
