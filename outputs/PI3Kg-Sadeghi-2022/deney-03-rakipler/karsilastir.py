"""Run with Python 3.11, proqsar==0.0.9 installed, puqsar source on PYTHONPATH."""
from pathlib import Path
import hashlib, importlib.metadata as md, json, platform, sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.linear_model import LinearRegression
from proqsar.Evaluation.conformal_predictor import ConformalPredictor
from proqsar.Model.ModelDeveloper.model_validation import ModelValidation
from proqsar.Model.ModelDeveloper.model_developer_utils import _get_ev_scoring
from proqsar.Data.Standardizer.smiles_standardizer import SMILESStandardizer
from proqsar.Preprocessor.Clean.duplicate_handler import DuplicateHandler
from puqsar.calibrators import ICP

out=Path(__file__).resolve().parent
p=out.parent
wheel=p.parent/'doqsh-0.3.0a9-py3-none-any.whl'
sys.path.insert(0,str(wheel))
from doqsh.validation import metrics
from doqsh.extra_checks import intervals
assert md.version('proqsar')=='0.0.9' and md.version('MAPIE')=='0.9.2'
raw=Path(ICP.__file__).read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+bytes([0])+raw).hexdigest()=='611a04eba24e89641e4290d6a737ccecf2a700ae'
spec=json.loads((p/'PI3Kg-MLR-equation.json').read_text())
names=spec['features'];df=pd.read_csv(p/'PI3Kg-MLR.csv')
train,test,ext=[df[df.split==s].copy() for s in ('train','test','external')]
assert (len(train),len(test),len(ext))==(196,49,45)
def frame(sub):
    return sub[['compound_id','y',*names]].copy()
class Equation4(LinearRegression):
    # Interface adapter. fit never uses outcomes; it loads only the published parameters.
    def fit(self,X,y=None):
        assert list(X.columns)==names
        self.n_features_in_=len(names);self.feature_names_in_=np.asarray(names,dtype=object)
        self.coef_=np.asarray(spec['coefficients']);self.intercept_=spec['intercept']
        return self
model=Equation4().fit(train[names])
pred=model.predict(df[names])
assert np.max(np.abs(df.y_pred-pred))<=0.005
df['replay']=pred
replay=df.set_index('compound_id').replay
point={}
for label,sub in [('test',test),('external',ext)]:
    report=ModelValidation.external_validation_report(frame(train),frame(sub),'y','compound_id',
              add_model={'Eq4':Equation4()},select_model=['Eq4'],scoring_list=['root_mean_squared_error','r2','mean_absolute_error'])
    fixed=report['Eq4'].to_dict()
    recorded=_get_ev_scoring('R',sub.y,sub.y_pred)
    dd=metrics(sub.y,replay.loc[sub.compound_id],train.y)
    for k,kk in [('root_mean_squared_error','rmsep'),('r2','q2_f2'),('mean_absolute_error','mae')]:
        np.testing.assert_allclose(fixed[k],dd[kk],rtol=1e-12)
    point[label]=dict(proqsar_equation=fixed,proqsar_published_predictions=recorded,
                      doqsh_equation={k:dd[k] for k in ['rmsep','q2_f2','mae']})

# Probe consolidation on structure vs on the published descriptor vectors.
# Work only on copies; make earlier splits the first choice, hence external IDs are traceable.
ordered=pd.concat([train,test,ext],ignore_index=True)
standard=SMILESStandardizer(tautomerize=False,normalize=False,handle_stereo=True)
ordered['canonical']=[standard.standardize_smiles(s)[0] for s in ordered.smiles]
assert ordered.canonical.notna().all()
default_standard=SMILESStandardizer()
ordered['default_smiles']=[default_standard.standardize_smiles(s)[0] for s in ordered.smiles]
assert ordered.default_smiles.notna().all()
dedup={}
for label,features in [('ten_descriptors',names),('canonical_structure',['canonical']),('default_standardization',['default_smiles'])]:
    cols=['compound_id','y',*features]
    dh=DuplicateHandler(id_col='compound_id',activity_col='y',cols=False,rows=True,keep='first')
    kept=dh.fit_transform(ordered[cols].copy())
    removed=sorted(set(ordered.compound_id)-set(kept.compound_id))
    dedup[label]=dict(input_rows=len(ordered),kept=len(kept),removed_ids=removed,
                      removed_external=sorted(set(removed)&set(ext.compound_id)))
prior=ordered[ordered.split!='external']
pairlist=[]
for _,r in ordered[ordered.split=='external'].iterrows():
    for _,m in prior[prior.canonical==r.canonical].iterrows():
        pairlist.append(dict(external_id=int(r.compound_id),prior_id=int(m.compound_id),prior_split=m.split))
overlap={r['external_id'] for r in pairlist}
all_groups=[g.compound_id.astype(int).tolist() for _,g in ordered.groupby('canonical') if len(g)>1]
train_keys=set(ordered.loc[ordered.split=='train','canonical'])
cal_overlap=set(ordered.loc[(ordered.split=='test') & ordered.canonical.isin(train_keys),'compound_id'])
ext_repeated=set(dedup['canonical_structure']['removed_external'])-overlap
assert overlap=={267,269,275} and ext_repeated=={289} and cal_overlap=={146}
# Fields y and split never enter the point prediction; external labels are used only for scoring.
cp=ConformalPredictor(model=model,id_col='compound_id',activity_col='y',cv='prefit',method='base')
cp.fit(frame(test))
pro=cp.predict(frame(ext).drop(columns='y'),alpha=0.1)
assert list(pro.compound_id)==list(ext.compound_id)
np.testing.assert_allclose(pro['Predicted value'],replay.loc[ext.compound_id],rtol=0,atol=1e-10)
limits=np.stack(pro['Prediction Interval (alpha=0.1)'].values)
cal=pd.DataFrame({'Act':test.y.to_numpy(),'Pred':replay.loc[test.compound_id].to_numpy()})
pu=ICP.CP_homo(cal,alpha=.9)(pd.DataFrame({'Pred':replay.loc[ext.compound_id].to_numpy()}),act_col=None)
details=ext[['compound_id','y']].copy().reset_index(drop=True)
details['point']=pro['Predicted value'].to_numpy()
details['prior_exact']=details.compound_id.isin(overlap)
details['pro_lo'],details['pro_hi']=limits.T
details['pu_lo']=pu.Pred-pu.PI_width;details['pu_hi']=pu.Pred+pu.PI_width
uq={}
for label,sub in [('all45',details),('unique42',details[~details.prior_exact])]:
    uq[label]={}
    for tool in ['pro','pu']:
        lo,hi=sub[tool+'_lo'],sub[tool+'_hi'];ok=(sub.y>=lo)&(sub.y<=hi)
        n=len(sub); k=int(ok.sum()); ci=binomtest(k,n).proportion_ci(method='wilson')
        rows=[dict(lower=l,upper=h,nominal=.9) for l,h in zip(lo,hi)]
        result=intervals(rows,[dict(row=i+2,split='external',observed=v) for i,v in enumerate(sub.y)])
        assert result['groups'][0]['covered']==k
        uq[label][tool]=dict(n=n,covered=k,coverage=k/n,mean_width=float((hi-lo).mean()),
                             missed_ids=sub.loc[~ok,'compound_id'].tolist(),wilson95=[ci.low,ci.high])
        details[tool+'_covered']=(details.y>=details[tool+'_lo'])&(details.y<=details[tool+'_hi'])
assert len(details)==45 and len(overlap)==3
# Post hoc sensitivity for the within-external repeat and the train/calibration repeat.
ct=test[~test.compound_id.isin(cal_overlap)]
ce=ext[~ext.compound_id.isin(overlap|ext_repeated)]
cp2=ConformalPredictor(model=model,id_col='compound_id',activity_col='y',cv='prefit',method='base').fit(frame(ct))
lim2=np.stack(cp2.predict(frame(ce).drop(columns='y'),alpha=0.1)['Prediction Interval (alpha=0.1)'])
pu2=ICP.CP_homo(pd.DataFrame({'Act':ct.y.to_numpy(),'Pred':replay.loc[ct.compound_id].to_numpy()}),alpha=.9)(
        pd.DataFrame({'Pred':replay.loc[ce.compound_id].to_numpy()}),act_col=None)
uq['cal48_ext41']={}
for key,(lo,hi) in {'pro':lim2.T,'pu':(pu2.Pred-pu2.PI_width,pu2.Pred+pu2.PI_width)}.items():
    lo,hi=np.asarray(lo),np.asarray(hi); ok=(ce.y.to_numpy()>=lo)&(ce.y.to_numpy()<=hi)
    uq['cal48_ext41'][key]=dict(n=len(ok),covered=int(ok.sum()),coverage=float(ok.mean()),mean_width=float((hi-lo).mean()))
    for col,values in [('lo',lo),('hi',hi),('covered',ok)]:
        details[key+'_sensitivity_'+col]=details.compound_id.map(dict(zip(ce.compound_id,values)))
summary=dict(point=point,structure=dedup,matches=pairlist,all_duplicate_groups=all_groups,cal_overlap=sorted(cal_overlap),external_internal_removed=sorted(ext_repeated),uq=uq,versions={n:md.version(n) for n in ['proqsar','MAPIE','numpy','pandas','scikit-learn','rdkit']},
    python=platform.python_version(),puqsar_commit='6998b6d44a2908c0aa3c26de9d9e731d8e5d1ee2',
    doqsh_version='0.3.0a9',sha256={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [p/'PI3Kg-MLR.csv',p/'PI3Kg-MLR-equation.json',wheel,Path(ICP.__file__)]})
details.to_csv(out/'dis-kume-araliklari.csv',index=False,encoding='utf-8-sig')
(out/'sonuclar.json').write_text(json.dumps(summary,indent=2,allow_nan=False),encoding='utf8')
print(json.dumps(summary,indent=1))
