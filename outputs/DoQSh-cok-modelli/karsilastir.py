"""Run with the frozen comparison environment. All scores come from executable APIs."""
import csv, hashlib, json, math, re, sys, tempfile, time
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors
from sklearn.linear_model import LinearRegression
from proqsar.Model.ModelDeveloper.model_developer_utils import _get_ev_scoring
from proqsar.Data.Standardizer.smiles_standardizer import SMILESStandardizer
from proqsar.Preprocessor.Clean.duplicate_handler import DuplicateHandler
from proqsar.Evaluation.conformal_predictor import ConformalPredictor
from puqsar.calibrators.ICP import CP_homo
import puqsar.calibrators.ICP as icp
from importlib.metadata import version
p=Path(__file__).resolve().parent;g=p/'girdiler';out=p/'sonuclar';out.mkdir(exist_ok=True)
wheel=p.parent/'doqsh-0.3.0a9-py3-none-any.whl';sys.path.insert(0,str(wheel))
import doqsh
from doqsh.audit_model import audit as table_audit
from doqsh.extra_checks import intervals as check_intervals
assert doqsh.__version__=='0.3.0a9' and version('proqsar')=='0.0.9'
b=Path(icp.__file__).read_bytes()
assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes([0])+b).hexdigest()=='611a04eba24e89641e4290d6a737ccecf2a700ae'
def digest(x):return hashlib.sha256(x).hexdigest()
def save(name,obj):(out/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
def mathrmse(df):return math.sqrt(sum((v-w)**2 for v,w in zip(df.y,df.y_pred))/len(df))
std=SMILESStandardizer(normalize=False,tautomerize=False,handle_stereo=True)
def point_audit(fpath,modelpath):return table_audit(fpath,modelpath)
def do_scores(d,path,model,claim):
    r=point_audit(path,model)
    ss=r['metrics']['test']; assert ss['n_scored']==len(d[d.split=='test'])
    overlaps=next(f for f in r['findings'] if f['title'].startswith('Molekül örtüşmesi'))
    idx=overlaps['detail'].partition('(başlık 1): ')[2]
    assert ss['n_total']<=20 or int(overlaps['detail'].split('/')[0])<=20
    cross=[str(d.iloc[int(i)-2].audit_id) for i in re.findall(r'\d+',idx)]
    assert len(cross)==int(overlaps['detail'].split('/')[0])
    return {'metric':(abs(ss['rmse']-claim)>.005,[]),'cross':(overlaps['status']=='Risk tespit edildi',cross),'within':None}
def pro_scores(d,path,model,claim):
    sub=d[d.split=='test'];rmse=_get_ev_scoring('R',sub.y,sub.y_pred)['root_mean_squared_error']
    a=d.copy();a['key']=[std.standardize_smiles(s)[0] for s in d.smiles];assert a.key.notna().all()
    def removed(f):
        kept=DuplicateHandler(id_col='audit_id',activity_col='y',cols=False,rows=True,keep='first').fit_transform(f[['audit_id','y','key']].copy())
        return set(f.audit_id)-set(kept.audit_id)
    t=a[a.split=='test']; drop=removed(a); within=removed(t)
    cross=sorted(t.loc[t.audit_id.isin(drop)&t.key.isin(a.loc[a.split=='train','key']),'audit_id'])
    return {'metric':(abs(rmse-claim)>.005,[]),'cross':(bool(cross),cross),'within':(bool(within),sorted(within))}
def load(name):
    df=pd.read_csv(g/(name+'.csv'));spec=json.loads((g/(name+'-model.json')).read_text())
    df['id']=(df.compound_id.astype(str) if name=='pi3kg' else df.name.astype(str) if name=='esol' else df.id.astype(str))
    if name=='esol':
        mol=[Chem.MolFromSmiles(s) for s in df.smiles]
        for n in spec['features']:
            func=(lambda m:sum(a.GetIsAromatic() for a in m.GetAtoms())/m.GetNumAtoms()) if n=='AromaticAtomFraction' else getattr(Descriptors,n)
            df[n]=[func(m) for m in mol]
    df['replay']=spec['intercept']+df[spec['features']].to_numpy()@np.array(spec['coefficients'])
    df['key']=[Chem.MolToSmiles(Chem.MolFromSmiles(v)) for v in df.smiles]
    assert df.key.notna().all()
    return df
def prepared(d,name):
    # Reference structures from all earlier sets for ESOL; primary test only for PI3Kg and PIM-1.
    ref=d[d.split=='train']; val=d[d.split==('external' if name=='esol' else 'test')]
    v=pd.concat([ref.assign(split='train'),val.assign(split='test')],ignore_index=True)
    v=v.drop_duplicates('key',keep='first').copy().reset_index(drop=True)
    v['audit_id']=['ref-'+str(i) for i in range(len(v))]
    v['y_pred']=v['y_pred'].fillna(v.replay)
    return v
def fixtures(df,name):
    truth={}; pack=[]
    for key in ['metric','cross','within']:
        for bad in [False,True]:
            v=df.copy(); offenders=[]
            if bad and key in ['within','cross']:
                src=v[v.split==('train' if key=='cross' else 'test')].iloc[0].copy()
                src['audit_id']='added-'+key;src['split']='test';offenders=[src['audit_id']]
                v=pd.concat([v,src.to_frame().T],ignore_index=True)
            v[['y','y_pred']]=v[['y','y_pred']].astype(float)
            claim=round(mathrmse(v[v.split=='test']),6)+(.3 if bad and key=='metric' else 0.)
            tag=digest(f'{name}/{key}/{bad}'.encode())[:12]
            truth[tag]=dict(model=name,task=key,fault=bad,rows=offenders)
            folder=out/'vakalar'/tag;folder.mkdir(parents=True,exist_ok=True);file=folder/'data.csv'
            cols=['audit_id','id','smiles','split','y','y_pred']
            v[cols].to_csv(file,index=False)
            (folder/'claim.json').write_text(json.dumps(dict(metric='RMSE',split='test',value=claim)))
            pack.append((tag,file,folder/'claim.json'))
    return truth,pack

class Identity(LinearRegression):
    """Expose the same frozen point predictions to MAPIE as one numeric feature."""
    def fit(self,X,y=None):
        self.coef_=np.array([1.]);self.intercept_=0.;self.n_features_in_=1
        self.feature_names_in_=np.array(['point'],dtype=object);return self
def uq(name,df):
    if name=='pim1':return dict(status='yetersiz',n_test=7)
    if name=='pi3kg':c,e=df[df.split=='test'],df[df.split=='external']
    else:
        pool=df[df.split=='external'].copy()
        pool['hash']=[digest((i+'|'+s).encode()) for i,s in zip(pool.id,pool.smiles)]
        pool=pool.sort_values('hash');assert len(pool)==56;c,e=pool.iloc[:28],pool.iloc[28:]
    def fmt(d):return pd.DataFrame(dict(id=d.id,point=d.replay,activity=d.y)).reset_index(drop=True)
    a,b=fmt(c),fmt(e);model=Identity().fit(a[['point']])
    cp=ConformalPredictor(model=model,id_col='id',activity_col='activity',cv='prefit',method='base').fit(a)
    pres=cp.predict(b.drop(columns='activity'),alpha=.1);np.testing.assert_allclose(pres['Predicted value'],b.point)
    lim=np.stack(pres['Prediction Interval (alpha=0.1)'])
    gen=CP_homo(a.rename(columns={'activity':'Act','point':'Pred'}),alpha=.9)
    pred=gen(b[['point']].rename(columns={'point':'Pred'}),act_col=None)
    r={};details=b.copy()
    for nm,(lo,hi) in {'ProQSAR':lim.T,'puqsar':(pred.Pred-pred.PI_width,pred.Pred+pred.PI_width)}.items():
        lo,hi=np.asarray(lo),np.asarray(hi);obs=b.activity.to_numpy();ok=(lo<=obs)&(obs<=hi)
        do=check_intervals([dict(lower=l,upper=h,nominal=.9) for l,h in zip(lo,hi)],
                           [dict(row=i+2,split='external',observed=y) for i,y in enumerate(obs)])['groups'][0]
        assert do['covered']==int(ok.sum())
        r[nm]=dict(covered=int(ok.sum()),n=len(obs),width=float(np.mean(hi-lo)))
        details[nm+'_lo']=lo;details[nm+'_hi']=hi;details[nm+'_covered']=ok
    details.to_csv(out/(name+'-aralik.csv'),index=False)
    return dict(status='ok',cal=len(c),eval=len(e),calibration_evaluation_key_overlap=len(set(c.key)&set(e.key)),
                train_calibration_key_overlap=len(set(df[df.split=='train'].key)&set(c.key)),tools=r)

alltruth={};decisions=[];actual={};bounds={}
for name in ('esol','pi3kg','pim1'):
    df=load(name);mod=g/(name+'-model.json');actual[name]={}
    with tempfile.TemporaryDirectory() as tmp:
        csvpath=Path(tmp)/'data.csv';df.to_csv(csvpath,index=False)
        try:
            page=doqsh.audit(csvpath,mod,output=Path(tmp)/'native',scientific=False,atol=.005)
            actual[name]['public_model_api']='ok'
        except (ValueError,KeyError) as exc:actual[name]['public_model_api']=f'{type(exc).__name__}: {exc}'
        a=point_audit(csvpath,mod)
        for split in ['train','test','external']:
            sub=df[(df.split==split)&df.y_pred.notna()]
            if sub.empty:continue
            pr=_get_ev_scoring('R',sub.y,sub.y_pred)
            if split!='train':np.testing.assert_allclose(pr['root_mean_squared_error'],a['metrics'][split]['rmse'])
            actual[name][split]=dict(n=len(sub),mse=float(pr['mean_squared_error']),rmse=float(pr['root_mean_squared_error']),
                r2=float(pr['r2']),pearson2=float(sub.y.corr(sub.y_pred)**2),max_replay_gap=float((sub.replay-sub.y_pred).abs().max()))
    if name=='pim1':
        df[['id','split','y','y_pred','replay']].to_csv(out/'pim1-denklem.csv',index=False)
    truth,cases=fixtures(prepared(df,name),name);alltruth.update(truth)
    for tag,file,card in cases:
        claim=json.loads(card.read_text())['value'];tbl=pd.read_csv(file)
        for tool,runner in [('DoQSh',do_scores),('ProQSAR',pro_scores)]:
            results=runner(tbl,file,mod,claim)
            for task,v in results.items():
                decisions.append(dict(case=tag,tool=tool,task=task,flag=None if v is None else bool(v[0]),rows=[] if v is None else v[1]))
        for task in ['metric','cross','within']:decisions.append(dict(case=tag,tool='puqsar',task=task,flag=None,rows=[]))
    bounds[name]=uq(name,df)
save('beklenen.json',alltruth);save('arac-kararlari.json',decisions)
scored=[]
for d in decisions:
    t=alltruth[d['case']]
    if t['task']!=d['task']:continue
    flag=d['flag'];result='NA' if flag is None else ('TP' if flag and t['fault'] and d['rows']==t['rows'] else 'FN' if t['fault'] else 'FP' if flag else 'TN')
    scored.append(dict(model=t['model'],task=t['task'],tool=d['tool'],case=d['case'],fault=t['fault'],flag=flag,expected='|'.join(t['rows']),reported='|'.join(d['rows']),score=result))
pd.DataFrame(scored).to_csv(out/'vaka-puanlari.csv',index=False)
summary={k:dict(Counter(v['score'] for v in scored if v['tool']==k)) for k in ['DoQSh','ProQSAR','puqsar']}
save('ozet.json',dict(models=actual,uq=bounds,counts=summary,files={f.name:digest(f.read_bytes()) for f in [*sorted(g.glob('*')),p/'protokol.md',wheel]},versions={k:version(k) for k in ['numpy','pandas','rdkit','scikit-learn','proqsar','MAPIE']},doqsh=doqsh.__version__,puqsar='6998b6d44a2908c0aa3c26de9d9e731d8e5d1ee2'))
print(ascii((summary,actual,bounds)))
