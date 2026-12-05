"""Re-fit OLS and a preselected ridge (alpha=10) on training folds only."""
import csv
import json
import re
from collections import Counter
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import sklearn
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.base import clone
from sklearn.dummy import DummyRegressor
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

out = Path(__file__).resolve().parent
p = out.parent
with (p/'PI3Kg-MLR.csv').open(encoding='utf8') as f:
    rr = [r for r in csv.DictReader(f) if r['split']=='train']
ids = [int(r['compound_id']) for r in rr]
assert len(set(ids))==len(rr)==196
features = json.loads((p/'PI3Kg-MLR-equation.json').read_text())['features']
X = np.array([[float(r[c]) for c in features] for r in rr])
y = np.array([float(r['y']) for r in rr])
scaffolds = [MurckoScaffold.MurckoScaffoldSmiles(mol=Chem.MolFromSmiles(r['smiles'])) or '(acyclic)' for r in rr]
ref = {}
for row in ET.parse(p/'PMC9005662.1.xml').findall('.//table-wrap[@id="Tab6"]//tbody/tr'):
    cells = row.findall('td')
    k = int(re.match(r'\d+', ''.join(cells[0].itertext())).group())
    if k in ids:
        refs = {i.get('rid') for i in cells[-1].findall('.//xref')}
        assert len(refs)==1
        ref[k] = refs.pop()
methods = {'ortalama':DummyRegressor(), 'MLR':make_pipeline(StandardScaler(),LinearRegression()),
           'Ridge':make_pipeline(StandardScaler(),Ridge(alpha=10))}
def rmse(y,pred):
    return float(np.sqrt(np.mean((y-pred)**2)))
report = {'n':len(y), 'versions':{'sklearn':sklearn.__version__,'rdkit':rdBase.rdkitVersion,'numpy':np.__version__},'checks':{}}
oof=[]
for name, groups, splitter in [('iskelet',scaffolds,GroupKFold(5)), ('kaynak',[ref[k] for k in ids],LeaveOneGroupOut())]:
    groups=np.array(groups)
    pred={m:np.full(len(y),np.nan) for m in methods}
    fold_results=[]
    for fold,(tr,te) in enumerate(splitter.split(X,y,groups),1):
        assert set(groups[tr]).isdisjoint(groups[te])
        for m,obj in methods.items():
            assert np.isnan(pred[m][te]).all()
            pred[m][te]=clone(obj).fit(X[tr],y[tr]).predict(X[te])
        fold_results.append(dict(fold=fold,n=len(te),**{m:rmse(y[te],z[te]) for m,z in pred.items()}))
        oof.extend(dict(scheme=name,fold=fold,id=ids[i],group=groups[i],observed=y[i],**{m:z[i] for m,z in pred.items()}) for i in te)
    assert all(np.isfinite(z).all() for z in pred.values())
    report['checks'][name]=dict(groups=len(set(groups)),largest=max(Counter(groups).values()),folds=fold_results,
        pooled_rmse={m:rmse(y,z) for m,z in pred.items()},
        pooled_mae={m:float(np.mean(np.abs(y-z))) for m,z in pred.items()})
(out/'sonuc.json').write_text(json.dumps(report,indent=2),encoding='utf8')
with (out/'kat-tahminleri.csv').open('w',newline='',encoding='utf-8-sig') as f:
    w=csv.DictWriter(f,fieldnames=list(oof[0]));w.writeheader();w.writerows(oof)
for k,t in report['checks'].items():
    print(k,t['groups'],t['largest'],t['pooled_rmse'],[(a['n'],round(a['MLR']-a['Ridge'],3)) for a in t['folds']])
