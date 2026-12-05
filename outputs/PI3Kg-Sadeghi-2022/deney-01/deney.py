"""python deney.py ; requires the sibling inputs, archived DoQSh wheel, NumPy, lxml, SciPy, RDKit."""
from collections import Counter
from decimal import Decimal as D
import csv, hashlib, json, platform, re, sys
from pathlib import Path

import numpy as np
from lxml import etree
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
import scipy
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent
SRC = OUT.parent
wheel = SRC.parent/'doqsh-0.3.0a9-py3-none-any.whl'
assert wheel.is_file()
sys.path.insert(0, str(wheel))
import doqsh
from doqsh.validation import metrics
assert doqsh.__version__ == '0.3.0a9' and str(wheel) in str(doqsh.__file__)
def dump_csv(name, rows):
    with (OUT/name).open('w', newline='', encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
spec = json.loads((SRC/'PI3Kg-MLR-equation.json').read_text(),parse_float=D)
b=spec['coefficients']; names=spec['features']; intercept=spec['intercept']
with (SRC/'PI3Kg-MLR.csv').open(encoding='utf-8-sig') as f:
    rows=list(csv.DictReader(f))
assert Counter(r['split'] for r in rows)==dict(train=196,test=49,external=45)
assert len(set(int(r['compound_id']) for r in rows))==290
xml=etree.parse(str(SRC/'PMC9005662.1.xml'))
refs={}
for t in (6,9):
    for tr in xml.xpath(f'//table-wrap[@id="Tab{t}"]//tbody/tr'):
        c=tr.findall('td'); k=int(re.match(r'\d+',c[0].xpath('string()')).group())
        refs[k]=set(c[-1].xpath('.//xref/@rid'))
        assert refs[k] and all(v.startswith('CR') for v in refs[k])
        rr=next(r for r in rows if int(r['compound_id'])==k)
        assert (rr['split'],D(rr['y']),D(rr['y_pred']))==('external' if t==9 else ('test' if c[0].find('bold') is not None else 'train'),D(c[1].xpath('string()')),D(c[2].xpath('string()')))

delta=D('0.0005'); half=D('0.005')
details=[]; mols={}; pred_by_id={}
generator=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=False)
par=Chem.SmilesParserParams();par.parseName=False
for r in rows:
    k=int(r['compound_id']); x=[D(r[n]) for n in names]; printed=D(r['y_pred'])
    pred=intercept+sum(v*c for v,c in zip(x,b,strict=True))
    diff=pred-printed; bound=half+delta+sum(delta*(abs(v)+abs(c))+delta**2 for v,c in zip(x,b))
    details.append(dict(id=k,split=r['split'],observed=r['y'],published=printed,equation4=pred,
        difference=diff,abs_difference=abs(diff),rounding_upper=bound,within_005=abs(diff)<=half,
        within_bound=abs(diff)<=bound,refs='|'.join(sorted(refs[k]))))
    pred_by_id[k]=pred
    m=Chem.MolFromSmiles(r['smiles'],par)
    if m is not None and m.GetNumAtoms():
        clean=Chem.Mol(m);Chem.RemoveStereochemistry(clean)
        mols[k]=(Chem.MolToSmiles(m),Chem.MolToSmiles(clean),
                 MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False),generator.GetFingerprint(m))
ids={s:[d['id'] for d in details if d['split']==s] for s in ['train','test','external']}
held=[];structure={}
for s in ('train','test'):
    ref=[k for k in ids[s] if k in mols]; subset=[]
    for k in ids['external']:
        good=k in mols
        exact=[];nost=[];scaf=[];best=[];score=None
        if good:
            iso,flat,sc,fp=mols[k]
            exact=[i for i in ref if mols[i][0]==iso]
            nost=[i for i in ref if mols[i][1]==flat]
            scaf=[i for i in ref if sc and mols[i][2]==sc]
            sims=DataStructs.BulkTanimotoSimilarity(fp,[mols[i][3] for i in ref])
            score=max(sims);best=[i for i,v in zip(ref,sims) if v==score]
        ids_string=lambda lst:'|'.join(map(str,lst))
        ent=dict(external_id=k,reference_split=s,structure_readable=good,exact_ids=ids_string(exact),no_stereo_ids=ids_string(nost),scaffold_ids=ids_string(scaf),
                 nearest_ids=ids_string(best),max_tanimoto=score,shared_references='|'.join(sorted(refs[k]&set.union(*(refs[i] for i in ids[s])))))
        subset.append(ent)
    held+=subset
    scores=[u['max_tanimoto'] for u in subset if u['structure_readable']]
    structure[s]=dict(readable_reference=len(ref),readable_external=len(scores),exact=sum(bool(u['exact_ids']) for u in subset),
        ignoring_stereo=sum(bool(u['no_stereo_ids']) for u in subset),same_scaffold=sum(bool(u['scaffold_ids']) for u in subset),
        similarity_ge_085=sum(v>=.85 for v in scores),median_nearest=float(np.median(scores)),max_nearest=max(scores),
        shared_source_rows=sum(bool(u['shared_references']) for u in subset),external_sources=sorted(set.union(*(refs[i] for i in ids['external']))),ref_sources=sorted(set.union(*(refs[i] for i in ids[s]))))

train_y=[float(r['y']) for r in rows if r['split']=='train']
def joint(rr):
    # Each b has a fixed sign in its rounding interval. Independent input perturbations
    # can shift b.x by up to delta*sum(abs(b)), so a common-coefficient feasibility
    # test can be written as linear constraints. Ancillary to rowwise protocol.
    X=np.array([[1.]+[float(r[n]) for n in names] for r in rr]); sign=np.sign(np.array([0.,*map(float,b)]))
    yy=np.array([float(r['y_pred']) for r in rr]); h=float(delta)
    A=np.vstack([X-h*sign,-X-h*sign]); v=np.r_[yy+.005,-yy+.005]
    sol=linprog(np.zeros(len(names)+1),A_ub=A,b_ub=v,bounds=[(float(t)-h,float(t)+h) for t in [intercept,*b]],method='highs')
    assert sol.status in [0,2], sol.message
    return sol.success
result={}
for s in ids:
    sub=[d for d in details if d['split']==s]; obs=[float(d['observed']) for d in sub]
    m={field:metrics(obs,[float(d[field]) for d in sub],train_y) for field in ('published','equation4')}
    result[s]=dict(n=len(sub),within_005=sum(d['within_005'] for d in sub),within_bound=sum(d['within_bound'] for d in sub),
                   max_abs=float(max(d['abs_difference'] for d in sub)),bound_range=list(map(float,(min(d['rounding_upper'] for d in sub),max(d['rounding_upper'] for d in sub)))),
                   outside_ids=[d['id'] for d in sub if not d['within_bound']],joint_precision_feasible=joint([r for r in rows if r['split']==s]),metrics=m)
    for field in m:
        diff=np.array([float(d[field])-float(d['observed']) for d in sub])
        assert np.isclose(m[field]['rmsep'],np.sqrt(np.mean(diff**2))) and np.isclose(m[field]['q2_f2'],1.-diff@diff/np.sum((obs-np.mean(obs))**2))
dump_csv('tahminler.csv',details);dump_csv('dis-yapi-kontrolu.csv',held)
summary=dict(sets=result,structural=structure,unreadable_ids=sorted(set(refs)-set(mols)),joint_all=joint(rows),
             versions=dict(python=platform.python_version(),doqsh=doqsh.__version__,numpy=np.__version__,rdkit=rdBase.rdkitVersion,scipy=scipy.__version__),
             sha256={p.name:sha(p) for p in [*sorted(SRC.glob('*.*')),wheel,OUT/'protokol.md'] if p.is_file()})
(OUT/'sonuclar.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8')
print('unreadable',summary['unreadable_ids'],'joint',summary['joint_all'])
for s,v in result.items():
    print(s,{k:n for k,n in v.items() if k!='metrics'})
    print({k: {stat: round(n[stat],5) for stat in ['rmsep','q2_f2','pearson_r2','ccc']} for k,n in v['metrics'].items()})
print(structure)

# Supplementary checks prompted by the initial comparison. These do not change
# the primary endpoint, membership, or rounding rules in the protocol.
test_rows=[d for d in details if d['split']=='test']
resid=np.array([float(abs(d['published']-D(d['observed']))) for d in test_rows])
rmse_band=[float(np.sqrt(np.mean(v*v))) for v in (np.maximum(resid-.01,0),resid+.01)]
matches=[u for u in held if u['exact_ids']]
matched_ids={u['external_id'] for u in matches}
novel=[d for d in details if d['split']=='external' and d['id'] not in matched_ids]
novel_m=metrics([float(d['observed']) for d in novel],[float(d['equation4']) for d in novel],train_y)
summary['additional_checks']=dict(published_pairs_rmsep_rounding_range_test=rmse_band,
        external_exact_matches=matches,external_without_exact_match=novel_m,
        distinct_external_with_shared_scaffold=len({u['external_id'] for u in held if u['scaffold_ids']}))
(OUT/'sonuclar.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf8')
print('rounding band',rmse_band,'unique_external',novel_m['n'],novel_m['rmsep'])
