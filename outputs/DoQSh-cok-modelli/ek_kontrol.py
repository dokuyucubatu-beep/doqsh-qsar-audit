"""Post hoc common row comparison, kept separate from the released tools' scores."""
from pathlib import Path
import csv,json,collections
from rdkit import Chem
p=Path(__file__).resolve().parent/'sonuclar'
expected=json.loads((p/'beklenen.json').read_text())
engine=json.loads((p/'arac-kararlari.json').read_text())
counts=collections.Counter();traces=[]
for tag in sorted(expected):
    with (p/'vakalar'/tag/'data.csv').open(encoding='utf8') as f:rows=list(csv.DictReader(f))
    seen={};pairs=[]
    for r in rows:
        if r['split']!='test':continue
        key=Chem.MolToSmiles(Chem.MolFromSmiles(r['smiles']),isomericSmiles=True)
        if key in seen:pairs.append([seen[key],r['audit_id']])
        else:seen[key]=r['audit_id']
    truth=expected[tag]; extra=[b for _,b in pairs]
    assert extra==(truth['rows'] if truth['task']=='within' else [])
    if truth['task']=='within':
        counts['TP' if extra else 'TN']+=1
    traces.append(dict(case=tag,pairs=pairs))
# All runnable decisions across all case copies, including non-target controls.
allchecks={}
for tool in ['DoQSh','ProQSAR','puqsar']:
    c=collections.Counter()
    for d in engine:
        if d['tool']!=tool:continue
        t=expected[d['case']]
        fault=t['fault'] and t['task']==d['task']
        isright=d['flag']==fault and d['rows']==(t['rows'] if fault else [])
        c['NA' if d['flag'] is None else ('TP' if isright else 'FN') if fault else ('TN' if isright else 'FP')]+=1
    allchecks[tool]=dict(c)
(p/'ek-kontrol.json').write_text(json.dumps(dict(prototype_same_split=dict(counts),pairs=traces,allchecks=allchecks),indent=2))
print(counts,allchecks)
