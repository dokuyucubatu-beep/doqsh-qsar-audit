"""Build the PIM-1 input from the public primary publication and ChEMBL records."""
from pathlib import Path
from xml.etree import ElementTree as ET
import json,csv,zipfile,io,urllib.request as u
from urllib.parse import urlencode
p=Path(__file__).resolve().parent
def read(name,url):
    cache=p/'kaynak-onbellek'/name
    if not cache.exists():
        cache.parent.mkdir(exist_ok=True);b=u.urlopen(url,timeout=45).read();cache.write_bytes(b)
    return cache.read_bytes()
base='https://pmc-oa-opendata.s3.amazonaws.com/PMC12796144.1/'
x=ET.fromstring(read('pim1.xml',base+'PMC12796144.1.xml'))
d=ET.fromstring(zipfile.ZipFile(io.BytesIO(read('pim1.docx',base+'sj-docx-1-bbi-10.1177_11779322251410083.docx'))).read('word/document.xml'))
n='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
t=d.findall('.//'+n+'tbl')[3]
rows=[[''.join(i.text or '' for i in c.iter(n+'t')).strip() for c in tr.findall(n+'tc')] for tr in t.findall(n+'tr')]
assert rows[0][2:9]==['LogP','MR','RB','MW','HBD','HBA','RC']
desc={r[0]:r for r in rows[1:]};assert len(desc)==28
q=urlencode({'molecule_chembl_id__in':','.join(sorted(desc)),'limit':100,'only':'molecule_chembl_id,molecule_structures'})
j=json.loads(read('pim1-chembl.json','https://www.ebi.ac.uk/chembl/api/data/molecule.json?'+q))
structures={r['molecule_chembl_id']:r['molecule_structures']['canonical_smiles'] for r in j['molecules']}
assert set(structures)==set(desc)
dest=p/'girdiler';dest.mkdir(exist_ok=True)
coef=[.57,-.03270,-.387,.0142,.762,-.179,-.30]
spec=dict(source='https://doi.org/10.1177/11779322251410083',equation=2,intercept=8.308,features=rows[0][2:9],coefficients=coef)
(dest/'pim1-model.json').write_text(json.dumps(spec,indent=2))
with (dest/'pim1.csv').open('w',newline='',encoding='utf8') as f:
    w=csv.writer(f);w.writerow(['id','smiles','split','y','y_pred',*spec['features']])
    for tab,split in [(5,'train'),(6,'test')]:
        for r in x.findall(f".//table-wrap[@id='table{tab}-11779322251410083']//tbody/tr"):
            uid,y,pred=[''.join(v.itertext()).strip() for v in r[:3]]
            assert desc[uid][-1].lower().startswith(split) and abs(float(y)-float(desc[uid][1]))<=.011
            w.writerow([uid,structures[uid],split,y,pred,*desc[uid][2:9]])
