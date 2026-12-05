import csv, json, re, zipfile
from collections import Counter
from pathlib import Path
from lxml import etree as E

p=Path(__file__).resolve().parent
a=E.parse(str(next(p.glob('*.xml'))))
w=E.fromstring(zipfile.ZipFile(next(p.glob('*.docx'))).read('word/document.xml'))
ns={'w':w.nsmap['w']}
tables=w.xpath('//w:tbl',namespaces=ns)
def rows(i):
    return [[''.join(c.xpath('.//w:t/text()',namespaces=ns)).strip() for c in tr.xpath('./w:tc',namespaces=ns)] for tr in tables[i].xpath('./w:tr',namespaces=ns)]
features=rows(3)[0][1:]
assert features==rows(8)[0][1:] and len(features)==10
def lookup(indices):
    pairs=[(int(r[0]),r[1:]) for i in indices for r in rows(i)[1:]]
    assert len(pairs)==len(dict(pairs))==290
    return dict(pairs)
smi=lookup([1,7]); descriptors=lookup([3,8])
records=[]
for t in [6,9]:
    for tr in a.xpath(f'//table-wrap[@id="Tab{t}"]//tbody/tr'):
        cells=tr.findall('td')
        cell=lambda i: ''.join(cells[i].itertext()).strip()
        k=int(re.match(r'\d+',cell(0))[0])
        group='external' if t==9 else ('test' if cells[0].find('bold') is not None else 'train')
        records.append([k,group,smi[k][0],float(cell(1)),float(cell(2)),*map(float,descriptors[k])])
assert Counter(r[1] for r in records)==dict(train=196,test=49,external=45)
assert len({r[0] for r in records})==290
with (p/'PI3Kg-MLR.csv').open('w',encoding='utf-8',newline='') as f:
    wr=csv.writer(f);wr.writerow(['compound_id','split','smiles','y','y_pred',*features]);wr.writerows(records)
spec=dict(source='https://doi.org/10.1038/s41598-022-09843-0',equation=4,model='MLR',endpoint='pIC50',features=features,intercept=9.670,coefficients=[-.891,.246,-.604,-.540,-1.727,-.732,.038,-12.244,-.039,.718],input='Published descriptor values in supplementary tables S4 and S9, in the listed order. Coefficients are rounded as published.')
(p/'PI3Kg-MLR-equation.json').write_text(json.dumps(spec,indent=2),encoding='utf8')
print(len(records),features)
