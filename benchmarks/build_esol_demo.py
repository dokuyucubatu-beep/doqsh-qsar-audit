"""Rebuild the benchmark from an explicitly supplied DeepChem delaney-processed.csv."""
import csv
import hashlib
import json
import random
import sys
from pathlib import Path
import numpy as np
from rdkit import Chem, rdBase
from sklearn.linear_model import LinearRegression
from doqsh import features, FEATURES, FORMAT


def build(source, dest):
    source, dest = Path(source), Path(dest)
    with source.open(encoding="utf-8-sig",newline="") as f:
        rows = list(csv.DictReader(f))
    random.Random(19).shuffle(rows)
    sample, keys = [], set()
    for r in rows:
        m = Chem.MolFromSmiles(r["smiles"].strip())
        if not m:
            continue
        k = Chem.MolToSmiles(m)
        if k not in keys:
            sample.append((k,float(r["measured log solubility in mols per litre"]),features(m)))
            keys.add(k)
        if len(sample)==180:
            break
    assert len(sample)==180
    train, test = sample[:140], sample[140:]+sample[:5]
    reg = LinearRegression().fit([x for _,_,x in train],[y for _,y,_ in train])
    dest.mkdir(parents=True,exist_ok=True)
    def write(name,obj):
        (dest/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding="utf-8")
    write("model.json",dict(format=FORMAT, features=FEATURES,coefficients=reg.coef_.tolist(),intercept=reg.intercept_,
                           rdkit_version=rdBase.rdkitVersion))
    write("card.json",dict(endpoint="ESOL · experimental aqueous solubility, log10(mol/L).",
          algorithm="Least-squares regression on 140 unique structures. 5 training records were deliberately added to the test set.",
          source="DeepChem delaney-processed.csv / Delaney 2004, DOI 10.1021/ci034243x.",
          source_sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
    with (dest/"data.csv").open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f)
        w.writerow(["smiles","split","y","y_pred"])
        for split, group in [("train",train),("test",test)]:
            for k,y,x in group:
                w.writerow([k,split,y,"" if split=="train" else float(reg.predict([x])[0])])


if __name__=="__main__":
    build(*sys.argv[1:])
