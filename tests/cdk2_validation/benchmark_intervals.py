"""Replay the preselected CDK2 splits without modifying any archived case."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from rdkit import Chem
from doqsh import conformal_intervals

ROOT=Path(__file__).resolve().parent


def load(case):
    with (case/"data.csv").open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def key(r):
    return Chem.MolToSmiles(Chem.MolFromSmiles(r["smiles"]))


def run(out):
    out.mkdir(parents=True,exist_ok=False)
    folders=sorted((ROOT/"cases").glob("[ABC]_*"))
    c=load(folders[2])
    excluded={key(r) for r in c if r["split"]=="test"} & {key(r) for r in c if r["split"]=="train"}
    assert len(excluded)==25
    summaries={}
    for case in folders:
        name=case.name[0];rows=load(case)
        train=[r for r in rows if r["split"]=="train"]
        # Match prior A/B competitor comparison. Keep C intact to exercise both safety checks.
        pool=[r for r in rows if r["split"]=="test" and (name!="B" or key(r) not in excluded)]
        pool.sort(key=lambda r:hashlib.sha256(key(r).encode()).hexdigest())
        for r in pool[:len(pool)//2]: r["split"]="calibration"
        data=out/(name+".csv")
        with data.open("w",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(train+pool)
        summaries[name]={}
        for method in ("global","similarity"):
            page=conformal_intervals(data,method=method,fit_manifest=case/"fit_manifest.json",output=out/f"{name}-{method}")
            r=json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
            assert r["status"]==("blocked" if name=="C" else "computed")
            s=dict(status=r["status"],groups=r["groups"],calibration=r["calibration"],overlapping_structures=len(r["overlaps"]),
                   fit_stage_counts={e["stage"]:len(e["heldout"]) for e in r["fit_trace"]["events"]},
                   data_sha256=r["data_sha256"],rdkit=r["rdkit"])
            summaries[name][method]=s
            print(name,method,s["status"],s["groups"].get("all"),flush=True)
    assert summaries["C"]["global"]["fit_stage_counts"]["StandardScaler"]==403
    assert summaries["C"]["global"]["overlapping_structures"]==25
    (out/"summary.json").write_text(json.dumps(summaries,ensure_ascii=False,indent=2),encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("new_output",type=Path)
    run(p.parse_args().new_output)
