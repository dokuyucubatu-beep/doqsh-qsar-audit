"""Run the reference-ledger challenge on the original FreeSolv inputs."""
import argparse,csv,hashlib,json
from pathlib import Path
from doqsh import audit

SHA="2d13f095713bc39b85f85dd7b4e5483fbb12fc694bf253bb1d92a4c4d484f260"
def write(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def run(inputs,dest):
    raw=inputs/"freesolv.txt"
    if hashlib.sha256(raw.read_bytes()).hexdigest()!=SHA:
        raise ValueError("FreeSolv snapshot mismatch")
    ledger=[]
    for l in raw.read_text(encoding="utf8").splitlines():
        if not l.strip() or l.startswith("#"):continue
        a=[x.strip() for x in l.split(";")]
        ledger.append(dict(compound_id=a[0],smiles=a[1],y=float(a[3]),unit="kcal/mol"))
    with (inputs/"data.csv").open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    dest.mkdir(parents=True,exist_ok=False)
    summary={}
    for name in ("clean","wrong_label","converted_reference","incomplete_reference"):
        d=dest/name;d.mkdir()
        ref=[r.copy() for r in ledger]; submitted=[r.copy() for r in rows]
        test=[r for r in submitted if r["split"]=="test"]
        if name=="wrong_label":
            for r in test:r["y"]=float(r["y"])*4.184
        elif name=="converted_reference":
            for r in ref:r.update(y=float(r["y"])*4.184,unit="kJ/mol")
        elif name=="incomplete_reference":
            delid,ambig,wrong=(r["compound_id"] for r in test[:3])
            ref=[r for r in ref if r["compound_id"]!=delid]
            ref.append(next(r.copy() for r in ref if r["compound_id"]==ambig))
            next(r for r in ref if r["compound_id"]==wrong)["smiles"]="[He]"
        write(d/"reference.csv",ref);write(d/"submitted.csv",submitted)
        page=audit(d/"submitted.csv",inputs/"model.json",reference=d/"reference.csv",target_unit="kcal/mol",
                   metadata=inputs/"card.json",output=d/"report")
        rpt=json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))
        c=rpt["target_check"]["counts"]
        hints=sum(bool(r["hint"]) for r in rpt["target_check"]["records"])
        if name=="incomplete_reference":
            assert c["test"]==dict(match=len(test)-3,ambiguous_reference=1,reference_missing=1,structure_mismatch=1)
        elif name=="wrong_label":
            nz=sum(float(r["y"])!=0 for r in test)
            assert c["test"].get("value_mismatch",0)==nz and hints==nz
        else:
            assert c["test"]=={"match":len(test)}
        assert c["train"]=={"match":len(rows)-len(test)} and not rpt["mismatched_rows"]
        summary[name]=dict(counts=c,alternative_unit_hints=hints,replay_mismatches=len(rpt["mismatched_rows"]))
    (dest/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf8")
    print(summary)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("inputs",type=Path);p.add_argument("destination",type=Path)
    a=p.parse_args();run(a.inputs,a.destination)
