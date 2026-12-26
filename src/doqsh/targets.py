"""Check submitted measurements against a separately supplied reference table."""
import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem

from .audit_model import check_headers, read_csv_text
from .rows import csv_safe

# Scale to kJ/mol. No guessing of log bases, endpoints or dimension.
ENERGY = {"kJ/mol": 1., "kcal/mol": 4.184}
MOLAR = {"M":0,"mM":3,"uM":6,"µM":6,"μM":6,"nM":9,"pM":12}
REVERSE = {"=":"=","<":">",">":"<","<=":">=",">=":"<="}

NOT_SUBMITTED_NOTE = ("Reference records with no submitted row. These were declared in the reference table and are "
                      "absent from the audited file, so no prediction, score or check in this report covers them. "
                      "A reference that lists exactly the audited records gives 0 here; a reference that deliberately "
                      "covers more records than this dataset gives a positive count and that is expected. "
                      "This is a count of what is missing from the submission, not a finding about any submitted record.")


def numeric(v):
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def key(s):
    mol = Chem.MolFromSmiles((s or "").strip())
    return Chem.MolToSmiles(mol) if mol is not None and mol.GetNumAtoms() else None


def compare(rows, reference, target_unit, tolerance):
    if target_unit not in (*ENERGY,"pIC50") or not math.isfinite(tolerance) or tolerance < 0:
        raise ValueError("The target unit must be kcal/mol, kJ/mol or pIC50, and the tolerance a finite, non-negative number.")
    if not rows or not {"compound_id","smiles","y","split"} <= rows[0].keys():
        raise ValueError("The measurement audit requires the compound_id, smiles, y and split columns.")
    source = Path(reference)
    index = defaultdict(list)
    with read_csv_text(source) as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        check_headers(fields, ("compound_id","smiles","y","unit"), source)
        if len(fields)!=len(set(fields)) or not {"compound_id","smiles","y","unit"} <= set(fields):
            raise ValueError("The reference CSV columns must be compound_id, smiles, y, unit.")
        for i, item in enumerate(reader, 2):
            ident = (item["compound_id"] or "").strip()
            if not ident:
                raise ValueError(f"Reference record {i}: empty ID.")
            index[ident].append((i,item))
    findings=[]
    counts=defaultdict(Counter)
    for i,row in enumerate(rows,2):
        ident=(row["compound_id"] or "").strip()
        hits=index.get(ident,[])
        val=numeric(row["y"])
        result=dict(row=i,split=row["split"].strip().lower(),compound_id=ident,
                    reference_rows=[j for j,_ in hits],observed=val,reference_value=None,
                    reference_unit=None,expected=None,abs_delta=None,hint=None)
        if not hits:
            status="reference_missing"
        elif len(hits)>1:
            status="ambiguous_reference"
        else:
            item=hits[0][1]
            a,b=key(row["smiles"]),key(item["smiles"])
            v=numeric(item["y"])
            unit=(item["unit"] or "").strip()
            result.update(reference_value=v,reference_unit=unit)
            if a is None or b is None:
                status="structure_unreadable"
            elif a!=b:
                status="structure_mismatch"
            elif target_unit=="pIC50":
                rel=(item.get("relation") or "=").strip()
                obsrel=(row.get("relation") or "=").strip()
                src=(item.get("assay_id") or "").strip()
                submitted=(row.get("assay_id") or "").strip()
                if (item.get("endpoint") or "").strip().upper()!="IC50":
                    status="endpoint_unverified"
                elif not src or not submitted or src!=submitted:
                    status="assay_unverified"
                elif unit not in MOLAR:
                    status="unsupported_unit"
                elif v is None or v<=0 or val is None:
                    status="unusable_measurement"
                elif rel not in REVERSE or obsrel not in REVERSE:
                    status="unsupported_relation"
                else:
                    expected=MOLAR[unit]-math.log10(v)
                    delta=abs(val-expected)
                    result.update(expected=expected,abs_delta=delta)
                    if obsrel!=REVERSE[rel]:status="relation_mismatch"
                    elif delta>tolerance:status="value_mismatch"
                    else:status="match" if rel=="=" else "bound_match"
            elif unit not in ENERGY:
                status="unsupported_unit"
            elif v is None or val is None:
                status="unusable_measurement"
            elif (item.get("relation") or "=").strip() not in REVERSE or (row.get("relation") or "=").strip() not in REVERSE:
                status="unsupported_relation"
            else:
                rel=(item.get("relation") or "=").strip()
                obsrel=(row.get("relation") or "=").strip()
                expected=v*(ENERGY[unit]/ENERGY[target_unit])
                delta=abs(val-expected)
                result.update(expected=expected,abs_delta=delta)
                # Unit scaling is a positive factor, so an inequality keeps its direction.
                if obsrel!=rel:status="relation_mismatch"
                elif delta>tolerance:status="value_mismatch"
                else:status="match" if rel=="=" else "bound_match"
                if status=="value_mismatch":
                    other=next(u for u in ENERGY if u!=target_unit)
                    if abs(val-v*(ENERGY[unit]/ENERGY[other]))<=tolerance:
                        result["hint"]="numeric_value_consistent_with_"+other
        result["status"]=status
        counts[result["split"]][status]+=1
        findings.append(result)
    # The loop above walks the submitted rows, so a reference record with no submitted
    # row is never examined. Report those separately: a record that was declared and
    # then not submitted is a record this audit could not see at all.
    submitted={(row["compound_id"] or "").strip() for row in rows}
    absent=[(j,ident) for ident,hits in index.items() if ident not in submitted for j,_ in hits]
    absent.sort()
    return dict(reference_file=source.name,sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                target_unit=target_unit,tolerance=tolerance,counts=dict(counts),records=findings,
                not_submitted=dict(note=NOT_SUBMITTED_NOTE,n=len(absent),
                                   reference_rows=[j for j,_ in absent],
                                   compound_ids=[ident for _,ident in absent]))


def write_csv(dest, findings):
    with dest.open("w",encoding="utf-8-sig",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=findings[0].keys())
        writer.writeheader()
        for r in findings:
            row={**r,"reference_rows":" ".join(map(str,r["reference_rows"]))}
            for k,v in row.items():
                if isinstance(v,str):
                    row[k]=csv_safe(v)
            writer.writerow(row)
