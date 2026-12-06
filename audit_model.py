"""Local, prediction-based audit of a submitted regression model."""
import argparse
import csv
import hashlib
import html
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def number(value):
    try:
        x = float(value)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def stereo_overlap(parts):
    """Compare evaluation records with their references after removing only stereochemistry.

    Test records are compared with train; external records with train and test,
    the same references used for exact structure overlap.
    """
    cache = {}
    def without_stereo(key):
        if key not in cache:
            mol = Chem.MolFromSmiles(key)
            Chem.RemoveStereochemistry(mol)
            cache[key] = Chem.MolToSmiles(mol, isomericSmiles=True)
        return cache[key]
    index = {split: defaultdict(list) for split in ("train", "test")}
    for split, rows in index.items():
        for row, key, *_ in parts[split]:
            if key:
                rows[without_stereo(key)].append((row, key))
    def others(split, key):
        return [i for i, other in index[split].get(without_stereo(key), ()) if key != other]
    matches = []
    for split in ("test", "external"):
        for row, key, *_ in parts[split]:
            if key:
                train = others("train", key)
                test = others("test", key) if split == "external" else []
                if train or test:
                    matches.append(dict(row=row, split=split, train_rows=train, test_rows=test))
    return matches


def audit(data, model, metadata=None, *, require_train=True):
    meta = json.loads(Path(metadata).read_text(encoding="utf-8-sig")) if metadata else {}
    if not isinstance(meta, dict) or any(not isinstance(v, str) for v in meta.values()):
        raise ValueError("The model card must be a JSON object with text fields.")
    if model is not None and not Path(model).stat().st_size:
        raise ValueError("The model file is empty.")
    findings = []
    def add(title, status, detail):
        findings.append(dict(title=title, status=status, detail=detail))
    def declaration(title, field):
        value = meta.get(field, "").strip()
        add(title, "Researcher declaration" if value else "Not provided",
            value or "The model card contains no description.")

    parts = {k: [] for k in ("train", "test", "external")}
    with Path(data).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        missing = {"smiles", "split", "y", "y_pred"} - set(fields)
        if missing or len(set(fields)) != len(fields):
            raise ValueError("Check the CSV headers. Required fields: smiles, split, y, y_pred.")
        for i, row in enumerate(reader, 2):
            split = (row["split"] or "").strip().lower()
            if split not in parts or None in row:
                raise ValueError(f"CSV row {i}: invalid split label or column count.")
            s = (row["smiles"] or "").strip()
            m = Chem.MolFromSmiles(s) if s else None
            key = Chem.MolToSmiles(m) if m is not None and m.GetNumAtoms() else None
            scaffold = MurckoScaffoldSmiles(mol=m) if key else None
            point=number(row["y"]) if (row.get("relation") or "=").strip()=="=" else None
            parts[split].append((i, key, scaffold, point, number(row["y_pred"])))
    if require_train and not parts["train"]:
        raise ValueError("At least one train record and one test or external record are required.")
    if not (parts["test"] or parts["external"]):
        raise ValueError("At least one test or external record is required.")
    if not parts["train"]:
        add("Training records", "No data provided", "Structural overlap with training and training-referenced metrics cannot be verified.")
    declaration("Measured property and unit (endpoint)", "endpoint")
    declaration("Algorithm and preprocessing", "algorithm")
    declaration("Molecular standardization protocol", "standardization")
    invalid = sum(r[1] is None for rows in parts.values() for r in rows)
    add("Structure readability", "Missing structure information" if invalid else "Computed",
        f"Structure could not be read in {invalid} rows. Canonical isomeric SMILES were compared. Salt and tautomer equivalence were not examined.")
    metrics = {}
    stereo = stereo_overlap(parts)
    partial = invalid or not parts["train"]
    status = "Match observed" if stereo else ("Insufficient data" if partial else "No match observed")
    add("Records matching the training set except for stereochemistry", status,
        f"{len(stereo)} evaluation records matched at least one different reference structure once stereochemistry was removed. "
        "Test records were compared with training, external records with training and test. "
        "Isotope labels were kept. Unspecified stereochemistry also counts as a difference. "
        "This match alone is not evidence of leakage. Exact structure duplicates are counted separately."
        + (" Missing training data or unreadable structures limit the comparison." if partial else ""))
    for name in ("test", "external"):
        rows = parts[name]
        if not rows:
            continue
        ref = parts["train"] + (parts["test"] if name == "external" else [])
        reference = "train + test" if name == "external" else "train"
        keys = {r[1] for r in ref if r[1]}
        shared = [r[0] for r in rows if r[1] and r[1] in keys]
        incomplete = not parts["train"] or any(r[1] is None for r in rows + ref)
        add(f"Molecule overlap ({reference} / {name})",
            "Risk detected" if shared else ("Partially evaluated" if incomplete else "No overlap observed"),
            f"{len(shared)}/{len(rows)} evaluation rows also appear in the reference set. "
            + ("First row numbers (header = 1): " + ", ".join(map(str, shared[:20])) if shared else ""))
        rings = {r[2] for r in ref if r[2]}
        nring = sum(bool(r[2]) for r in rows)
        shared_ring = sum(bool(r[2]) and r[2] in rings for r in rows)
        add(f"Scaffold separation ({reference} / {name})", "Overlap observed" if shared_ring else
            ("Partially evaluated" if incomplete or nring != len(rows) or not rings else "No overlap observed"),
            f"{shared_ring}/{nring} ring-containing evaluation records share a Bemis–Murcko scaffold. "
            "Acyclic structures are excluded from the comparison. This check does not show that cross-validation was done.")
        valid = [(y, p) for _, _, _, y, p in rows if y is not None and p is not None]
        n = len(valid)
        total = sum((y-p)**2 for y,p in valid)
        mean = sum(y for y,_ in valid)/n if n else None
        ss = sum((y-mean)**2 for y,_ in valid)
        metrics[name] = dict(n_total=len(rows), n_scored=n, rmse=math.sqrt(total/n) if n else None,
                             mae=sum(abs(y-p) for y,p in valid)/n if n else None,
                             r2=1-total/ss if ss and n > 1 else None)
    declaration("Y-randomization", "y_randomization")
    declaration("Applicability domain", "applicability_domain")
    declaration("SHAP analysis", "shap")
    declaration("Mechanistic interpretation", "mechanism")
    declaration("Prediction uncertainty and calibration", "uncertainty")
    add("Independent external validation", "Origin review needed" if parts["external"] else "No external set provided",
        f'{len(parts["external"])} external records. ' + (meta.get("external_origin") or "Independent origin not verified."))
    return dict(version="0.1", rdkit=rdBase.rdkitVersion, counts={k:len(v) for k,v in parts.items()},
                inputs={k:dict(name=Path(p).name, sha256=digest(p)) for k,p in
                        [("data",data),("model",model),("metadata",metadata)] if p},
                findings=findings, metrics=metrics, stereo_overlap=stereo, scope="Regression audit. The model file was recorded only by its SHA-256. "
                "Predictions were not reproduced. Results rest on the submitted data and split labels. "
                "This is not an OECD compliance approval.")


def render(report):
    esc = lambda x: html.escape(str(x))
    rows = "".join(f"<tr><th>{esc(f['title'])}</th><td>{esc(f['status'])}</td><td>{esc(f['detail'])}</td></tr>" for f in report["findings"])
    fmt = lambda x: "—" if x is None else f"{x:.4g}"
    scores = "".join(f"<tr><th>{esc(k)}</th><td>{v['n_scored']} / {v['n_total']}</td>" +
                     "".join(f"<td>{fmt(v[m])}</td>" for m in ("rmse","mae","r2"))+"</tr>" for k,v in report["metrics"].items())
    files = "".join(f"<li>{esc(v['name'])} <code>{esc(v['sha256'])}</code></li>" for v in report["inputs"].values())
    return f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>QSAR-Inspector audit</title>
<style>body{{max-width:1050px;margin:3em auto;padding:0 1em;font:16px/1.55 system-ui;color:#172e39}}h1,h2{{color:#075658}}
table{{border-collapse:collapse;width:100%}}th,td{{padding:.6em;text-align:left;border-bottom:1px solid #ccdada}}code{{overflow-wrap:anywhere}}</style>
<h1>QSAR-Inspector</h1><p>{esc(report['scope'])}</p><h2>Performance of submitted predictions</h2>
<table><tr><th>Set</th><th>Scored / total</th><th>RMSE</th><th>MAE</th><th>R²</th></tr>{scores}</table>
<p>A record is excluded from the metrics if its measurement or prediction is missing. A dash marks an undefined value.</p>
<h2>Audit findings</h2><table><tr><th>Check</th><th>Result</th><th>Basis and limits</th></tr>{rows}</table>
<h2>File identities</h2><ul>{files}</ul><p>Version {esc(report['version'])} · RDKit {esc(report['rdkit'])}</p></html>"""


def save(data, model, metadata, output):
    dest = Path(output)
    # A new report directory prevents accidental replacement of inputs or past audits.
    report = audit(data, model, metadata)
    payload = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
    page = render(report)
    dest.mkdir(parents=True, exist_ok=False)
    (dest/"audit.json").write_text(payload, encoding="utf-8")
    (dest/"report.html").write_text(page, encoding="utf-8")
    return dest/"report.html"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data")
    parser.add_argument("model")
    parser.add_argument("output", help="New report directory")
    parser.add_argument("--metadata")
    args = parser.parse_args()
    print(save(args.data, args.model, args.metadata, args.output))
