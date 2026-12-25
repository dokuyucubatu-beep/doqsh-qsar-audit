"""Local, prediction-based audit of a submitted regression model."""
import argparse
import csv
import hashlib
import html
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

from .rows import is_masked


def read_csv_text(path):
    """Return the CSV text as a file-like object. Only UTF-8 (with or without BOM) is accepted.

    Other encodings are refused with a message instead of being guessed at.
    """
    path = Path(path)
    raw = path.read_bytes()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as e:
        kind = "UTF-16" if raw[:2] in (b"\xff\xfe", b"\xfe\xff") else "a non-UTF-8 encoding such as Windows-1252/Latin-1"
        raise ValueError(f"{path.name} is not valid UTF-8 (byte {e.start}); it looks like {kind}. "
                         "Re-save it as CSV UTF-8 (in Excel: Save As > CSV UTF-8) and run again.") from None
    return io.StringIO(text, newline="")


def check_headers(fields, required, path):
    """Raise a ValueError naming the missing columns and the headers that were found."""
    fields = list(fields or [])
    missing = [c for c in required if c not in fields]
    if not missing:
        return
    found = ", ".join(repr(f) for f in fields) or "none"
    msg = f"{Path(path).name}: missing required column(s): {', '.join(missing)}. Found: {found}."
    hints = []
    if len(fields) == 1 and any(d in fields[0] for d in ";\t|"):
        d = next(d for d in ";\t|" if d in fields[0])
        hints.append(f"The whole header was read as one column; the file seems to use {'a semicolon' if d == ';' else repr(d)} as separator. "
                     "Save it with commas.")
    for c in missing:
        close = [f for f in fields if f.replace("\u00a0", " ").strip().lower() == c]
        if close:
            hints.append(f"{close[0]!r} differs from {c!r} only in letter case, spaces or a non-breaking space; "
                         "column names must match exactly (lower case, no surrounding spaces).")
    raise ValueError(msg + (" " + " ".join(hints) if hints else ""))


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


def _masked(rest):
    """The w = 0 flag of a parts tuple, False when the caller supplied none."""
    return bool(rest[3]) if len(rest) > 3 else False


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
        for row, key, *rest in parts[split]:
            # rest is (scaffold, y, y_pred, masked) when audit() builds parts;
            # callers that pass bare (row, key) pairs carry no mask.
            if key and not _masked(rest):
                rows[without_stereo(key)].append((row, key))
    def others(split, key):
        return [i for i, other in index[split].get(without_stereo(key), ()) if key != other]
    matches = []
    for split in ("test", "external"):
        for row, key, *rest in parts[split]:
            if key and not _masked(rest):
                train = others("train", key)
                test = others("test", key) if split == "external" else []
                if train or test:
                    matches.append(dict(row=row, split=split, train_rows=train, test_rows=test))
    return matches


#: The shape of audit.json. Bumped when a field changes meaning.
REPORT_SCHEMA = "0.1"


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
    masked = {k: 0 for k in parts}
    with read_csv_text(data) as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        check_headers(fields, ("smiles", "split", "y", "y_pred"), data)
        if len(set(fields)) != len(fields):
            raise ValueError("Check the CSV headers: a column name appears more than once.")
        for i, row in enumerate(reader, 2):
            split = (row["split"] or "").strip().lower()
            # `None in row` tests the row's keys, so it catches an extra column
            # and never a short one: csv.DictReader fills a missing trailing
            # field with None as a *value*. A short row whose split was still
            # valid therefore passed, number(None) returned None, and the row
            # left the scored total with no error and no warning. The DeepChem
            # reader already tests the values for this.
            if split not in parts or None in row or None in row.values():
                raise ValueError(f"CSV row {i}: invalid split label or column count.")
            # w = 0 excludes the row from fitting and audit computations
            # (doqsh.rows.is_masked). The row stays in its split, because it is
            # in the file and the split guards below count it, but it feeds no
            # metric and no overlap comparison: a row that was never fitted
            # cannot leak into an evaluation set.
            drop = is_masked(row, i)
            if drop:
                masked[split] += 1
            s = (row["smiles"] or "").strip()
            m = Chem.MolFromSmiles(s) if s else None
            key = Chem.MolToSmiles(m) if m is not None and m.GetNumAtoms() else None
            scaffold = MurckoScaffoldSmiles(mol=m) if key else None
            point=number(row["y"]) if (row.get("relation") or "=").strip()=="=" else None
            parts[split].append((i, key, scaffold, point, number(row["y_pred"]), drop))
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
    n_masked = sum(masked.values())
    add("Rows excluded by weight", "Rows excluded" if n_masked else "No rows excluded",
        f"{n_masked} rows carry w = 0 and were excluded from the metrics and the overlap checks "
        f"(train {masked['train']}, test {masked['test']}, external {masked['external']}). "
        "They still appear in the split counts and in the structure readability check, because they are "
        "rows in the file, but they feed no metric and no overlap or scaffold comparison, "
        "because a row excluded from fitting cannot leak into a set it was never fitted on. "
        "Remove the w column to score every row.")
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
        scored = [r for r in rows if not r[5]]
        keys = {r[1] for r in ref if r[1] and not r[5]}
        shared = [r[0] for r in scored if r[1] and r[1] in keys]
        incomplete = not parts["train"] or any(r[1] is None for r in rows + ref if not r[5])
        add(f"Molecule overlap ({reference} / {name})",
            "Risk detected" if shared else ("Partially evaluated" if incomplete else "No overlap observed"),
            f"{len(shared)}/{len(scored)} evaluation rows also appear in the reference set. "
            + ("First row numbers (header = 1): " + ", ".join(map(str, shared[:20])) if shared else ""))
        rings = {r[2] for r in ref if r[2] and not r[5]}
        nring = sum(bool(r[2]) for r in scored)
        shared_ring = sum(bool(r[2]) and r[2] in rings for r in scored)
        add(f"Scaffold separation ({reference} / {name})", "Overlap observed" if shared_ring else
            ("Partially evaluated" if incomplete or nring != len(scored) or not rings else "No overlap observed"),
            f"{shared_ring}/{nring} ring-containing evaluation records share a Bemis–Murcko scaffold. "
            "Acyclic structures are excluded from the comparison. This check does not show that cross-validation was done.")
        valid = [(y, p) for _, _, _, y, p, drop in rows if not drop and y is not None and p is not None]
        n = len(valid)
        try:
            total = sum((y-p)**2 for y,p in valid)
            mean = sum(y for y,_ in valid)/n if n else None
            ss = sum((y-mean)**2 for y,_ in valid)
        except OverflowError:
            raise ValueError(f"A y or y_pred value in the {name} set is too large: squared errors overflow. "
                             "Check the units or typos in those columns.") from None
        metrics[name] = dict(n_total=len(rows), n_masked_excluded=masked[name], n_scored=n,
                             rmse=math.sqrt(total/n) if n else None,
                             mae=sum(abs(y-p) for y,p in valid)/n if n else None,
                             r2=1-total/ss if ss and n > 1 else None)
    declaration("Y-randomization", "y_randomization")
    declaration("Applicability domain", "applicability_domain")
    declaration("SHAP analysis", "shap")
    declaration("Mechanistic interpretation", "mechanism")
    declaration("Prediction uncertainty and calibration", "uncertainty")
    add("Independent external validation", "Origin review needed" if parts["external"] else "No external set provided",
        f'{len(parts["external"])} external records. ' + (meta.get("external_origin") or "Independent origin not verified."))
    # report_schema is the shape of audit.json, which a reader needs in order to
    # know what the fields mean. It used to be written as `version`, where it
    # read as the package version and contradicted CONTRIBUTING's statement that
    # the version lives in one place. Callers that know their own package
    # version set `version` on top; the two are different numbers.
    return dict(report_schema=REPORT_SCHEMA, version=None, rdkit=rdBase.rdkitVersion, counts={k:len(v) for k,v in parts.items()},
                masked_excluded=dict(masked),
                inputs={k:dict(name=Path(p).name, sha256=digest(p)) for k,p in
                        [("data",data),("model",model),("metadata",metadata)] if p},
                findings=findings, metrics=metrics, stereo_overlap=stereo, scope="Regression audit. The model file was recorded only by its SHA-256. "
                "Predictions were not reproduced. Results rest on the submitted data and split labels. "
                "This is not an OECD compliance approval.")


def render(report):
    esc = lambda x: html.escape(str(x))
    # The package version is set by whichever entry point produced the report;
    # the schema version always is. Show what is there and never invent either.
    parts_version = [f"Version {esc(report['version'])}"] if report.get("version") else []
    parts_version.append(f"Report schema {esc(report.get('report_schema', REPORT_SCHEMA))}")
    version_line = " · ".join(parts_version)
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
<h2>File identities</h2><ul>{files}</ul><p>{version_line} · RDKit {esc(report['rdkit'])}</p></html>"""


def save(data, model, metadata, output):
    dest = Path(output)
    # A new report directory prevents accidental replacement of inputs or past audits.
    if dest.exists():
        raise FileExistsError(f"Output directory already exists: {dest}")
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
