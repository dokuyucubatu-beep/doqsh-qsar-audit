"""Audit one original-unit regression endpoint from a CSV or a live DeepChem model."""
import csv
from html import escape
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .audit_model import audit, check_headers, digest, read_csv_text, render
from .chem_utils import parse_smiles
from .validation import metrics
from . import stereo, ad_diagnostics
from .rows import weight as _weight


def _number(value, name, line, optional=False):
    if optional and value == "":
        return None
    try:
        n = float(value)
        if np.isfinite(n):
            return n
    except (ValueError, TypeError):
        pass
    raise ValueError(f"Row {line}: {name} must be a finite number.")


def _read(data, replay):
    rows = []
    with read_csv_text(data) as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        required = {"smiles", "split", "y"} | (set() if replay else {"y_pred"})
        check_headers(fields, sorted(required), data)
        if not required.issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Check the CSV headers. Required fields: {sorted(required)}")
        for i, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"Row {i}: wrong number of columns.")
            split = row["split"].strip().lower()
            if split not in {"train", "test", "external"}:
                raise ValueError(f"Row {i}: unknown split.")
            # A blank weight cell counts as 1, the same as a missing w column.
            weight = _weight(row, i)
            point = (row.get("relation") or "=").strip() == "="
            rows.append(dict(row=i, split=split, smiles=row["smiles"].strip(),
                             y=_number(row["y"], "y", i, True) if weight and point else None,
                             submitted=_number(row.get("y_pred", ""), "y_pred", i, True),
                             masked=weight == 0))
    if not rows:
        raise ValueError("The CSV is empty.")
    return rows


def _save(data, rows, values, output, provenance, atol=None):
    from . import __version__
    dest = Path(output)
    if dest.exists():
        raise FileExistsError(dest)
    train = [r["y"] for r in rows if r["split"] == "train" and r["y"] is not None]
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "pairs.csv"
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            # Carry the mask through. _read knows which rows are masked, but
            # the pairs file did not say so, and audit_model.audit cannot infer
            # it: a w = 0 training row matching a test molecule was reported as
            # overlap here while `doqsh audit` left it out, so one CSV gave two
            # different leakage answers depending on the entry point.
            w.writerow(["smiles", "split", "y", "y_pred", "w"])
            w.writerows((r["smiles"], r["split"], r["y"], v, 0 if r["masked"] else 1)
                        for r, v in zip(rows, values, strict=True))
        result = audit(path, None, require_train=False)
    replay = atol is not None
    stereo.analyze(result, [r["smiles"] for r in rows], predictions=values if replay else None, atol=atol)
    result.update(version=__version__, inputs={"data": {"name": Path(data).name, "sha256": digest(data)}},
                  adapter=provenance, classical={}, scope=(
                      "The loaded DeepChem model was rerun on the submitted SMILES records." if replay else
                      "The submitted regression predictions were audited. The model was not run."
                  ) + " Training history and the independence of the external set were not verified. This is not an OECD approval.")
    for split in ("test", "external"):
        pairs = [(r["y"], v) for r,v in zip(rows, values, strict=True) if r["split"] == split
                 and r["y"] is not None and v is not None]
        result["classical"][split] = metrics([y for y,v in pairs], [v for y,v in pairs], train)
    records = []
    stereo_by_row = {s["row"]:s for s in result["stereo_overlap"]}
    for r,v in zip(rows, values, strict=True):
        # v is None for a masked row: the model was not asked to predict one,
        # so there is nothing to compare its submitted value with.
        delta = (abs(r["submitted"]-v) if replay and r["submitted"] is not None
                 and v is not None else None)
        records.append(dict(row=r["row"], split=r["split"], observed=r["y"], masked=r["masked"],
                            submitted=r["submitted"], replayed=v if replay else None,
                            abs_delta=delta, mismatch=None if delta is None else delta>atol,
                            stereo_only_train_rows=stereo_by_row.get(r["row"], {}).get("train_rows", []),
                            stereo_only_test_rows=stereo_by_row.get(r["row"], {}).get("test_rows", [])))
    compared = [r for r in records if r["mismatch"] is not None]
    result["comparison"] = dict(n=len(compared), mismatches=sum(r["mismatch"] for r in compared), atol=atol)
    result["records"] = records
    result.update(ad_diagnostics.predictions_only())
    result["findings"].append(dict(title="Leverage, Mahalanobis distance and applicability diagnostics",
        status="Not run", detail=result["applicability_domain_descriptor"]["reason"] + " "
        + result["local_error"]["reason"]))
    result["not_run"] = ["LOO", "Y-randomization", "scaffold CV", "SHAP", "uncertainty calibration"]
    result["findings"].append(dict(title="Refitting and explainability", status="Not run",
                                   detail=", ".join(result["not_run"])))
    if replay:
        result["findings"].append(dict(title="Comparison with submitted predictions",status="Computed" if compared else "No submitted predictions",
                                       detail=f"{len(compared)} comparisons, {result['comparison']['mismatches']} outside tolerance. Absolute tolerance {atol:g}."))
    extra_sections = []
    for split, stats in result["classical"].items():
        if stats["status"] == "computed":
            items = [("RMSEP", stats["rmsep"]), ("MAE", stats["mae"]), ("CCC", stats["ccc"]),
                     ("Roy mean rm²", stats["roy_raw"]["mean_rm2"]), ("Q² F2", stats["q2_f2"])]
            cells = "".join(
                f"<li>{escape(key)} = {value:.4g}</li>" if value is not None else
                f"<li>{escape(key)} undefined</li>" for key, value in items
            )
            extra_sections.append((f"classical-metrics-{split}", f"{split} · classical metrics", f"<ul>{cells}</ul>"))
    page = render(
        result,
        brand="DoQSh",
        title="DoQSh · DeepChem model audit" if replay else "DoQSh · Prediction audit",
        heading="DoQSh · DeepChem model audit" if replay else "DoQSh · Prediction audit",
        performance_heading=(
            "Performance of reproduced predictions" if replay else "Performance of submitted predictions"
        ),
        extra_sections=extra_sections,
    )
    payload = json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2)
    dest.mkdir(parents=True, exist_ok=False)
    stereo.write_pairs(dest,result)
    (dest/"audit.json").write_text(payload, encoding="utf-8")
    with (dest/"records.csv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader()
        w.writerows({**r, **{k:" ".join(map(str, r[k])) for k in ("stereo_only_train_rows", "stereo_only_test_rows")}}
                    for r in records)
    (dest/"report.html").write_text(page, encoding="utf-8")
    return dest/"report.html"


def audit_predictions(data, *, output):
    """Audit third-party predictions, with no DeepChem dependency or model loading."""
    rows = _read(data, False)
    return _save(data, rows, [r["submitted"] for r in rows], output, {"mode":"prediction_table"})


def audit_deepchem(model, featurizer, data, *, output, task=0, transformers=(), atol=1e-6):
    """Run a trusted live regression model on the CSV. Labels must be in original units.

    Supply the original SMILES featurizer and fitted target transformers. No model
    directory, pickled object, or user-supplied Python module is loaded by DoQSh.
    """
    import deepchem as dc
    if isinstance(task, bool) or not isinstance(task, int) or task < 0:
        raise ValueError("task must be a zero-based task index.")
    if not np.isfinite(atol) or atol < 0:
        raise ValueError("atol must be a finite, non-negative number.")
    objects = (model, getattr(model, "model", None))
    if any(getattr(obj, "mode", None) == "classification" or
           getattr(obj, "_estimator_type", None) == "classifier" for obj in objects):
        raise ValueError("Only regression is supported.")
    transformers = list(transformers)
    if any(not getattr(t, "transform_y", False) or getattr(t, "transform_X", False) for t in transformers):
        raise ValueError("Pass only the target transformers used in training.")
    rows = _read(data, True)
    # w = 0 keeps the row out of fitting and audit computations, so the model is
    # not asked to predict it and its structure is never featurized. A masked
    # row with an unreadable SMILES used to stop a replay that would never have
    # read that structure, and its prediction was computed only to be discarded.
    scored = [r for r in rows if not r["masked"]]
    by_row = {}
    for start in range(0, len(scored), 128):
        batch = scored[start:start+128]
        for r in batch:
            if parse_smiles(r["smiles"]) is None:
                raise ValueError(f"Row {r['row']}: invalid SMILES.")
        X = featurizer.featurize([r["smiles"] for r in batch])
        if len(X) != len(batch):
            raise ValueError("The number of records changed during featurization.")
        for r, feature in zip(batch, X, strict=True):
            if feature is None or np.asarray(feature).size == 0:
                raise ValueError(f"Row {r['row']}: features could not be computed.")
        ds = dc.data.NumpyDataset(X=X, ids=[r["row"] for r in batch])
        p = np.asarray(model.predict(ds, transformers=transformers))
        if p.ndim == 3 and p.shape[-1] == 1:
            p = p[..., 0]
        if p.ndim == 1:
            p = p[:, None]
        if p.ndim != 2 or len(p) != len(batch) or task >= p.shape[1]:
            raise ValueError(f"Regression output or task index does not match: {p.shape}, task={task}")
        v = np.asarray(p[:,task], dtype=float)
        if not np.isfinite(v).all():
            raise ValueError("The model returned non-finite predictions.")
        for r, value in zip(batch, v.tolist(), strict=True):
            by_row[r["row"]] = value
    preds = [by_row.get(r["row"]) for r in rows]
    def typename(obj):
        return type(obj).__module__ + "." + type(obj).__qualname__
    provenance = dict(mode="deepchem_replay", deepchem=dc.__version__, model=typename(model),
                      featurizer=typename(featurizer), task=task, transformers=[typename(t) for t in transformers])
    return _save(data, rows, preds, output, provenance, atol)
