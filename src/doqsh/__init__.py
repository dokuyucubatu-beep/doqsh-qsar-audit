"""DoQSh alpha: replay supported QSAR models locally."""
import argparse
import csv
import json
import sys
from collections import defaultdict
from datetime import datetime
from html import escape
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
from .audit_model import REPORT_SCHEMA, audit as evidence, check_headers, number, read_csv_text
from .chem_utils import parse_smiles
from . import targets, science, validation, extra_checks, stereo, report_html
from .deepchem_audit import audit_predictions, audit_deepchem
from . import refit, audit_evidence, applicability, standardized, cliffs, ad_diagnostics
from .rows import csv_safe, is_masked
from .uncertainty import conformal_intervals
from .models import (FORMAT_V2, Model, available_descriptors, export_model, featurize,
                     load_model, rdkit_check)

__version__ = "0.3.0a10"
FEATURES = ("MolWt", "MolLogP", "TPSA", "NumRotatableBonds")
FORMAT = "doqsh-linear-v1"
# Default number of Y-scrambling permutations. The smallest attainable one-sided
# empirical p-value is 1/(permutations+1): 0.005 for 199, 0.05 for 19.
DEFAULT_PERMUTATIONS = 199
RDKIT_STATUS = {"same": "Same version", "different": "Version mismatch", "missing": "No version recorded"}


def _load_json(path):
    path=Path(path)
    try:
        return json.loads(path.read_text(encoding="utf-8-sig"))
    except json.JSONDecodeError as e:
        raise ValueError(f"{path.name} is not valid JSON ({e.msg} at line {e.lineno}, column {e.colno}).") from None
    except UnicodeDecodeError:
        raise ValueError(f"{path.name} is not valid UTF-8. Save JSON files as UTF-8.") from None


def features(mol):
    return [getattr(Descriptors, name)(mol) for name in FEATURES]


def _score(rows, field):
    rows = [r for r in rows if r[field] is not None and r["observed"] is not None]
    if not rows:
        return dict(n=0, molecules=0, r2=None, rmse=None, rmse_ci95=None)
    y = np.array([r["observed"] for r in rows])
    err = (y - [r[field] for r in rows])**2
    ss = np.sum((y-y.mean())**2)
    clusters = defaultdict(list)
    for r,e in zip(rows,err, strict=True):
        clusters[r["key"]].append(e)
    groups = list(clusters.values())
    ci = None
    if len(groups) >= 2:
        sums, counts = np.array([sum(g) for g in groups]), np.array([len(g) for g in groups])
        rng = np.random.default_rng(42)
        means = []
        for _ in range(1000):
            ids = rng.integers(len(groups), size=len(groups))
            means.append(np.sqrt(sums[ids].sum()/counts[ids].sum()))
        ci = np.quantile(means,[.025,.975]).tolist()
    return dict(n=len(rows), molecules=len(groups), r2=float(1-err.sum()/ss) if ss else None,
                rmse=float(np.sqrt(err.mean())), rmse_ci95=ci)


def audit(data, model, *, output=None, metadata=None, atol=1e-6, reference=None, target_unit=None, target_atol=1e-6,
          training_recipe=None, permutations=DEFAULT_PERMUTATIONS, scientific=True, fit_manifest=None,
          replicate_tol=audit_evidence.REPLICATE_TOL_DEFAULT,
          ad_k=applicability.AD_K_DEFAULT, ad_percentile=applicability.AD_PERCENTILE_DEFAULT,
          cliff_similarity=cliffs.CLIFF_SIMILARITY_DEFAULT, cliff_delta=cliffs.CLIFF_DELTA_DEFAULT):
    """Replay an explicitly supported JSON model. Return the HTML report path."""
    if not np.isfinite(atol) or atol < 0:
        raise ValueError("atol must be a finite, non-negative number.")
    # target_atol was checked only inside targets.compare, which runs only when
    # a reference file is supplied: a nonsense value was accepted in silence on
    # every other run. Check it here with the rest, before any computation.
    if not np.isfinite(target_atol) or target_atol < 0:
        raise ValueError("target_atol must be a finite, non-negative number.")
    # replicate_tol was checked inside audit_evidence.replicates, which runs
    # after the replay, the domain and the scientific checks: a nonsense value
    # cost the user the whole computation before it was refused.
    if not np.isfinite(replicate_tol) or replicate_tol < 0:
        raise ValueError("replicate_tol must be a finite, non-negative number.")
    if type(ad_k) is not int or ad_k < 1:
        raise ValueError("ad_k must be a positive integer.")
    if not np.isfinite(ad_percentile) or not 0 < ad_percentile <= 100:
        raise ValueError("ad_percentile must be a number in (0, 100].")
    cliffs.validate(cliff_similarity, cliff_delta)
    # Fail on an existing output folder before any computation, not after the audit has run.
    dest = Path(output) if output else Path(datetime.now().strftime("doqsh-%Y%m%d-%H%M%S-%f"))
    if dest.exists():
        raise FileExistsError(f"Output directory already exists: {dest}. Choose a new folder name.")
    if (reference is None) != (target_unit is None):
        raise ValueError("The measurement audit needs reference and target_unit together.")
    spec = _load_json(model)
    if not isinstance(spec, dict):
        raise ValueError(f"The model file {Path(model).name} must contain a JSON object, not {type(spec).__name__}.")
    if type(permutations) is not int or permutations < 1:
        raise ValueError("The number of permutations must be a positive integer.")
    recipe=training_recipe if training_recipe is not None else spec.get("training_recipe")
    if isinstance(recipe,(str,Path)):
        recipe=_load_json(recipe)
    science_train=[]
    replay = load_model(spec)
    rdkit = rdkit_check(replay.rdkit_version)
    with read_csv_text(data) as handle:
        reader = csv.DictReader(handle)
        check_headers(reader.fieldnames, ("smiles", "split", "y", "y_pred"), data)
        records = list(reader)
    if not records:
        raise ValueError("The CSV has no records.")
    # Cheap input checks run before any heavy computation.
    trace=extra_checks.fit_trace(records,fit_manifest)
    report = evidence(data, model, metadata)
    target_check = targets.compare(records,reference,target_unit,target_atol) if reference is not None else None
    masked_rows={i for i,r in enumerate(records,2) if is_masked(r,i)}
    def point(r,i):
        # Censored (<, >) and masked (w = 0) rows have no point observation.
        return number(r["y"]) if (r.get("relation") or "=").strip()=="=" and i not in masked_rows else None
    train = defaultdict(list)
    train_sources, test_sources = set(), set()
    has_source = "source_id" in records[0]
    results, pending, unreadable_train = [], [], []
    masked_train=0
    for i,r in enumerate(records,2):
        m = parse_smiles(r["smiles"])
        key = Chem.MolToSmiles(m) if m is not None else None
        split = r["split"].strip().lower()
        source = (r.get("source_id") or "").strip()
        # A masked row (w = 0) is excluded from fitting, so its source id is not
        # compared either: a row that was never fitted cannot share a source
        # with an evaluation record. The row keeps its own source_id below.
        if source and split in ("train", "test") and i not in masked_rows:
            (train_sources if split=="train" else test_sources).add(source)
        if split == "train":
            if i in masked_rows:
                masked_train+=1
                continue
            if key is None:
                unreadable_train.append(i)
            else:
                train[key].append(i)
                if scientific:
                    x,err=replay.featurizer(m)
                    if err is None:
                        scaf=science.MurckoScaffoldSmiles(mol=m) or "acyclic"
                        science_train.append((x,point(r,i),scaf,i))
            continue
        res = dict(row=i,split=split,key=key,source_id=source,observed=point(r,i),submitted=number(r["y_pred"]),
                   replayed=None,absolute_error=None,replay_status="replayed",replay_detail="")
        if key is None:
            res.update(replay_status="unreadable_structure",replay_detail="SMILES unreadable or empty")
        else:
            x, problem = replay.featurizer(m)
            if problem:
                res.update(replay_status="feature_error",replay_detail=problem)
            else:
                pending.append((res,x))
        results.append(res)
    if pending:
        for (res,_),pred in zip(pending, replay.predict(np.vstack([x for _,x in pending])), strict=True):
            if np.isfinite(pred):
                res["replayed"] = float(pred)
            else:
                res.update(replay_status="prediction_error",replay_detail="The model did not return a finite prediction")
    test_keys = defaultdict(list)
    for r in results:
        if r["split"] == "test" and r["key"]:
            test_keys[r["key"]].append(r["row"])
    for r in results:
        r["matching_train_rows"] = train.get(r["key"],[]) if r["key"] else []
        r["matching_test_rows"] = test_keys.get(r["key"],[]) if r["split"] == "external" and r["key"] else []
        r["source_overlap"] = (r["source_id"] in train_sources or
            (r["split"]=="external" and r["source_id"] in test_sources)) if r["source_id"] else None
        if r["replayed"] is None:
            r["comparison"] = "not_replayed"
        elif r["submitted"] is None:
            r["comparison"] = "missing_submission"
        else:
            r["absolute_error"] = abs(r["replayed"]-r["submitted"])
            r["comparison"] = "mismatch" if r["absolute_error"] > atol else "within_tolerance"
    scores = {}
    for split in ("test","external"):
        sub = [r for r in results if r["split"]==split]
        if sub:
            # CSV and model scores always use the same replayed, submitted and measured records.
            paired = [r for r in sub if r["submitted"] is not None and r["replayed"] is not None]
            scores[split] = {"submitted":_score(paired,"submitted"), "replayed":_score(sub,"replayed"),
                             "paired_replayed":_score(paired,"replayed"),
                             "unseen":_score([r for r in sub if not r["matching_train_rows"]],"replayed")}
            if split == "external":
                scores[split]["unseen_train_test"] = _score([r for r in sub if not
                    (r["matching_train_rows"] or r["matching_test_rows"])],"replayed")
    checked = [r for r in results if r["absolute_error"] is not None]
    mismatch = [r["row"] for r in checked if r["absolute_error"] > atol]
    coverage = {}
    for s in scores:
        rr = [r for r in results if r["split"] == s]
        coverage[s] = dict(total=len(rr), missing_submission=sum(r["submitted"] is None for r in rr),
                       missing_target=sum(r["observed"] is None for r in rr),
                       unreadable_structure=sum(r["replay_status"]=="unreadable_structure" for r in rr),
                       not_replayed=sum(r["replayed"] is None for r in rr),
                       mismatched=sum(r["comparison"]=="mismatch" for r in rr))
        if has_source:
            known = sum(r["source_overlap"] is not None for r in rr)
            shared = sum(r["source_overlap"] is True for r in rr)
            report["findings"].append(dict(title=f"Source ID overlap ({s})",
                status="Shared source observed" if shared else "Review needed",
                detail=f"{known} of {len(rr)} records have a source ID. {shared} records matched a known source "
                       "in the reference set. The reference is training for test, and training plus test for the "
                       "external set. Source IDs are as declared."))
    detail_rdkit = {"same": "The RDKit version recorded in the model file matches the installed version.",
        "different": f"The model was computed with {rdkit['model']}, the audit with {rdkit['installed']}. Descriptor "
                     "calculations can change between versions; some out-of-tolerance predictions may stem from this difference.",
        "missing": f"The model file has no rdkit_version field. The audit used {rdkit['installed']}. "
                   "Out-of-tolerance predictions may stem from a version difference."}[rdkit["status"]]
    report["findings"].insert(0, dict(title="RDKit version (model / audit)", status=RDKIT_STATUS[rdkit["status"]],
                                      detail=detail_rdkit))
    if unreadable_train:
        report["findings"].insert(1, dict(title="Unreadable training structures", status="Partially evaluated",
            detail=f"{len(unreadable_train)} training records could not be read and were left out of the overlap comparison. "
                   "Row numbers (header = 1): " + ", ".join(map(str, unreadable_train[:20]))))
    report.update(version=__version__, target_check=target_check, model_format=spec["format"], estimator=replay.kind,
                  n_features=replay.n_features, rdkit_check=rdkit, unreadable_train_rows=unreadable_train,
                  scores=scores, records=results, atol=atol, coverage=coverage,
                  compared=len(checked), mismatched_rows=mismatch,
                  scope="The saved model's predictions were recomputed from RDKit features. "
                        "Training history was not verified. This is not an OECD compliance approval.")
    scientific_results=science.run(replay,science_train,[(r,x) for r,x in pending if r["replayed"] is not None],recipe,
        permutations,len(science_train)!=report["counts"]["train"]-masked_train) if scientific else {}
    report["scientific_checks"]=scientific_results
    scientific_sections = []
    if scientific_results:
        sh,dom,rob=(scientific_results[k] for k in ("shap","domain","robustness"))
        for f in report["findings"]:
            if f["title"] in ("SHAP analysis","Y-randomization","Applicability domain"):
                f["title"]+=" · model card"
        def finding(name,result,msg):
            report["findings"].insert(1,dict(title=name,status="Computed" if result["status"]=="computed" else "Not computed",
                detail=msg+" "+result["detail"]))
        finding("Y-scrambling and scaffold cross-validation",rob,
            (f"{rob['n_train']} training records, {rob['scaffold_folds']} folds, observed RMSE {rob['observed_rmse']:.4g}, "
             f"shuffled median RMSE {np.median(rob['shuffled_rmse']):.4g}, {permutations} permutations, p={rob['p_value']:.4g}.") if rob["status"]=="computed" else "")
        finding("Training range of structural features",dom,
            (f"{len(dom['outside_rows'])} of {dom['evaluated']} evaluation records fall outside the range in at least one feature.") if dom["status"]=="computed" else "")
        finding("SHAP contributions to the model prediction",sh,
            (f"{len(sh['rows'])} evaluation and {len(sh['background_rows'])} background records. Mean absolute contributions: "+
            ", ".join(f"{k} {v:.3g}" for k,v in sh["top"].items())) if sh["status"]=="computed" else "")
        mapping=[("1 · Defined endpoint","The model card is checked for a definition and unit. The measurement protocol is reviewed by an expert."),
                 ("2 · Unambiguous algorithm","Predictions of the supported model are recomputed. Training history must be verified separately."),
                 ("3 · Applicability domain","Feature range check: "+("computed." if dom["status"]=="computed" else "not performed.")),
                 ("4 · Goodness of fit, robustness and predictivity","Scores for the reported splits are shown. Scaffold validation and Y-scrambling: "+("computed." if rob["status"]=="computed" else "not performed.")),
                 ("5 · Mechanistic interpretation, if possible","SHAP explains feature contributions to the prediction. Mechanistic interpretation needs independent scientific evidence.")]
        report["oecd_evidence"]=mapping
        scientific_sections.append((
            "oecd-scope",
            "OECD principles and audit scope",
            "<ul>"+"".join(f"<li><b>{escape(a)}</b> · {escape(b)}</li>" for a,b in mapping)+"</ul>",
        ))
        if sh["status"]=="computed":
            scientific_sections.append((
                "shap-contributions",
                "SHAP · mean absolute contribution",
                "<table><tr><th>Feature</th><th>Contribution (model output unit)</th></tr>"
                + "".join(f"<tr><td>{escape(k)}</td><td>{v:.4g}</td></tr>" for k,v in sh["top"].items())
                + "</table><p>Signed per-record contributions and the base prediction are stored in audit.json.</p>",
            ))
    lines = []
    fmt = lambda x: "—" if x is None else f"{x:.4f}"
    for split, parts in scores.items():
        for key,label in [("submitted","CSV predictions · paired records"),
                          ("paired_replayed","Model predictions · same paired records"),
                          ("replayed","Model predictions · all records with a measurement"),
                          ("unseen","Molecules not seen in training"),
                          ("unseen_train_test","External molecules not seen in training or test")]:
            if key not in parts:
                continue
            v = parts[key]
            ci = v["rmse_ci95"]
            lines.append(f"<tr><td>{escape(split)}</td><th>{escape(label)}</th><td>{v['n']}</td><td>{v['molecules']}</td>"
                         f"<td>{fmt(v['r2'])}</td><td>{fmt(v['rmse'])}</td><td>{' – '.join(map(fmt,ci)) if ci else '—'}</td></tr>")
    overlaps = [r for r in results if r["matching_train_rows"]]
    warnings = "".join(f"<li>{escape(s)} · of {v['total']} records: missing/invalid CSV predictions {v['missing_submission']}, "
                       f"missing/invalid measurements {v['missing_target']}, unreadable structures {v['unreadable_structure']}, "
                       f"predictions not recomputed {v['not_replayed']}, out-of-tolerance predictions {v['mismatched']}.</li>"
                       for s,v in coverage.items())
    detail = "".join(f"<li>{escape(r['split'])} #{r['row']} ↔ train {', '.join(map(str,r['matching_train_rows']))}</li>" for r in overlaps)
    # A replay difference can come from the numeric stack rather than the
    # predictions: a numpy wheel built against a different BLAS carries the same
    # version number and sums floating point in a different order. Name the
    # stack here so the reader can check it before blaming the submission.
    numeric_hint = ""
    if mismatch:
        nm = audit_evidence.numeric_stack()
        if nm and nm.get("blas"):
            numeric_hint = (f" This run's numpy is built against BLAS {escape(str(nm['blas']))}. A wheel built "
                            "against another BLAS reports the same version and can move the last digits, so compare "
                            "the reproducibility record before reading a small difference as a wrong submission.")
    replay_body = (
        f"<p>Prediction pairs were compared for {len(checked)} of {len(results)} evaluation records. "
        f"Absolute tolerance {atol:g}. Records outside tolerance: <b>{len(mismatch)}</b>.{numeric_hint}</p>"
        f"<p>RDKit · {escape(RDKIT_STATUS[rdkit['status']])}: {escape(detail_rdkit)}</p>"
        f"<ul>{warnings}</ul>"
        "<p>Use the first two rows to compare CSV and model scores. Both scores cover the same measurement and "
        "prediction pairs. Unreadable or non-recomputed records are excluded from scores.</p>"
        '<p><a href="records.csv">Per-record predictions, comparison status and matching row numbers (CSV)</a></p>'
        f"<p>Evaluation records overlapping training: <b>{len(overlaps)}</b>. Identity criterion: canonical isomeric SMILES.</p>"
        "<table><tr><th>Set</th><th>Evaluation</th><th>Records</th><th>Molecules</th><th>R²</th><th>RMSE</th>"
        f"<th>RMSE 95% interval</th></tr>{''.join(lines)}</table>"
        "<p>RMSE intervals were computed with 1000 molecule-level bootstrap resamples. They are approximate intervals "
        "for a fixed model and the current sample. A subset difference does not show a causal effect.</p>"
        f"<details><summary>Overlapping row numbers ({len(overlaps)})</summary><ul>{detail}</ul></details>"
        f"<details><summary>Records outside tolerance ({len(mismatch)})</summary>{escape(str(mismatch))}</details>"
    )
    source_section = None
    if target_check is not None:
        labels = {"match":"match", "value_mismatch":"value mismatch","ambiguous_reference":"multiple source records",
                  "reference_missing":"reference not found","structure_mismatch":"structure mismatch",
                  "structure_unreadable":"unreadable structure","unsupported_unit":"unsupported unit","unusable_measurement":"missing/invalid measurement"}
        hints = sum(r["hint"] is not None for r in target_check["records"])
        labels.update(bound_match="bound value matches",relation_mismatch="inequality mismatch",unsupported_relation="unsupported inequality",endpoint_unverified="IC50 endpoint not verified",assay_unverified="assay ID not verified")
        summary = "".join(f"<li>{escape(split)} · "+", ".join(f"{labels[k]} = {v}" for k,v in c.items())+"</li>"
                          for split,c in target_check["counts"].items())
        source_section = (
            "source-measurement-audit",
            "Source measurement audit",
            f"<p>Declared target unit {escape(target_unit)}. "
            f"Source {escape(target_check['reference_file'])}. Measurement tolerance {target_atol:g}. "
            f"Suspect records that match numerically in the other energy unit: {hints}. "
            f"Reference records with no submitted row: {target_check['not_submitted']['n']}. "
            f"{escape(target_check['not_submitted']['note'])} "
            "The comparison does not convert scores or predictions. A unit hint is not a definitive cause. "
            "Source independence and experimental conditions must be reviewed separately.</p>"
            f"<ul>{summary}</ul><p><a href='measurements.csv'>Per-record source comparison</a></p>",
        )
    else:
        replay_body += "<p>No source measurement audit was run. No reference measurement table was provided.</p>"
    if scientific:
        key_by_row={i:key for key,indices in train.items() for i in indices}
        leave=validation.loo(replay,science_train,recipe,len(science_train)!=report["counts"]["train"]-masked_train,
                             [key_by_row[r[3]] for r in science_train])
    else:
        leave=dict(status="skipped",reason="Replay-only mode was selected.")
    labels=[point(r,i) for i,r in enumerate(records,2) if r["split"].strip().lower()=="train" and i not in masked_rows]
    # An incomplete training target distribution cannot be silently used as the reference.
    ytrain=labels if all(v is not None for v in labels) else []
    panels={}
    for split in scores:
        rr=[r for r in results if r["split"]==split]
        # Panel names are audit.json keys and stay unchanged; validation.section shows English labels.
        for name,field,subset in [("Model","replayed",rr),("Bildirilen CSV","submitted",rr),
                ("Referans kümelerde görülmeyen yapılar","replayed",[r for r in rr if r["key"] and
                not (r["matching_train_rows"] or r["matching_test_rows"])])]:
            pairs=[(r["observed"],r[field]) for r in subset if r["observed"] is not None and r[field] is not None]
            m=validation.metrics([a for a,_ in pairs],[b for _,b in pairs],ytrain,leave.get("q2"))
            m["eligible_rows"]=len(subset)
            panels[f"{split} · {name}"]=m
    report["classical_validation"]=dict(loo=leave,panels=panels)
    classical_section = report_html.extract_section("classical-validation", validation.section(panels, leave))
    recipe_section = None
    checks=(leave, scientific_results.get("robustness",{}))
    if scientific and any(c.get("reason_code")=="refit_mismatch" for c in checks):
        diagnosis=refit.diagnose(science_train,key_by_row,[r["key"] for r in results],recipe,permutations,
                                 len(science_train)!=report["counts"]["train"]-masked_train)
        report["recipe_refit"]=diagnosis
        recipe_section = report_html.extract_section("recipe-validation", refit.section(diagnosis))
        report["findings"].append(dict(title="Validation of the training recipe alone",
            status={"computed":"Computed","partial":"Partially computed","skipped":"Not computed"}[diagnosis["status"]],
            detail=diagnosis.get("reason",f"{diagnosis['n_train_used']} training rows were used. "
                "Results are in the separate recipe validation section. The saved model's results did not change.")))
    note=extra_checks.skipped_refit_note(trace,scientific_results.get("robustness",{}),leave)
    if note:
        trace["skipped_checks_note"]=note
        report["findings"].append(dict(title="Skipped tests and fit log",status="Review needed",detail=note))
    stereo_by_row={s["row"]:s for s in report["stereo_overlap"]}
    stereo.analyze(report, [(r["smiles"] or "").strip() for r in records], model=replay, atol=atol)
    for r in results:
        r["stereo_only_train_rows"]=stereo_by_row.get(r["row"],{}).get("train_rows",[])
        r["stereo_only_test_rows"]=stereo_by_row.get(r["row"],{}).get("test_rows",[])
    interval=extra_checks.intervals(records,results)
    near=extra_checks.neighborhood(records,results)
    report.update(fit_trace=trace,prediction_intervals=interval,structural_neighbors=near)
    keyed=[(i,"train",k) for k,idx in train.items() for i in idx]+[(i,"train",None) for i in unreadable_train]
    keyed+=[(r["row"],r["split"],r["key"]) for r in results]
    replicate_result=audit_evidence.replicates(records,keyed,point,replicate_tol)
    report["replicate_measurements"]=replicate_result
    std_result=standardized.standardized_matches(records,keyed,point,replicate_tol)
    report["standardized_matches"]=std_result
    fit_result=audit_evidence.training_fit(replay,science_train,records,scores,report["counts"]["train"],scientific)
    report["training_fit"]=fit_result
    diagnostics=audit_evidence.baselines_and_residuals(records,results,[i for idx in train.values() for i in idx],point,near)
    report["baseline_residual_diagnostics"]=diagnostics
    knn_ad=applicability.knn_domain(records,sorted(i for idx in train.values() for i in idx),results,ad_k,ad_percentile,masked_rows)
    report["applicability_domain_knn"]=knn_ad
    train_preds={}
    tr_ok=[t for t in science_train if t[1] is not None]
    if tr_ok:
        tp=np.asarray(replay.predict(np.vstack([t[0] for t in tr_ok])),dtype=float).reshape(-1)
        train_preds={t[3]:float(p) for t,p in zip(tr_ok,tp, strict=True) if np.isfinite(p)}
    desc_ad=ad_diagnostics.descriptor_domain(replay,science_train,pending,records,masked_rows,ad_percentile,
        report["counts"]["train"]-masked_train,scientific)
    local=ad_diagnostics.local_error(records,results,[i for idx in train.values() for i in idx],train_preds,point,
        masked_rows,ad_k,scientific)
    ad_perf=ad_diagnostics.performance(results,knn_ad,scientific_results,desc_ad,masked_rows,_score)
    report.update(applicability_domain_descriptor=desc_ad,local_error=local,applicability_performance=ad_perf)
    cliff_preds={r["row"]:r["replayed"] for r in results if r["replayed"] is not None}
    cliff_preds.update(train_preds)
    cliff_result=cliffs.analyze(records,keyed,point,results,cliff_preds,cliff_similarity,cliff_delta,target_unit)
    report["activity_cliffs"]=cliff_result
    repro=audit_evidence.reproducibility(report,scientific_results,__version__,
        dict(atol=atol,target_atol=target_atol,permutations=permutations,replicate_tol=replicate_tol,scientific=scientific),
        loo_computed=report.get("classical_validation",{}).get("loo",{}).get("status")=="computed")
    report["reproducibility"]=repro
    leakage_parts = [
        "<p>Fit log: "
        + {"leakage":"held-out records were used in fitting","unverified":"could not be verified",
           "no_overlap_in_log":"no held-out records seen in the submitted events"}[trace["status"]]
        + ". " + escape(str(trace["detail"])) + "</p>",
    ]
    for event in trace.get("events",[]):
        leakage_parts.append(f"<p>{escape(event['stage'])} · fit records {event['n']}, held-out records {len(event['heldout'])}, unknown IDs {len(event['unknown'])}.</p>")
    if near["median"] is not None:
        leakage_parts.append(f"<p>Median Tanimoto similarity to the nearest training neighbour for {near['n_evaluated']} structures: {near['median']:.3f}. On its own it does not decide inside/outside the domain.</p>")
    leakage_parts.append("<p>" + escape(str(interval["detail"])) + "</p>")
    for g in interval.get("groups",[]):
        leakage_parts.append(f"<p>{escape(str(g['split']))} · nominal {100*g['nominal']:.1f}%, observed coverage {g['covered']}/{g['n']} ({100*g['coverage']:.1f}%), mean width {g['mean_width']:.4g}.</p>")
    if interval.get("unusable_rows"):
        leakage_parts.append(f"<p>Records excluded from the interval calculation: {len(interval['unusable_rows'])}.</p>")

    sections = [
        ("audit-findings", "Audit findings", report_html.render_findings_table(report["findings"])),
        ("model-replay", "Model replay and evaluation scores", replay_body),
        ("submitted-performance", "Performance of submitted predictions", report_html.render_metrics_table(report["metrics"])),
    ]
    if source_section is not None:
        sections.append(source_section)
    sections.extend(scientific_sections)
    sections.append(classical_section)
    if recipe_section is not None:
        sections.append(recipe_section)
    sections.extend([
        report_html.extract_section("replicates", audit_evidence.replicates_section(replicate_result)),
        report_html.extract_section("standardized-matches", standardized.standardized_section(std_result)),
        report_html.extract_section("training-fit", audit_evidence.fit_section(fit_result)),
        report_html.extract_section("baselines-residuals", audit_evidence.baselines_section(diagnostics)),
        report_html.extract_section("applicability-knn", applicability.knn_section(knn_ad)),
        report_html.extract_section("applicability-descriptor", ad_diagnostics.descriptor_section(desc_ad)),
        report_html.extract_section("local-error", ad_diagnostics.local_section(local)),
        report_html.extract_section("applicability-performance", ad_diagnostics.performance_section(ad_perf)),
        report_html.extract_section("activity-cliffs", cliffs.cliff_section(cliff_result)),
        ("leakage-similarity-uncertainty", "Training leakage, structural similarity and uncertainty", "".join(leakage_parts)),
        report_html.extract_section("reproducibility", audit_evidence.reproducibility_section(repro)),
        ("file-identities", "File identities", report_html.render_file_identities(report["inputs"])),
    ])
    intro_html = (
        f'<div class="scope-banner"><p>{escape(report["scope"])}</p></div>'
        + report_html.build_executive_summary(report, section_ids=[sid for sid, _, _ in sections])
    )
    page = report_html.render_document(
        "DoQSh audit",
        "DoQSh · Model audit",
        intro_html,
        sections,
        footer_html=report_html.render_version_footer(report, REPORT_SCHEMA),
    )
    payload = json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)
    dest.mkdir(parents=True,exist_ok=False)
    if "recipe_refit" in report:
        refit.write_predictions(dest,report["recipe_refit"])
    stereo.write_pairs(dest,report)
    (dest/"audit.json").write_text(payload,encoding="utf-8")
    if leave["status"]=="computed":
        with (dest/"loo_predictions.csv").open("w",encoding="utf-8-sig",newline="") as handle:
            w=csv.writer(handle)
            w.writerow(["input_row","observed","loo_prediction","loo_residual","leave_one_molecule_out_prediction"])
            group_pred=leave.get("leave_one_molecule_out",{}).get("predictions",[None]*len(science_train))
            for (_,y,_,i),p,g in zip(science_train,leave["predictions"],group_pred, strict=True):
                w.writerow([i,y,p,y-p,g])
    if target_check is not None:
        targets.write_csv(dest/"measurements.csv",target_check["records"])
    with (dest/"records.csv").open("w",encoding="utf-8-sig",newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["row","split","key","source_id","source_overlap","observed","submitted","replayed",
            "absolute_error","comparison","replay_status","replay_detail","matching_train_rows","matching_test_rows","stereo_only_train_rows","stereo_only_test_rows"])
        writer.writeheader()
        for row in results:
            exported = dict(row)
            exported["key"] = exported["key"] or ""
            for k in ("key","source_id","replay_detail"):
                exported[k] = csv_safe(exported[k])
            writer.writerow({**exported, **{k:" ".join(map(str,row[k])) for k in
                            ("matching_train_rows","matching_test_rows","stereo_only_train_rows","stereo_only_test_rows")}})
    (dest/"report.html").write_text(page,encoding="utf-8")
    return dest/"report.html"


def demo(output=None):
    p = Path(__file__).parent/"example"
    return audit(p/"data.csv",p/"model.json",metadata=p/"card.json",output=output,
                 training_recipe={"estimator":"LinearRegression","params":{},"scaler":None})


def cli():
    parser=argparse.ArgumentParser(
        prog="doqsh",
        description="Local evidence-based scientific audit of QSAR regression models and predictions.",
    )
    parser.add_argument("--version",action="version",version=f"%(prog)s {__version__}")
    common=argparse.ArgumentParser(add_help=False)
    common.add_argument("--debug",action="store_true",help="Show the full traceback instead of a one-line error message")
    sub=parser.add_subparsers(dest="command",required=True)
    d=sub.add_parser(
        "demo",
        parents=[common],
        help="Run an example audit on the bundled dataset and model",
        description="Run a self-contained audit on the bundled example dataset, model and model card.",
    )
    a=sub.add_parser(
        "audit",
        parents=[common],
        help="Replay a supported JSON QSAR model and generate an audit report",
        description="Replay a supported JSON QSAR model against a CSV dataset and write HTML, JSON and CSV audit reports.",
    )
    a.add_argument("data",help="Input CSV with smiles, split, y and y_pred columns")
    a.add_argument("--model",required=True,help="Supported JSON model file to replay")
    a.add_argument("--metadata",help="Optional model card JSON file with text declarations")
    a.add_argument("--reference",help="Reference measurement CSV for the source-measurement audit")
    a.add_argument("--target-unit",choices=["kcal/mol","kJ/mol","pIC50"],
                   help="Declared unit of y (required together with --reference)")
    a.add_argument("--fit-manifest",help="JSON with the record IDs that entered each fit stage")
    a.add_argument("--target-atol",type=float,default=1e-6,
                   help="Absolute tolerance for the source-measurement audit (default 1e-6)")
    a.add_argument("--atol",type=float,default=1e-6,
                   help="Absolute tolerance for submitted vs replayed predictions (default 1e-6)")
    a.add_argument("--training-recipe",help="Optional JSON training recipe for LOO, scaffold CV and Y-scrambling")
    a.add_argument("--permutations",type=int,default=DEFAULT_PERMUTATIONS,
                   help=f"Y-scrambling permutations (default {DEFAULT_PERMUTATIONS}; smallest p = 1/(N+1))")
    a.add_argument("--ad-k",type=int,default=applicability.AD_K_DEFAULT,help="Neighbours for the kNN applicability domain and the local error analysis")
    a.add_argument("--ad-percentile",type=float,default=applicability.AD_PERCENTILE_DEFAULT,help="Percentile of training distances used as kNN (leave-one-out) and Mahalanobis threshold")
    a.add_argument("--replicate-tol",type=float,default=audit_evidence.REPLICATE_TOL_DEFAULT,
                   help="Spread (in y units) above which repeated structures are flagged. Adjustable default, not a scientific threshold.")
    a.add_argument("--cliff-similarity",type=float,default=cliffs.CLIFF_SIMILARITY_DEFAULT,
                   help="Minimum Tanimoto similarity of an activity-cliff pair. Adjustable default, not a scientific threshold.")
    a.add_argument("--cliff-delta",type=float,default=cliffs.CLIFF_DELTA_DEFAULT,
                   help="Minimum |difference of y| of an activity-cliff pair, in the unit of y (1.0 = 10-fold for log-scale targets). Adjustable default.")
    a.add_argument("--replay-only",action="store_true",
                   help="Skip refitting-based scientific checks (SHAP, LOO, scaffold CV, Y-scrambling)")
    for p in (d,a):
        p.add_argument("--output",help="New directory for the audit report (default: timestamped folder)")
    uq=sub.add_parser(
        "intervals",
        parents=[common],
        help="90 percent prediction intervals and group coverage for regression",
        description="Calibrate 90% split-conformal prediction intervals for fixed regression predictions and audit group coverage.",
    )
    uq.add_argument("data",help="Input CSV with train, calibration and test splits (smiles, split, y, y_pred)")
    uq.add_argument("--output",required=True,help="New directory for the prediction-interval report")
    uq.add_argument("--fit-manifest",help="Optional JSON with the record IDs that entered each fit stage")
    uq.add_argument("--method",choices=["global","similarity"],default="global",
                    help="Shared half-width (global) or half-width per similarity group (similarity)")
    table=sub.add_parser(
        "predictions",
        parents=[common],
        help="Run the audit on externally supplied regression predictions",
        description="Audit externally supplied regression predictions from a CSV without loading or replaying a model.",
    )
    table.add_argument("data",help="Input CSV with smiles, split, y and y_pred columns")
    table.add_argument("--output",required=True,help="New directory for the prediction audit report")
    args=parser.parse_args()
    try:
        _run(args)
    # AttributeError is not in this list: it is raised by a bug in this program
    # far more often than by malformed input, and catching it reported the bug
    # as the user's error with exit code 1. A JSON input of the wrong shape is
    # refused by the loaders with a ValueError that says so.
    except (OSError,ValueError,UnicodeError,json.JSONDecodeError) as e:
        # Bad input is a user error: one clear line and exit code 1. --debug keeps the traceback.
        if args.debug:
            raise
        print(f"doqsh: error: {_describe(e)}",file=sys.stderr)
        # from None: the one-line message is the whole report here, and a chained
        # traceback would put back exactly what --debug exists to ask for.
        raise SystemExit(1) from None


def _describe(e):
    if isinstance(e,FileNotFoundError):
        return f"file not found: {e.filename or e}"
    if isinstance(e,FileExistsError):
        return str(e)
    if isinstance(e,PermissionError):
        return f"permission denied: {e.filename or e}"
    if isinstance(e,json.JSONDecodeError):
        return f"invalid JSON ({e.msg} at line {e.lineno}, column {e.colno}); check the model, recipe or card file"
    if isinstance(e,UnicodeError):
        return f"a text file is not valid UTF-8 ({e}). Save CSV and JSON files as UTF-8"
    return str(e)


def _run(args):
    if args.command=="intervals":
        page=conformal_intervals(args.data,output=args.output,method=args.method,fit_manifest=args.fit_manifest)
        print(page.resolve())
        if json.loads(page.with_name("audit.json").read_text(encoding="utf-8"))["status"] in ("blocked","insufficient_calibration"):
            raise SystemExit(2)
        return
    if args.command=="predictions":
        print(audit_predictions(args.data, output=args.output).resolve())
        return
    print((demo(args.output) if args.command=="demo" else audit(args.data,args.model,metadata=args.metadata,
          atol=args.atol,output=args.output,reference=args.reference,target_unit=args.target_unit,target_atol=args.target_atol,
          training_recipe=args.training_recipe,permutations=args.permutations,scientific=not args.replay_only,fit_manifest=args.fit_manifest,replicate_tol=args.replicate_tol,ad_k=args.ad_k,ad_percentile=args.ad_percentile,
          cliff_similarity=args.cliff_similarity,cliff_delta=args.cliff_delta)).resolve())
