"""Additive audit evidence: replicate measurements, goodness-of-fit, baselines and reproducibility.

Everything here only reads values the audit already computed. Results go into new audit.json keys.
"""
from html import escape

import numpy as np
from .audit_model import number

REPLICATE_TOL_DEFAULT = 0.5


def _members(rows, records, point, ids):
    """Collect (key -> [(row, split, value, record_id)]) from (row, split, key) triples."""
    out = {}
    for row, split, key in rows:
        if key is None:
            continue
        raw = records[row-2]
        out.setdefault(key, []).append(dict(row=row, split=split, value=point(raw, row),
                                            record_id=(raw.get("record_id") or "").strip() if ids else None))
    return out


def _group(key, members, tol):
    values = [m["value"] for m in members if m["value"] is not None]
    spread = float(max(values)-min(values)) if len(values) >= 2 else None
    return dict(key=key, rows=[m["row"] for m in members], splits=sorted({m["split"] for m in members}),
                record_ids=[m["record_id"] for m in members] if members[0]["record_id"] is not None else None,
                values=[m["value"] for m in members], n_values=len(values), spread=spread,
                exceeds_tolerance=bool(spread > tol) if spread is not None else None)


def replicates(records, keyed_rows, point, tol=REPLICATE_TOL_DEFAULT):
    """Find records with one canonical structure inside each split, and across splits.

    keyed_rows: (row, split, canonical key) for every record, with the same key the overlap check uses.
    The tolerance is an adjustable default and not a scientific threshold. Rows are never removed.
    Inequality records (relation other than "=") have no point value and are counted, not compared.
    """
    if not np.isfinite(tol) or tol < 0:
        raise ValueError("replicate_tol must be a finite, non-negative number.")
    ids = any((r.get("record_id") or "").strip() for r in records)
    by_key = _members(keyed_rows, records, point, ids)
    result = dict(tolerance=float(tol), tolerance_note="Adjustable default, not a scientific threshold. "
                  "Spread = max - min of the measured values in a group, in the unit of y.",
                  within_set={}, cross_set=[])
    for split in sorted({s for _, s, _ in keyed_rows}):
        groups, inequality = [], 0
        unreadable = sum(1 for _, s, k in keyed_rows if s == split and k is None)
        for key, members in by_key.items():
            sub = [m for m in members if m["split"] == split]
            inequality += sum(m["value"] is None for m in sub) if len(sub) > 1 else 0
            if len(sub) > 1:
                groups.append(_group(key, sub, tol))
        groups.sort(key=lambda g: g["rows"][0])
        measured = [g for g in groups if g["spread"] is not None]
        result["within_set"][split] = dict(
            n_groups=len(groups), n_records_in_groups=sum(len(g["rows"]) for g in groups),
            n_groups_compared=len(measured), n_exceeding_tolerance=sum(g["exceeds_tolerance"] for g in measured),
            max_spread=max((g["spread"] for g in measured), default=None),
            records_without_point_value_in_groups=inequality, unreadable_structures_not_compared=unreadable,
            groups=groups)
    for key, members in by_key.items():
        if len({m["split"] for m in members}) > 1:
            result["cross_set"].append(_group(key, members, tol))
    result["cross_set"].sort(key=lambda g: g["rows"][0])
    n_cross = [g for g in result["cross_set"] if g["spread"] is not None]
    result["cross_set_summary"] = dict(n_groups=len(result["cross_set"]), n_groups_compared=len(n_cross),
        n_exceeding_tolerance=sum(g["exceeds_tolerance"] for g in n_cross),
        note="The overlap check lists matching row numbers only. These groups add the measured values "
             "of the matching records. Cross-set spread of identical structures is a data-quality signal, "
             "not proof of leakage.")
    result["detail"] = ("Same canonical isomeric SMILES, as in the overlap check. Salt, tautomer and stereo-only "
                        "differences are not merged. A spread above the tolerance may reflect different assays, "
                        "conditions or sources, or a data error; it is not shown to be an error.")
    return result


def replicates_section(result):
    out = ["<h2>Replicate and conflicting measurements</h2>",
           f"<p>Records with the same canonical structure, per set. Tolerance {result['tolerance']:g} (unit of y), "
           "an adjustable default and not a scientific threshold. Records are not removed.</p><ul>"]
    for split, v in result["within_set"].items():
        out.append(f"<li>{escape(split)} · {v['n_groups']} groups with repeated structures "
                   f"({v['n_records_in_groups']} records), {v['n_exceeding_tolerance']} of "
                   f"{v['n_groups_compared']} comparable groups exceed the tolerance"
                   + (f", largest spread {v['max_spread']:.4g}" if v["max_spread"] is not None else "")+".</li>")
    c = result["cross_set_summary"]
    out.append(f"<li>across sets · {c['n_groups']} structures appear in more than one set, "
               f"{c['n_exceeding_tolerance']} of {c['n_groups_compared']} comparable groups exceed the tolerance.</li></ul>")
    flagged = [(s, g) for s, v in result["within_set"].items() for g in v["groups"] if g["exceeds_tolerance"]]
    if flagged:
        out.append("<details><summary>Flagged within-set groups</summary><ul>"+"".join(
            f"<li>{escape(s)} rows {', '.join(map(str, g['rows']))} · values "
            f"{', '.join(f'{x:.4g}' for x in g['values'] if x is not None)} · spread {g['spread']:.4g}</li>"
            for s, g in flagged)+"</ul></details>")
    out.append("<p>"+escape(result["detail"])+" Details are in audit.json.</p>")
    return "".join(out)


def _fit(y, p):
    y, p = np.asarray(y, dtype=float), np.asarray(p, dtype=float)
    if not len(y):
        return dict(n=0, r2=None, rmse=None, mae=None, bias=None)
    d = p-y
    ss = float(np.sum((y-y.mean())**2))
    return dict(n=int(len(y)), r2=float(1-np.sum(d**2)/ss) if ss > 0 else None,
                rmse=float(np.sqrt(np.mean(d**2))), mae=float(np.mean(np.abs(d))), bias=float(d.mean()))


FIT_NOTE = ("Goodness of fit (OECD principle 4) on the training records the model was fitted to. "
            "It describes how well the model reproduces its own training data and is not evidence of predictivity. "
            "A small train RMSE with a larger test RMSE can indicate overfitting but does not prove it; "
            "the gap also depends on how the sets were split.")


def training_fit(replay, science_train, records, scores, n_train, scientific=True):
    """Fit statistics on training rows: recomputed model predictions and, if present, CSV predictions.

    science_train holds (features, observed, scaffold, row) for readable training structures.
    """
    skipped = lambda why: dict(status="skipped", reason=why, note=FIT_NOTE)
    if not scientific:
        return skipped("Replay-only mode does not featurize training records.")
    if not n_train:
        return skipped("The CSV has no training records.")
    rows = [r for r in science_train if r[1] is not None]
    if not rows:
        return skipped("No training record has both a readable structure and a point measurement.")
    pred = np.asarray(replay.predict(np.vstack([r[0] for r in rows])), dtype=float).reshape(-1)
    ok = np.isfinite(pred)
    if not ok.any():
        return skipped("The model returned no finite prediction for the training records.")
    y = np.array([r[1] for r in rows])
    res = dict(status="computed", note=FIT_NOTE, n_train_records=n_train, n_with_measurement_and_features=len(rows),
               n_predicted=int(ok.sum()), rows=[r[3] for r, k in zip(rows, ok, strict=True) if k])
    res["replayed"] = _fit(y[ok], pred[ok])
    pairs = [(r[1], n) for r in rows for n in [number(records[r[3]-2].get("y_pred"))] if n is not None]
    res["submitted"] = _fit([a for a, _ in pairs], [b for _, b in pairs]) if pairs else None
    if res["submitted"] is None:
        res["submitted_skip_reason"] = "No training record has a submitted y_pred value."
    res["train_vs_evaluation"] = {}
    for split in ("test", "external"):
        ev = scores.get(split, {}).get("replayed")
        if ev and ev["rmse"] is not None and res["replayed"]["rmse"] is not None:
            res["train_vs_evaluation"][split] = dict(
                train_rmse=res["replayed"]["rmse"], evaluation_rmse=ev["rmse"], n_evaluation=ev["n"],
                rmse_gap=ev["rmse"]-res["replayed"]["rmse"],
                rmse_ratio=ev["rmse"]/res["replayed"]["rmse"] if res["replayed"]["rmse"] > 0 else None,
                train_r2=res["replayed"]["r2"], evaluation_r2=ev["r2"])
    return res


def fit_section(result):
    out = ["<h2>Training fit (goodness of fit)</h2>"]
    if result["status"] != "computed":
        return "".join(out)+"<p>Not computed. "+escape(result["reason"])+"</p>"
    f = lambda x: "—" if x is None else f"{x:.4g}"
    rows = [("Model predictions", result["replayed"])]
    if result["submitted"]:
        rows.append(("CSV predictions", result["submitted"]))
    out.append("<table><tr><th>Predictions</th><th>Records</th><th>R²</th><th>RMSE</th><th>MAE</th></tr>"+"".join(
        f"<tr><td>{a}</td><td>{v['n']}</td><td>{f(v['r2'])}</td><td>{f(v['rmse'])}</td><td>{f(v['mae'])}</td></tr>"
        for a, v in rows)+"</table>")
    for split, g in result["train_vs_evaluation"].items():
        out.append(f"<p>{escape(split)} · train RMSE {f(g['train_rmse'])}, {escape(split)} RMSE {f(g['evaluation_rmse'])}, "
                   f"difference {f(g['rmse_gap'])}.</p>")
    out.append("<p>"+escape(FIT_NOTE)+"</p>")
    return "".join(out)


def _installed(name):
    from importlib import metadata
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


THREAD_VARS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def numeric_stack(n_jobs=1):
    """The BLAS and LAPACK build under numpy, and any thread limits that are set.

    A declared version range does not pin this layer: a numpy wheel built against
    Accelerate and one built against OpenBLAS carry the same version number and
    sum floating point in a different order. Installing an unrelated package can
    swap the wheel, which is how a stored prediction stops matching its replay
    while numpy, scikit-learn and scipy all report the version they did before.
    Recording it makes such a difference visible instead of unattributable.
    """
    import os
    out = dict(blas=None, lapack=None, blas_version=None, lapack_version=None,
               thread_limits={k: os.environ[k] for k in THREAD_VARS if k in os.environ},
               n_jobs=n_jobs,
               worker_thread_limits=1 if n_jobs != 1 else None)
    try:
        build = np.__config__.show(mode="dicts").get("Build Dependencies", {})
    except (AttributeError, TypeError, KeyError):
        return dict(out, note="This numpy does not report its build dependencies.")
    for key in ("blas", "lapack"):
        entry = build.get(key) or {}
        name, version = entry.get("name"), entry.get("version")
        out[key] = str(name) if name else None
        out[f"{key}_version"] = None if version in (None, "unknown") else str(version)
    return out


def reproducibility(report, scientific_results, doqsh_version, settings, loo_computed=False, n_jobs=1):
    """Environment, seeds and input digests for this run. No paths and no host names are recorded.

    Input digests are the ones the base audit already computed (report["inputs"]); file names
    are base names only. `settings` holds the audit parameters that affect the numbers.
    """
    import platform
    from rdkit import rdBase
    seeds = [dict(use="molecule-level bootstrap for RMSE 95% intervals", seed=42, resamples=1000)]
    shap = scientific_results.get("shap", {})
    if shap.get("status") == "computed":
        seeds.append(dict(use="SHAP background and explanation sampling", seed=shap.get("seed")))
    rob = scientific_results.get("robustness", {})
    if rob.get("status") == "computed":
        seeds.append(dict(use="Y-scrambling permutations", seed=rob.get("seed"), permutations=rob.get("permutations")))
    # The recipe builder assigns this seed, and leave-one-out calls the same
    # builder. Recording it only inside the robustness branch left the record of
    # random sources short of a source that was used whenever robustness was
    # skipped and leave-one-out was computed.
    if rob.get("status") == "computed" or loo_computed:
        seeds.append(dict(use="estimators in the training recipe with random_state=None are fitted with random_state", seed=42))
    versions = dict(python=platform.python_version(), numpy=_installed("numpy"), scikit_learn=_installed("scikit-learn"),
                    joblib=_installed("joblib"), threadpoolctl=_installed("threadpoolctl"),
                    rdkit=rdBase.rdkitVersion, xgboost=_installed("xgboost"), doqsh=doqsh_version)
    return dict(versions=versions, optional_packages_not_installed=[k for k, v in versions.items() if v is None],
                platform=dict(system=platform.system(), release=platform.release(), machine=platform.machine(),
                              python_implementation=platform.python_implementation()),
                numeric=numeric_stack(n_jobs=n_jobs), seeds=seeds, settings=settings,
                inputs={k: dict(name=v["name"], sha256=v["sha256"]) for k, v in report["inputs"].items()},
                note="Records the environment and seeds of this run so it can be repeated; it does not prove that "
                     "the run reproduces on another platform or library version. xgboost is needed only to export "
                     "XGBoost models, not to replay them. The numeric block records the BLAS and LAPACK build "
                     "under numpy, which a version range does not pin and which changes how floating point is "
                     "summed. Paths and host names are not recorded.")


def reproducibility_section(result):
    v = result["versions"]
    names = ", ".join(f"{k} {escape(str(x))}" for k, x in v.items() if x is not None)
    return ("<h2>Reproducibility record</h2><p>"+names+f". Platform {escape(result['platform']['system'])} "
            f"{escape(result['platform']['release'])} {escape(result['platform']['machine'])}. Random seeds: "
            +"; ".join(f"{escape(s['use'])} = {s['seed']}" for s in result["seeds"])+". "
            +_numeric_sentence(result.get("numeric"))+
            "Input SHA-256 digests are listed under file identities and in audit.json.</p>")


def _numeric_sentence(numeric):
    """One sentence naming the numeric stack, so a replay difference is attributable."""
    if not numeric:
        return ""
    limits = numeric.get("thread_limits") or {}
    worker_limit = numeric.get("worker_thread_limits")
    n_jobs = numeric.get("n_jobs")
    worker_note = (f" Parallel workers (n_jobs={escape(str(n_jobs))}) ran with "
                   f"thread limits pinned to {escape(str(worker_limit))}.") if worker_limit is not None else ""
    if not numeric.get("blas"):
        return "The BLAS build under numpy is not reported by this numpy." + worker_note + " "
    def named(key):
        version = numeric.get(f"{key}_version")
        return escape(numeric[key]) + (f" {escape(version)}" if version else "")
    pair = named("blas") if numeric.get("lapack") == numeric.get("blas") else \
        f"{named('blas')} and LAPACK {named('lapack')}"
    env_tail = (" Thread limits: " + ", ".join(f"{escape(k)}={escape(v)}" for k, v in sorted(limits.items())) + ".") \
        if limits else " No thread limits are set in the environment."
    return (f"numpy is built against BLAS {pair}, which a declared version range does not pin."
            + env_tail + worker_note + " ")


def _rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a)-np.asarray(b))**2))) if len(a) else None


def _corr(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    if len(a) < 3 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return None
    return float(np.corrcoef(a, b)[0, 1])


def _compare(model_rmse, base_rmse, name):
    if model_rmse is None or base_rmse is None:
        return f"No comparison with the {name} baseline: no scorable records."
    word = "lower than" if model_rmse < base_rmse else ("higher than" if model_rmse > base_rmse else "equal to")
    return f"The model RMSE ({model_rmse:.4g}) is {word} the {name} baseline RMSE ({base_rmse:.4g})."


BASELINE_NOTE = ("Reference points, not a validation. Training-mean predicts the mean of the training point measurements "
                 "for every record. Nearest-neighbour predicts the measurement of the most similar training structure "
                 "(Morgan radius 2, 2048 bits, Tanimoto; the same neighbour as in structural_neighbors), so a record "
                 "that also sits in training gets its own training value. A model that does not beat these baselines "
                 "adds little over them on this sample; beating them does not show the model is adequate. "
                 "Unrelated to the SHAP 'baseline', which is the mean prediction of the SHAP background.")
RESIDUAL_NOTE = ("Residual = prediction - observation, from the recomputed model predictions on records with a measurement. "
                 "corr(residual, prediction) shows a trend of the error with the predicted value; corr(|residual|, prediction) is a simple "
                 "indicator of whether the error size changes with it (heteroscedasticity). Both are descriptive and need enough "
                 "records to mean anything. Outliers are records with |residual| > 3 x the sample SD of the residuals "
                 "(with fewer than about 11 records none can exceed this by construction). They are listed, not removed.")


def baselines_and_residuals(records, results, train_rows, point, near):
    """Baselines and residual diagnostics on test/external records.

    train_rows: input row numbers of training records; near: extra_checks.neighborhood result.
    """
    ytrain = {i: point(records[i-2], i) for i in train_rows}
    known = [v for v in ytrain.values() if v is not None]
    nearest = {p["row"]: p["nearest_train_row"] for p in near["records"]}
    ids = any((r.get("record_id") or "").strip() for r in records)
    out = dict(baseline_note=BASELINE_NOTE, residual_note=RESIDUAL_NOTE, training_mean=float(np.mean(known)) if known else None,
               n_training_values=len(known), baselines={}, residuals={})
    for split in ("test", "external"):
        sub = [r for r in results if r["split"] == split and r["observed"] is not None and r["replayed"] is not None]
        if not sub:
            continue
        def block(rows):
            y = [r["observed"] for r in rows]
            model = _rmse(y, [r["replayed"] for r in rows])
            b = dict(n=len(rows), model_rmse=model)
            if known:
                mean_rmse = _rmse(y, [out["training_mean"]]*len(rows))
                b["training_mean"] = dict(rmse=mean_rmse, statement=_compare(model, mean_rmse, "training-mean"))
            else:
                b["training_mean"] = dict(rmse=None, statement="No training measurements: no training-mean baseline.")
            nn = [r for r in rows if ytrain.get(nearest.get(r["row"])) is not None]
            if nn:
                nn_rmse = _rmse([r["observed"] for r in nn], [ytrain[nearest[r["row"]]] for r in nn])
                same = _rmse([r["observed"] for r in nn], [r["replayed"] for r in nn])
                b["nearest_neighbour"] = dict(n=len(nn), rmse=nn_rmse, model_rmse_same_records=same,
                                              statement=_compare(same, nn_rmse, "nearest-neighbour"))
            else:
                b["nearest_neighbour"] = dict(n=0, rmse=None, statement="No nearest training neighbour with a measurement.")
            return b
        out["baselines"][split] = dict(all=block(sub),
            not_seen_in_training=block([r for r in sub if not r["matching_train_rows"]]))
        p = np.array([r["replayed"] for r in sub]); res = p-np.array([r["observed"] for r in sub])
        sd = float(np.std(res, ddof=1)) if len(res) > 1 else None
        flag = [i for i, v in enumerate(res) if sd and abs(v) > 3*sd]
        out["residuals"][split] = dict(n=len(sub), mean=float(res.mean()), sd=sd,
            corr_residual_prediction=_corr(res, p), corr_abs_residual_prediction=_corr(np.abs(res), p),
            n_outliers=len(flag), outliers=[dict(row=sub[i]["row"], record_id=(records[sub[i]["row"]-2].get("record_id") or "").strip() if ids else None,
                                                 residual=float(res[i]), z=float(res[i]/sd)) for i in flag])
    if not out["baselines"]:
        out["status"] = "skipped"
        out["reason"] = "No test or external record has both a measurement and a recomputed prediction."
    else:
        out["status"] = "computed"
    return out


def baselines_section(result):
    out = ["<h2>Baselines and residuals</h2>"]
    if result["status"] != "computed":
        return "".join(out)+"<p>Not computed. "+escape(result["reason"])+"</p>"
    f = lambda x: "—" if x is None else f"{x:.4g}"
    for split, b in result["baselines"].items():
        a = b["all"]
        out.append(f"<h3>{escape(split)}</h3><p>{a['n']} records. "+escape(a["training_mean"]["statement"])+" "
                   +escape(a["nearest_neighbour"]["statement"])+f" (nearest-neighbour records: {a['nearest_neighbour']['n']}).</p>")
        r = result["residuals"][split]
        out.append(f"<p>Residuals (prediction - observation): mean {f(r['mean'])}, SD {f(r['sd'])}, "
                   f"corr with prediction {f(r['corr_residual_prediction'])}, corr of |residual| with prediction "
                   f"{f(r['corr_abs_residual_prediction'])}, records beyond 3 SD: {r['n_outliers']}"
                   +(" (rows "+", ".join(str(o["row"]) for o in r["outliers"])+")" if r["outliers"] else "")+".</p>")
    out.append("<p>"+escape(result["baseline_note"])+" "+escape(result["residual_note"])+"</p>")
    return "".join(out)
