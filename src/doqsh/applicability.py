"""Additive, model-agnostic kNN applicability-domain check.

For each test/external molecule: mean Tanimoto distance (1 - similarity) to its k nearest training
molecules (Morgan radius 2, 2048 bits, chirality on, the same fingerprint as structural_neighbors).
The threshold is a percentile of the training molecules' own leave-one-out kNN distances.
The existing min-max feature range check is not touched.
"""
from html import escape

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

AD_K_DEFAULT = 5
AD_PERCENTILE_DEFAULT = 95
MIN_GROUP = 5

NOTE = ("Data-derived default, not a regulatory threshold. Distance is 1 - Tanimoto similarity on a Morgan "
        "fingerprint (radius 2, 2048 bits, chirality on), so the result depends on that fingerprint and on the "
        "chosen k and percentile; it does not use the model's own features. The threshold is the percentile of the "
        "training molecules' own leave-one-out kNN distances, taken over distinct training structures (each distinct "
        "structure is compared with the other distinct structures), so by construction about (100 - percentile)% of "
        "them fall outside. Replicate measurements of one compound are counted once here: leaving them in would make "
        "every structure's leave-one-out distance 0 and collapse the threshold to 0. Evaluation molecules are still "
        "compared with every readable training record, replicates included. "
        "An evaluation molecule that is also in the training set has distance 0 to that copy. "
        "Inside is not a proof that a prediction is reliable and outside is not a proof that it is wrong. "
        "Cost: one fingerprint per record and one training-by-training similarity pass, O(n_train^2).")


def _gen():
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def _knn_distance(sims, k):
    """Mean distance to the k most similar entries of an array of similarities."""
    sims = np.asarray(sims, dtype=float)
    top = np.partition(sims, len(sims)-k)[len(sims)-k:]
    return float(np.mean(1.0-top))


def _error_summary(abs_res_in, abs_res_out):
    def one(v):
        return dict(n=len(v), rmse=float(np.sqrt(np.mean(np.square(v)))) if v else None)
    inside, outside = one(abs_res_in), one(abs_res_out)
    ok = inside["n"] >= MIN_GROUP and outside["n"] >= MIN_GROUP
    if ok:
        word = ("higher" if outside["rmse"] > inside["rmse"] else
                "lower" if outside["rmse"] < inside["rmse"] else "equal")
        statement = (f"RMSE outside ({outside['rmse']:.4g}, n={outside['n']}) is {word} than inside "
                     f"({inside['rmse']:.4g}, n={inside['n']}). Descriptive only.")
    else:
        statement = (f"Too few records to compare error inside and outside (needs at least {MIN_GROUP} in each group; "
                     f"inside n={inside['n']}, outside n={outside['n']}).")
    return dict(inside=inside, outside=outside, comparable=ok, statement=statement)


def knn_domain(records, train_rows, results, k=AD_K_DEFAULT, percentile=AD_PERCENTILE_DEFAULT,
               masked_rows=()):
    """kNN applicability domain.

    train_rows: input row numbers (2-based) of training records; records: raw CSV rows;
    results: per-record evaluation results (row, split, key, observed, replayed);
    masked_rows: input row numbers with w = 0, which are excluded from fitting and
    audit computations and so get no domain verdict here either.
    """
    if type(k) is not int or k < 1:
        raise ValueError("ad_k must be a positive integer.")
    if not np.isfinite(percentile) or not 0 < percentile <= 100:
        raise ValueError("ad_percentile must be a number in (0, 100].")
    gen = _gen()
    train_fps, distinct = [], {}
    for i in train_rows:
        smi = (records[i-2]["smiles"] or "").strip()
        m = Chem.MolFromSmiles(smi) if smi else None
        if m is not None and m.GetNumAtoms():
            fp = gen.GetFingerprint(m)
            train_fps.append(fp)
            # Keyed by canonical SMILES so replicate measurements of one
            # compound contribute a single structure below.
            distinct.setdefault(Chem.MolToSmiles(m), fp)
    # The threshold is derived over distinct structures. Replicate measurements
    # are the normal case for the measured properties this tool audits, and
    # leaving them in makes every structure's leave-one-out distance 0, which
    # collapses the threshold to 0 and reports every test structure that is not
    # an exact training duplicate as outside the domain.
    loo_fps = list(distinct.values())
    out = dict(method="kNN mean Tanimoto distance over distinct training structures, Morgan r=2, 2048 bits, chirality on",
               k_requested=k, percentile=float(percentile), n_training_used=len(train_fps),
               n_distinct_training_structures=len(loo_fps), note=NOTE)
    if len(loo_fps) < 2:
        out.update(status="skipped", reason="At least two distinct readable training structures are needed to derive a threshold.")
        return out
    ke = min(k, len(loo_fps)-1)
    loo = []
    for j, f in enumerate(loo_fps):
        sims = np.delete(np.asarray(DataStructs.BulkTanimotoSimilarity(f, loo_fps)), j)
        loo.append(_knn_distance(sims, ke))
    threshold = float(np.percentile(loo, percentile))
    out.update(status="computed", k_used=ke, threshold=threshold,
               threshold_note=f"{percentile:g}th percentile of the leave-one-out distances of {len(loo_fps)} distinct training structures: a data-derived default, not a regulatory threshold.",
               training_loo_distance=dict(min=float(np.min(loo)), median=float(np.median(loo)), max=float(np.max(loo))),
               small_training_set=len(loo_fps) < 10, splits={}, records=[])
    ids = any((r.get("record_id") or "").strip() for r in records)
    for split in ("test", "external"):
        in_split = [r for r in results if r["split"] == split]
        # w = 0 rows are excluded from audit computations, so they get no inside
        # or outside verdict: reporting one would contradict the descriptor
        # domain, which already drops them.
        sub = [r for r in in_split if r["row"] not in masked_rows]
        if not in_split:
            continue
        recs = []
        for r in sub:
            if not r["key"]:
                continue
            sims = DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(Chem.MolFromSmiles(r["key"])), train_fps)
            d = _knn_distance(sims, ke)
            ar = abs(r["replayed"]-r["observed"]) if r["replayed"] is not None and r["observed"] is not None else None
            recs.append(dict(row=r["row"], split=split,
                             record_id=(records[r["row"]-2].get("record_id") or "").strip() if ids else None,
                             knn_distance=d, inside=bool(d <= threshold), abs_residual=ar))
        n_in = sum(x["inside"] for x in recs)
        out["splits"][split] = dict(
            n_records=len(in_split), n_masked_excluded=len(in_split)-len(sub),
            n_evaluated=len(recs), n_unreadable=len(sub)-len(recs), n_inside=n_in,
            n_outside=len(recs)-n_in, share_inside=n_in/len(recs) if recs else None,
            share_outside=(len(recs)-n_in)/len(recs) if recs else None,
            error=_error_summary([x["abs_residual"] for x in recs if x["inside"] and x["abs_residual"] is not None],
                                 [x["abs_residual"] for x in recs if not x["inside"] and x["abs_residual"] is not None]))
        out["records"] += recs
    return out


def knn_section(r):
    out = ["<h2>Applicability domain (kNN distance)</h2>"]
    if r["status"] != "computed":
        return out[0]+f"<p>Not computed: {escape(r['reason'])}</p>"
    out.append(f"<p>k = {r['k_used']} nearest training molecules (requested {r['k_requested']}); threshold {r['threshold']:.3f} "
               f"= {r['percentile']:g}th percentile of the leave-one-out kNN distances of "
               f"{r['n_distinct_training_structures']} distinct training structures "
               f"(from {r['n_training_used']} readable training records).</p>")
    if r["small_training_set"]:
        out.append("<p>The training set has fewer than 10 usable structures; the threshold is very uncertain.</p>")
    for s, v in r["splits"].items():
        share = "n/a" if v["share_inside"] is None else f"{v['share_inside']:.1%}"
        out.append(f"<p>{escape(s)} · {v['n_evaluated']} evaluated: {v['n_inside']} inside, {v['n_outside']} outside "
                   f"(inside share {share}); unreadable {v['n_unreadable']}"
                   + (f"; excluded by w = 0: {v['n_masked_excluded']}" if v["n_masked_excluded"] else "")
                   + f". {escape(v['error']['statement'])}</p>")
    out.append("<p>"+escape(NOTE)+"</p>")
    return "".join(out)
