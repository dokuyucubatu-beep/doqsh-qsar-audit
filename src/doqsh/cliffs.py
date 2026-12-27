"""Additive activity-cliff analysis.

An activity-cliff pair is two structurally similar molecules (Morgan radius 2, 2048 bits, chirality on, the same
fingerprint as structural_neighbors and the kNN applicability domain) whose measured values differ by a large amount.
Cliffs mark a limit on what a model can be expected to learn from the data. They are not proof that a model failed.

Two measurements are only compared when target, measurement type and unit are known to be consistent
(see `_metadata`). Nothing here changes any other audit number or key.
"""
from collections import Counter
from html import escape

import numpy as np
from rdkit import DataStructs
from rdkit.Chem import rdFingerprintGenerator

from .chem_utils import parse_smiles

CLIFF_SIMILARITY_DEFAULT = 0.85
CLIFF_DELTA_DEFAULT = 1.0
MAX_RECORDS_PER_SET = 20000
MAX_PAIRS_LISTED = 200
MIN_COMPARE = 5

# Optional per-record CSV columns that describe what y means. The first existing alias of each dimension is used.
COLUMNS = {"target": ("target_id", "target", "target_chembl_id"),
           "measurement_type": ("measurement_type", "standard_type", "endpoint"),
           "unit": ("unit", "units", "standard_units")}

SCOPES = ("within_train", "within_test", "within_external", "train_vs_test", "train_vs_external")

NOTE = ("Data-derived default, not a scientific threshold. A pair is a cliff when Tanimoto similarity (Morgan radius 2, "
        "2048 bits, chirality on) is at least cliff_similarity and the absolute difference of the measured values is at "
        "least cliff_delta, in the unit of y (1.0 is a 10-fold difference only for log-scale targets such as pIC50 or "
        "logS). Both depend on the fingerprint and on the assay; other fingerprints give other pairs. Only records "
        "with an exact point value (relation '=' or empty) are compared; censored records ('<', '>') are counted and "
        "never compared. Pairs with an identical canonical SMILES are not cliffs: they are the replicates handled in "
        "replicate_measurements and are excluded here and counted separately. Pairs whose fingerprints are identical "
        "but whose canonical SMILES differ are kept and flagged. Pairs are formed inside training, test and external "
        "sets and between training and test, and training and external; test-vs-external is not examined. Records are "
        "compared only when target, measurement type and unit are consistent: within one set the same y column is "
        "assumed consistent unless per-record columns say otherwise; across sets the comparison runs only when "
        "target, measurement type and unit are all present per record (or the unit is declared for the whole column) "
        "and equal for both records. Cliffs limit what a model can be expected to learn; a model that misses a cliff "
        "pair has not thereby been shown to be wrong, and a model that orders a pair correctly may do so by chance. "
        "Predictions for training records are in-sample fitted values. "
        f"Cost: pairwise similarity with RDKit BulkTanimotoSimilarity is O(n^2) per scope; a scope is skipped when a "
        f"set has more than {MAX_RECORDS_PER_SET} comparable records, so that memory and time stay bounded.")


def validate(similarity, delta):
    for name, v in (("cliff_similarity", similarity), ("cliff_delta", delta)):
        if isinstance(v, bool) or not isinstance(v, (int, float, np.integer, np.floating)) or not np.isfinite(v):
            raise ValueError(f"{name} must be a finite number.")
    if not 0 < similarity <= 1:
        raise ValueError("cliff_similarity must be in (0, 1].")
    if delta <= 0:
        raise ValueError("cliff_delta must be positive.")


def _metadata(records, split_names, declared_unit):
    """Decide which of target / measurement type / unit are known per record."""
    fields = set(records[0].keys()) if records else set()
    used = {dim: next((c for c in names if c in fields), None) for dim, names in COLUMNS.items()}
    unit_source = "column" if used["unit"] else ("declared_for_whole_y_column" if declared_unit else None)
    missing = [d for d in COLUMNS if used[d] is None and not (d == "unit" and declared_unit)]
    return dict(columns={d: c for d, c in used.items() if c}, declared_target_unit=declared_unit,
                unit_source=unit_source, dimensions_not_available=missing,
                all_dimensions_available=not missing)


def _group_value(raw, cols):
    vals = tuple((raw.get(c) or "").strip() for c in cols.values())
    return None if any(not v for v in vals) else vals


def _fp_gen():
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def _pair(scope, a, b, sim, preds, exact_fp):
    hi, lo = (a, b) if a["value"] >= b["value"] else (b, a)
    p = dict(scope=scope, row_a=hi["row"], row_b=lo["row"], record_id_a=hi["record_id"], record_id_b=lo["record_id"],
             split_a=hi["split"], split_b=lo["split"], similarity=float(sim), value_a=hi["value"], value_b=lo["value"],
             delta=float(hi["value"]-lo["value"]), identical_fingerprint_different_smiles=bool(exact_fp))
    pa, pb = preds.get(hi["row"]), preds.get(lo["row"])
    if pa is not None and pb is not None:
        pd_ = float(pa-pb)
        p.update(prediction_a=float(pa), prediction_b=float(pb), predicted_delta=pd_, ordering_correct=bool(pd_ > 0),
                 predicted_over_measured_delta=pd_/p["delta"])
    else:
        p.update(prediction_a=None, prediction_b=None, predicted_delta=None, ordering_correct=None,
                 predicted_over_measured_delta=None)
    return p


def _scan(scope, A, B, thr, dthr, preds, fps):
    """Pairs between lists A and B (B is None: all pairs inside A). Returns (n_examined, n_exact, cliff pairs, n_ge_sim)."""
    out, examined, exact, ge_sim = [], 0, 0, 0
    if B is None:
        counts = Counter(m["key"] for m in A)
        exact = sum(c*(c-1)//2 for c in counts.values())
        examined = len(A)*(len(A)-1)//2-exact
        for i, a in enumerate(A[:-1]):
            rest = A[i+1:]
            sims = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[a["row"]], [fps[m["row"]] for m in rest]))
            for j in np.nonzero(sims >= thr)[0]:
                b = rest[j]
                if b["key"] == a["key"]:
                    continue
                ge_sim += 1
                if abs(a["value"]-b["value"]) >= dthr-1e-9:
                    out.append(_pair(scope, a, b, sims[j], preds, sims[j] >= 1.0))
        return examined, exact, out, ge_sim
    cb = Counter(m["key"] for m in B)
    exact = sum(cb.get(k, 0)*c for k, c in Counter(m["key"] for m in A).items())
    examined = len(A)*len(B)-exact
    fb = [fps[m["row"]] for m in B]
    for a in A:
        sims = np.asarray(DataStructs.BulkTanimotoSimilarity(fps[a["row"]], fb))
        for j in np.nonzero(sims >= thr)[0]:
            b = B[j]
            if b["key"] == a["key"]:
                continue
            ge_sim += 1
            if abs(a["value"]-b["value"]) >= dthr-1e-9:
                out.append(_pair(scope, a, b, sims[j], preds, sims[j] >= 1.0))
    return examined, exact, out, ge_sim


def _summaries(pairs, results, involved):
    with_pred = [p for p in pairs if p["ordering_correct"] is not None]
    oos = [p for p in with_pred if "train" not in (p["split_a"], p["split_b"])]

    def order(ps):
        n = len(ps)
        if n < MIN_COMPARE:
            return dict(n=n, share_correct=None, statement=f"Too few cliff pairs with predictions to summarise "
                        f"(needs at least {MIN_COMPARE}; n={n}).")
        k = sum(p["ordering_correct"] for p in ps)
        return dict(n=n, n_correct=k, share_correct=k/n, median_predicted_over_measured_delta=float(
            np.median([p["predicted_over_measured_delta"] for p in ps])),
            statement=f"The predicted ordering matches the measured ordering for {k} of {n} cliff pairs "
                      f"({k/n:.1%}). Descriptive; ties count as not correct.")
    ev = [r for r in results if r["split"] != "train" and r["observed"] is not None and r["replayed"] is not None]
    inv = [abs(r["replayed"]-r["observed"]) for r in ev if r["row"] in involved]
    oth = [abs(r["replayed"]-r["observed"]) for r in ev if r["row"] not in involved]
    rm = lambda v: float(np.sqrt(np.mean(np.square(v)))) if v else None
    ok = len(inv) >= MIN_COMPARE and len(oth) >= MIN_COMPARE
    if ok:
        w = "higher" if rm(inv) > rm(oth) else "lower" if rm(inv) < rm(oth) else "equal"
        st = (f"RMSE on test/external records in a cliff pair ({rm(inv):.4g}, n={len(inv)}) is {w} than on the others "
              f"({rm(oth):.4g}, n={len(oth)}). Descriptive only; cliff-involved records can differ in other ways.")
    else:
        st = (f"Too few records to compare (needs at least {MIN_COMPARE} in each group; cliff-involved n={len(inv)}, "
              f"others n={len(oth)}).")
    return dict(ordering_all_pairs_with_predictions=order(with_pred),
                ordering_pairs_without_training_members=order(oos),
                error_on_evaluation_records=dict(cliff_involved=dict(n=len(inv), rmse=rm(inv)),
                                                 others=dict(n=len(oth), rmse=rm(oth)), comparable=ok, statement=st))


def analyze(records, keyed, point, results, predictions=None, similarity=CLIFF_SIMILARITY_DEFAULT,
            delta=CLIFF_DELTA_DEFAULT, declared_unit=None, max_records=MAX_RECORDS_PER_SET):
    """keyed: (row, split, canonical key or None) for every record; point: (raw record, row) -> value or None (None for w = 0 rows);
    results: per-evaluation-record dicts (row, split, observed, replayed); predictions: {row: model prediction}."""
    validate(similarity, delta)
    preds = predictions or {}
    meta = _metadata(records, None, declared_unit)
    cols = meta["columns"]
    ids = any((r.get("record_id") or "").strip() for r in records)
    sets = {s: [] for s in ("train", "test", "external")}
    censored = Counter()
    unreadable = Counter()
    no_value = Counter()
    no_meta = Counter()
    for row, split, key in keyed:
        if split not in sets:
            continue
        raw = records[row-2]
        if key is None:
            unreadable[split] += 1
            continue
        rel = (raw.get("relation") or "=").strip()
        if rel != "=":
            censored[split] += 1
            continue
        v = point(raw, row)
        if v is None:
            no_value[split] += 1
            continue
        g = _group_value(raw, cols) if cols else ()
        if g is None:
            no_meta[split] += 1
            continue
        sets[split].append(dict(row=row, split=split, key=key, value=float(v), group=g,
                                record_id=(raw.get("record_id") or "").strip() if ids else None))
    counts = {s: dict(comparable_records=len(sets[s]), censored_not_compared=censored[s],
                      without_point_value=no_value[s], unreadable_structures=unreadable[s],
                      missing_metadata_not_compared=no_meta[s]) for s in sets}
    out = dict(method="Tanimoto, Morgan r=2, 2048 bits, chirality on", cliff_similarity=float(similarity),
               cliff_delta=float(delta), max_records_per_set=max_records, max_pairs_listed=MAX_PAIRS_LISTED,
               metadata=meta, records=counts, note=NOTE, scopes={})
    within_verified = meta["all_dimensions_available"]
    within_basis = ("target, measurement type and unit taken from per-record columns and required to be equal"
                    if within_verified else
                    "no complete per-record target/measurement-type/unit metadata; the single y column of one set is "
                    "assumed to be consistent and this was not verified" +
                    (f" (columns used for partitioning: {', '.join(cols.values())})" if cols else ""))
    cross_ok = meta["all_dimensions_available"]
    cross_reason = ("target, measurement type and unit are not all available per record "
                    f"(not available: {', '.join(meta['dimensions_not_available'])}); comparing values across sets "
                    "without confirming them would be an assumption, so these scopes are skipped")
    plan = [("within_train", sets["train"], None), ("within_test", sets["test"], None),
            ("within_external", sets["external"], None),
            ("train_vs_test", sets["train"], sets["test"]), ("train_vs_external", sets["train"], sets["external"])]
    fps, gen = {}, _fp_gen()
    all_pairs = []
    for scope, A, B in plan:
        cross = B is not None
        info = dict(n_a=len(A), n_b=len(B) if cross else None)
        if not A or (cross and not B) or (not cross and len(A) < 2):
            info.update(status="skipped", reason="Fewer than two comparable records" if not cross else
                        "One of the sets has no comparable records (empty or only censored/unreadable)")
        elif cross and not cross_ok:
            info.update(status="skipped", reason=cross_reason)
        elif max(len(A), len(B) if cross else 0) > max_records:
            info.update(status="skipped", reason=f"A set has more than {max_records} comparable records; the pairwise "
                        "similarity pass is O(n^2) and is skipped to bound time and memory")
        else:
            info.update(status="computed", metadata_basis=("per-record target, measurement type and unit equal for both "
                        "records" if cross or within_verified else within_basis),
                        metadata_verified=bool(cross or within_verified))
            if not (cross or within_verified):
                info["status"] = "assumed_consistent_unverified"
            for m in A+(B or []):
                if m["row"] not in fps:
                    fps[m["row"]] = gen.GetFingerprint(parse_smiles(m["key"]))
            examined = exact = ge = 0
            pairs = []
            groups = sorted({m["group"] for m in A})
            for g in groups:
                ga = [m for m in A if m["group"] == g]
                gb = [m for m in B if m["group"] == g] if cross else None
                if (gb is not None and not gb) or (gb is None and len(ga) < 2):
                    continue
                e, x, ps, n_ge = _scan(scope, ga, gb, similarity, delta, preds, fps)
                examined, exact, ge = examined+e, exact+x, ge+n_ge
                pairs += ps
            info.update(n_pairs_examined=examined, n_exact_structure_pairs_excluded=exact,
                        n_pairs_at_or_above_similarity=ge, n_cliff_pairs=len(pairs))
            all_pairs += pairs
        out["scopes"][scope] = info
    all_pairs.sort(key=lambda p: (-p["delta"], -p["similarity"], p["row_a"], p["row_b"]))
    ran = [s for s in out["scopes"].values() if s["status"] != "skipped"]
    involved = {p["row_a"] for p in all_pairs} | {p["row_b"] for p in all_pairs}
    out.update(status="computed" if ran else "skipped",
               reason=None if ran else "No scope could be compared; see scopes for the reason of each.",
               n_pairs_examined=sum(s["n_pairs_examined"] for s in ran), n_cliff_pairs=len(all_pairs),
               n_exact_structure_pairs_excluded=sum(s["n_exact_structure_pairs_excluded"] for s in ran),
               n_pairs_identical_fingerprint_different_smiles=sum(p["identical_fingerprint_different_smiles"] for p in all_pairs),
               n_records_in_cliff_pairs=len(involved), pairs_truncated=len(all_pairs) > MAX_PAIRS_LISTED,
               pairs=all_pairs[:MAX_PAIRS_LISTED])
    out["n_pairs_listed"] = len(out["pairs"])
    if ran:
        out["model_check"] = _summaries(all_pairs, results, involved)
    return out


def cliff_section(r):
    out = ["<h2>Activity cliffs</h2>"]
    if r["status"] != "computed":
        out.append("<ul>"+"".join(f"<li>{escape(k)}: {escape(v['reason'])}</li>" for k, v in r["scopes"].items())+"</ul>")
        return "".join(out)+"<p>"+escape(NOTE)+"</p>"
    out.append(f"<p>Cliff = Tanimoto similarity at least {r['cliff_similarity']:g} and |delta y| at least "
               f"{r['cliff_delta']:g} (unit of y). {r['n_pairs_examined']} pairs examined, "
               f"<b>{r['n_cliff_pairs']}</b> cliff pairs involving {r['n_records_in_cliff_pairs']} records; "
               f"{r['n_exact_structure_pairs_excluded']} exact structure matches excluded (see replicate measurements).</p><ul>")
    for k, v in r["scopes"].items():
        if v["status"] == "skipped":
            out.append(f"<li>{escape(k)} · skipped: {escape(v['reason'])}</li>")
        else:
            tag = "" if v["metadata_verified"] else " (same-column consistency assumed, not verified)"
            out.append(f"<li>{escape(k)} · {v['n_pairs_examined']} pairs, {v['n_cliff_pairs']} cliffs{escape(tag)}</li>")
    out.append("</ul>")
    mc = r.get("model_check")
    if mc:
        out.append("<p>"+escape(mc["ordering_all_pairs_with_predictions"]["statement"])+" "+
                   escape(mc["error_on_evaluation_records"]["statement"])+"</p>")
    if r["pairs"]:
        out.append(f"<details><summary>Cliff pairs ({r['n_pairs_listed']}"+(" of "+str(r["n_cliff_pairs"]) if r["pairs_truncated"] else "")+
                   ")</summary><ul>"+"".join(
            f"<li>{escape(p['scope'])} · rows {p['row_a']}, {p['row_b']} · similarity {p['similarity']:.3f} · values "
            f"{p['value_a']:.4g}, {p['value_b']:.4g} · delta {p['delta']:.4g}"
            + ("" if p['predicted_delta'] is None else f" · predicted delta {p['predicted_delta']:.4g}")+"</li>"
            for p in r["pairs"])+"</ul></details>")
    return "".join(out)+"<p>"+escape(NOTE)+"</p>"
