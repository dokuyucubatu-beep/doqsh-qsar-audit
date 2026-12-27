"""Additive applicability diagnostics: leverage, Mahalanobis distance, local error, inside/outside scores.

Everything that is "fitted" (mean, scale, covariance, thresholds, residual SD) uses training rows only.
Rows with w = 0 take no part. Results go into new audit.json keys; no existing number changes.
"""
from html import escape

import numpy as np
from rdkit import DataStructs

from .applicability import MIN_GROUP, _gen
from .chem_utils import parse_smiles

MIN_CORRELATION = 10
OUTLIER_LIMIT = 3.0
ILL_CONDITIONED = 1000.0

SPACE_NOTE = ("Descriptor space: the model's own RDKit descriptors, as listed, one column each. Leverage and Mahalanobis "
              "distance do not change under the model's centring and scaling. The mean, covariance and thresholds come "
              "from the training rows with computable descriptors (w > 0); other positive w values are not used as weights.")
LEVERAGE_NOTE = ("Leverage h = x'(X'X)^-1 x with an intercept column in the training matrix X; warning value h* = 3(p+1)/n "
                 "for p descriptors and n training rows (a QSAR convention, not a regulatory threshold). Mahalanobis "
                 "distance uses the training mean and sample covariance (n-1). The two are one quantity, "
                 "h = 1/n + d^2/(n-1), so they are not independent evidence; only the cut-off differs: the Mahalanobis "
                 "cut-off is a percentile of the training rows' own (in-sample, therefore optimistic) distances. "
                 "Neither detects a gap or hole inside the descriptor cloud. High leverage does not show that a "
                 "prediction is wrong.")
WILLIAMS_NOTE = ("Standardized residual = (prediction - observation) / s, with s = sqrt(training SSE / (n - p - 1)) from "
                 "the recomputed predictions of the saved model on training rows with a point measurement; no "
                 "(1 - h) correction. Lines mark h* and +/- 3. The degrees of freedom are those of ordinary least "
                 "squares. For other estimators (regularized, SVR, trees) leverage is only a distance in descriptor "
                 "space, not the model's hat value, and a small training error inflates the standardized residuals.")


def _skip(reason):
    return dict(status="skipped", reason=reason)


def _record_ids(records):
    if any((r.get("record_id") or "").strip() for r in records):
        return lambda row: (records[row-2].get("record_id") or "").strip()
    return lambda row: None


class _Space:
    """Training mean, scale and SVD of the standardized training matrix."""

    def __init__(self, X):
        self.n, self.p = X.shape
        self.mean = X.mean(axis=0)
        self.scale = X.std(axis=0, ddof=1)
        _, self.s, self.vt = np.linalg.svd((X-self.mean)/self.scale, full_matrices=False)

    @property
    def rank(self):
        return int(np.sum(self.s > self.s[0]*max(self.n, self.p)*np.finfo(float).eps))

    def q(self, X):
        """Squared norm in the whitened space: h = 1/n + q and d^2 = (n-1) q."""
        w = ((X-self.mean)/self.scale) @ self.vt.T / self.s
        return np.sum(w**2, axis=1)


def _fit_space(featurizer, X):
    """Return (space, None) or (None, reason)."""
    names = list(featurizer.names)
    if featurizer.spec["morgan"] is not None:
        return None, (f"The model uses Morgan fingerprint features ({featurizer.spec['morgan']['n_bits']} columns"
                      + (f" plus {len(names)} descriptors" if names else "") + "). Leverage and covariance-based distance "
                      "in sparse bit or count columns are not meaningful here, and restricting them to the descriptors "
                      "would not describe the model's input space. See the kNN Tanimoto applicability domain.")
    n, p = len(X), len(names)
    if n <= p+1:
        return None, (f"Needs more training rows than descriptors + 1 (n = {n}, p = {p}): otherwise the matrix is "
                      "singular or every training row has leverage 1.")
    constant = [name for name, column in zip(names, X.T, strict=True) if np.ptp(column) == 0]
    if constant:
        return None, ("Singular covariance: constant in the training rows: " + ", ".join(constant[:20]) + ". "
                      "A pseudo-inverse would ignore deviations along these descriptors, so none is used.")
    with np.errstate(over="ignore", invalid="ignore"):
        spread = X.std(axis=0, ddof=1)
    if not np.isfinite(spread).all() or np.any(spread <= 0):
        return None, "A descriptor has a spread that cannot be represented numerically."
    space = _Space(X)
    if space.rank < p:
        return None, (f"Singular covariance: the {p} descriptors have rank {space.rank} in the training rows "
                      "(linearly dependent descriptors). No pseudo-inverse is used.")
    return space, None


def descriptor_domain(replay, train, pending, records, masked_rows, percentile, n_train, scientific=True):
    """Leverage, Mahalanobis distance and Williams plot data.

    train: (features, observed or None, scaffold, row) of unmasked readable training rows;
    pending: (result, features) of evaluation records with computable features;
    n_train: number of training rows with w > 0.
    """
    names = list(replay.featurizer.names)
    out = dict(descriptors=names, p=len(names), percentile=float(percentile), space_note=SPACE_NOTE, note=LEVERAGE_NOTE)
    stop = lambda why: {**out, **_skip(why), "leverage": _skip(why), "mahalanobis": _skip(why), "williams": _skip(why)}
    if not scientific:
        return stop("Replay-only mode does not featurize training records.")
    if not train:
        return stop("No training row has computable descriptors.")
    X = np.vstack([t[0] for t in train])
    space, why = _fit_space(replay.featurizer, X)
    if why:
        return stop(why)
    n, p = space.n, space.p
    evaluated = [(r, x) for r, x in pending if r["row"] not in masked_rows]
    h_train = 1/n + space.q(X)
    T = np.vstack([x for _, x in evaluated]) if evaluated else np.empty((0, p))
    h_eval = 1/n + space.q(T)
    # (n-1) q, from q itself rather than h - 1/n to avoid cancellation.
    d_train, d_eval = (np.sqrt((n-1)*space.q(M)) for M in (X, T))
    h_star = 3*(p+1)/n
    cut = float(np.percentile(d_train, percentile))
    condition = float(space.s[0]/space.s[-1])
    ident = _record_ids(records)
    recs = [dict(row=r["row"], split=r["split"], record_id=ident(r["row"]), leverage=float(h),
                 inside_leverage=bool(h <= h_star), mahalanobis=float(d), inside_mahalanobis=bool(d <= cut))
            for (r, _), h, d in zip(evaluated, h_eval, d_eval, strict=True)]
    def counts(field, split):
        sub = [x for x in recs if x["split"] == split]
        return dict(n=len(sub), n_inside=sum(x[field] for x in sub), n_outside=sum(not x[field] for x in sub))
    splits = sorted({x["split"] for x in recs}, reverse=True)
    out.update(status="computed", n_training_used=n, n_training_without_descriptors=n_train-n,
               n_evaluation_masked_excluded=sum(r["row"] in masked_rows for r, _ in pending),
               condition_number=condition, ill_conditioned=bool(condition > ILL_CONDITIONED), records=recs)
    out["leverage"] = dict(status="computed", h_star=h_star, h_star_note="3(p+1)/n",
        threshold_above_1=bool(h_star >= 1), n_training_above=int(np.sum(h_train > h_star)),
        max_training=float(h_train.max()), training=[dict(row=t[3], leverage=float(h)) for t, h in zip(train, h_train, strict=True)],
        splits={s: counts("inside_leverage", s) for s in splits})
    out["mahalanobis"] = dict(status="computed", threshold=cut,
        threshold_note=f"{percentile:g}th percentile of the training rows' distances: a data-derived default.",
        training=dict(min=float(d_train.min()), median=float(np.median(d_train)), max=float(d_train.max())),
        splits={s: counts("inside_mahalanobis", s) for s in splits})
    out["williams"] = _williams(replay, train, evaluated, h_train, h_eval, p, h_star)
    return out


def _williams(replay, train, evaluated, h_train, h_eval, p, h_star):
    fitted = np.asarray(replay.predict(np.vstack([t[0] for t in train])), dtype=float).reshape(-1)
    base = [(t[3], "train", h, pred-t[1]) for t, h, pred in zip(train, h_train, fitted, strict=True)
            if t[1] is not None and np.isfinite(pred)]
    n = len(base)
    if n <= p+1:
        return _skip(f"Too few training rows with a measurement for the residual SD (n = {n}, p = {p}).")
    errors = np.array([e for *_, e in base])
    s = float(np.sqrt(np.sum(errors**2)/(n-p-1)))
    scale = max(1.0, float(max(abs(t[1]) for t in train if t[1] is not None)))
    if not s > 1e-10*scale:
        return _skip("The training residuals are zero, so standardized residuals are undefined.")
    other = [(r["row"], r["split"], h, r["replayed"]-r["observed"]) for (r, _), h in zip(evaluated, h_eval, strict=True)
             if r["replayed"] is not None and r["observed"] is not None]
    points = [dict(row=row, split=split, leverage=float(h), standardized_residual=float(e/s),
                   high_leverage=bool(h > h_star), residual_outlier=bool(abs(e/s) > OUTLIER_LIMIT))
              for row, split, h, e in base+other]
    summary = {}
    for split in ("train", "test", "external"):
        sub = [x for x in points if x["split"] == split]
        if sub:
            summary[split] = dict(n=len(sub), high_leverage=sum(x["high_leverage"] for x in sub),
                                  residual_outlier=sum(x["residual_outlier"] for x in sub),
                                  both=sum(x["high_leverage"] and x["residual_outlier"] for x in sub))
    return dict(status="computed", residual_sd=s, degrees_of_freedom=n-p-1, h_star=h_star,
                outlier_limit=OUTLIER_LIMIT, splits=summary, points=points, note=WILLIAMS_NOTE)


def _ranks(a):
    _, inverse, counts = np.unique(a, return_inverse=True, return_counts=True)
    return (np.cumsum(counts)-(counts-1)/2)[inverse]


def _spearman(pairs):
    """Spearman rank correlation of (a, b) pairs, or None with too few or constant values."""
    pairs = [(a, b) for a, b in pairs if a is not None and b is not None]
    value = None
    if len(pairs) >= MIN_CORRELATION:
        a, b = (np.array(v, dtype=float) for v in zip(*pairs, strict=True))
        if np.ptp(a) > 0 and np.ptp(b) > 0:
            value = float(np.corrcoef(_ranks(a), _ranks(b))[0, 1])
    return dict(n=len(pairs), rho=value)


LOCAL_NOTE = ("Neighbours are chosen by Tanimoto similarity (Morgan radius 2, 2048 bits, chirality on), up to the k most "
              "similar; every molecule tied with the k-th is included. Training-neighbour error is the mean |prediction - "
              "observation| of the saved model on those training molecules: it is available without the record's own "
              "measurement, but it is in-sample and therefore optimistic, especially for flexible models; a record that "
              "is also in training counts its own copy. Evaluation-neighbour error uses the other records of the same "
              "set (the same canonical structure is excluded): it uses held-out measurements and is a description of "
              "where errors cluster, not something known at prediction time. Neighbours can be far away; read the "
              "similarity. Spearman correlations are descriptive, need at least 10 records, and have no p-value "
              "because records share neighbours.")


def local_error(records, results, train_rows, train_predictions, point, masked_rows, k, scientific=True):
    """Error of the nearest training and evaluation neighbours of every scorable evaluation record.

    train_rows: unmasked readable training rows; train_predictions: row -> recomputed prediction.
    """
    out = dict(k_requested=k, note=LOCAL_NOTE)
    gen = _gen()
    fp = lambda smiles: gen.GetFingerprint(parse_smiles(smiles))
    sub = [r for r in results if r["split"] in ("test", "external") and r["row"] not in masked_rows
           and r["key"] and r["replayed"] is not None and r["observed"] is not None]
    if not sub:
        return {**out, **_skip("No test or external record has both a measurement and a recomputed prediction.")}
    pool = []
    for row in sorted(train_rows):
        y = point(records[row-2], row)
        if y is not None and row in train_predictions:
            pool.append((fp(records[row-2]["smiles"].strip()), abs(train_predictions[row]-y)))
    fps = [fp(r["key"]) for r in sub]
    errors = [abs(r["replayed"]-r["observed"]) for r in sub]

    def nearest(query, candidates):
        """candidates: list of (fingerprint, absolute error)."""
        if not candidates:
            return None, 0, None
        sims = np.asarray(DataStructs.BulkTanimotoSimilarity(query, [c[0] for c in candidates]))
        kth = np.sort(sims)[-min(k, len(sims))]
        chosen = np.flatnonzero(sims >= kth)
        return float(np.mean([candidates[i][1] for i in chosen])), len(chosen), float(np.mean(sims[chosen]))

    ident, recs = _record_ids(records), []
    for r, f, error in zip(sub, fps, errors, strict=True):
        tr = nearest(f, pool)
        ev = nearest(f, [(g, e) for other, g, e in zip(sub, fps, errors, strict=True)
                         if other["split"] == r["split"] and other["key"] != r["key"]])
        recs.append(dict(row=r["row"], split=r["split"], record_id=ident(r["row"]), abs_residual=error,
                         train_neighbour_mae=tr[0], n_train_neighbours=tr[1], train_neighbour_similarity=tr[2],
                         evaluation_neighbour_mae=ev[0], n_evaluation_neighbours=ev[1],
                         evaluation_neighbour_similarity=ev[2]))
    splits = {}
    for split in ("test", "external"):
        rr = [x for x in recs if x["split"] == split]
        if not rr:
            continue
        s = dict(n=len(rr), mae=float(np.mean([x["abs_residual"] for x in rr])))
        for name in ("train", "evaluation"):
            have = [x for x in rr if x[f"{name}_neighbour_mae"] is not None]
            s[f"{name}_neighbours"] = dict(n=len(have),
                median_neighbour_mae=float(np.median([x[f"{name}_neighbour_mae"] for x in have])) if have else None,
                median_similarity=float(np.median([x[f"{name}_neighbour_similarity"] for x in have])) if have else None,
                spearman_with_abs_residual=_spearman([(x[f"{name}_neighbour_mae"], x["abs_residual"]) for x in have]))
        splits[split] = s
    out.update(status="computed", n_training_pool=len(pool), splits=splits, records=recs)
    if not pool:
        out["train_skip_reason"] = ("Replay-only mode does not featurize training records." if not scientific else
                                    "No training row has both a measurement and a recomputed prediction.")
    return out


CRITERIA = (("knn_tanimoto", "kNN Tanimoto distance"), ("feature_range", "Training feature range"),
            ("leverage", "Leverage h <= h*"), ("mahalanobis", "Mahalanobis distance"))
PERFORMANCE_NOTE = ("RMSE, MAE, mean error (prediction - observation) and R² of the recomputed predictions inside and outside "
                    "each criterion, with molecule-level bootstrap intervals for RMSE. Descriptive: no significance test, "
                    "the groups differ in more than their distance to training, and R² depends on the spread of y inside "
                    f"a group. A group with fewer than {MIN_GROUP} records is too small to compare and gets no R² or interval. "
                    "Records also present "
                    "in training sit inside most criteria and have in-sample errors, so the scores without them are given "
                    "too. The criteria overlap and are not independent confirmations.")


def performance(results, knn, scientific_results, descriptor, masked_rows, score):
    """Scores inside vs outside every applicability criterion. score: the audit's own metric function."""
    flags = {}
    flags["knn_tanimoto"] = ({x["row"]: x["inside"] for x in knn["records"]} if knn["status"] == "computed"
                             else knn["reason"])
    domain = scientific_results.get("domain", {})
    if domain.get("status") == "computed":
        outside = set(domain["outside_rows"])
        flags["feature_range"] = {r["row"]: r["row"] not in outside for r in results if r["replayed"] is not None}
    else:
        flags["feature_range"] = domain.get("detail", "Replay-only mode was selected.")
    for name in ("leverage", "mahalanobis"):
        flags[name] = ({x["row"]: x[f"inside_{name}"] for x in descriptor["records"]}
                       if descriptor[name]["status"] == "computed" else descriptor[name]["reason"])

    def group(rows):
        s = score(rows, "replayed")
        d = [r["replayed"]-r["observed"] for r in rows]
        s.update(mae=float(np.mean(np.abs(d))) if d else None, bias=float(np.mean(d)) if d else None)
        if s["n"] < MIN_GROUP:  # an R² or bootstrap interval of a handful of records misleads
            s.update(r2=None, rmse_ci95=None)
        return s

    def compare(rows, inside):
        known = [r for r in rows if r["row"] in inside]
        a, b = ([r for r in known if inside[r["row"]] is flag] for flag in (True, False))
        return dict(inside=group(a), outside=group(b), n_not_classified=len(rows)-len(known),
                    comparable=len(a) >= MIN_GROUP and len(b) >= MIN_GROUP)

    out = dict(note=PERFORMANCE_NOTE, min_group=MIN_GROUP, criteria={})
    scorable = [r for r in results if r["row"] not in masked_rows and r["replayed"] is not None
                and r["observed"] is not None]
    for name, label in CRITERIA:
        inside = flags[name]
        if isinstance(inside, str):
            out["criteria"][name] = dict(label=label, **_skip(inside))
            continue
        splits = {}
        for split in ("test", "external"):
            rows = [r for r in scorable if r["split"] == split]
            if rows:
                splits[split] = dict(all=compare(rows, inside),
                    not_seen_in_training=compare([r for r in rows if not r["matching_train_rows"]], inside))
        out["criteria"][name] = dict(label=label, status="computed", splits=splits)
    if not scorable:
        out.update(_skip("No test or external record has both a measurement and a recomputed prediction."))
    else:
        out["status"] = "computed"
    return out


def predictions_only():
    """The same three keys for audits of a submitted prediction table."""
    no_model = ("Prediction-only audit: no model file with descriptor definitions is available, so there is no "
                "descriptor space for leverage or Mahalanobis distance.")
    not_run = ("Not run in the prediction-only audit: it computes neither an applicability domain nor neighbour errors.")
    return dict(applicability_domain_descriptor={**_skip(no_model), "leverage": _skip(no_model),
                "mahalanobis": _skip(no_model), "williams": _skip(no_model)},
                local_error=_skip(not_run), applicability_performance=_skip(not_run))


# ---------------------------------------------------------------- HTML

_STYLE = {"train": ("#8a9499", "Training"), "test": ("#2a78d6", "Test"), "external": ("#eb6834", "External")}


def _marker(split, x, y, tip):
    colour = _STYLE[split][0]
    tip = f"<title>{escape(tip)}</title>" if tip else ""
    if split == "train":  # circle, test: square, external: diamond (readable without colour)
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="none" stroke="{colour}" stroke-width="1.3">{tip}</circle>'
    if split == "test":
        return (f'<rect x="{x-3.8:.1f}" y="{y-3.8:.1f}" width="7.6" height="7.6" fill="{colour}" stroke="#fff" '
                f'stroke-width="1">{tip}</rect>')
    return (f'<path d="M{x:.1f} {y-5:.1f}l5 5-5 5-5-5Z" fill="{colour}" stroke="#fff" stroke-width="1">{tip}</path>')


def williams_svg(williams):
    """Inline SVG Williams plot. Far points are drawn on the axis edge; their tooltip keeps the true value."""
    points, h_star = williams["points"], williams["h_star"]
    top_h = max(max(p["leverage"] for p in points), h_star)
    xmax = 1.05*min(top_h, 4*h_star)
    ymax = 1.05*min(max([abs(p["standardized_residual"]) for p in points]+[OUTLIER_LIMIT+0.5]), 3*OUTLIER_LIMIT)
    width, height, left, right, top, bottom = 720, 430, 62, 16, 34, 48
    px = lambda h: left+(width-left-right)*min(h, xmax)/xmax
    py = lambda r: top+(height-top-bottom)*(ymax-max(-ymax, min(r, ymax)))/(2*ymax)
    text = lambda x, y, s, anchor="middle", extra="": (
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="12" fill="#435e62" {extra}>{escape(s)}</text>')
    line = lambda x1, y1, x2, y2, colour="#ccdada", dash="": (
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{colour}"'
        + (f' stroke-dasharray="{dash}"' if dash else "")+"/>")
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="100%" '
         f'style="max-width:{width}px;font-family:system-ui" role="img" aria-label="Williams plot: standardized residual '
         'against leverage">']
    for t in np.linspace(0, xmax, 6):
        s += [line(px(t), height-bottom, px(t), height-bottom+4), text(px(t), height-bottom+18, f"{t:.2g}")]
    step = 1 if ymax <= 5 else 3
    for t in range(-int(ymax//step)*step, int(ymax//step)*step+1, step):
        s += [line(left, py(t), width-right, py(t), "#ebf0f0"), text(left-8, py(t)+4, str(t), "end")]
    s += [line(left, height-bottom, width-right, height-bottom), line(left, top, left, height-bottom)]
    for limit in (OUTLIER_LIMIT, -OUTLIER_LIMIT):
        s.append(line(left, py(limit), width-right, py(limit), "#435e62", "5 4"))
    s += [line(px(h_star), top, px(h_star), height-bottom, "#435e62", "5 4"),
          text(px(h_star), top-6, f"h* = {h_star:.3g}"),
          text((left+width-right)/2, height-8, "Leverage h"),
          text(16, (top+height-bottom)/2, "Standardized residual",
               extra=f'transform="rotate(-90 16 {(top+height-bottom)/2:.1f})"')]
    clipped = 0
    for split in ("train", "test", "external"):
        for p in points:
            if p["split"] != split:
                continue
            h, r = p["leverage"], p["standardized_residual"]
            clipped += h > xmax or abs(r) > ymax
            s.append(_marker(split, px(h), py(r), f"{split} row {p['row']}: h = {h:.4g}, residual = {r:.3g} s"))
    x = left
    for split in ("train", "test", "external"):
        if any(p["split"] == split for p in points):
            s += [_marker(split, x+6, 12, ""), text(x+16, 16, _STYLE[split][1], "start")]
            x += 100
    s.append("</svg>")
    note = f"<p>{clipped} points beyond the axis range are drawn on its edge.</p>" if clipped else ""
    return "".join(s)+note


def descriptor_section(r):
    out = ["<h2>Leverage, Mahalanobis distance and Williams plot</h2>"]
    if r["status"] != "computed":
        return out[0]+f"<p>Not computed. {escape(r['reason'])}</p>"
    lev, mah, w = r["leverage"], r["mahalanobis"], r["williams"]
    names = ", ".join(r["descriptors"][:12])+(f" and {r['p']-12} more" if r["p"] > 12 else "")
    out.append(f"<p>Descriptor space (p = {r['p']}): {escape(names)}. Fitted on {r['n_training_used']} training rows"
               f" ({r['n_training_without_descriptors']} training rows without descriptors left out). "
               f"h* = {lev['h_star']:.4g}; Mahalanobis cut-off {mah['threshold']:.4g} "
               f"({r['percentile']:g}th percentile of training distances); condition number of the standardized training "
               f"matrix {r['condition_number']:.3g}.</p>")
    if lev["threshold_above_1"]:
        out.append("<p>h* is at least 1 because there are few training rows per descriptor: no training row can exceed "
                   "it and the warning has little value.</p>")
    if r["ill_conditioned"]:
        out.append("<p>The descriptors are nearly collinear; leverage and distance are sensitive to small changes.</p>")
    for split, v in lev["splits"].items():
        m = mah["splits"][split]
        out.append(f"<p>{escape(split)} · {v['n']} records: {v['n_outside']} above h*, "
                   f"{m['n_outside']} beyond the Mahalanobis cut-off.</p>")
    if w["status"] == "computed":
        out.append(williams_svg(w))
        out.append("<ul>"+"".join(
            f"<li>{escape(s)} · {v['n']} points: {v['high_leverage']} high leverage, {v['residual_outlier']} beyond "
            f"±3, {v['both']} both.</li>" for s, v in w["splits"].items())+"</ul>")
        out.append(f"<p>{escape(w['note'])}</p>")
    else:
        out.append(f"<p>Williams plot not drawn. {escape(w['reason'])}</p>")
    out.append(f"<p>{escape(r['space_note'])} {escape(r['note'])} Per-record values are in audit.json.</p>")
    return "".join(out)


def local_section(r):
    out = ["<h2>Local prediction error</h2>"]
    if r["status"] != "computed":
        return out[0]+f"<p>Not computed. {escape(r['reason'])}</p>"
    f = lambda x: "—" if x is None else f"{x:.3g}"
    out.append("<table><tr><th>Set</th><th>Neighbours</th><th>Records</th><th>Median neighbour MAE</th>"
               "<th>Median similarity</th><th>Spearman with record error</th></tr>")
    for split, v in r["splits"].items():
        for name in ("train", "evaluation"):
            n = v[f"{name}_neighbours"]
            rho = n["spearman_with_abs_residual"]
            out.append(f"<tr><td>{escape(split)}</td><td>{name}</td><td>{n['n']}</td><td>{f(n['median_neighbour_mae'])}</td>"
                       f"<td>{f(n['median_similarity'])}</td><td>{f(rho['rho'])} (n={rho['n']})</td></tr>")
    out.append("</table>")
    if "train_skip_reason" in r:
        out.append(f"<p>Training neighbours not used. {escape(r['train_skip_reason'])}</p>")
    out.append(f"<p>k = {r['k_requested']}. {escape(r['note'])}</p>")
    return "".join(out)


def performance_section(r):
    out = ["<h2>Performance inside and outside the applicability domain</h2>"]
    if r["status"] != "computed":
        return out[0]+f"<p>Not computed. {escape(r['reason'])}</p>"
    f = lambda x: "—" if x is None else f"{x:.3g}"
    out.append("<table><tr><th>Criterion</th><th>Set</th><th>Domain</th><th>Records</th><th>RMSE</th>"
               "<th>RMSE 95%</th><th>MAE</th><th>R²</th></tr>")
    skipped = []
    for c in r["criteria"].values():
        if c["status"] != "computed":
            skipped.append(f"<p>{escape(c['label'])} not compared. {escape(c['reason'])}</p>")
            continue
        for split, v in c["splits"].items():
            variants = [("", v["all"])]
            if v["not_seen_in_training"] != v["all"]:
                variants.append((", not seen in training", v["not_seen_in_training"]))
            for suffix, cmp in variants:
                for side in ("inside", "outside"):
                    g = cmp[side]
                    ci = " – ".join(map(f, g["rmse_ci95"])) if g["rmse_ci95"] else "—"
                    small = " (too few)" if g["n"] < r["min_group"] else ""
                    out.append(f"<tr><td>{escape(c['label'])}</td><td>{escape(split)}{suffix}</td><td>{side}</td>"
                               f"<td>{g['n']}{small}</td><td>{f(g['rmse'])}</td><td>{ci}</td><td>{f(g['mae'])}</td>"
                               f"<td>{f(g['r2'])}</td></tr>")
    out.append("</table>"+"".join(skipped)+f"<p>{escape(r['note'])}</p>")
    return "".join(out)
