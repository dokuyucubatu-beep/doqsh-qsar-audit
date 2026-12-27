"""90% split-conformal intervals for fixed, original-unit regression predictions."""
import csv
import json
import math
from collections import defaultdict
from html import escape
from pathlib import Path

from rdkit import Chem, rdBase

from .audit_model import check_headers, digest, read_csv_text
from .chem_utils import parse_smiles
from .extra_checks import fit_trace, neighborhood
from .report_html import render_document, status_badge
from .rows import weight


def _number(s, row, name):
    try:
        x = float(s)
        if math.isfinite(x):
            return x
    except (ValueError, TypeError):
        pass
    raise ValueError(f"Row {row}: {name} must be a finite number.")


def _radius(errors):
    # ceil(0.9*(n+1)), without interpolation or floating-point rounding.
    n = len(errors)
    k = (9*(n+1)+9)//10
    return {"n": n, "rank": k, "radius": sorted(errors)[k-1] if k <= n else None}


def _coverage(rows):
    issued = [r for r in rows if r["lower"] is not None]
    scored = [r for r in issued if r["covered"] is not None]
    n = len(scored)
    hits = sum(r["covered"] for r in scored)
    return dict(n=len(rows), issued=len(issued), scored=n, covered=hits,
                coverage=hits/n if n else None,
                mean_width=sum(r["upper"]-r["lower"] for r in issued)/len(issued) if issued else None)


def _read(path):
    with read_csv_text(path) as f:
        rd = csv.DictReader(f)
        fields = rd.fieldnames or []
        check_headers(fields, ("smiles","split","y","y_pred"), path)
        if len(set(fields)) != len(fields) or not {"smiles","split","y","y_pred"} <= set(fields):
            raise ValueError("The CSV needs smiles, split, y, y_pred and unique headers.")
        raw = list(rd)
    seen = defaultdict(list)
    ids = set()
    records = []
    for i,r in enumerate(raw,2):
        if None in r or None in r.values():
            raise ValueError(f"Row {i}: invalid number of fields.")
        if "record_id" in r:
            ident=r["record_id"].strip()
            if not ident or ident in ids:
                raise ValueError(f"Row {i}: record_id is empty or duplicated.")
            ids.add(ident)
        split = r["split"].strip().lower()
        if split not in ("train","calibration","test"):
            raise ValueError(f"Row {i}: split must be train, calibration or test.")
        mol = parse_smiles(r["smiles"])
        if mol is None:
            raise ValueError(f"Row {i}: independence cannot be checked with an unreadable structure.")
        key = Chem.MolToSmiles(mol)
        seen[key].append((i,split))
        if split=="train":
            continue
        pred = _number(r["y_pred"], i, "y_pred")
        w = weight(r,i)
        if w not in (0,1):
            raise ValueError(f"Row {i}: w can only be 0 or 1.")
        point = w==1 and (r.get("relation") or "=").strip()=="=" and r["y"].strip()
        y = _number(r["y"],i,"y") if point else None
        records.append(dict(row=i, key=key, split=split, y=y, prediction=pred))
    if {r["split"].strip().lower() for r in raw} != {"train","calibration","test"}:
        raise ValueError("Separate train, calibration and test records are required.")
    # Repeated training records alone do not leak into calibration or evaluation.
    overlap = [dict(key=k, rows=[i for i,_ in entries], splits=[s for _,s in entries])
               for k,entries in seen.items() if len(entries)>1 and any(s!="train" for _,s in entries)]
    return raw, records, overlap


def conformal_intervals(data, *, output, method="global", fit_manifest=None):
    """Calibrate a frozen regressor's predictions and audit coverage by train similarity."""
    if method not in ("global","similarity"):
        raise ValueError("method must be global or similarity.")
    dest = Path(output)
    if dest.exists():
        raise FileExistsError(dest)
    raw, records, overlap = _read(data)
    trace = fit_trace(raw,fit_manifest)
    reasons = []
    if overlap:
        reasons.append("There are duplicated structures involving the calibration or test set.")
    if trace["status"]=="leakage":
        reasons.append("The fit log contains calibration or test rows.")
    if fit_manifest is not None and any(e["unknown"] for e in trace["events"]):
        reasons.append("Some IDs in the fit log are not in this table.")
    warning = ("No fit log was provided. Which rows preprocessing and model selection saw could not be verified."
               if fit_manifest is None else "The fit check covers only the reported events.")
    report = dict(method=method, nominal=.9, similarity_threshold=.7, rdkit=rdBase.rdkitVersion,
                  data_sha256=digest(data), fit_trace=trace, overlaps=overlap, blocked_reasons=reasons,
                  provenance_warning=warning, calibration={}, groups={}, records=[],
                  excluded_calibration_rows=[r["row"] for r in records if r["split"]=="calibration" and r["y"] is None])
    report["status"] = "blocked" if reasons else "computed"
    if not reasons:
        near = neighborhood(raw, records)
        report["similarity_method"] = near["method"]
        sim = {r["row"]:r["tanimoto"] for r in near["records"]}
        errors = {name:[] for name in ("all","near","far")}
        for r in records:
            r["similarity"] = sim[r["row"]]
            r["group"] = "near" if r["similarity"]>=.7 else "far"
            if r["split"]=="calibration" and r["y"] is not None:
                err = abs(r["prediction"]-r["y"])
                errors["all"].append(err)
                errors[r["group"]].append(err)
        report["calibration"] = {k:_radius(v) for k,v in errors.items()}
        for r in records:
            if r["split"]!="test":
                continue
            rad = report["calibration"][r["group"] if method=="similarity" else "all"]["radius"]
            lo = r["prediction"]-rad if rad is not None else None
            hi = r["prediction"]+rad if rad is not None else None
            report["records"].append(dict(row=r["row"], group=r["group"], similarity=r["similarity"],
                prediction=r["prediction"],observed=r["y"],lower=lo,upper=hi,
                covered=lo<=r["y"]<=hi if lo is not None and r["y"] is not None else None))
        rr=report["records"]
        report["groups"]={k:_coverage(rr if k=="all" else [r for r in rr if r["group"]==k])
                          for k in ("all","near","far")}
        issued=report["groups"]["all"]["issued"]
        if issued<len(rr):
            report["status"]="partial" if issued else "insufficient_calibration"
    payload=json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)
    page=_html(report)
    dest.mkdir(parents=True,exist_ok=False)
    (dest/"audit.json").write_text(payload,encoding="utf-8")
    (dest/"report.html").write_text(page,encoding="utf-8")
    if report["records"]:
        with (dest/"intervals.csv").open("w",encoding="utf-8-sig",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(report["records"][0]))
            writer.writeheader()
            writer.writerows(report["records"])
    return dest/"report.html"


def _html(r):
    state = {
        "blocked": "Interval generation blocked",
        "computed": "Intervals generated",
        "partial": "Insufficient calibration in some groups",
        "insufficient_calibration": "Insufficient calibration",
    }
    scope = (
        "The 90% target assumes that calibration and future samples are exchangeable. "
        "It gives no guarantee for a single molecule or a new chemical series. "
        "This is not an OECD compliance approval."
    )
    intro_parts = [f'<div class="scope-banner"><p>{escape(scope)}</p></div>']
    flags = [("risk", s, "interval-status") for s in r["blocked_reasons"]]
    if r["status"] in ("partial", "insufficient_calibration"):
        flags.append(("warn", f"{state[r['status']]}.", "calibration-summary" if r["groups"] else "interval-status"))
    for k, label in (("all", "All"), ("near", "Near"), ("far", "Far")):
        g = (r["groups"] or {}).get(k)
        if g and g["coverage"] is not None and g["coverage"] < r["nominal"]:
            flags.append((
                "warn",
                f"Observed coverage in the {label.lower()} group is below {r['nominal']:.0%} target "
                f"({g['covered']}/{g['scored']}, {g['coverage']:.1%}).",
                "group-coverage",
            ))
    if r.get("provenance_warning"):
        flags.append(("warn", r["provenance_warning"], "interval-status"))

    if flags:
        flag_items = "".join(
            f'<li><span class="badge {"badge-risk" if lvl == "risk" else "badge-warn"}">'
            f'{"Risk" if lvl == "risk" else "Notice"}</span> {escape(txt)} '
            f'<a class="flag-link" href="#{escape(tgt)}">View section</a></li>'
            for lvl, txt, tgt in flags
        )
        intro_parts.append(
            f'<div class="flag-box has-flags" role="region" aria-label="Evidence flags">'
            f'<div class="flag-title">Evidence flags ({len(flags)})</div>'
            f'<ul class="flag-list">{flag_items}</ul></div>'
        )
    else:
        intro_parts.append(
            '<div class="flag-box no-flags" role="region" aria-label="Evidence flags">'
            '<div class="flag-title">Evidence flags</div>'
            '<p>No automated evidence flags were triggered by the checks performed in this report. '
            'This is a summary of recorded checks, not an OECD compliance approval.</p></div>'
        )

    status_parts = [
        f"<p>Status: {status_badge(r['status'])}</p>",
        f"<p>{escape(r['provenance_warning'])}</p>",
        *(f"<p>{escape(s)}</p>" for s in r["blocked_reasons"]),
    ]
    for e in r["fit_trace"].get("events", []):
        if e["heldout"] or e["unknown"]:
            status_parts.append(
                f"<p>{escape(e['stage'])} · {len(e['heldout'])} held-out records, {len(e['unknown'])} unknown IDs.</p>"
            )
    sections = [("interval-status", state[r["status"]], "".join(status_parts))]

    if r["groups"]:
        cal_parts = [
            "<p>Method: "
            + ("single half-width" if r["method"] == "global" else "half-width per similarity group")
            + ". Near group: Tanimoto ≥ 0.70 to the nearest training molecule.</p>"
        ]
        for k in (("all",) if r["method"] == "global" else ("near", "far")):
            c = r["calibration"][k]
            radius = "insufficient" if c["radius"] is None else f"{c['radius']:.4g}"
            label = {"all": "All", "near": "Near", "far": "Far"}[k]
            cal_parts.append(f"<p>Calibration · {label} · {c['n']} usable measurements · half-width {radius}.</p>")
        sections.append(("calibration-summary", "Calibration summary", "".join(cal_parts)))

        cov_parts = [
            "<table><tr><th>Group</th><th>Test records</th><th>Intervals issued</th><th>Covered / measured</th>"
            "<th>Coverage</th><th>Mean full width</th></tr>"
        ]
        for k, g in r["groups"].items():
            label = {"all": "All", "near": "Near", "far": "Far"}[k]
            cov = "—" if g["coverage"] is None else f"{g['coverage']:.1%}"
            width = "—" if g["mean_width"] is None else f"{g['mean_width']:.4g}"
            cov_parts.append(
                f"<tr><td>{label}</td><td>{g['n']}</td><td>{g['issued']}</td>"
                f"<td>{g['covered']} / {g['scored']}</td><td>{cov}</td><td>{width}</td></tr>"
            )
        cov_parts.append(
            "</table><p>Calibration needs at least 9 usable measurements. "
            "Test rows without a measurement are not in the coverage denominator.</p>"
        )
        for k, label in (("near", "Near"), ("far", "Far")):
            g = r["groups"][k]
            if g["coverage"] is not None and g["coverage"] < .9:
                cov_parts.append(
                    f"<p>Observed coverage in the {label.lower()} group is below target ({g['covered']}/{g['scored']}). "
                    "This result describes this test sample.</p>"
                )
        sections.append(("group-coverage", "Group coverage", "".join(cov_parts)))

    prov_body = (
        f"<ul><li>Data SHA-256: <code>{escape(str(r['data_sha256']))}</code></li>"
        f"<li>Method: {escape(str(r['method']))} (nominal {100 * r['nominal']:.0f}%)</li>"
        f"<li>Excluded calibration rows: {len(r['excluded_calibration_rows'])}</li></ul>"
    )
    sections.append(("input-provenance", "Input and provenance", prov_body))

    return render_document(
        "DoQSh · Prediction intervals",
        "DoQSh · 90% prediction intervals",
        "".join(intro_parts),
        sections,
        footer_html=f"RDKit {escape(str(r['rdkit']))}",
    )
