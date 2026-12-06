"""Additive audit evidence: replicate measurements, goodness-of-fit, baselines and reproducibility.

Everything here only reads values the audit already computed. Results go into new audit.json keys.
"""
from html import escape

import numpy as np

REPLICATE_TOL_DEFAULT = 0.5


def _members(rows, records, point, ids):
    """Collect (key -> [(row, split, value, record_id)]) from (row, split, key) triples."""
    out = {}
    for row, split, key in rows:
        if key is None:
            continue
        raw = records[row-2]
        out.setdefault(key, []).append(dict(row=row, split=split, value=point(raw),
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
